# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = ["cyvcf2==0.31.4", "numpy==2.2.6", "requests==2.32.5"]
# ///
"""Read bounded GCS object heads and audit fixed diploid imputation AF/INFO."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal, InvalidOperation
import fcntl
import gzip
import hashlib
import io
from itertools import combinations
import json
import logging
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile
from urllib.parse import quote

from cyvcf2 import VCF
import numpy as np
import requests


LABELS = ["cohort_50k", *(f"teaspoons_{i}" for i in range(5))]
DESCRIPTIONS = dict(ID="Atomic variant ID", RAF="Panel reference allele frequency",
                    AF="Recalculated allele frequency", INFO="Recalculated IMPUTE INFO score")


def uris(chrom):
    yield f"gs://long-reads-phase-2-imputation-vwb/info_fix/chr{chrom}/aou2_50k.cohort_info.chr{chrom}.bcf"
    for i in range(5):
        yield ("gs://long-reads-phase-2-imputation-staging-wb-rapid-tomato-9816/"
               f"50k-tsps-finalized-vcfs/finalized-vcfs/teaspoons_50001_batch_{i}.chr{chrom}.vcf.gz")


def object_url(uri):
    bucket, name = uri[5:].split("/", 1)
    return f"https://storage.googleapis.com/storage/v1/b/{bucket}/o/{quote(name, safe='')}"


def read_head(session, uri, metadata, limit):
    size = int(metadata["size"])
    n = min(size, limit)
    params = dict(alt="media", generation=metadata["generation"])
    with session.get(object_url(uri), params=params, headers={"Range": f"bytes=0-{n-1}", "Accept-Encoding": "gzip"},
                     stream=True, allow_redirects=False, timeout=(15, 90)) as response:
        response.raise_for_status()
        expected = f"bytes 0-{n-1}/{size}"
        if response.status_code != 206 or response.headers.get("Content-Range") != expected:
            raise ValueError("GCS did not honor the requested range; stopped before reading the body")
        data = response.raw.read(n, decode_content=False)
        if len(data) != n:
            raise ValueError("Short GCS range response")
        return data


def bounded_vcf(head, path, max_records, whole_object=False):
    # Keep only whole BGZF blocks. A prefix can end inside a block or a sample row.
    offset = 0
    while offset + 18 <= len(head):
        if head[offset:offset+4] != b"\x1f\x8b\x08\x04" or head[offset+12:offset+16] != b"BC\x02\x00":
            raise ValueError("Invalid BGZF block header")
        length = struct.unpack_from("<H", head, offset + 16)[0] + 1
        if length < 26:
            raise ValueError("Invalid BGZF block length")
        if offset + length > len(head):
            break
        offset += length
    if whole_object and offset != len(head):
        raise ValueError("Object ends in a partial BGZF block")
    with gzip.GzipFile(fileobj=io.BytesIO(head[:offset])) as src, path.open("wb") as dst:
        binary = path.suffix == ".bcf"
        if binary:
            prefix = src.read(9)
            if len(prefix) != 9 or prefix[:5] != b"BCF\x02\x02":
                raise ValueError("Incomplete or invalid BCF 2.2 header")
            length = struct.unpack_from("<I", prefix, 5)[0]
            header = src.read(length)
            if len(header) != length or not header.endswith(b"\0"):
                raise ValueError("Incomplete BCF sample header; increase --head-mib")
            dst.write(prefix + header)
        else:
            while True:
                line = src.readline()
                if not line.startswith(b"#") or not line.endswith(b"\n"):
                    raise ValueError("Incomplete VCF sample header; increase --head-mib")
                dst.write(line)
                if line.startswith(b"#CHROM\t"):
                    break
        for _ in range(max_records):
            if binary:
                prefix = src.read(8)
                if len(prefix) != 8:
                    if whole_object and prefix:
                        raise ValueError("Partial BCF record header")
                    break
                length = sum(struct.unpack("<II", prefix))
                record = src.read(length)
                if len(record) != length:
                    if whole_object:
                        raise ValueError("Partial BCF record")
                    break
                dst.write(prefix + record)
            else:
                line = src.readline()
                if not line.endswith(b"\n"):
                    if whole_object and line:
                        raise ValueError("Unterminated VCF record")
                    break
                dst.write(line)
        # Reading through the next block boundary validates the CRC of the last
        # contributing block. GzipFile validates earlier blocks while decoding.
        src.read(65537)


def layouts(n, width):
    full, extra = divmod(n, width)
    sizes = [width] * full
    yield "contiguous", sizes + ([extra] if extra else [])
    if extra and full:
        yield "extra_in_last", sizes[:-1] + [width + extra]
        if full > 1:
            yield "extra_in_first", [width + extra] + sizes[1:]
        if extra == 1 and full == 10:
            for pos in range(1, full - 1):
                yield f"extra_in_group_{pos+1}", sizes[:pos] + [width + extra] + sizes[pos+1:]


def minibatch(moment, start, n):
    # Rust accumulates in order in float32. np.sum may use pairwise summation.
    ds, squared, second = np.add.accumulate(moment[:, start:start+n], axis=1, dtype=np.float32)[:, -1]
    h = np.float32(2 * n)
    af = ds / h
    info = np.float32(1)
    if 0 < af < 1:
        info -= (second - squared) / (h * af * (np.float32(1) - af))
    rounded = math.floor(float(max(info, 0) * np.float32(1000)) + 0.5) / 1000
    return n, float(f"{af:.3f}"), rounded


def three_sig(x):
    if x == 0:
        return 0.0
    factor = 10.0 ** (2.0 - math.floor(math.log10(abs(x))))
    return round(x * factor) / factor


def pool(groups):
    n = sum(g[0] for g in groups)
    weighted, unc = 0.0, 0.0
    for size, p, i in groups:
        weighted += p * size
        unc += (1 - i) * 2 * size * p * (1 - p)
    af = weighted / n
    info = 1 - unc / (2 * n * af * (1 - af)) if 0 < af < 1 else 1.0
    return n, three_sig(af), three_sig(info)


def predictions(gp, width):
    d = gp[:, 1] + np.float32(2) * gp[:, 2]
    moments = np.vstack((d, d*d, gp[:, 1] + np.float32(4)*gp[:, 2]))
    parts = {}
    for label, sizes in layouts(len(gp), width):
        start = 0
        groups = []
        for size in sizes:
            if (start, size) not in parts:
                parts[start, size] = minibatch(moments, start, size)
            groups.append(parts[start, size])
            start += size
        first_delivery = pool(groups[:10]) if width == 1000 and len(gp) == 50000 else groups[0]
        yield label, pool(groups), groups[0], first_delivery
        if len(gp) == 50000 and width == 1000 and label == "contiguous":
            children = [pool(groups[k:k+10]) for k in range(0, len(groups), 10)]
            yield "five_rounded_10k", pool(children), groups[0], children[0]


def close(a, b):
    return math.isclose(a, b, rel_tol=2e-6, abs_tol=1e-10)


def inspect(path, chrom, width):
    reader = VCF(str(path))
    counts = Counter()
    models = {key: Counter() for key, _ in layouts(len(reader.samples), width)}
    samples = reader.samples
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("Empty or duplicate sample IDs in header")
    fingerprint = sum(bool(re.search(rf'^##INFO=<ID={tag},[^\n]*Description="{desc}"', reader.raw_header, re.M))
                      for tag, desc in DESCRIPTIONS.items())
    try:
        for r in reader:
            counts["records"] += 1
            if r.CHROM.removeprefix("chr") != str(chrom):
                raise ValueError(f"Record contig differs from expected chr{chrom}")
            if len(r.ALT) != 1 or "GP" not in r.FORMAT:
                counts["unsupported_or_no_gp"] += 1
                continue
            alt = r.ALT[0]
            is_sv = bool(r.INFO.get("SVTYPE") or re.match(r"<(DEL|DUP|INS|INV|CNV|BND|CPX)(:|>)", alt)
                         or "[" in alt or "]" in alt or abs(len(r.REF) - len(alt)) >= 50)
            gp = r.format("GP")
            if (gp is None or gp.shape != (len(samples), 3) or not np.isfinite(gp).all()
                    or gp.min() < 0 or gp.max() > 1 or np.max(np.abs(gp.sum(axis=1) - 1)) > 0.0021):
                counts["invalid_or_missing_gp"] += 1
                continue
            observed = [r.INFO.get(tag) for tag in ("AF", "INFO")]
            if any(not isinstance(v, (float, int)) or not math.isfinite(v) for v in observed):
                counts["missing_scores"] += 1
                continue
            counts["compared"] += 1
            counts["recognizable_sv_compared"] += is_sv
            for label, (_, af, info), (_, _, first_info), (_, _, carried_info) in predictions(
                    gp.astype(np.float32, copy=False), width):
                m = models.setdefault(label, Counter())
                af_ok, info_ok = close(af, observed[0]), close(info, observed[1])
                m["af_matches"] += af_ok
                m["info_matches"] += info_ok
                m["joint_matches"] += af_ok and info_ok
                m["recognizable_sv_joint_matches"] += is_sv and af_ok and info_ok
                if 0 < af < 1 and 0 < info < 1 and af_ok and info_ok:
                    m["interior_matches"] += 1
                    m["distinct_from_first_info"] += not close(first_info, info) and not close(carried_info, info)
                m["max_af_error"] = max(m["max_af_error"], abs(af - observed[0]))
                m["max_info_error"] = max(m["max_info_error"], abs(info - observed[1]))
    finally:
        reader.close()
    return samples, dict(counts), models, fingerprint


def verdict(counts, models):
    n = counts.get("compared", 0)
    if not n:
        return "INSUFFICIENT"
    matching = [m for m in models.values() if m.get("joint_matches", 0) == n]
    if not matching:
        return "DISAGREES_WITH_TESTED_LAYOUTS"
    if max(m.get("interior_matches", 0) for m in matching) < 3:
        return "INSUFFICIENT_INFORMATIVE"
    if max(m.get("distinct_from_first_info", 0) for m in matching) < 3:
        return "AGREES_LIMITED_DISCRIMINATION"
    return "CONSISTENT_ON_SAMPLED_SITES"


def stored_scores(path, chrom):
    sites = {}
    with path.open("rb") as handle:
        for line in handle:
            if line.startswith(b"#"):
                continue
            chrom_name, pos, variant_id, ref, alt, _, _, attributes = (
                item.decode() for item in line.rstrip(b"\r\n").split(b"\t", 8)[:8])
            if chrom_name.removeprefix("chr") != str(chrom):
                raise ValueError(f"Unexpected contig in chr{chrom} file")
            key = (chrom_name, int(pos), ref, alt)
            if key in sites:
                sites[key] = None  # ambiguous even if the two INFO values agree
                continue
            tags = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
            identifiers = tuple([variant_id] + [tags.get(t, ".") for t in ("ID", "END", "SVTYPE", "SVLEN")])
            is_sv = bool(tags.get("SVTYPE") or alt.startswith("<") or "[" in alt or "]" in alt
                         or abs(len(ref) - len(alt)) >= 50)
            sites[key] = (identifiers, tags.get("INFO", "."), is_sv)
    return sites


def compare_sites(files):
    counts = Counter()
    compared = []
    for key in sorted(set().union(*(f.keys() for f in files))):
        if not all(key in f for f in files):
            counts["outside_five_way_intersection"] += 1
            continue
        records = [f[key] for f in files]
        if any(r is None for r in records):
            counts["duplicate_key"] += 1
            continue
        identity, _, is_sv = records[0]
        if any(r[0] != identity for r in records[1:]):
            counts["inconsistent_site_identifiers"] += 1
            continue
        alt = key[3]
        if "," in alt or alt in (".", "*", "<NON_REF>", "<*>"):
            counts["unsupported_alleles"] += 1
            continue
        if alt.startswith("<") and identity[0] == identity[1] == "." and not (
                identity[2] != "." and re.match(r"<(DEL|DUP|INV)(:|>)", alt)):
            counts["unresolved_symbolic_identity"] += 1
            continue
        strings = [r[1] for r in records]
        try:
            values = [Decimal(s) for s in strings]
        except InvalidOperation:
            values = []
        if not values or not all(v.is_finite() for v in values):
            counts["missing_or_invalid_info"] += 1
            continue
        distinct = len(set(values))
        compared.append(dict(chrom=key[0], pos=key[1], ref=key[2], alt=alt, id=identity[0],
                             sv=is_sv, scores=strings, distinct=distinct, spread=str(max(values)-min(values))))
    return dict(counts), compared


def report_comparison(results, out):
    failed = [r for result in results for r in result["rows"] if "error" in r]
    if failed:
        raise SystemExit("Incomplete comparison. See run.log and compare.chr*.json for failed inputs.")
    sites = [s for result in results for s in result["compared"]]
    labels = LABELS[1:]
    path = out / "five_batch_scores.tsv"
    temp = path.with_suffix(".tmp")
    with temp.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["chrom", "pos", "ref", "alt", "id", "sv", *labels, "distinct_scores", "max_minus_min"])
        for s in sites:
            writer.writerow([*(s[k] for k in ("chrom", "pos", "ref", "alt", "id", "sv")),
                             *s["scores"], s["distinct"], s["spread"]])
    temp.replace(path)
    print("subset\tcompared\tall_five_equal\tat_least_one_differs\tmax_spread")
    for name, rows in [("all", sites), ("recognizable_SVs", [s for s in sites if s["sv"]])]:
        equal = sum(s["distinct"] == 1 for s in rows)
        spread = max((Decimal(s["spread"]) for s in rows), default="NA")
        print(name, len(rows), equal, len(rows)-equal, spread, sep="\t")
    if sites:
        print("batch_pair\tequal\tdifferent")
        for i, j in combinations(range(5), 2):
            equal = sum(Decimal(s["scores"][i]) == Decimal(s["scores"][j]) for s in sites)
            print(f"{labels[i]}/{labels[j]}", equal, len(sites)-equal, sep="\t")
    skipped = Counter()
    for result in results:
        skipped.update(result["excluded"])
    print("Excluded keys:", dict(skipped))
    print("Local per-variant scores:", path)


def audit_chrom(args, chrom):
    compare = args.compare_teaspoons
    cache = args.out / (f"compare.chr{chrom}.json" if compare else f"chr{chrom}.json")
    params = dict(version=1, chrom=chrom, head_mib=args.head_mib, records=args.records, minibatch=args.minibatch)
    rows, members, overlaps = [], {}, {}
    files = []
    with requests.Session() as session:
        token = subprocess.check_output(["gcloud", "auth", "print-access-token"], text=True).strip()
        session.headers["Authorization"] = f"Bearer {token}"
        session.params["userProject"] = args.project
        for label, uri in zip(LABELS, uris(chrom)):
            if compare and label == LABELS[0]:
                continue
            row = dict(batch=label, chrom=chrom, uri=uri)
            rows.append(row)
            try:
                response = session.get(object_url(uri), params={"fields": "size,generation"}, timeout=(15, 60))
                response.raise_for_status()
                row.update(response.json())
            except Exception as exc:
                row["error"] = str(exc)
        sources = [(r["uri"], r.get("generation"), r.get("size")) for r in rows]
        signature = hashlib.sha256(json.dumps([params, sources]).encode()).hexdigest()
        if cache.exists() and all("error" not in r for r in rows):
            prior = json.loads(cache.read_text())
            if prior["signature"] == signature and all("error" not in r for r in prior["rows"]):
                logging.info("chr%s reusing generation-matched audit", chrom)
                return prior
        for row in rows:
            if "error" in row:
                continue
            try:
                data = read_head(session, row["uri"], row, args.head_mib * 2**20)
                row["bytes"] = len(data)
                with tempfile.TemporaryDirectory(dir=args.out) as temp:
                    path = Path(temp) / ("head.bcf" if row["uri"].endswith(".bcf") else "head.vcf")
                    bounded_vcf(data, path, args.records, len(data) == int(row["size"]))
                    if compare:
                        files.append(stored_scores(path, chrom))
                        row["keys"] = len(files[-1])
                        logging.info("chr%s %s %s keys in prefix", chrom, row["batch"], row["keys"])
                        continue
                    samples, counts, models, fingerprint = inspect(path, chrom, args.minibatch)
                row.update(samples=len(samples), counts=counts, models=models, fix_header_matches=fingerprint,
                           order_digest=hashlib.sha256("\0".join(samples).encode()).hexdigest(),
                           members_digest=hashlib.sha256("\0".join(sorted(samples)).encode()).hexdigest(),
                           verdict=verdict(counts, models))
                members[row["batch"]] = set(samples)
            except Exception as exc:
                row["error"] = str(exc)
            logging.info("chr%s %s %s", chrom, row["batch"], row.get("error") or row["verdict"])
        for i, left in enumerate(LABELS):
            for right in LABELS[i+1:]:
                if left in members and right in members:
                    overlaps[f"{left}/{right}"] = len(members[left] & members[right])
    result = dict(signature=signature, parameters=params, rows=rows, overlaps=overlaps)
    if compare and len(files) == 5:
        result["excluded"], result["compared"] = compare_sites(files)
    tmp = cache.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2))
    tmp.replace(cache)
    return result


def report(results, out):
    flags = []
    rows = [r for result in results for r in result["rows"]]
    columns = ["chrom", "batch", "samples", "fix_header_matches", "records", "compared", "recognizable_sv_compared",
               "unsupported_or_no_gp", "invalid_or_missing_gp", "missing_scores", "verdict", "bytes", "error"]
    with (out / "files.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow({**r, **r.get("counts", {})})
    print("batch\tchr_read\tsamples_per_file\tmembership\torder\tchr_with_GP_checks\tchr_fix_headers"
          "\tbest_layout\tAF+INFO_match/tested\tSV_match/tested\tpooled_evidence")
    for batch in LABELS:
        usable = [r for r in rows if r["batch"] == batch and "error" not in r]
        counts, models = Counter(), {}
        for r in usable:
            counts.update(r["counts"])
            for key, model in r["models"].items():
                models.setdefault(key, Counter()).update({k: v for k, v in model.items() if not k.startswith("max_")})
        ns = sorted({r["samples"] for r in usable})
        membership_ok = len({r["members_digest"] for r in usable}) == 1
        order_ok = len({r["order_digest"] for r in usable}) == 1
        best = max(models, key=lambda k: models[k]["joint_matches"], default=None)
        best_model = models.get(best, Counter())
        print(batch, f"{len(usable)}/{len(results)}", ",".join(map(str, ns)) or "?",
              "stable" if membership_ok else "unknown/changed", "stable" if order_ok else "unknown/changed",
              sum(bool(r["counts"].get("compared")) for r in usable),
              sum(r["fix_header_matches"] == 4 for r in usable), best if counts["compared"] else "-",
              f"{best_model['joint_matches']}/{counts['compared']}",
              f"{best_model['recognizable_sv_joint_matches']}/{counts['recognizable_sv_compared']}",
              verdict(counts, models), sep="\t")
        if not (membership_ok and order_ok and len(usable) == len(results)):
            flags.append(f"{batch} incomplete or inconsistent headers")
    for result in results:
        sizes = [r.get("samples", -1) for r in result["rows"]]
        if sizes[0] != 50000 or sorted(sizes[1:]) != [10000]*4 + [10001]:
            flags.append(f"chr{result['parameters']['chrom']} sample counts {sizes}")
        for pair, overlap in result["overlaps"].items():
            if overlap:
                flags.append(f"chr{result['parameters']['chrom']} {pair} share {overlap} IDs")
    print("Layout:", "as expected; six disjoint headers per chromosome" if not flags else "REVIEW")
    for flag in flags:
        print(" ", flag)
    print(f"Per-file counts and verdicts: {out / 'files.tsv'}")
    print("Per-model AF/INFO matches, maximum errors, header hashes and overlaps: chr*.json")
    if any("error" in r for r in rows):
        raise SystemExit("Some objects could not be audited. See the error column in files.tsv.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--project", required=True)
    cli.add_argument("--head-mib", type=int, default=2)
    cli.add_argument("--records", type=int, default=32)
    cli.add_argument("--minibatch", type=int, default=1000)
    cli.add_argument("--threads", type=int, default=4)
    cli.add_argument("--compare-teaspoons", action="store_true",
                     help="compare stored INFO across the five teaspoons files at matched sites")
    args = cli.parse_args()
    if min(args.head_mib, args.records, args.minibatch, args.threads) <= 0:
        cli.error("All numeric parameters must be positive")
    os.umask(0o077)
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        logging.basicConfig(filename=args.out / "run.log", level=logging.INFO, format="%(asctime)s %(message)s")
        logging.info("Parameters %s", vars(args))
        with ThreadPoolExecutor(max_workers=args.threads) as pool_threads:
            results = list(pool_threads.map(lambda chrom: audit_chrom(args, chrom), range(1, 23)))
        if args.compare_teaspoons:
            report_comparison(results, args.out)
        else:
            report(results, args.out)


if __name__ == "__main__":
    main()
