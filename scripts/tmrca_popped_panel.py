"""Original AoU popped BCFs and per-population, allele-specific SV frequencies."""
import csv
import gzip
import hashlib
import json
import logging
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pysam

from gamma_smc_aou.workbench import read_sample_list, sha256_file
from inspect_sv_representation import SOURCE, describe

MODE = "original_popped"
SOURCE_TEMPLATE = SOURCE.replace(".chr1.", ".chr{chrom}.")
AF_POLICY = "v2: trimmed max(REF,ALT) or symbolic SV length, 50 <= size < 10000"


def source_identity(chrom, flags):
    uri = SOURCE_TEMPLATE.format(chrom=chrom)
    fingerprint = subprocess.check_output(["gcloud", "storage", "objects", "describe", uri,
        "--format=value(generation,size,crc32c_hash)", *flags], text=True).strip()
    if len(fingerprint.split()) != 3:
        raise ValueError(f"{uri}: incomplete cloud object fingerprint")
    return {"uri": uri, "cloud_fingerprint": fingerprint}


def sv_details(record, alt, allele):
    ref = record.ref
    if alt.startswith("<") and alt.endswith(">"):
        kind = alt[1:-1].split(":")[0]
        if kind not in {"DEL", "DUP", "INS", "INV", "CNV"}:
            return None
        lengths = record.info.get("SVLEN") if "SVLEN" in record.header.info else None
        if isinstance(lengths, tuple):
            length = lengths[allele-1] if len(lengths) == len(record.alts) else None
        else:
            length = lengths if len(record.alts) == 1 else None
        span = record.stop - record.pos if len(record.alts) == 1 else 0
        size = abs(length) if length is not None else span if kind != "INS" else 0
        if 50 <= size < 10000:
            if kind == "INS":
                return record.pos, record.pos + 1, size, kind
            return record.pos, record.pos + (span if span > 0 else size), size, kind
        return None
    if max(len(ref), len(alt)) < 50:
        return None
    trimmed, _ = describe(ref, alt)
    if trimmed is None or not 50 <= max(trimmed["residual_ref_bp"], trimmed["residual_alt_bp"]) < 10000:
        return None
    start = record.start + trimmed["shared_prefix_bp"]
    r, a = trimmed["residual_ref_bp"], trimmed["residual_alt_bp"]
    return start, start + max(1, r), max(r, a), "DELINS" if r and a else "INS" if a else "DEL"


def cached_af(cache, pop, st, signature):
    dest = cache / pop
    path = dest / f"{st}.sv_af.tsv.gz"
    try:
        receipt = json.loads((dest / f"{st}.json").read_text())
    except (FileNotFoundError, ValueError):
        return False
    return (receipt.get("inputs") == signature and path.is_file() and
            sha256_file(path) == receipt.get("sha256"))


def extract_af(bcf, cache, chrom, signatures, sample_paths, threads):
    """One sequential pass for all populations needing AF on this chromosome."""
    st = f"chr{chrom}"
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as folder, pysam.VariantFile(bcf, threads=threads) as reader:
        tmp = Path(folder)
        names = list(reader.header.samples)
        selectors, matched, counts = {}, {}, {}
        for pop, sig in signatures.items():
            path = sample_paths[pop]
            if sha256_file(path) != sig["samples"]:
                raise ValueError(f"{path}: sample checksum mismatch")
            wanted = set(read_sample_list(path))
            matched[pop] = [s for s in names if s in wanted]
            if not matched[pop]:
                raise ValueError(f"{st}: no popped samples for {pop}")
        wanted_union = set().union(*matched.values())
        union = [s for s in names if s in wanted_union]
        reader.subset_samples(union)
        order = {s: i for i, s in enumerate(reader.header.samples)}
        for pop, selected in matched.items():
            selectors[pop] = [order[s] for s in selected]
        n_sv = 0
        with ExitStack() as stack:
            writers = {}
            for pop in signatures:
                out = stack.enter_context(gzip.open(tmp / f"{pop}.gz", "wt", compresslevel=3, newline=""))
                writers[pop] = csv.writer(out, delimiter="\t")
                writers[pop].writerow(["chrom", "start", "end", "panel_key", "vcf_pos_1based", "vcf_id",
                                       "alt_index", "sv_type", "sv_length_bp", "sv_ac", "sv_an", "af_" + pop.lower()])
            for row, rec in enumerate(reader):
                if rec.contig != st:
                    raise ValueError(f"{bcf}: unexpected contig {rec.contig}")
                alts = rec.alts or ()
                hits = [(a, span) for a, alt in enumerate(alts, 1)
                        if (span := sv_details(rec, alt, a)) is not None]
                if not hits:
                    continue
                gts = [sample.get("GT") or () for sample in rec.samples.values()]
                for pop, indices in selectors.items():
                    called = np.fromiter((a for i in indices for a in gts[i] if a is not None), dtype=np.int32)
                    counts[pop] = np.bincount(called, minlength=len(alts)+1), len(called)
                for a, (start, end, size, kind) in hits:
                    key = f"popped.{st}.{row+1}.{a}"
                    for pop, (ac, an) in counts.items():
                        writers[pop].writerow([st, start, end, key, rec.pos, rec.id or ".", a, kind,
                                               size, ac[a], an, ac[a]/an if an else "NA"])
                    n_sv += 1
        for pop, sig in signatures.items():
            dest = cache / pop
            dest.mkdir(exist_ok=True)
            shard = tmp / f"{pop}.gz"
            receipt = {"inputs": sig, "sha256": sha256_file(shard), "n_alleles": n_sv,
                       "matched_samples_sha256": hashlib.sha256(
                           "".join(s + "\n" for s in matched[pop]).encode()).hexdigest()}
            marker = tmp / f"{pop}.json"
            marker.write_text(json.dumps(receipt, indent=2))
            shard.replace(dest / f"{st}.sv_af.tsv.gz")
            marker.replace(dest / f"{st}.json")
        logging.info("%s: cached %d popped SV alleles for %s", st, n_sv, list(signatures))


def write_popped_plots(coverage, args, digest):
    from tmrca_sv_frequency import write_sv_plots
    from tmrca_sv_pli import write_pli
    base = args.output.parent if args.output.name == "partial_plots" else args.output
    for pop, chroms in coverage.items():
        inputs = json.loads((args.output / pop / "plot_manifest.json").read_text())["inputs"]
        shards = []
        folder = base / "popped_sv_af" / pop
        for c in chroms:
            receipt = json.loads((folder / f"chr{c}.json").read_text())
            path = folder / f"chr{c}.sv_af.tsv.gz"
            if (receipt["inputs"]["panel"] != inputs["popped_inputs"][str(c)]
                    or receipt["matched_samples_sha256"] != inputs["chromosomes"][str(c)]["sample_selection"]["sha256"]
                    or receipt["inputs"]["af_policy"] != AF_POLICY or digest(path) != receipt["sha256"]):
                raise ValueError(f"{path}: AF shard and popped decode inputs differ")
            shards.append((path, receipt["sha256"]))
        write_sv_plots([pop], args, digest, shards)
    write_pli(args.output, list(coverage), args.threads, digest)
