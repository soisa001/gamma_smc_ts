# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = ["cyvcf2==0.31.4", "numpy==2.2.6", "pysam==0.24.1", "requests==2.32.5", "google-crc32c==1.8.0"]
# ///
"""Stream the six Workbench cohort objects and write per-chromosome sites-only VCFs."""
import argparse
import base64
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, ExitStack, contextmanager
import ctypes
import fcntl
import gzip
import hashlib
import heapq
from itertools import groupby
import json
import logging
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

import cyvcf2
import google_crc32c
import numpy as np
import pysam

from spotcheck_imputation_info import LABELS, uris


METHOD = "diploid-gp-cohort-v1"
TAGS = ("ID", "END", "SVTYPE", "SVLEN")
EXPECTED = [50000, 10000, 10000, 10000, 10000, 10001]
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def checksum(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_json(path, value):
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False))
    tmp.replace(path)


def cached_manifest(path):
    try:
        return json.loads(path.read_text())
    except FileNotFoundError:
        return {}
    except (ValueError, UnicodeError):
        logging.warning("Rebuilding unreadable manifest %s", path)
        return {}


def storage_command(project):
    cmd = ["gcloud", "storage"]
    if project:
        cmd.append(f"--billing-project={project}")
    return cmd


def inventory(chrom, project):
    sources = []
    for uri in uris(chrom):
        cmd = storage_command(project) + ["objects", "describe", uri, "--raw", "--format=json(size,generation,crc32c)"]
        meta = json.loads(subprocess.check_output(cmd))
        sources.append(dict(uri=uri, size=int(meta["size"]), generation=str(meta["generation"]), crc32c=meta["crc32c"]))
    return sources


def stream_object(meta, project, dest, *, start=0, crc=0, skip=0, journal=None):
    """Resume a short cloud read without closing or replaying the decoder's input."""
    source = f"{meta['uri']}#{meta['generation']}"
    size = start
    if start < 0 or start >= meta["size"] or not 0 <= skip < 2**20:
        raise ValueError("Invalid compressed stream checkpoint")
    if journal is not None:
        journal.write(crc.to_bytes(4, "little"))
    tail = b""
    retries = stalled = 0
    while True:
        offset = size
        # Count compressed bytes actually forwarded. The IncompleteRead message
        # can refer to just one HTTP response inside the CLI transfer.
        if offset:
            cmd = storage_command(project) + ["cat", f"--range={offset}-", source]
        else:
            cmd = storage_command(project) + ["cp", "--do-not-decompress", source, "-"]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE) as transfer:
            try:
                with transfer.stdout as pipe:
                    while chunk := pipe.read(2**20 - size % (2**20)):
                        if size + len(chunk) > meta["size"]:
                            raise ValueError(f"Excess bytes copying {source}")
                        payload = chunk[skip:]
                        skip -= len(chunk) - len(payload)
                        if payload and dest.write(payload) != len(payload):
                            raise OSError(f"Short write to decoder for {source}")
                        size += len(chunk)
                        crc = google_crc32c.extend(crc, chunk)
                        if journal is not None and size % (2**20) == 0:
                            journal.write(crc.to_bytes(4, "little"))
                        tail = (tail + chunk)[-28:] if len(chunk) < 28 else chunk[-28:]
            except BaseException:
                transfer.kill()
                raise
            status = transfer.wait()
        if size == meta["size"]:
            if status:
                raise subprocess.CalledProcessError(status, cmd)
            break
        if size - offset >= 2**20:
            stalled = 0
        if stalled >= 6 or retries >= 64:
            raise OSError(f"Download retries exhausted for {source} at {size}/{meta['size']} bytes, exit {status}")
        delay = min(60, 2 << stalled)
        retries += 1
        stalled += 1
        logging.warning("Short download %s: exit %d, retry %d from byte %d/%d in %ds",
                        source, status, retries, size, meta["size"], delay)
        time.sleep(delay)
    if size != meta["size"] or skip or base64.b64encode(crc.to_bytes(4, "big")).decode() != meta["crc32c"] or tail != BGZF_EOF:
        raise ValueError(f"Size, CRC32C or BGZF EOF validation failed for {source}")
    if retries:
        logging.warning("Recovered and verified %s after %d download retries", source, retries)


def moments(record, n_samples, gp_type=None):
    """Return valid N, sums of dosage and posterior variance for each ALT."""
    k = len(record.ALT)
    if not k:
        raise ValueError("VCF record has no ALT allele")
    empty = (0, [0.0]*k, [0.0]*k)
    if "GP" not in (record.FORMAT or []):
        return empty
    raw = record.format("GP") if gp_type is None else record.format("GP", vtype=gp_type)
    width = (k + 1)*(k + 2)//2
    if raw is None or raw.ndim != 2 or raw.shape[0] != n_samples:
        raise ValueError("Invalid GP matrix")
    if raw.shape[1] < width:
        return empty  # no complete diploid GP in this record
    if raw.shape[1] > width:
        raw = raw[~np.isfinite(raw[:, width:]).any(axis=1), :width]
    if k == 1:
        # Most records are biallelic. Work on contiguous float64 vectors and
        # use the pairwise form of Var(G) to avoid cancellation near fixation.
        p0, p1, p2 = raw.T.astype(np.float64, order="C")
        total = p0 + p1 + p2
        good = ((np.abs(total-1) <= 0.001501) & (p0 >= 0) & (p0 <= 1)
                & (p1 >= 0) & (p1 <= 1) & (p2 >= 0) & (p2 <= 1))
        if not good.all():
            p0, p1, p2, total = p0[good], p1[good], p2[good], total[good]
        d = (p1 + 2*p2) / total
        v = (p1*(p0+p2) + 4*p0*p2) / (total*total)
        return len(total), [float(d.sum())], [float(v.sum())]
    gp = raw.astype(np.float64)
    sums = gp.sum(axis=1)
    # Allow three-decimal GP serialization and normalize retained probability triples/vectors.
    good = (np.isfinite(sums) & (np.abs(sums - 1) <= min(0.01, 0.0005 * width + 1e-6))
            & (gp.min(axis=1) >= 0) & (gp.max(axis=1) <= 1))
    if not good.all():
        gp, sums = gp[good], sums[good]
    if not len(gp):
        return empty
    gp /= sums[:, None]
    doses, variances = [], []
    for a in range(1, k + 1):
        hom = a*(a+1)//2 + a
        # In diploid VCF Number=G order, genotype j/i occurs at i*(i+1)/2+j (j <= i).
        first = a*(a+1)//2
        d = gp[:, first:hom].sum(axis=1) + 2*gp[:, hom]
        for other in range(a+1, k+1):
            d += gp[:, other*(other+1)//2 + a]
        doses.append(float(d.sum()))
        variances.append(float(np.maximum(0, d + 2*gp[:, hom] - d*d).sum()))
    return len(gp), doses, variances


def text_records(stream, full, sites, decode, n_samples, label):
    table = (np.arange(1001)/1000.0).astype(np.float32)
    doses = np.empty(n_samples, dtype=np.float64)
    variances = np.empty_like(doses)
    buffers = table.ctypes.data, doses.ctypes.data, variances.ctypes.data
    gp_type = next((h["Type"] for h in full.header_iter()
                    if h.type == "FORMAT" and h["ID"] == "GP"), "Float")
    fast = fallback = 0
    for index, line in enumerate(stream):
        if index and index % 100000 == 0:
            logging.info("GP text reader %s: %d fast records, %d HTSlib records", label, fast, fallback)
        line = line.removesuffix(b"\r")
        fields = line.split(b"\t", 9)
        if len(fields) == 10 and gp_type == "Float" and fields[4] != b"." and b"," not in fields[4]:
            fmt = fields[8].split(b":")
            length = decode(fields[9], len(fields[9]), n_samples, fmt.index(b"GP"), *buffers) if b"GP" in fmt else 0
            if length:
                record = sites.variant_from_string(b"\t".join(fields[:8]).decode())
                fast += 1
                n = length - 1
                yield record, (n, [float(doses[:n].sum())], [float(variances[:n].sum())])
                continue
        record = full.variant_from_string(line.decode())
        fallback += 1
        yield record, moments(record, n_samples, gp_type)
    logging.info("GP text reader %s: %d fast records, %d HTSlib records", label, fast, fallback)


@contextmanager
def input_records(path, label, bcf_threads=0):
    library = Path(__file__).with_name("cohort_gp_decode_v1.so")
    if label == LABELS[0] or not library.is_file():
        threads = bcf_threads if label == LABELS[0] and bcf_threads else None
        with closing(cyvcf2.VCF(str(path), threads=threads)) as reader:
            samples = reader.samples
            yield samples, reader.raw_header, ((r, moments(r, len(samples))) for r in reader)
        return
    decode = ctypes.CDLL(str(library)).cohort_gp_decode
    decode.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_int,
                       ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
    decode.restype = ctypes.c_int
    with ExitStack() as stack:
        stream = stack.enter_context(pysam.BGZFile(str(path), "rb"))
        header = []
        for line in stream:
            if not line.startswith(b"#"):
                raise ValueError("Missing VCF sample header")
            header.append(line.removesuffix(b"\r"))
            if line.startswith(b"#CHROM\t"):
                break
        if not header or not header[-1].startswith(b"#CHROM\t"):
            raise ValueError("Incomplete VCF header")
        raw_header = b"\n".join(header).decode() + "\n"
        full = stack.enter_context(closing(cyvcf2.Writer.from_string(os.devnull, raw_header)))
        header[-1] = b"\t".join(header[-1].split(b"\t", 8)[:8])
        sites = stack.enter_context(closing(cyvcf2.Writer.from_string(os.devnull, b"\n".join(header).decode()+"\n")))
        samples = full.samples
        logging.info("Using fast GP text reader for %s", label)
        yield samples, full.raw_header, text_records(stream, full, sites, decode, len(samples), label)


def field(value):
    if isinstance(value, tuple):
        return ",".join(field(v) for v in value)
    return "." if value is None or value in (-2147483648, -2147483647) else str(value)


def summarize(path, chrom, stats, names, label, expected_samples, bcf_threads=0):
    start = time.monotonic()
    n_records = excluded = last = 0
    contig = None
    with input_records(path, label, bcf_threads) as (samples, raw_header, records), gzip.open(stats, "wt", compresslevel=1) as out:
        if len(samples) != expected_samples:
            raise ValueError(f"{label}: expected {expected_samples} samples, observed {len(samples)}")
        hashes = [hashlib.sha256(s.encode()).digest() for s in samples]
        if not samples or len(set(hashes)) != len(samples):
            raise ValueError(f"{label}: empty or duplicate sample IDs")
        manifest = b"".join(sorted(hashes))
        names.write_bytes(manifest)
        for r, (n, ds, var) in records:
            if r.CHROM.removeprefix("chr") != str(chrom) or (contig and r.CHROM != contig) or r.POS < last:
                raise ValueError(f"{label}: wrong chromosome or unsorted input at {r.CHROM}:{r.POS}")
            contig, last = r.CHROM, r.POS
            attrs = [field(r.INFO.get(t)) for t in TAGS]
            if attrs[1] == "." and r.end > r.start + len(r.REF):
                attrs[1] = str(r.end)  # BCF can convey the span through its record length.
            row = [last, r.REF, ",".join(r.ALT), r.ID or ".", attrs, n, ds, var]
            out.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
            n_records += 1
            excluded += len(samples)-n
            if n_records % 10000 == 0:
                logging.info("chr%s %s: %d records through POS %s, %.1f min", chrom, label, n_records,
                             last, (time.monotonic()-start)/60)
        if not n_records:
            raise ValueError(f"{label}: chromosome input has no records")
        meta_lines = [line for line in raw_header.splitlines() if line.startswith("##ALT=<")]
        contig_lines = [line for line in raw_header.splitlines()
                        if line.startswith((f"##contig=<ID={contig},", f"##contig=<ID={contig}>"))]
    return dict(contig=contig, contig_lines=contig_lines, alt_lines=meta_lines, samples=len(samples),
                sample_digest=hashlib.sha256(manifest).hexdigest(), records=n_records, excluded_gp=excluded)


def batch(args, chrom, index, meta, work):
    label = LABELS[index]
    stats, names, marker = [work / (label + ext) for ext in (".jsonl.gz", ".hashes", ".json")]
    if stats.exists() and names.exists():
        data = cached_manifest(marker)
        if (data.get("method") == METHOD and data.get("source") == meta and checksum(stats) == data.get("stats_sha256")
                and checksum(names) == data.get("sample_digest")):
            logging.info("chr%s reusing %s summary", chrom, label)
            return stats, names, data
    tmp_stats, tmp_names = Path(str(stats)+".part"), Path(str(names)+".part")
    tmp_meta = Path(str(marker)+".part")
    # HTSlib can block with the interpreter lock held while opening a pipe.
    # Decode in a separate process so the network writer always makes progress.
    cmd = [sys.executable, __file__, "_summarize", str(chrom), str(tmp_stats), str(tmp_names),
           label, str(tmp_meta), str(args.out/"run.log"), str(EXPECTED[index]),
           str(max(0, args.workers - len(LABELS)) if index == 0 else 0)]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as parser:
        try:
            with parser.stdin as dest:
                stream_object(meta, args.project, dest)
        except BaseException:
            parser.kill()
            raise
        if parser.wait():
            raise RuntimeError(f"chr{chrom} {label}: genotype parser failed")
    data = json.loads(tmp_meta.read_text())
    tmp_meta.unlink()
    data.update(source=meta, method=METHOD, stats_sha256=checksum(tmp_stats))
    tmp_stats.replace(stats)
    tmp_names.replace(names)
    write_json(marker, data)
    logging.info("chr%s %s verified %d variants, %d excluded sample-site GPs", chrom, label,
                 data["records"], data["excluded_gp"])
    return stats, names, data


def partition(rows, alt):
    """Separate repeated alleles at one POS only with a shared, unambiguous identifier scheme."""
    duplicate = len({i for i, r in rows}) < len(rows)
    symbolic = any(a.startswith("<") for a in alt.split(","))
    if len(rows) == 1:
        return [rows]
    # Atom ID, VCF ID, and then END for interval SVs. Allow a missing identifier
    # to fall through to another complete discriminator.
    options = [[r[4][0] for _, r in rows], [r[3] for _, r in rows]]
    if all(a.startswith(("<DEL", "<DUP", "<INV", "<CNV")) for a in alt.split(",")):
        options.append([r[4][1] for _, r in rows])
    candidates = []
    for priority, keys in enumerate(options):
        if "." in keys:
            continue
        grouped = defaultdict(list)
        for key, item in zip(keys, rows):
            grouped[key].append(item)
        if all(len({i for i, _ in g}) == len(g) for g in grouped.values()):
            if priority == 0:
                return list(grouped.values())  # keep distinct annotated atomic variants separate
            candidates.append(list(grouped.values()))
    if not duplicate and not symbolic:
        return [rows]
    if not candidates:
        raise ValueError("Ambiguous repeated or symbolic allele: no usable atomic ID, VCF ID or interval END")
    # Prefer a discriminator that establishes agreement across batches.
    return min(candidates, key=len)


def emit_group(handle, contig, group):
    rows = [r for _, r in group]
    pos, ref, alt = rows[0][:3]
    ids = dict.fromkeys(v for r in rows for v in r[3].split(";") if v != ".")
    tags = []
    for j, key in enumerate(TAGS):
        values = {r[4][j] for r in rows if r[4][j] != "."}
        if len(values) > 1:
            raise ValueError(f"{contig}:{pos} {key} conflicts for this allele")
        if values:
            tags.append(f"{key}={values.pop()}")
    n = sum(r[5] for r in rows)
    afs, infos = [], []
    for j in range(len(rows[0][6])):
        p = min(1.0, max(0.0, math.fsum(r[6][j] for r in rows)/(2*n))) if n else None
        afs.append("." if p is None else format(p, ".10g"))
        if p is None or not 0 < p < 1:
            infos.append(".")
        else:
            score = 1 - math.fsum(r[7][j] for r in rows)/(2*n*p*(1-p))
            infos.append(format(max(0.0, score), ".10g"))
    tags.extend([f"AF={','.join(afs)}", f"INFO={','.join(infos)}", f"N_GP={n}", f"N_BATCH={len(rows)}"])
    line = [contig, str(pos), ";".join(ids) or ".", ref, alt, ".", ".", ";".join(tags)]
    handle.write(("\t".join(line)+"\n").encode())


def tagged_rows(handle, index):
    for line in handle:
        row = json.loads(line)
        yield row[0], index, row


def combine(parts, output):
    first = parts[0][2]
    contig = first["contig"]
    seen = set()
    alt_defs = {}
    contig_line = f"##contig=<ID={contig}>"
    contig_lengths = set()
    for _, names, data in parts:
        if data["contig"] != contig:
            raise ValueError("Inconsistent contig naming across batches")
        raw = names.read_bytes()
        hashes = {raw[k:k+32] for k in range(0, len(raw), 32)}
        if len(hashes) != data["samples"] or seen & hashes:
            raise ValueError("Duplicate or overlapping sample IDs across batches")
        seen.update(hashes)
        for line in data["alt_lines"]:
            alt_defs.setdefault(line.split(",", 1)[0], line)
        for line in data["contig_lines"]:
            length = re.search(r",length=(\d+)[,>]", line, re.I)
            if length:
                contig_lengths.add(int(length.group(1)))
            if length or not contig_lengths:
                contig_line = line
    if len(contig_lengths) > 1:
        raise ValueError("Inconsistent contig lengths across batches")
    header = ["##fileformat=VCFv4.3", "##source=cohort_gp_sites", contig_line, *alt_defs.values()]
    for tag, number, typ, desc in [
            ("ID",".","String","Input atomic variant identifier(s)"), ("END","1","Integer","End of variant"),
            ("SVTYPE","1","String","Structural variant type"), ("SVLEN",".","Integer","Structural variant length(s)"),
            ("AF","A","Float","ALT frequency from valid normalized diploid GP"),
            ("INFO","A","Float","Pooled diploid IMPUTE INFO, floored at zero; missing for zero denominator"),
            ("N_GP","1","Integer","Samples contributing valid GP"), ("N_BATCH","1","Integer","Batches containing the record")]:
        header.append(f'##INFO=<ID={tag},Number={number},Type={typ},Description="{desc}">')
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    histogram = Counter()
    with ExitStack() as stack:
        out = stack.enter_context(pysam.BGZFile(str(output), "wb"))
        out.write(("\n".join(header)+"\n").encode())
        streams = [tagged_rows(stack.enter_context(gzip.open(path, "rt")), i) for i, (path, _, _) in enumerate(parts)]
        for pos, records in groupby(heapq.merge(*streams, key=lambda x: x[0]), key=lambda x: x[0]):
            alleles = defaultdict(list)
            for _, i, r in records:
                alleles[r[1], r[2]].append((i, r))
            for (_, alt), rows in alleles.items():
                try:
                    for group in partition(rows, alt):
                        emit_group(out, contig, group)
                        histogram[len(group)] += 1
                except ValueError as exc:
                    raise ValueError(f"{contig}:{pos}: {exc}") from exc
    if sum(k*v for k, v in histogram.items()) != sum(data["records"] for _, _, data in parts):
        raise ValueError("Batch record accounting failed")
    pysam.tabix_index(str(output), preset="vcf", csi=True)
    with pysam.VariantFile(output) as vcf:
        if len(vcf.header.samples) or sum(1 for _ in vcf.fetch(contig)) != sum(histogram.values()):
            raise ValueError("Sites-only header, index or record count validation failed")
    return dict(histogram)


def check_membership(batches, expected):
    if expected is not None and [batches[label]["sample_digest"] for label in LABELS] != expected:
        raise ValueError("Batch membership differs between chromosomes")


def run_chrom(args, chrom, expected_membership=None):
    sources = inventory(chrom, args.project)
    out = args.out / f"chr{chrom}.cohort.sites.vcf.gz"
    index = Path(str(out)+".csi")
    receipt = args.out / f"chr{chrom}.complete.json"
    work = args.out / f".chr{chrom}.work"
    def cleanup():
        for label in LABELS:
            for ext in (".jsonl.gz", ".hashes", ".json", ".jsonl.gz.part", ".hashes.part", ".json.part", ".json.tmp"):
                (work / (label+ext)).unlink(missing_ok=True)
        if work.is_dir() and not any(work.iterdir()):
            work.rmdir()
    if out.exists() and index.exists():
        prior = cached_manifest(receipt)
        if (prior.get("method") == METHOD and prior.get("sources") == sources and prior.get("output_sha256") == checksum(out)
                and prior.get("index_sha256") == checksum(index)):
            check_membership(prior["batches"], expected_membership)
            logging.info("chr%s reusing verified sites VCF", chrom)
            cleanup()
            return prior
    work.mkdir(exist_ok=True)
    logging.info("chr%s sources=%s, free disk %.1f GiB", chrom, sources,
                 os.statvfs(work).f_bavail * os.statvfs(work).f_frsize / 2**30)
    with ThreadPoolExecutor(max_workers=min(args.workers, len(sources))) as pool:
        jobs = [pool.submit(batch, args, chrom, i, source, work) for i, source in enumerate(sources)]
        parts = [job.result() for job in jobs]
    batches = {LABELS[i]: p[2] for i, p in enumerate(parts)}
    check_membership(batches, expected_membership)
    tmp = work / out.name
    tmp_index = Path(str(tmp)+".csi")
    tmp_index.unlink(missing_ok=True)
    histogram = combine(parts, tmp)
    result = dict(method=METHOD, sources=sources, batches=batches,
                  sites_by_n_batch=histogram, output_sha256=checksum(tmp), index_sha256=checksum(tmp_index))
    tmp.replace(out)
    tmp_index.replace(index)
    write_json(receipt, result)
    cleanup()
    logging.info("chr%s complete: %d sites; sites by contributing file count %s", chrom, sum(histogram.values()), histogram)
    return result


def lock_owner(lock):
    stat = os.fstat(lock.fileno())
    key = (os.major(stat.st_dev), os.minor(stat.st_dev), stat.st_ino)
    for line in Path("/proc/locks").read_text().splitlines():
        fields = line.split()
        if fields[1:4] != ["FLOCK", "ADVISORY", "WRITE"]:
            continue
        major, minor, inode = fields[5].split(":")
        if (int(major, 16), int(minor, 16), int(inode)) == key:
            return int(fields[4])
    return None


def interrupt_coordinator(fd, signum=signal.SIGINT):
    # Linux pidfd_send_signal also accepts an open /proc/PID directory. Keep
    # targeting this descriptor even on Python builds without pidfd bindings.
    send = getattr(signal, "pidfd_send_signal", None)
    if send is not None:
        send(fd, signum)
        return
    libc = ctypes.CDLL(None, use_errno=True)
    send = getattr(libc, "pidfd_send_signal", None)
    if send is not None:
        send.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_uint]
        result = send(fd, signum, None, 0)
    elif os.uname().machine in ("x86_64", "aarch64") and ctypes.sizeof(ctypes.c_void_p) == 8:
        # SYS_pidfd_send_signal on the 64-bit Linux x86 and Arm ABIs, for
        # Workbench images with a libc that predates the named wrapper.
        libc.syscall.restype = ctypes.c_long
        result = libc.syscall(ctypes.c_long(424), fd, int(signum), ctypes.c_void_p(), 0)
    else:
        raise RuntimeError("No process-descriptor signal binding for this platform")
    if result < 0:
        error = ctypes.get_errno()
        raise OSError(error, os.strerror(error))


def acquire_run_lock(lock, args):
    if not args.handoff:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return True
    # Only one replacement should signal the previous runner. Its children
    # continue to EOF and commit their batch checkpoints under the old lock.
    with (args.out / ".handoff.lock").open("a+") as handoff:
        try:
            fcntl.flock(handoff, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("Another runner is already handling this handoff.", flush=True)
            return False
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return True
        except BlockingIOError:
            pass
        pid = lock_owner(lock)
        if pid is None:
            # The previous owner might have finished between the two checks.
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise RuntimeError("Cannot identify the output lock owner in this Linux PID namespace") from exc
            return True
        try:
            fd = os.open(f"/proc/{pid}", os.O_RDONLY | os.O_DIRECTORY)
        except (FileNotFoundError, ProcessLookupError):
            fcntl.flock(lock, fcntl.LOCK_EX)
            return True
        try:
            if lock_owner(lock) == pid:
                proc = Path(f"/proc/self/fd/{fd}")
                argv = os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")
                if (len(argv) < 2 or (proc / "cwd" / argv[1]).resolve() != Path(__file__).resolve()
                        or "_summarize" in argv):
                    raise RuntimeError("Output lock belongs to another program; cannot hand off this run")
                old_workers = 4
                for i, arg in enumerate(argv):
                    if arg.split("=", 1)[0] in ("--workers", "--threads"):
                        old_workers = int(arg.split("=", 1)[1] if "=" in arg else argv[i+1])
                if old_workers == args.workers:
                    print(f"The active runner already has {old_workers} processing slots.", flush=True)
                    return False
                start_ticks = (proc / "stat").read_text().rsplit(")", 1)[1].split()[19]
                owner_key = f"{pid}/{start_ticks}"
                handoff.seek(0)
                if handoff.read().strip() != owner_key:
                    ignored = re.search(r"^SigIgn:\s*([\da-fA-F]+)", (proc / "status").read_text(), re.M)
                    if ignored and int(ignored[1], 16) & (1 << (signal.SIGINT-1)):
                        raise RuntimeError("The active coordinator ignores SIGINT; use its original notebook to stop it")
                    interrupt_coordinator(fd)
                    handoff.seek(0)
                    handoff.truncate()
                    handoff.write(owner_key)
                    handoff.flush()
                print(f"Handing off PID {pid}: its submitted batch jobs can finish and checkpoint. "
                      f"Waiting for the output lock before starting {args.workers} processing slots.", flush=True)
        except (FileNotFoundError, ProcessLookupError):
            pass  # Previous owner exited before delivery.
        finally:
            os.close(fd)
        fcntl.flock(lock, fcntl.LOCK_EX)
        return True


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--project", help="optional billing project override for gcloud storage")
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--chromosomes", nargs="+", type=int, choices=range(1,23), default=list(range(1,23)))
    cli.add_argument("--threads", "--workers", dest="workers", type=int, choices=range(1,9), default=4,
                     help="processing slots: up to six batch readers, then extra BCF decompression threads")
    cli.add_argument("--handoff", action="store_true",
                     help="on Linux, drain a running coordinator for this checkout/output before taking over")
    cli.add_argument("--ready-fd", type=int, help=argparse.SUPPRESS)
    args = cli.parse_args()
    os.umask(0o077)
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / ".lock").open("a") as lock:
        if not acquire_run_lock(lock, args):
            return
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                            handlers=[logging.FileHandler(args.out/"run.log"), logging.StreamHandler()])
        logging.info("method=%s parameters=%s versions cyvcf2=%s numpy=%s pysam=%s", METHOD, vars(args),
                     cyvcf2.__version__, np.__version__, pysam.__version__)
        logging.info("Batch reader slots=%d; extra BCF decompression threads=%d",
                     min(args.workers, len(LABELS)), max(0, args.workers-len(LABELS)))
        membership = None
        for chrom in dict.fromkeys(args.chromosomes):
            result = run_chrom(args, chrom, membership)
            membership = [result["batches"][label]["sample_digest"] for label in LABELS]
            if args.ready_fd is not None:
                try:
                    os.write(args.ready_fd, bytes([chrom]))
                except BrokenPipeError:
                    # An independent merge failure must not discard the remaining sites work.
                    logging.warning("Merge listener disconnected; continuing sites generation")
                    os.close(args.ready_fd)
                    args.ready_fd = None


if __name__ == "__main__":
    if sys.argv[1:2] == ["_summarize"]:
        logging.basicConfig(filename=sys.argv[7], level=logging.INFO, format="%(asctime)s %(message)s")
        result = summarize("/dev/stdin", int(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5],
                           int(sys.argv[8]), int(sys.argv[9]) if len(sys.argv) > 9 else 0)
        Path(sys.argv[6]).write_text(json.dumps(result))
    else:
        main()
