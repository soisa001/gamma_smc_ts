# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = ["cyvcf2==0.31.4", "numpy==2.2.6", "pysam==0.24.1", "requests==2.32.5", "google-crc32c==1.8.0", "Cython==3.1.4", "setuptools==80.9.0"]
# ///
"""Stage genotypes from the six pinned inputs on the completed cohort GP sites."""
import argparse
import base64
from collections import Counter, defaultdict
from contextlib import contextmanager, ExitStack
import fcntl
import hashlib
import heapq
from functools import cache
from itertools import groupby
import json
import logging
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import uuid

import google_crc32c
import pysam
from pysam import bcftools

import cohort_gp_sites as sites


DEST = "gs://long-reads-phase-2-imputation-vwb/merged_100001"
METHOD = "sites-and-source-format-v1"


@cache
def native():
    import pyximport
    # The extension links against the HTSlib in this specific uv environment.
    key = hashlib.sha256(str(Path(pysam.__file__).parent).encode()).hexdigest()[:16]
    pyximport.install(build_dir=str(Path.home()/".cache"/"cohort-format"/key), language_level=3)
    import cohort_format
    return cohort_format


def metadata(record, extension):
    attrs = [sites.field(record.info.get(key)) if key in record.info else "." for key in sites.TAGS]
    if extension.explicit_end(record) or record.stop > record.start + len(record.ref):
        attrs[1] = str(record.stop)
    return [record.pos, record.ref, ",".join(record.alts), record.id or ".", attrs]


def ordered_input(reader, index, contig, counts, extension):
    last = 0
    for record in reader:
        if record.contig != contig or record.pos < last:
            raise ValueError(f"Unexpected chromosome or unsorted input in {sites.LABELS[index]}")
        last = record.pos
        counts[index] += 1
        yield last, index, metadata(record, extension) + [record]


def merged_header(template, readers, batches):
    header = template.copy()
    if len(header.samples):
        raise ValueError("The sites template already contains samples")
    seen = set()
    order = hashlib.sha256()
    sizes = []
    for label, reader in zip(sites.LABELS, readers, strict=True):
        for key, spec in reader.header.formats.items():
            if key in header.formats:
                old = header.formats[key]
                if (spec.number, spec.type) != (old.number, old.type):
                    raise ValueError(f"Incompatible FORMAT/{key} headers")
            else:
                header.formats.add(key, spec.number, spec.type, spec.description)
        names = list(reader.header.samples)
        hashes = [hashlib.sha256(name.encode()).digest() for name in names]
        digest = hashlib.sha256(b"".join(sorted(hashes))).hexdigest()
        if len(names) != batches[label]["samples"] or digest != batches[label]["sample_digest"]:
            raise ValueError(f"{label} differs from the sites sample manifest")
        if seen.intersection(names) or len(set(names)) != len(names):
            raise ValueError(f"Overlapping sample IDs in {label}")
        seen.update(names)
        native().append_samples(header, names)
        order.update(b"".join(hashes))
        sizes.append(len(names))
    return header, sizes, order.hexdigest()


def aligned_groups(source, template, contig, extension):
    for pos, records in groupby(source, key=lambda item: item[0]):
        alleles = defaultdict(list)
        for _, i, row in records:
            alleles[row[1], row[2]].append((i, row))
        for (_, alt), rows in alleles.items():
            for group in sites.partition(rows, alt):
                site = next(template, None)
                if site is None or site.contig != contig:
                    raise ValueError(f"Missing template record at {contig}:{pos}")
                ref = group[0][1][1]
                ids = dict.fromkeys(v for _, row in group for v in row[3].split(";") if v != ".")
                attrs = []
                for j in range(len(sites.TAGS)):
                    values = {r[4][j] for _, r in group} - {"."}
                    if len(values) > 1:
                        raise ValueError(f"Conflicting {sites.TAGS[j]} at {contig}:{pos}")
                    attrs.append(next(iter(values), "."))
                if (metadata(site, extension) != [pos, ref, alt, ";".join(ids) or ".", attrs]
                        or site.info["N_BATCH"] != len(group)):
                    raise ValueError(f"Source groups and sites template disagree at {contig}:{pos}")
                yield site, group


def merge(readers, template, receipt, output, index, threads, previous_order=None):
    extension = native()
    batches = receipt["batches"]
    contig = batches[sites.LABELS[0]]["contig"]
    header, sizes, order = merged_header(template.header, readers, batches)
    if previous_order and order != previous_order:
        raise ValueError("Sample order changed across chromosomes")
    total = sum(sizes)
    counts = [0] * len(readers)
    streams = [ordered_input(reader, i, contig, counts, extension) for i, reader in enumerate(readers)]
    source = heapq.merge(*streams, key=lambda item: item[0])
    observed = Counter()
    count = 0
    index_name = os.fsencode(index)  # HTSlib borrows this buffer until finish_index.
    with pysam.VariantFile(output, "wb", header=header, threads=threads) as out:
        extension.start_index(out, index_name)
        for site, group in aligned_groups(source, template, contig, extension):
            blocks = [None] * len(readers)
            for i, row in group:
                blocks[i] = row[5]
            out.write(extension.attach(site, out.header, blocks, sizes, total))
            count += 1
            observed[len(group)] += 1
            if count % 10000 == 0:
                logging.info("%s merged %d records through POS %d", contig, count, site.pos)
        if next(template, None) is not None or counts != [batches[k]["records"] for k in sites.LABELS]:
            raise ValueError("Sites or source records left unaccounted for")
        if dict(observed) != {int(k): v for k, v in receipt["sites_by_n_batch"].items()}:
            raise ValueError("Contributing-batch counts differ from sites receipt")
        extension.finish_index(out)
    if extension.index_count(index_name, header.contigs[contig].id) != count:
        raise ValueError("Indexed BCF record count differs from the sites template")
    return dict(records=count, samples=total, order_sha256=order)


@contextmanager
def child_pipe(cmd, **kwargs):
    proc = subprocess.Popen(cmd, start_new_session=True, **kwargs)
    try:
        yield proc
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, cmd[:2])
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        for pipe in (proc.stdin, proc.stdout):
            if pipe:
                pipe.close()


def stream_input(meta, project):
    if meta["uri"].endswith(".bcf"):
        sites.stream_object(meta, project, sys.stdout.buffer)
    else:
        # HTSlib text decoding runs independently for each VCF input.
        with subprocess.Popen([sys.executable, __file__, "_decode"], stdin=subprocess.PIPE) as proc:
            with proc.stdin as dest:
                sites.stream_object(meta, project, dest)
            if proc.wait():
                raise RuntimeError("VCF decoder failed")


def fingerprint(stream, dest=None):
    digest = google_crc32c.Checksum()
    size = 0
    tail = b""
    while chunk := stream.read(2**20):
        size += len(chunk)
        digest.update(chunk)
        if dest:
            dest.write(chunk)
            tail = (tail + chunk)[-28:] if len(chunk) < 28 else chunk[-28:]
    if dest and tail != sites.BGZF_EOF:
        raise ValueError("Output stream lacks a complete BGZF EOF block")
    return dict(size=size, crc32c=base64.b64encode(digest.digest()).decode())


def cloud(*args):
    return sites.storage_command(None) + list(map(str, args))


def describe(uri, optional=False):
    result = subprocess.run(cloud("objects", "describe", uri, "--raw", "--format=json(size,generation,crc32c)"),
                            capture_output=True, text=True)
    if result.returncode:
        message = result.stderr.lower()
        if optional and any(s in message for s in ("404", "not found", "matched no objects", "does not exist")):
            return None
        raise RuntimeError(result.stderr.strip())
    data = json.loads(result.stdout)
    return dict(size=int(data["size"]), generation=str(data["generation"]), crc32c=data["crc32c"])


def verify(meta, expected):
    if meta is None or any(meta.get(k) != v for k, v in expected.items()):
        raise ValueError(f"Cloud object integrity mismatch: {meta}, expected {expected}")
    return meta


def file_meta(path):
    with path.open("rb") as f:
        return fingerprint(f)


def publish(source, uri, expected):
    current = describe(uri, optional=True)
    if current is None:
        subprocess.run(cloud("cp", "--if-generation-match=0", source, uri), check=True)
        current = describe(uri)
    return verify(current, expected)


def upload(uri, stamp):
    with subprocess.Popen(cloud("cp", "--if-generation-match=0", "-", uri), stdin=subprocess.PIPE) as proc:
        with proc.stdin as sink:
            meta = fingerprint(sys.stdin.buffer, sink)
        if proc.wait():
            raise RuntimeError("Streaming BCF upload failed")
    sites.write_json(Path(stamp), verify(describe(uri), meta))


def remote_json(uri, meta):
    return json.loads(subprocess.check_output(cloud("cp", f"{uri}#{meta['generation']}", "-")))


def cleanup_pending(work, uri):
    journal = work/"pending.json"
    if journal.is_file():
        pending = json.loads(journal.read_text())["uri"]
        prefix = DEST+"/_pending/"
        attempt, _, name = pending.removeprefix(prefix).partition("/")
        if (not pending.startswith(prefix) or len(attempt) != 32 or any(c not in "0123456789abcdef" for c in attempt)
                or name != uri.rsplit("/", 1)[-1]):
            raise ValueError(f"Invalid staging journal in {work}")
        meta = describe(pending, optional=True)
        if meta:
            subprocess.run(cloud("rm", pending+"#"+meta["generation"]), check=True)
        journal.unlink()


def build(work, pending, template_path, receipt, threads, order):
    logging.info("Streaming %s to %s from %s", template_path, pending, receipt["sources"])
    idx = work/"output.csi"
    stamp = work/"upload.json"
    stamp.unlink(missing_ok=True)
    with ExitStack() as stack:
        readers = []
        for meta in receipt["sources"]:
            proc = stack.enter_context(child_pipe([sys.executable, __file__, "_input", json.dumps(meta)],
                                                  stdout=subprocess.PIPE))
            readers.append(stack.enter_context(pysam.VariantFile(proc.stdout)))
        uploader = stack.enter_context(child_pipe([sys.executable, __file__, "_upload", pending, str(stamp)],
                                                 stdin=subprocess.PIPE))
        with uploader.stdin, pysam.VariantFile(template_path) as template:
            stats = merge(readers, template, receipt, uploader.stdin, idx, threads, order)
    return dict(pending=pending, bcf=json.loads(stamp.read_text()), index=file_meta(idx), **stats)


def stage_inputs(args, chrom):
    stem = f"chr{chrom}"
    work = args.work/stem
    work.mkdir(exist_ok=True)
    receipt = json.loads((args.sites/f"{stem}.complete.json").read_text())
    template = args.sites/f"{stem}.cohort.sites.vcf.gz"
    batches = receipt["batches"]
    if (receipt["method"] != sites.METHOD or [m["uri"] for m in receipt["sources"]] != list(sites.uris(chrom))
            or [batches[k]["samples"] for k in sites.LABELS] != sites.EXPECTED
            or any(batches[k]["source"] != m for k, m in zip(sites.LABELS, receipt["sources"], strict=True))
            or sites.checksum(template) != receipt["output_sha256"]
            or sites.checksum(Path(str(template)+".csi")) != receipt["index_sha256"]):
        raise ValueError(f"{stem} sites receipt or files failed verification")
    key = dict(method=METHOD, sources=receipt["sources"], sites_sha256=receipt["output_sha256"],
               sample_digests=[batches[k]["sample_digest"] for k in sites.LABELS])
    uri = f"{DEST}/cohort_100001.{stem}.bcf"
    marker = f"{DEST}/{stem}.complete.json"
    return work, receipt, template, key, uri, marker


def published(work, receipt, key, uri, marker, order):
    old = describe(marker, optional=True)
    if old:
        done = remote_json(marker, old)
        if (done["inputs"] != key or (order and order != done["order_sha256"])
                or done["samples"] != sum(sites.EXPECTED) or done["records"] != sum(receipt["sites_by_n_batch"].values())):
            raise ValueError(f"Existing {marker} describes a different cohort")
        for target in (uri, uri+".csi"):
            verify(describe(target), done["objects"][target])
        cleanup_pending(work, uri)
        logging.info("%s reusing verified staged BCF and CSI", work.name)
        return done["order_sha256"]
    return None


def stage(args, chrom, order):
    work, receipt, template, key, uri, marker = stage_inputs(args, chrom)
    stem = work.name
    prior = published(work, receipt, key, uri, marker, order)
    if prior:
        return prior
    ready = sites.cached_manifest(work/"ready.json")
    idx = work/"output.csi"
    reusable = ready.get("inputs") == key and idx.exists() and file_meta(idx) == ready.get("index")
    if reusable:
        # A previous publication may already have cleaned up its temporary copy.
        existing = describe(uri, optional=True)
        if existing:
            verify(existing, {k: ready["bcf"][k] for k in ("size", "crc32c")})
        else:
            pending = describe(ready["pending"], optional=True)
            reusable = pending == ready["bcf"]
    if not reusable:
        cleanup_pending(work, uri)
        pending = f"{DEST}/_pending/{uuid.uuid4().hex}/{uri.rsplit('/', 1)[-1]}"
        sites.write_json(work/"pending.json", dict(uri=pending))
        try:
            ready = build(work, pending, template, receipt, args.compression_threads, order)
        except BaseException:
            cleanup_pending(work, uri)
            raise
        ready["inputs"] = key
        sites.write_json(work/"ready.json", ready)
    if order and ready["order_sha256"] != order:
        raise ValueError(f"{stem} sample order mismatch")
    temp = ready["pending"]+"#"+ready["bcf"]["generation"]
    data = publish(temp, uri, {k: ready["bcf"][k] for k in ("size", "crc32c")})
    index = publish(idx, uri+".csi", ready["index"])
    done = {k: ready[k] for k in ("inputs", "order_sha256", "samples", "records")}
    done["objects"] = {uri: data, uri+".csi": index}
    manifest = work/"complete.json"
    sites.write_json(manifest, done)
    publish(manifest, marker, file_meta(manifest))
    logging.info("Published %s; %s samples, %s records, %s BCF bytes", marker, done["samples"], done["records"], data["size"])
    cleanup_pending(work, uri)
    return done["order_sha256"]


def limit_cpus(budget):
    # Affinity is inherited by the sites coordinator, HTSlib, decoders, and
    # gcloud. Both phases can use spare CPUs when the other is waiting for I/O.
    cpus = set(sorted(os.sched_getaffinity(0))[:budget])
    for task in Path("/proc/self/task").iterdir():
        try:
            os.sched_setaffinity(int(task.name), cpus)
        except ProcessLookupError:
            continue
    return cpus


def sites_active(lock):
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        return True
    fcntl.flock(lock, fcntl.LOCK_UN)
    return False


def existing_sites(args, pending, cpus):
    """Follow an already running sites job without interrupting its current batch."""
    with (args.sites/".lock").open("a") as lock:
        if not sites_active(lock):
            return
        pid = sites.lock_owner(lock)
        try:
            fits = pid is not None and os.sched_getaffinity(pid) <= cpus
        except ProcessLookupError:
            return
        if not fits:
            logging.info("Waiting for the existing sites lock before taking over within the CPU limit")
            fcntl.flock(lock, fcntl.LOCK_EX)
            return
        logging.info("Following active sites PID %d on shared CPUs %s", pid, sorted(cpus))
        checked = {}
        while pending and sites_active(lock):
            for chrom in list(pending):
                receipt = args.sites/f"chr{chrom}.complete.json"
                if not receipt.exists():
                    continue
                version = receipt.stat().st_mtime_ns
                if checked.get(chrom) == version:
                    continue
                checked[chrom] = version
                # A receipt left over from an older run can still be present
                # while that chromosome is being rebuilt.
                data = sites.cached_manifest(receipt)
                if data.get("method") == sites.METHOD and data.get("sources") == sites.inventory(chrom, None):
                    pending.remove(chrom)
                    yield chrom
                    break
            else:
                time.sleep(5)


def produce_sites(args, cpus):
    pending = list(args.chromosomes)
    yield from existing_sites(args, pending, cpus)
    if not pending:
        return
    # Validate cached chromosomes first, even if a chromosome earlier in the
    # requested order needs hours of new GP decoding.
    pending.sort(key=lambda c: not (args.sites/f"chr{c}.complete.json").is_file())
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, "rb", buffering=0) as ready:
        with os.fdopen(write_fd, "wb") as writer:
            cmd = [sys.executable, sites.__file__, "--out", str(args.sites),
                   "--threads", str(len(cpus)), "--ready-fd", str(writer.fileno()),
                   "--chromosomes", *map(str, pending)]
            logging.info("Starting sites worker for %s", pending)
            worker = subprocess.Popen(cmd, pass_fds=(writer.fileno(),))
        # A pipe holds all 22 notifications even while a large BCF is being
        # written. run_chrom signals only after verification and atomic commit.
        while event := ready.read(1):
            chrom = event[0]
            pending.remove(chrom)
            yield chrom
        if worker.wait() or pending:
            raise RuntimeError(f"Sites worker exited with status {worker.returncode}, unfinished: {pending}")


def ready_sites(args):
    pending = list(args.chromosomes)
    while pending:
        for chrom in list(pending):
            if (args.sites/f"chr{chrom}.complete.json").is_file():
                pending.remove(chrom)
                yield chrom
                break
        else:
            if not args.wait:
                raise FileNotFoundError(f"Missing sites receipts for chromosomes {pending}")
            logging.info("Waiting for the next sites receipt, outstanding %s", pending)
            while not any((args.sites/f"chr{c}.complete.json").is_file() for c in pending):
                time.sleep(5)


def take_over_waiter(lock, args, parser):
    """Retire only the former all-chromosome waiter from the same checkout."""
    pid = sites.lock_owner(lock)
    if not pid:
        return False
    try:
        fd = os.open(f"/proc/{pid}", os.O_RDONLY | os.O_DIRECTORY)
        try:
            proc = Path(f"/proc/self/fd/{fd}")
            argv = os.fsdecode((proc/"cmdline").read_bytes()).rstrip("\0").split("\0")
            if (len(argv) < 3 or (proc/"cwd"/argv[1]).resolve() != Path(__file__).resolve()
                    or "--wait" not in argv or "--run-sites" in argv):
                return False
            old = parser.parse_args(argv[2:])
            if ((proc/"cwd"/old.work).resolve() != args.work or (proc/"cwd"/old.sites).resolve() != args.sites
                    or set(old.chromosomes) != set(args.chromosomes)
                    or not any(not (args.sites/f"chr{c}.complete.json").exists() for c in old.chromosomes)):
                return False
            # The original waiter has no child processes until all receipts exist.
            if (proc/"task"/str(pid)/"children").read_text().strip() or sites.lock_owner(lock) != pid:
                return False
            logging.info("Replacing the previous idle --wait process PID %d", pid)
            sites.interrupt_coordinator(fd, signal.SIGTERM)
        finally:
            os.close(fd)
    except (FileNotFoundError, ProcessLookupError):
        pass
    fcntl.flock(lock, fcntl.LOCK_EX)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--chromosomes", type=int, nargs="+", choices=range(1, 23), default=[22, *range(1, 22)])
    parser.add_argument("--compression-threads", type=int, default=2, choices=range(1, 9))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--wait", action="store_true", help="Merge each available chromosome as its sites receipt appears")
    mode.add_argument("--run-sites", action="store_true", help="Run or follow the sites job and merge as chromosomes finish")
    parser.add_argument("--cpus", type=int, choices=range(1, 9), default=8, help="Shared Linux CPU limit for both stages")
    parser.add_argument("--replace-idle-waiter", action="store_true", help="Take over a previous idle all-sites waiter")
    args = parser.parse_args()
    args.chromosomes = list(dict.fromkeys(args.chromosomes))
    args.sites = args.sites.resolve()
    args.work = args.work.resolve()
    if args.sites == args.work:
        parser.error("--work and --sites need separate directories")
    os.umask(0o077)
    cpus = limit_cpus(args.cpus)
    if args.run_sites:
        args.sites.mkdir(parents=True, exist_ok=True)
    def stop(signum, frame):
        raise SystemExit(128 + signum)
    signal.signal(signal.SIGTERM, stop)
    args.work.mkdir(parents=True, exist_ok=True)
    with (args.work/".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            if not (args.run_sites and args.replace_idle_waiter and take_over_waiter(lock, args, parser)):
                print(f"A staging worker already owns {args.work}", flush=True)
                return
        # The extension build can reset the root logger. Configure it afterwards
        # so progress and completion messages reach run.log on a cold start.
        native()
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", force=True,
                            handlers=[logging.FileHandler(args.work/"run.log"), logging.StreamHandler()])
        logging.info("Method %s, pysam %s, Python %s, destination %s, settings %s",
                     METHOD, pysam.__version__, sys.version.split()[0], DEST, vars(args))
        logging.info("Shared CPU limit %d, logical CPUs %s", len(cpus), sorted(cpus))
        ready = produce_sites(args, cpus) if args.run_sites else ready_sites(args)
        order = None
        for chrom in ready:
            logging.info("chr%d sites ready, starting genotype stage", chrom)
            order = stage(args, chrom, order)
        logging.info("All requested BCFs staged and verified")


if __name__ == "__main__":
    if sys.argv[1:2] == ["_input"]:
        stream_input(json.loads(sys.argv[2]), None)
    elif sys.argv[1:2] == ["_decode"]:
        bcftools.view("--no-version", "-Ou", "-o", "-", "-", catch_stdout=False)
    elif sys.argv[1:2] == ["_upload"]:
        upload(*sys.argv[2:])
    else:
        main()
