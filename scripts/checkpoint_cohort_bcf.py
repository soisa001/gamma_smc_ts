# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = ["cyvcf2==0.31.4", "numpy==2.2.6", "pysam==0.24.1", "requests==2.32.5", "google-crc32c==1.8.0", "Cython==3.1.4", "setuptools==80.9.0"]
# ///
"""Merge completed cohort sites in parallel, checkpointing at 20 Mb POS boundaries."""
import argparse
import base64
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
import fcntl
import hashlib
import heapq
from itertools import groupby
import json
import logging
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import time
import zlib

import numpy as np
import pysam

import cohort_gp_sites as sites
import stage_cohort_bcf as stage


WINDOW = 20_000_000
MIB = 1 << 20
QUEUE = [1, 21, 20, 2, 19, 18, 3, 17, 16, 4, 15, 14, 5, 13, 12, 6, 11, 10, 7, 9, 8]


def send_header(meta, end, tmp):
    """Replay the original BGZF header only, including the exact BCF dictionary."""
    block, within = divmod(end, 65536)
    length = min(meta["size"], block + (65536 if within else 0))
    uri = f"{meta['uri']}#{meta['generation']}"
    data = subprocess.check_output(stage.cloud("cat", f"--range=0-{length-1}", uri))
    if len(data) != length:
        raise OSError("Incomplete header range")
    sys.stdout.buffer.write(data[:block])
    if within:
        partial = zlib.decompressobj(31).decompress(data[block:])
        if len(partial) < within:
            raise ValueError("Invalid header cursor")
        with pysam.BGZFile(str(tmp), "wb") as out:
            out.write(partial[:within])
        sys.stdout.buffer.write(tmp.read_bytes()[:-len(sites.BGZF_EOF)])
        tmp.unlink()


def stream(meta, cursor, journal):
    # Resume from the preceding MiB checksum, then forward only the BGZF block
    # containing the next record and everything after it.
    block = cursor["offset"] >> 16
    if cursor["offset"]:
        send_header(meta, cursor["header"], journal.with_suffix(".header"))
    start = block // MIB * MIB
    with journal.open("wb", buffering=0) as hashes:
        sites.stream_object(meta, None, sys.stdout.buffer, start=start, skip=block-start,
                            crc=cursor["crc"], journal=hashes)


class Input:
    def __init__(self, stack, work, index, meta, cursor, extension):
        self.index = index
        self.journal = work/f"batch{index}.crc"
        self.extension = extension
        offset = cursor["offset"]
        cmd = [sys.executable, __file__, "_stream", json.dumps(meta), json.dumps(cursor), str(self.journal)]
        proc = stack.enter_context(stage.child_pipe(cmd, stdout=subprocess.PIPE))
        self.reader = stack.enter_context(pysam.VariantFile(proc.stdout))
        header = extension.stream_offset(self.reader)
        self.header = cursor.get("header", header)
        self.base = 0
        self.crc_start = (offset >> 16) // MIB
        if offset:
            if header & 65535:
                raise ValueError("Restored header must end at a BGZF block boundary")
            self.base = (offset & ~65535) - header
            extension.skip_prefix(self.reader, offset & 65535)
        self.offset = offset
        self.count = cursor["count"]

    def checkpoint(self):
        with self.journal.open("rb") as source:
            source.seek(4 * ((self.offset >> 16) // MIB - self.crc_start))
            crc, = struct.unpack("<I", source.read(4))
        return dict(offset=self.offset, count=self.count, header=self.header, crc=crc)

    def read_block(self):
        records = []
        for _ in range(8):
            rec = next(self.reader, None)
            if rec is None:
                break
            records.append((rec, self.base + self.extension.stream_offset(self.reader)))
        return records

    def rows(self, pool, contig):
        # HTSlib releases the GIL while parsing. Keep at most two small blocks
        # per stream, and commit only offsets of records actually merged.
        last = 0
        job = pool.submit(self.read_block)
        while records := job.result():
            job = pool.submit(self.read_block)
            for rec, offset in records:
                if rec.contig != contig or rec.pos < last:
                    raise ValueError(f"Unexpected input order in {sites.LABELS[self.index]}")
                last = rec.pos
                yield last, self.index, stage.metadata(rec, self.extension) + [rec, offset]


def scan_part(path, first, expected):
    """Verify BGZF and BCF framing locally and collect CSI coordinates and virtual offsets."""
    table = np.empty((expected, 3), dtype=np.uint64)
    with pysam.BGZFile(str(path), "rb") as f:
        if first:
            magic, length = struct.unpack("<5sI", f.read(9))
            if magic != b"BCF\x02\x02" or len(f.read(length)) != length:
                raise ValueError("Bad BCF header")
        start = f.tell()
        for i in range(expected):
            shared, indiv, rid, pos, span = struct.unpack("<IIiii", f.read(20))
            size = shared + indiv - 12
            if rid != 0 or pos < 0 or span < 1 or shared < 24 or len(f.read(size)) != size:
                raise ValueError("Invalid BCF record")
            table[i] = pos, pos + span, f.tell()
        if f.read(1):
            raise ValueError("Unexpected extra BCF records")
    return start, table


def crc_join(crc, right, length):
    """Apply the reflected CRC32C zero-byte operator, then add the right-hand CRC."""
    def multiply(matrix, vector):
        result = 0
        while vector:
            bit = vector & -vector
            result ^= matrix[bit.bit_length()-1]
            vector ^= bit
        return result
    matrix = [0x82F63B78] + [1 << i for i in range(31)]
    bits = length * 8
    while bits:
        if bits & 1:
            crc = multiply(matrix, crc)
        matrix = [multiply(matrix, v) for v in matrix]
        bits >>= 1
    return crc ^ right


def compose(parts, uri):
    if not 1 <= len(parts) <= 32:
        raise ValueError("Unexpected number of 20 Mb fragments")
    crc = size = 0
    sources = []
    for name, meta in parts:
        sources.append(f"{name}#{meta['generation']}")
        value = int.from_bytes(base64.b64decode(meta["crc32c"]), "big")
        crc = crc_join(crc, value, meta["size"])
        size += meta["size"]
    current = stage.describe(uri, optional=True)
    if current is None:
        subprocess.run(stage.cloud("objects", "compose", "--if-generation-match=0", *sources, uri), check=True)
        current = stage.describe(uri)
    return stage.verify(current, dict(size=size, crc32c=base64.b64encode(crc.to_bytes(4, "big")).decode()))


def part_name(prefix, number):
    return f"{prefix}/part-{number:02d}"


def load_parts(prefix, work, key, order):
    parts = []
    for number in range(32):
        uri = part_name(prefix, number)
        meta = stage.describe(uri+".json", optional=True)
        if not meta:
            break
        part = stage.remote_json(uri+".json", meta)
        if (part["inputs"] != key or part["order_sha256"] != order or part["number"] != number
                or (parts and part["window"] <= parts[-1]["window"])):
            raise ValueError(f"Checkpoint mismatch at {uri}")
        stage.verify(stage.describe(uri+".bgzf"), part["data"])
        stage.verify(stage.describe(uri+".offsets"), part["offsets"])
        parts.append(part)
        if part["last"]:
            break
    if parts:
        logging.info("%s reusing %d checkpoints through %d records", work.name, len(parts), parts[-1]["records"])
    return parts


def save_part(prefix, work, part):
    logging.info("%s checking %d records in window %d", work.name, part["count"], part["window"]+1)
    path = work/"part.bgzf"
    offset_path = work/"part.offsets"
    first, table = scan_part(path, part["number"] == 0, part["count"])
    part["first_offset"] = first
    if not part["last"]:
        with path.open("r+b") as f:
            f.seek(-len(sites.BGZF_EOF), os.SEEK_END)
            end = f.tell()
            if f.read() != sites.BGZF_EOF:
                raise ValueError("Missing BGZF trailer")
            f.truncate(end)
    table.astype("<u8", copy=False).tofile(offset_path)
    part["data"] = stage.file_meta(path)
    part["offsets"] = stage.file_meta(offset_path)
    sites.write_json(work/"upload-ready.json", part)
    upload_part(prefix, work, part)


def upload_part(prefix, work, part):
    uri = part_name(prefix, part["number"])
    path = work/"part.bgzf"
    offset_path = work/"part.offsets"
    logging.info("%s uploading window %d, %d bytes", work.name, part["window"]+1, part["data"]["size"])
    part["data"] = stage.publish(path, uri+".bgzf", part["data"])
    part["offsets"] = stage.publish(offset_path, uri+".offsets", part["offsets"])
    marker = work/"part.json"
    sites.write_json(marker, part)
    stage.publish(marker, uri+".json", stage.file_meta(marker))
    marker.replace(work/"latest.json")
    (work/"upload-ready.json").unlink()
    path.unlink()
    offset_path.unlink()
    logging.info("%s checkpoint %d verified through POS %d, %d records", work.name,
                 part["number"]+1, part["pos"], part["records"])


def index_tables(prefix, work, parts):
    path = work/"part.offsets"
    for part in parts:
        meta = part["offsets"]
        uri = part_name(prefix, part["number"])+".offsets"
        subprocess.run(stage.cloud("cp", "--do-not-decompress", f"{uri}#{meta['generation']}", path), check=True)
        stage.verify(meta, stage.file_meta(path))
        table = np.fromfile(path, dtype="<u8").reshape(part["count"], 3)
        path.unlink()
        yield part["data"]["size"], table


def cleanup(prefix, work, parts, key, order):
    # Delete only recorded generations under this run's chromosome prefix.
    for number in range(parts):
        uri = part_name(prefix, number)
        marker = stage.describe(uri+".json", optional=True)
        if not marker:
            continue
        part = stage.remote_json(uri+".json", marker)
        if part["inputs"] != key or part["order_sha256"] != order or part["number"] != number:
            raise ValueError("Refusing to remove a checkpoint belonging to another run")
        for suffix, expected in [(".bgzf", part["data"]), (".offsets", part["offsets"]), (".json", marker)]:
            current = stage.describe(uri+suffix, optional=True)
            if current:
                stage.verify(current, expected)
                subprocess.run(stage.cloud("rm", f"{uri}{suffix}#{current['generation']}"), check=True)
    stage.cleanup_pending(work, f"{stage.DEST}/cohort_100001.{work.name}.bcf")
    for name in ["latest.json", "part.json", "upload-ready.json", "part.bgzf", "part.offsets", "merged.csi",
                 *(f"batch{i}.crc" for i in range(len(sites.LABELS)))]:
        (work/name).unlink(missing_ok=True)
    logging.info("%s removed verified chromosome intermediates", work.name)


def write_windows(args, work, receipt, template_path, key, order, prefix, parts):
    ext = stage.native()
    prior = parts[-1] if parts else {}
    count = prior.get("records", 0)
    histogram = Counter({int(k): v for k, v in prior.get("histogram", {}).items()})
    batches = receipt["batches"]
    contig = batches[sites.LABELS[0]]["contig"]
    expected = sum(receipt["sites_by_n_batch"].values())
    cursors = prior.get("cursors", [dict(count=0, offset=0, crc=0) for _ in sites.LABELS])
    pending = None
    with ExitStack() as stack:
        template = stack.enter_context(pysam.VariantFile(template_path))
        if prior:
            template.seek(prior["template_offset"])
        inputs = [Input(stack, work, i, meta, cursors[i], ext) for i, meta in enumerate(receipt["sources"])]
        header, sizes, observed = stage.merged_header(template.header, [s.reader for s in inputs], batches)
        if observed != order or header.contigs[contig].id != 0:
            raise ValueError("Unexpected sample order or contig dictionary")
        total = sum(sizes)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=len(inputs)))
        streams = [source.rows(pool, contig) for source in inputs]
        merged = heapq.merge(*streams, key=lambda item: item[0])
        groups = stage.aligned_groups(merged, template, contig, ext)
        rows = ((site, group, template.tell()) for site, group in groups)
        for window, records in groupby(rows, key=lambda row: row[0].start // WINDOW):
            if prior and window <= prior["window"]:
                raise ValueError("Checkpoint replayed an earlier position")
            if shutil.disk_usage(work).free < args.reserve_bytes:
                raise OSError("Insufficient free disk for the next output fragment")
            before = count
            with pysam.VariantFile(work/"part.bgzf", "wb", header=header, threads=args.compression_threads) as out:
                ext.write_part_header(out, count == 0)
                for site, group, template_offset in records:
                    blocks = [None] * len(inputs)
                    for i, row in group:
                        blocks[i] = row[5]
                        # Same-position SVs can arrive in a different order in each batch.
                        inputs[i].offset = max(inputs[i].offset, row[6])
                        inputs[i].count += 1
                    out.write(ext.attach(site, out.header, blocks, sizes, total))
                    count += 1
                    histogram[len(group)] += 1
                    if count % 10000 == 0:
                        logging.info("%s merged %d records through POS %d", contig, count, site.pos)
                        if shutil.disk_usage(work).free < args.reserve_bytes:
                            raise OSError("Reached output disk reserve")
            pending = dict(inputs=key, number=len(parts), window=window, count=count-before,
                           pos=site.pos, records=count, histogram=dict(histogram), template_offset=template_offset,
                           order_sha256=order, cursors=[s.checkpoint() for s in inputs], last=count == expected)
            if count < expected:
                save_part(prefix, work, pending)
                parts.append(pending)
        if (not pending or not pending["last"] or next(template, None) is not None
                or [s.count for s in inputs] != [batches[k]["records"] for k in sites.LABELS]
                or dict(histogram) != {int(k): v for k, v in receipt["sites_by_n_batch"].items()}):
            raise ValueError(f"{contig} final record accounting failed")
    # Every source subprocess has now checked its full-object CRC and EOF.
    save_part(prefix, work, pending)
    parts.append(pending)


def finish(work, receipt, key, order, uri, marker, prefix, parts):
    ext = stage.native()
    idx = work/"merged.csi"
    count = sum(part["count"] for part in parts)
    if not parts[-1]["last"] or count != sum(receipt["sites_by_n_batch"].values()):
        raise ValueError("Incomplete chromosome checkpoint chain")
    ext.joined_index(os.fsencode(idx), 0, parts[0]["first_offset"], index_tables(prefix, work, parts))
    if ext.index_count(os.fsencode(idx), 0) != count:
        raise ValueError("Final CSI record count mismatch")
    sources = [(part_name(prefix, p["number"])+".bgzf", p["data"]) for p in parts]
    data = compose(sources, uri)
    index = stage.publish(idx, uri+".csi", stage.file_meta(idx))
    done = dict(inputs=key, order_sha256=order, samples=sum(sites.EXPECTED), records=count,
                objects={uri: data, uri+".csi": index}, fragments=len(parts), window_bp=WINDOW)
    path = work/"complete.json"
    sites.write_json(path, done)
    stage.publish(path, marker, stage.file_meta(path))
    logging.info("Published %s; %d samples, %d records, %d BCF bytes", marker, done["samples"], count, data["size"])


def checkpoint_prefix(work, key, order):
    identity = json.dumps([key, order, WINDOW, "bgzf-v1"], sort_keys=True).encode()
    return f"{stage.DEST}/_checkpoints/{work.name}/{hashlib.sha256(identity).hexdigest()}"


def reuse_chrom(args, chrom, order, work, receipt, key, uri, marker, prefix):
    if stage.published(work, receipt, key, uri, marker, order):
        done = stage.remote_json(marker, stage.describe(marker))
        if done.get("fragments") and sites.cached_manifest(work/"cleaned.json").get("prefix") != prefix:
            cleanup(prefix, work, done["fragments"], key, order)
            sites.write_json(work/"cleaned.json", dict(prefix=prefix))
        return True
    ready = sites.cached_manifest(work/"ready.json")
    if (ready.get("inputs") == key and (work/"output.csi").exists()
            and stage.file_meta(work/"output.csi") == ready["index"]
            and (stage.describe(uri, optional=True) or stage.describe(ready["pending"], optional=True) == ready["bcf"])):
        # A complete upload from the former single-stream launcher can still be promoted.
        stage.stage(args, chrom, order)
        return True
    return False


def checkpoint_chrom(args, chrom, order):
    work, receipt, template, key, uri, marker = stage.stage_inputs(args, chrom)
    prefix = checkpoint_prefix(work, key, order)
    if reuse_chrom(args, chrom, order, work, receipt, key, uri, marker, prefix):
        return
    parts = load_parts(prefix, work, key, order)
    local = sites.cached_manifest(work/"upload-ready.json")
    if (local.get("inputs") == key and local.get("order_sha256") == order and local.get("number") == len(parts)
            and (work/"part.bgzf").exists() and (work/"part.offsets").exists()
            and stage.file_meta(work/"part.bgzf") == local["data"]
            and stage.file_meta(work/"part.offsets") == local["offsets"]):
        upload_part(prefix, work, local)
        parts.append(local)
    if not parts or not parts[-1]["last"]:
        write_windows(args, work, receipt, template, key, order, prefix, parts)
    finish(work, receipt, key, order, uri, marker, prefix, parts)
    cleanup(prefix, work, len(parts), key, order)
    sites.write_json(work/"cleaned.json", dict(prefix=prefix))


def launch(args, lock):
    # Use the published chr22 as the common sample-order anchor across workers.
    work, receipt, _, key, uri, marker = stage.stage_inputs(args, 22)
    order = stage.published(work, receipt, key, uri, marker, None)
    if not order:
        raise ValueError("The verified chr22 sample-order anchor is missing")
    def job(chrom):
        cmd = [sys.executable, __file__, *sys.argv[1:], "--worker", str(chrom), "--order", order]
        for attempt in range(3):
            logging.info("Starting chr%d, attempt %d", chrom, attempt+1)
            result = subprocess.run(cmd, pass_fds=(lock.fileno(),))
            if result.returncode == 0:
                return True
            if attempt < 2:
                logging.warning("chr%d failed; resuming from verified checkpoints", chrom)
                time.sleep(15 * (attempt+1))
        return False
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = {pool.submit(job, chrom): chrom for chrom in args.chromosomes}
        failed = [jobs[f] for f in as_completed(jobs) if not f.result()]
    if failed:
        raise RuntimeError(f"Failed chromosomes after retries: {failed}")
    logging.info("All requested BCFs staged and verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--cpus", type=int, choices=range(1, 17), default=16)
    parser.add_argument("--jobs", type=int, choices=range(1, 4), default=3)
    parser.add_argument("--compression-threads", type=int, choices=range(1, 9), default=5)
    parser.add_argument("--chromosomes", type=int, nargs="+", choices=range(1, 22), default=QUEUE)
    parser.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--order", help=argparse.SUPPRESS)
    args = parser.parse_args()
    args.chromosomes = list(dict.fromkeys(args.chromosomes))
    args.reserve_bytes = 32 * 2**30
    os.umask(0o077)
    args.work.mkdir(parents=True, exist_ok=True)
    cpus = stage.limit_cpus(args.cpus)
    stage.native()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", force=True,
                        handlers=[logging.FileHandler(args.work/"run.log"), logging.StreamHandler()])
    if args.worker:
        checkpoint_chrom(args, args.worker, args.order)
        return
    with (args.work/".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            logging.info("An existing merge still owns %s", args.work)
            return
        logging.info("Chromosome queue=%s, shared CPUs=%s, window=%d, destination=%s, settings=%s",
                     args.chromosomes, sorted(cpus), WINDOW, stage.DEST, vars(args))
        launch(args, lock)


if __name__ == "__main__":
    if sys.argv[1:2] == ["_stream"]:
        stream(json.loads(sys.argv[2]), json.loads(sys.argv[3]), Path(sys.argv[4]))
    else:
        main()
