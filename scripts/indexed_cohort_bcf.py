# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = ["cyvcf2==0.31.4", "numpy==2.2.6", "pysam==0.24.1", "requests==2.32.5", "google-crc32c==1.8.0", "Cython==3.1.4", "setuptools==80.9.0"]
# ///
"""Independently merge indexed windows and publish verified cohort chromosomes."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from contextlib import ExitStack
import fcntl
import heapq
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import pysam

import checkpoint_cohort_bcf as cp
import cohort_gp_sites as sites
import indexed_bgzf
import stage_cohort_bcf as stage
from spotcheck_imputation_info import bounded_vcf


GIB = 1 << 30
WINDOW = cp.WINDOW


def template_windows(template, expected):
    """Number nonempty windows in the same order as the sequential checkpoint writer."""
    counts = Counter()
    with pysam.BGZFile(str(template), "rb") as f:
        for line in f:
            if not line.startswith(b"#"):
                pos = int(line.split(b"\t", 2)[1])
                counts[(pos-1)//WINDOW] += 1
    if sum(counts.values()) != expected or not counts:
        raise ValueError("Sites count does not match receipt")
    windows = []
    records = 0
    for number, (window, count) in enumerate(sorted(counts.items())):
        records += count
        windows.append(dict(number=number, window=window, count=count, records=records,
                            last=records == expected, start=window*WINDOW, end=(window+1)*WINDOW))
    return windows


def read_source(meta, folder, batch, contig, windows):
    """Use a header-only file and the real TBI/CSI to plan bounded generation-pinned reads."""
    binary = meta["uri"].endswith(".bcf")
    index_uri = meta["uri"] + (".csi" if binary else ".tbi")
    index = stage.describe(index_uri)
    path = folder/f"batch{batch}"
    index_path = path.with_suffix(".csi" if binary else ".tbi")
    if not index_path.exists() or stage.file_meta(index_path) != {k: index[k] for k in ("size", "crc32c")}:
        tmp = path.with_suffix(".download")
        subprocess.run(stage.cloud("cp", "--do-not-decompress", f"{index_uri}#{index['generation']}", tmp), check=True)
        stage.verify(index, stage.file_meta(tmp))
        tmp.replace(index_path)
    raw = path.with_suffix(".bcf" if binary else ".vcf")
    header = path.with_suffix(".header.bcf" if binary else ".header.vcf.gz")
    length = min(meta["size"], cp.MIB)
    while True:
        head = b"".join(indexed_bgzf.byte_range(meta, 0, length))
        try:
            bounded_vcf(head, raw, 0, length == meta["size"])
            break
        except (EOFError, ValueError):
            if length >= min(meta["size"], 64*cp.MIB):
                raise
            length = min(2*length, meta["size"])
    with pysam.BGZFile(str(header), "wb") as f:
        f.write(raw.read_bytes())
    raw.unlink()
    # The header-only proxy was just re-encoded. Give it the timestamp of
    # the verified local index to avoid a spurious stale-index warning.
    os.utime(header, (index_path.stat().st_mtime,)*2)
    ext = stage.native()
    spans = []
    with pysam.VariantFile(header, index_filename=str(index_path)) as reader:
        for win in windows:
            query = reader.fetch(contig, win["start"], win["end"])
            chunks = indexed_bgzf.coalesce(ext.indexed_spans(query))
            if any(lo < 0 or (hi >> 16) > meta["size"] for lo, hi in chunks):
                raise ValueError(f"Index points outside {meta['uri']}")
            spans.append(chunks)
    return dict(**meta, header=str(header), index=index, spans=spans)


def matches(part, plan, win):
    return (part.get("inputs") == plan["key"] and part.get("order_sha256") == plan["order"]
            and all(part.get(k) == win[k] for k in ("number", "window", "count", "records", "last"))
            and win["start"] < part.get("pos", 0) <= win["end"])


def load_window(plan, win):
    uri = cp.part_name(plan["prefix"], win["number"])
    marker = stage.describe(uri+".json", optional=True)
    if not marker:
        return None
    part = stage.remote_json(uri+".json", marker)
    if not matches(part, plan, win):
        raise ValueError(f"Incompatible checkpoint {uri}")
    stage.verify(stage.describe(uri+".bgzf"), part["data"])
    stage.verify(stage.describe(uri+".offsets"), part["offsets"])
    return part


def window_dir(plan, number):
    return Path(plan["folder"])/f"part-{number:02d}"


def local_ready(folder, plan, win):
    part = sites.cached_manifest(folder/"upload-ready.json")
    if not matches(part, plan, win):
        return None
    for name, key in [("part.bgzf", "data"), ("part.offsets", "offsets")]:
        path = folder/name
        if not path.exists() or stage.file_meta(path) != part[key]:
            return None
    return part


def prepare(args, chrom, order):
    work, receipt, template, key, uri, marker = stage.stage_inputs(args, chrom)
    prefix = cp.checkpoint_prefix(work, key, order)
    folder = work/"indexed"/prefix.rsplit("/", 1)[-1]
    if cp.reuse_chrom(args, chrom, order, work, receipt, key, uri, marker, prefix):
        if folder.is_dir():
            shutil.rmtree(folder)
        return None
    folder.mkdir(parents=True, exist_ok=True)
    windows = template_windows(template, sum(receipt["sites_by_n_batch"].values()))
    contig = receipt["batches"][sites.LABELS[0]]["contig"]
    plan = dict(chrom=chrom, contig=contig, folder=str(folder), template=str(template),
                receipt=receipt, key=key, order=order, prefix=prefix, uri=uri, marker=marker,
                windows=windows, threads=args.compression_threads, reserve=args.reserve_gib*GIB)
    parts = {}
    for win in windows:
        number = win["number"]
        part = load_window(plan, win)
        if part:
            parts[number] = part
            continue
        # A legacy worker may have finished validating its last local window
        # before the session was stopped. Promote it using its original paths.
        legacy = local_ready(work, plan, win)
        if legacy:
            cp.upload_part(prefix, work, legacy)
            parts[number] = legacy
    if len(parts) < len(windows):
        plan["sources"] = [read_source(meta, folder, i, contig, windows)
                           for i, meta in enumerate(receipt["sources"])]
    sites.write_json(folder/"plan.json", plan)
    logging.info("chr%d prepared %d windows, reusing %d verified checkpoints", chrom, len(windows), len(parts))
    return plan, parts


class IndexedInput(cp.Input):
    def __init__(self, stack, plan, number, index):
        self.index = index
        self.extension = stage.native()
        self.base = 0
        cmd = [sys.executable, indexed_bgzf.__file__, str(Path(plan["folder"])/"plan.json"),
               str(number), str(index)]
        proc = stack.enter_context(stage.child_pipe(cmd, stdout=subprocess.PIPE))
        self.reader = stack.enter_context(pysam.VariantFile(proc.stdout))

    def window_rows(self, pool, contig, win):
        for item in self.rows(pool, contig):
            if win["start"] < item[0] <= win["end"]:
                yield item


def status(folder, phase, records, started):
    now = time.time()
    sites.write_json(folder/"status.json", dict(phase=phase, records=records, started=started, updated=now))


def merge_window(plan, number):
    win = plan["windows"][number]
    folder = window_dir(plan, number)
    folder.mkdir(exist_ok=True)
    contig = plan["contig"]
    ext = stage.native()
    started = time.time()
    status(folder, "merging", 0, started)
    counts = [0]*len(sites.LABELS)
    histogram = Counter()
    count = 0
    with ExitStack() as stack:
        inputs = [IndexedInput(stack, plan, number, i) for i in range(len(counts))]
        header_source = stack.enter_context(pysam.VariantFile(plan["template"]))
        header, sizes, order = stage.merged_header(header_source.header, [s.reader for s in inputs], plan["receipt"]["batches"])
        if order != plan["order"] or header.contigs[contig].id != 0:
            raise ValueError("Unexpected sample order or contig dictionary")
        # Indexed fetch returns interval overlaps. Only POS owns a record, including spanning SVs.
        template = (r for r in header_source.fetch(contig, win["start"], win["end"])
                    if win["start"] <= r.start < win["end"])
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=len(inputs)))
        streams = [s.window_rows(pool, contig, win) for s in inputs]
        source = heapq.merge(*streams, key=lambda item: item[0])
        total = sum(sizes)
        with pysam.VariantFile(folder/"part.bgzf", "wb", header=header, threads=plan["threads"]) as out:
            ext.write_part_header(out, number == 0)
            for site, group in stage.aligned_groups(source, template, contig, ext):
                blocks = [None]*len(inputs)
                for i, row in group:
                    blocks[i] = row[5]
                    counts[i] += 1
                out.write(ext.attach(site, out.header, blocks, sizes, total))
                count += 1
                histogram[len(group)] += 1
                if count % 10000 == 0:
                    status(folder, "merging", count, started)
                    logging.info("%s window %d merged %d/%d through POS %d", contig, win["window"]+1,
                                 count, win["count"], site.pos)
                    if shutil.disk_usage(folder).free < plan["reserve"]:
                        raise OSError("Local scratch reserve reached")
        if count != win["count"] or next(template, None) is not None:
            raise ValueError(f"Indexed inputs did not cover all sites in {contig} window {number}")
    part = dict(**win, inputs=plan["key"], order_sha256=order, pos=site.pos,
                window_counts=counts, window_histogram=dict(histogram))
    part["local_size"] = (folder/"part.bgzf").stat().st_size
    sites.write_json(folder/"merged.json", part)
    status(folder, "queued", count, started)


def validate_upload(plan, number):
    win = plan["windows"][number]
    folder = window_dir(plan, number)
    status(folder, "validating/uploading", win["count"], time.time())
    part = local_ready(folder, plan, win)
    if part:
        cp.upload_part(plan["prefix"], folder, part)
    else:
        part = sites.cached_manifest(folder/"merged.json")
        if not matches(part, plan, win):
            raise ValueError("Local merge receipt mismatch")
        path = folder/"part.bgzf"
        # A crash between removal of the intermediate BGZF trailer and writing
        # upload-ready.json must allow a second validation pass.
        if not part["last"] and path.stat().st_size == part["local_size"]-len(sites.BGZF_EOF):
            with path.open("ab") as out:
                out.write(sites.BGZF_EOF)
        if path.stat().st_size != part["local_size"]:
            raise ValueError("Incomplete local BCF fragment")
        cp.save_part(plan["prefix"], folder, part)
    (folder/"merged.json").unlink(missing_ok=True)
    status(folder, "verified", win["count"], time.time())


def verify_counts(plan, parts):
    totals = [0]*len(sites.LABELS)
    histogram = Counter()
    indexed = False
    for win, part in zip(plan["windows"], parts, strict=True):
        if not matches(part, plan, win):
            raise ValueError("Missing or incompatible window")
        if "window_counts" in part:
            indexed = True
            totals = [a+b for a, b in zip(totals, part["window_counts"], strict=True)]
            histogram.update({int(k): v for k, v in part["window_histogram"].items()})
        elif not indexed:
            # Sequential checkpoints stored cumulative totals for the complete prefix.
            totals = [c["count"] for c in part["cursors"]]
            histogram = Counter({int(k): v for k, v in part["histogram"].items()})
        else:
            raise ValueError("Unexpected sequential receipt after independent windows")
        if sum(histogram.values()) != win["records"] or sum(totals) != sum(k*v for k, v in histogram.items()):
            raise ValueError("Inconsistent per-window record accounting")
    receipt = plan["receipt"]
    if (totals != [receipt["batches"][k]["records"] for k in sites.LABELS]
            or dict(histogram) != {int(k): v for k, v in receipt["sites_by_n_batch"].items()}):
        raise ValueError("Combined source counts differ from sites receipt")


def finalize(plan, results):
    parts = [results[i] for i in range(len(plan["windows"]))]
    verify_counts(plan, parts)
    folder = Path(plan["folder"])
    work = folder.parent.parent
    if not stage.published(work, plan["receipt"], plan["key"], plan["uri"], plan["marker"], plan["order"]):
        cp.finish(work, plan["receipt"], plan["key"], plan["order"], plan["uri"],
                  plan["marker"], plan["prefix"], parts)
    cp.cleanup(plan["prefix"], work, len(parts), plan["key"], plan["order"])
    sites.write_json(work/"cleaned.json", dict(prefix=plan["prefix"]))
    if folder.is_dir():
        shutil.rmtree(folder)


def retry(label, function, *args):
    for attempt in range(3):
        try:
            return function(*args)
        except Exception:
            if attempt == 2:
                raise
            logging.exception("%s failed on attempt %d; retrying", label, attempt+1)
            time.sleep(15 * (attempt+1))


def run_step(plan, number, phase, lock_fd):
    folder = window_dir(plan, number)
    win = plan["windows"][number]
    if phase == "upload":
        # A previous attempt may have published the marker before the local rename.
        existing = load_window(plan, win)
        if existing:
            return existing
    cmd = [sys.executable, __file__, "_"+phase, str(Path(plan["folder"])/"plan.json"), str(number)]
    subprocess.run(cmd, pass_fds=(lock_fd,), check=True)
    if phase == "upload":
        result = sites.cached_manifest(folder/"latest.json")
        if not matches(result, plan, win):
            raise ValueError(f"Upload did not commit {folder}")
        return result


def resume_upload(plan, number):
    folder = window_dir(plan, number)
    win = plan["windows"][number]
    part = sites.cached_manifest(folder/"merged.json")
    path = folder/"part.bgzf"
    if not matches(part, plan, win) or not path.is_file():
        return False
    return part["local_size"]-path.stat().st_size in (0, len(sites.BGZF_EOF))


def snapshot(args, states, running, started, baseline, complete=False):
    active = []
    for phase, chrom, number in running.values():
        if number is None:
            continue
        folder = window_dir(states[chrom]["plan"], number)
        win = states[chrom]["plan"]["windows"][number]
        active.append(dict(chrom=chrom, window=win["window"], folder=str(folder), count=win["count"], phase=phase))
    info = {}
    for chrom, state in states.items():
        info[chrom] = dict(total=state["total"], phase=state["phase"], verified=state["verified"],
                           windows=state.get("windows"), saved=state.get("saved", 0))
    sites.write_json(args.work/"indexed-progress.json", dict(started=started, baseline=baseline,
                     updated=time.time(), chromosomes=info, active=active, complete=complete))


def disk_reservations(work, states, running, bytes_per_site):
    occupied = {}
    for path in work.glob("chr*/indexed/*/part-*/part.bgzf"):
        try:
            occupied[path.parent] = path.stat().st_size
        except FileNotFoundError:
            continue  # A verified upload released its local fragment.
    reserved = sum(occupied.values())
    for phase, chrom, number in running.values():
        if phase == "merge":
            plan = states[chrom]["plan"]
            expected = plan["windows"][number]["count"] * bytes_per_site
            reserved += max(0, expected - occupied.get(window_dir(plan, number), 0))
    return reserved, reserved - sum(occupied.values())


def launch(args, lock):
    anchor, receipt, _, key, uri, marker = stage.stage_inputs(args, 22)
    order = stage.published(anchor, receipt, key, uri, marker, None)
    if not order:
        raise ValueError("Missing verified chr22 anchor for sample order")
    n22 = sum(receipt["sites_by_n_batch"].values())
    bytes_per_site = stage.describe(uri)["size"] / n22 * 1.35
    states = {22: dict(total=n22, verified=n22, phase="published")}
    for chrom in args.chromosomes:
        path = args.sites/f"chr{chrom}.complete.json"
        count = sum(json.loads(path.read_text())["sites_by_n_batch"].values())
        states[chrom] = dict(total=count, phase="preparing", verified=0)
    started = time.time()
    baseline = n22
    running = {}
    failed = set()
    with ExitStack() as stack:
        prep = stack.enter_context(ThreadPoolExecutor(max_workers=3))
        merge = stack.enter_context(ThreadPoolExecutor(max_workers=args.jobs))
        upload = stack.enter_context(ThreadPoolExecutor(max_workers=args.uploaders))
        for chrom in args.chromosomes:
            future = prep.submit(retry, f"chr{chrom} planning", prepare, args, chrom, order)
            running[future] = ("prepare", chrom, None)

        while True:
            busy = Counter(chrom for phase, chrom, _ in running.values() if phase == "merge")
            slots = sum(busy.values())
            buffered = sum(phase in ("merge", "upload") for phase, _, _ in running.values())
            planning = any(phase == "prepare" for phase, _, _ in running.values())
            free = shutil.disk_usage(args.work).free
            reserved, growth = disk_reservations(args.work, states, running, bytes_per_site)
            while slots < args.jobs and buffered < args.jobs + args.uploaders:
                available = [c for c in args.chromosomes if states[c].get("pending") and c not in failed]
                if not available:
                    break
                candidates = [c for c in available if busy[c] < 2]
                if not candidates and planning:
                    break
                # Prefer two windows per chromosome within the front of the queue.
                # When the queue drains, let spare slots help the remaining chromosomes.
                frontier = (candidates or available)[:(args.jobs+1)//2]
                chrom = min(frontier, key=lambda c: busy[c])
                state = states[chrom]
                plan = state["plan"]
                number = state["pending"][0]
                win = plan["windows"][number]
                if resume_upload(plan, number):
                    phase, executor = "upload", upload
                else:
                    estimate = win["count"] * bytes_per_site
                    if free < args.reserve_gib*GIB or (buffered and
                            (reserved + estimate > args.scratch_gib*GIB or
                             growth + estimate > free-args.reserve_gib*GIB)):
                        break
                    reserved += estimate
                    growth += estimate
                    phase, executor = "merge", merge
                    busy[chrom] += 1
                    slots += 1
                state["pending"].pop(0)
                buffered += 1
                label = f"chr{chrom} window {win['window']+1}"
                logging.info("Starting %s %s (%d records)", label, phase, win["count"])
                future = executor.submit(retry, label, run_step, plan, number, phase, lock.fileno())
                running[future] = (phase, chrom, number)
            for chrom in args.chromosomes:
                state = states[chrom]
                if (state["phase"] == "active" and chrom not in failed
                        and len(state["parts"]) == state["windows"]):
                    state["phase"] = "assembling"
                    future = upload.submit(retry, f"chr{chrom} assembly", finalize, state["plan"], state["parts"])
                    running[future] = ("finish", chrom, None)
            snapshot(args, states, running, started, baseline)
            if not running:
                break
            done, _ = wait(running, timeout=15, return_when=FIRST_COMPLETED)
            for future in done:
                phase, chrom, number = running.pop(future)
                state = states[chrom]
                try:
                    result = future.result()
                except Exception:
                    logging.exception("chr%d %s failed after retries (part %s)", chrom, phase, number)
                    state["phase"] = "failed"
                    failed.add(chrom)
                    continue
                if phase == "finish" or (phase == "prepare" and result is None):
                    if phase == "prepare":
                        baseline += state["total"]
                    state.update(phase="published", verified=state["total"])
                elif phase == "prepare":
                    plan, parts = result
                    pending = [i for i in range(len(plan["windows"])) if i not in parts]
                    pending.sort(key=lambda n: not resume_upload(plan, n))
                    saved = sum(part["count"] for part in parts.values())
                    baseline += saved
                    state.update(phase="active", plan=plan, parts=parts, pending=pending, verified=saved,
                                 saved=len(parts), windows=len(plan["windows"]))
                elif phase == "merge":
                    label = f"chr{chrom} part {number} validation/upload"
                    job = upload.submit(retry, label, run_step, state["plan"], number, "upload", lock.fileno())
                    running[job] = ("upload", chrom, number)
                else:
                    state["parts"][number] = result
                    state["verified"] += result["count"]
                    state["saved"] += 1
                    logging.info("chr%d verified %d/%d windows, %d/%d records", chrom, state["saved"],
                                 state["windows"], state["verified"], state["total"])
    incomplete = [c for c, state in states.items() if state["phase"] != "published"]
    if incomplete:
        raise RuntimeError(f"Unfinished chromosomes {incomplete}. Check worker errors and free disk before resuming.")
    snapshot(args, states, running, started, baseline, complete=True)
    logging.info("All requested BCFs staged and verified")


def progress(work):
    info = sites.cached_manifest(work/"indexed-progress.json")
    if not info:
        print("No indexed progress snapshot yet. Check indexed-launcher.log for startup messages.")
        return
    with (work/".lock").open("a") as lock:
        active = stage.sites_active(lock)
    now = time.time()
    print("Coordinator", "ACTIVE" if active else "IDLE", "| snapshot age", round(now-info["updated"]), "s")
    print("Free disk %.1f GiB" % (shutil.disk_usage(work).free/GIB))
    counts = Counter()
    print("\nCHROM   WINDOW (Mb)    STEP                   RECORDS     AGE (min)")
    for task in info["active"]:
        item = sites.cached_manifest(Path(task["folder"])/"status.json")
        if item.get("started", 0) < info["started"]:
            item = {}
        phase = item.get("phase", task["phase"])
        n = task["count"] if task["phase"] == "upload" else item.get("records", 0)
        counts[task["chrom"]] += n
        start = task["window"]*20
        age = (now-item.get("updated", info["updated"]))/60
        print(f"chr{task['chrom']:<5}{str(start)+'-'+str(start+20):<15}{phase:<23}{n:>10,}   {age:>7.1f}")
    total = durable = processed = published = 0
    print("\nCHROM      TOTAL     VERIFIED    IN FLIGHT    WINDOWS    STATUS")
    for chrom, state in info["chromosomes"].items():
        n = state["total"]
        saved = state["verified"]
        inflight = counts[int(chrom)]
        windows = f"{state['saved']}/{state['windows']}" if state["windows"] else "-"
        print(f"chr{chrom:<3}{n:>11,}{saved:>13,}{inflight:>13,}{windows:>11}    {state['phase']}")
        total += n
        durable += saved
        processed += saved+inflight
        published += state["phase"] == "published"
    print(f"\nPublished {published}/{len(info['chromosomes'])} | verified {durable:,}/{total:,} ({100*durable/total:.2f}%)")
    rate = (processed-info["baseline"])/max(1, now-info["started"])
    if active and rate > 0 and not info["complete"]:
        print(f"Approx. {rate:.1f} records/s since launch, {(total-processed)/rate/86400:.1f} processing days remaining")


def main():
    os.umask(0o077)
    if sys.argv[1:2] in (["_merge"], ["_upload"]):
        plan = json.loads(Path(sys.argv[2]).read_text())
        stage.native()
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", force=True)
        action = merge_window if sys.argv[1] == "_merge" else validate_upload
        action(plan, int(sys.argv[3]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=Path, default=Path.home()/"cohort_gp_sites")
    parser.add_argument("--work", type=Path, default=Path.home()/"stage_cohort_100001")
    parser.add_argument("--cpus", type=int, choices=range(1, 33), default=32)
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=8)
    parser.add_argument("--uploaders", type=int, choices=range(1, 5), default=3)
    parser.add_argument("--compression-threads", type=int, choices=range(1, 9), default=4)
    parser.add_argument("--scratch-gib", type=int, default=800)
    parser.add_argument("--reserve-gib", type=int, default=96)
    parser.add_argument("--chromosomes", type=int, nargs="+", choices=range(1, 22), default=cp.QUEUE)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    args.chromosomes = list(dict.fromkeys(args.chromosomes))
    args.work = args.work.resolve()
    args.sites = args.sites.resolve()
    if args.progress:
        progress(args.work)
        return
    if args.scratch_gib <= 0 or args.reserve_gib < 0 or args.sites == args.work:
        parser.error("Invalid disk limits or output directories")
    args.work.mkdir(parents=True, exist_ok=True)
    with (args.work/".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("A merge already owns the output lock.", flush=True)
            return
        cpus = stage.limit_cpus(args.cpus)
        stage.native()
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", force=True,
                            handlers=[logging.FileHandler(args.work/"indexed.log"), logging.StreamHandler()])
        logging.info("Indexed merge CPUs=%s, window=%d, destination=%s, settings=%s",
                     sorted(cpus), WINDOW, stage.DEST, vars(args))
        launch(args, lock)


if __name__ == "__main__":
    main()
