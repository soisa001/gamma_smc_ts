# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2,<3", "pysam==0.24.1", "google-crc32c==1.8.0", "isal==1.9.1"]
# ///
"""Decompose post-merge introgressed bp by source and compare to the Section 25 historical event set."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path

import numpy as np

from sv_autosomes import AUTOSOMES
from build_unified_sv_panel import CUT, info_dict, profile, union_bp, write_tsv
from introgressed_sv_burden import (
    carrier_slots,
    read_cohort,
    sample_header,
    sv_lines,
    tract_arrays,
    tract_candidates,
)
from introgressed_sv_segments import hash_value
from phase_singletons import digest, identity, json_write

SCOPES = ("at_least_once", "only_full_panel")
KINDS = {"simple_INS", "simple_DEL", "symbolic_DEL"}
METRICS = ("simple_INS_inserted_bp", "simple_DEL_deleted_bp", "all_DEL_deleted_bp")
FIELDS = (
    "short_alleles",
    "long_alleles",
    "short_bp",
    "long_bp",
    "shared_bp",
    "incremental_long_bp",
    "combined_bp",
)
VERSION = 1


class Burden:
    def __init__(self):
        self.count = Counter()
        self.length = Counter()
        self.spans = defaultdict(list)

    def add(self, tier, kind, a, b, length):
        if kind == "simple_INS":
            metric = METRICS[0]
            self.count[metric, tier] += 1
            self.length[metric, tier] += length
        elif kind in ("simple_DEL", "symbolic_DEL"):
            if not 0 <= a < b:
                raise ValueError("Deletion without a reference span")
            for metric in (METRICS[1], METRICS[2]) if kind == "simple_DEL" else (METRICS[2],):
                self.count[metric, tier] += 1
                self.spans[metric, tier].append((a, b))

    def result(self):
        rows = {}
        for metric in METRICS:
            if metric in (METRICS[1], METRICS[2]):
                s, l = self.spans[metric, "short"], self.spans[metric, "long"]
                short, long, both = union_bp(s), union_bp(l), union_bp(s + l)
            else:
                short, long = (self.length[metric, t] for t in ("short", "long"))
                both = short + long
            rows[metric] = dict(
                zip(
                    FIELDS,
                    (
                        self.count[metric, "short"],
                        self.count[metric, "long"],
                        short,
                        long,
                        short + long - both,
                        both - short,
                        both,
                    ),
                )
            )
        return rows


def add_current(burden, pk, kind, a, b, length):
    if kind not in KINDS:
        return
    if pk.startswith("P."):
        tier = "short"
    elif pk.startswith("L."):
        tier = "long"
    else:
        raise ValueError("Unrecognized unified-panel key")
    burden.add(tier, kind, a, b, length)


def saved_table(panel, chrom, scope, vcf_sha, tract_sha, cohort_sha):
    if scope == SCOPES[0]:
        folder = panel / "introgressed_sv_allele_table" / chrom
        path = folder / "sv_allele_frequencies.tsv.gz"
    else:
        folder = panel / "before_after_analysis" / chrom
        path = folder / "introgressed_only.tsv.gz"
    receipt = folder / "done.json"
    if not path.is_file() or not receipt.is_file():
        return None
    meta = json.loads(receipt.read_text())
    sig = meta["inputs"]
    expected = (vcf_sha, tract_sha, cohort_sha)
    if sig.get("schema") != 1:
        return None
    observed = (
        (sig["vcf"], sig["tract_inputs"]["pooled"], sig["cohort"])
        if scope == SCOPES[0]
        else (sig["panel"][f"{chrom}.unified.vcf.gz"], sig["tracts"], sig["cohort"])
    )
    if expected != observed or digest(path) != meta["outputs"][path.name]:
        return None
    return path


def from_table(path, scope, chrom):
    result = Burden()
    seen = set()
    with gzip.open(path, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if scope == SCOPES[1] and r["stage"] != "after":
                continue
            if scope == SCOPES[0]:
                pk, start, end, length = r["panel_key"], r["start"], r["end"], r["bp"]
            else:
                pk, start, end, length = r["merged_panel_key"], r["start0"], r["end0"], r["event_size_bp"]
            if r["chrom"] != chrom or pk in seen:
                raise ValueError(f"{path}: unexpected chromosome or duplicate representative")
            seen.add(pk)
            add_current(
                result, pk, r["original_class"], int(start), int(end), int(length) if length != "NA" else 0
            )
    return result.result()


def scan_missing(path, chrom, ashg, cohort, vcf_sha, scopes):
    names = sample_header(path)
    cols = {s: i for i, s in enumerate(names)}
    matched = sorted(set(names).intersection(cohort.values()))
    if not matched:
        raise ValueError("No matched tract samples")
    order = np.array([cols[s] for s in matched + sorted(set(names).difference(matched))])
    tracts = tract_arrays(ashg / f"01_hotspots/arrays/{chrom}.tracts.tsv.gz", chrom, cohort, matched)
    out = {scope: Burden() for scope in scopes}
    for line in sv_lines(path, chrom, vcf_sha):
        r = line.split(b"\t", 8)
        tags = info_dict(r[7].decode())
        pk = tags.get("UP_KEY")
        if pk is None:
            continue
        kind, size, span, _, key = profile(int(r[1]), r[3].decode(), r[4].decode(), tags, already_sv=True)
        if kind not in KINDS or (kind.endswith("_DEL") and not span):
            continue
        # The full deletion must fit in a continuous tract on one carrying haplotype.
        # For an insertion, query its breakpoint on the same half-open coordinate axis.
        a, b = span or (key[0], key[0] + 1)
        fmt, tail = r[8].split(b"\t", 1)
        haps, unknown = carrier_slots(fmt, tail, len(names), order)
        _, _, inside = tract_candidates(haps[haps < 2 * len(matched)], a, b, tracts)
        hits = int(inside.sum())
        if hits:
            for scope, burden in out.items():
                if scope == SCOPES[0] or (hits == len(haps) and not len(unknown)):
                    add_current(burden, pk, kind, a, b, size or 0)
    return {s: v.result() for s, v in out.items()}


def chromosome(task):
    panel, ashg, out, c, cohort, cohort_sha = task
    folder = panel / c
    path = folder / f"{c}.unified.vcf.gz"
    artifacts = json.loads((folder / "done.json").read_text())["artifacts"]
    sha = artifacts[path.name]
    stats = folder / "stats.json"
    tract = ashg / f"01_hotspots/arrays/{c}.tracts.tsv.gz"
    tract_sha = json.loads((ashg / "01_hotspots/complete.json").read_text())["outputs"][
        "arrays/" + tract.name
    ]
    if digest(stats) != artifacts[stats.name] or digest(tract) != tract_sha:
        raise ValueError(f"{c}: input checksum mismatch")
    # For simple insertions the canonical key is (breakpoint, empty REF, inserted sequence).
    # Prove that summing one length per selected panel record counts each such allele once.
    for r in json.loads(stats.read_text())["rows"]:
        if (
            r["source"] == "combined"
            and r["sv_class"] == "simple_INS"
            and r["unique_allele_keys"] != r["allele_records"]
        ):
            raise ValueError(f"{c}: duplicated canonical insertion keys; length-only summation is invalid")
    signature = dict(
        schema=VERSION,
        location_policy="full_containment_on_carrying_haplotype",
        vcf=identity(path),
        sha=sha,
        stats=artifacts[stats.name],
        tracts=tract_sha,
        cohort=cohort_sha,
    )
    cache = out / f"{c}.json"
    if cache.exists():
        old = json.loads(cache.read_text())
        if old["inputs"] == signature and old["checksum"] == hash_value(old["rows"]):
            return old["rows"]
    rows = {}
    for scope in SCOPES:
        saved = saved_table(panel, c, scope, sha, tract_sha, cohort_sha)
        if saved:
            rows[scope] = from_table(saved, scope, c)
    missing = [s for s in SCOPES if s not in rows]
    if missing:
        print(f"{c}: scanning unified VCF for {', '.join(missing)}", flush=True)
        rows.update(scan_missing(path, c, ashg, cohort, sha, missing))
    else:
        print(f"{c}: used both saved allele tables", flush=True)
    json_write(cache, dict(inputs=signature, rows=rows, checksum=hash_value(rows)))
    return rows


def historical(folder, chroms):
    events = folder / "unique_sv_events.tsv"
    stats = folder / "per_chromosome.tsv"
    cert = json.loads((folder / "complete.json").read_text())["outputs"]
    for path in (events, stats):
        if digest(path) != cert[path.name]:
            raise ValueError(f"Historical checksum mismatch: {path}")
    with stats.open() as f:
        expected = {r["chrom"]: r for r in csv.DictReader(f, delimiter="\t")}
    if not set(chroms) <= set(expected):
        raise ValueError(f"Missing historical chromosomes: {sorted(set(chroms) - set(expected))}")
    groups = {c: Burden() for c in expected}
    with events.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            kind = {"pure_literal_INS": "simple_INS", "pure_literal_DEL": "simple_DEL"}.get(r["category"])
            if kind:
                size = int(r["sv_length_bp"])
                groups[r["chrom"]].add(
                    "long" if size > CUT else "short",
                    kind,
                    int(r["breakpoint_start"]),
                    int(r["breakpoint_end"]),
                    size,
                )
    result = {c: b.result() for c, b in groups.items()}
    for c, exp in expected.items():
        for metric, col in zip(
            METRICS[:2], ("pure_insertion_allele_length_sum_bp", "exact_deleted_reference_bp")
        ):
            if result[c][metric]["combined_bp"] != int(exp[col]):
                raise ValueError(f"{c}: reconstructed historical {metric} differs from saved statistic")
    return result


def summed(chunks, metric):
    acc = Counter()
    for chunk in chunks:
        acc.update(chunk[metric])
    return dict(acc)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, default=Path.home() / "unified_popped_lenient_p70")
    parser.add_argument("--ashg", type=Path, default=Path.home() / "ashg_revised")
    parser.add_argument("--historical", type=Path)
    parser.add_argument("--jobs", type=int, choices=range(1, 33), default=4)
    args = parser.parse_args()
    os.umask(0o077)
    out = args.panel / "long_tier_bp_audit"
    out.mkdir(exist_ok=True)
    chroms = AUTOSOMES
    with (out / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        hist = args.historical or args.ashg / "25_sv_segment_manhattan/sv_basepair_burden"
        manifest = args.ashg / "00_inputs/cohort.tsv"
        cohort_sha = digest(manifest)
        if (
            cohort_sha
            != json.loads((manifest.parent / "complete.json").read_text())["outputs"][manifest.name]
        ):
            raise ValueError("Cohort checksum mismatch")
        cohort = read_cohort(manifest)
        tasks = [(args.panel, args.ashg, out, c, cohort, cohort_sha) for c in chroms]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(chromosome, tasks))
        curr = {s: {m: summed([r[s] for r in results], m) for m in METRICS} for s in SCOPES}
        total = [dict(scope=s, metric=m, **v) for s, stats in curr.items() for m, v in stats.items()]
        write_tsv(out / "current_tiers.tsv", total)
        print((out / "current_tiers.tsv").read_text(), flush=True)
        if (hist / "unique_sv_events.tsv").exists() or args.historical:
            old = historical(hist, chroms)
            historical_cohort = json.loads((hist / "complete.json").read_text())["contract"][
                "cohort_sha256"
            ]
            same_cohort = historical_cohort == cohort_sha
            print(f"Historical and current tract cohort manifests match: {same_cohort}")
            comparison = []
            counts = []
            for m in METRICS[:2]:
                past = summed([old[c] for c in chroms], m)
                now = curr["at_least_once"][m]
                previous = past["short_alleles"] + past["long_alleles"]
                current = now["short_alleles"] + now["long_alleles"]
                counts.append(dict(sv_type=m.split("_")[1], historical=previous,
                                   current_popped=now["short_alleles"], current_lenient=now["long_alleles"],
                                   current_combined=current, change=current-previous))
                comparison.append(
                    dict(
                        metric=m,
                        same_tract_cohort_manifest=same_cohort,
                        historical_all_chrom_bp=summed(old.values(), m)["combined_bp"],
                        historical_chr1_22_bp=past["combined_bp"],
                        historical_gt10k_alleles=past["long_alleles"],
                        historical_le10k_bp=past["short_bp"],
                        historical_gt10k_increment_bp=past["incremental_long_bp"],
                        current_popped_bp=now["short_bp"],
                        current_lenient_increment_bp=now["incremental_long_bp"],
                        current_combined_bp=now["combined_bp"],
                        current_minus_historical_bp=now["combined_bp"] - past["combined_bp"],
                        popped_minus_historical_total_bp=now["short_bp"] - past["combined_bp"],
                        change_in_short_bp=now["short_bp"] - past["short_bp"],
                        change_in_long_increment_bp=now["incremental_long_bp"]
                        - past["incremental_long_bp"],
                    )
                )
            counts.append(dict(sv_type="INS+DEL", **{
                k:sum(row[k] for row in counts) for k in counts[0] if k != "sv_type"}))
            write_tsv(out / "historical_simple_allele_counts.tsv", counts)
            print((out / "historical_simple_allele_counts.tsv").read_text())
            write_tsv(out / "historical_comparison.tsv", comparison)
            print((out / "historical_comparison.tsv").read_text())
            for row in comparison:
                print(
                    f"{row['metric']}: removing the lenient tier removes "
                    f"{row['current_lenient_increment_bp']:,} bp. The popped tier alone differs "
                    f"from the original chr1-22 total by {row['popped_minus_historical_total_bp']:+,} bp."
                )
        else:
            (out / "historical_simple_allele_counts.tsv").unlink(missing_ok=True)
            (out / "historical_comparison.tsv").unlink(missing_ok=True)
            print(f"Historical event file unavailable in {hist}; current tier contributions are complete.")
        json_write(
            out / "parameters.json",
            dict(
                panel=str(args.panel),
                ashg=str(args.ashg),
                historical=str(hist),
                chromosomes=chroms,
                jobs=args.jobs,
                script_sha256=digest(__file__),
                schema=VERSION,
            ),
        )
        print(f"Results: {out}")


if __name__ == "__main__":
    main()
