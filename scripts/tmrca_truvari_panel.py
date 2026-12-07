"""Build chromosome AF tables from the completed popped + >10 kb Truvari panel."""

import csv
import gzip
import hashlib
import json
import logging
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from build_unified_sv_panel import info_dict, profile
from gamma_smc_aou.workbench import read_sample_list
from introgressed_sv_burden import sample_header, sv_lines
from median_sv_per_person import genotype_counts


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def frequency_shard(task):
    panel, cache, chrom, groups = task
    name = f"chr{chrom}"
    folder = panel / name
    vcf = folder / f"{name}.unified.vcf.gz"
    artifacts = json.loads((folder / "done.json").read_text())["artifacts"]
    stats = folder / "stats.json"
    if sha(stats) != artifacts[stats.name]:
        raise ValueError(f"{stats}: checksum mismatch")
    stamp = vcf.stat()
    signature = {"schema": 1, "vcf": str(vcf), "sha256": artifacts[vcf.name],
                 "size_bytes": stamp.st_size, "mtime_ns": stamp.st_mtime_ns,
                 "stats_sha256": artifacts[stats.name], "population_samples": {}}
    for pop, (path, expected_sha) in groups.items():
        if sha(path) != expected_sha:
            raise ValueError(f"{name} {pop}: sample list checksum mismatch")
        signature["population_samples"][pop] = expected_sha
    target = cache / f"{name}.sv_af.tsv.gz"
    receipt = cache / f"{name}.json"
    try:
        saved = json.loads(receipt.read_text())
    except (FileNotFoundError, ValueError):
        saved = {}
    cached = dict(saved.get("inputs", {}))
    samples = cached.get("population_samples", {})
    if all(samples.get(pop) == h for pop, h in signature["population_samples"].items()):
        cached["population_samples"] = signature["population_samples"]
    if cached == signature and target.is_file() and sha(target) == saved["output_sha256"]:
        logging.info("%s: verified cached unified-panel AF", name)
        return target, saved["output_sha256"]
    sample_names = sample_header(vcf)
    indices = {s: i for i, s in enumerate(sample_names)}
    selectors, sample_counts = {}, {}
    for pop, (path, _) in groups.items():
        wanted = read_sample_list(path)
        selectors[pop] = np.asarray([indices[s] for s in wanted if s in indices], dtype=np.int64)
        sample_counts[pop] = {"requested": len(wanted), "matched": len(selectors[pop])}
        if not len(selectors[pop]):
            raise ValueError(f"{name}: no {pop} Gamma-SMC samples match the unified VCF")
    logging.info("%s: scanning %s, matched population samples=%s", name, vcf, sample_counts)
    expected = {r["source"]: r for r in json.loads(stats.read_text())["rows"]
                if r["source"] in ("popped", "lenient") and r["sv_class"] == "ALL"}
    totals = {tier: [0, 0, 0] for tier in expected}
    with tempfile.TemporaryDirectory(dir=cache) as directory:
        tmp = Path(directory)
        with gzip.open(tmp / target.name, "wt", compresslevel=3, newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(["chrom", "start", "end", "panel_key", *["af_"+p.lower() for p in groups]])
            for line in sv_lines(vcf, name, artifacts[vcf.name]):
                fields = line.split(b"\t", 8)
                tags = info_dict(fields[7].decode())
                key = tags["UP_KEY"]
                tier = {"P": "popped", "L": "lenient"}[key.partition(".")[0]]
                if fields[0].decode() != name:
                    raise ValueError(f"{vcf}: unexpected contig")
                pos = int(fields[1])
                _, _, span, _, allele = profile(pos, fields[3].decode(), fields[4].decode(),
                                                tags, already_sv=True)
                start, end = span or (allele[0], allele[0]+1)
                fmt, tail = fields[8].split(b"\t", 1)
                ac, an = genotype_counts(fmt, tail, len(indices))
                counts = totals[tier]
                counts[0] += 1
                counts[1] += int(ac.sum())
                counts[2] += int(an.sum())
                frequencies = []
                for selected in selectors.values():
                    called = int(an[selected].sum())
                    frequencies.append(int(ac[selected].sum()) / called if called else "NA")
                writer.writerow([name, start, end, key, *frequencies])
        for tier, counts in totals.items():
            if counts != [expected[tier][k] for k in ("allele_records", "AC_sum", "AN_sum")]:
                raise ValueError(f"{vcf}: {tier} allele count, AC or AN disagrees with panel")
        checksum = sha(tmp / target.name)
        (tmp / receipt.name).write_text(json.dumps({"inputs": signature, "output_sha256": checksum,
            "sample_counts": sample_counts, "tier_counts": totals}, indent=2))
        (tmp / target.name).replace(target)
        (tmp / receipt.name).replace(receipt)
    return target, checksum


def panel_shards(pops, args, sync):
    panel = args.sv_panel.expanduser().resolve()
    chroms = args.chromosomes
    for chrom in chroms:
        if not (panel / f"chr{chrom}" / "done.json").is_file():
            raise FileNotFoundError(f"Missing completed unified panel: {panel}/chr{chrom}/done.json")
    cache = args.output / "unified_sv_af"
    cache.mkdir(exist_ok=True)
    groups = {c: {} for c in chroms}
    for pop in pops:
        dest = args.output / pop
        markers = json.loads((dest / "plot_manifest.json").read_text())["inputs"]["chromosomes"]
        source = f"{args.source}/{pop}/chromosomes"
        folder = Path(source)
        if source.startswith("gs://"):
            folder = dest / "inputs"
            sync(source, folder, r"chr[0-9]+\.samples\.txt", args.project_args)
        for chrom in chroms:
            groups[chrom][pop] = (folder / f"chr{chrom}.samples.txt",
                                  markers[str(chrom)]["sample_selection"]["sha256"])
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        return list(pool.map(frequency_shard, [(panel, cache, c, groups[c]) for c in chroms]))
