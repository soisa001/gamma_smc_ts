"""Render full-range and mask-filtered comparisons from completed Workbench tables."""
import hashlib
import json
import logging
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import POPS, digest, plot, plot_lock
from tmrca_sv_frequency import AF_PLOT_LAYOUT, annotate_chromosome, heatmap, manhattan, mpl, read_sv_table
import tmrca_sv_pli as pli_plots
from tmrca_sv_pli import pli_heatmap
import tmrca_sv_candidates as candidates

HARDMASK = "gs://rw-migration-aou-rw-fa99430f/hardmask.hg38.v4.over99.bed"
GIAB = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/"
        "v3.6/GRCh38@all/LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz")
GIAB_MD5 = "05a302a437da3f3514106d3eedd62696"
VIEWS = {
    "plot_manifest.json": ("tmrca_4500.tsv.gz", (plot,), ("tmrca_4500", "tmrca_4500_ymax5pct")),
    "sv_plot_manifest.json": ("tmrca_4500_by_sv_af.tsv.gz", (manhattan, heatmap),
                              ("tmrca_4500_by_sv_af", "tmrca_4500_by_sv_af_ymax5pct", "sv_af_vs_tmrca_4500")),
    "sv_pli_manifest.json": ("genic_sv_pli.tsv.gz", (pli_heatmap,), ("sv_pli_vs_tmrca_4500",)),
}


def valid_outputs(dest, hashes, names):
    return all((dest / n).is_file() and digest(dest / n) == hashes.get(n) for n in names)


def refresh_af_style(dest, grid, label, inputs, saved, **manhattan_options):
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        manhattan(grid, label, tmp, **manhattan_options)
        heatmap(grid, label, tmp)
        names = [f"{stem}.{ext}" for stem in VIEWS["sv_plot_manifest.json"][2] for ext in ("png", "pdf")]
        saved["inputs"] = inputs
        saved["outputs"].update({n: digest(tmp/n) for n in names})
        (tmp/"manifest.json").write_text(json.dumps(saved, indent=2))
        for name in [*names, "manifest.json"]:
            (tmp/name).replace(dest/name)
    logging.info("%s: updated SV AF figures in %s", label, dest)


def refresh_views(dest, pop, manifest_name):
    manifest = dest / manifest_name
    saved = json.loads(manifest.read_text())
    table, renderers, stems = VIEWS[manifest_name]
    if digest(dest / table) != saved["outputs"][table]:
        raise ValueError(f"{dest / table}: cached table checksum mismatch")
    names = [f"{stem}.{ext}" for stem in stems for ext in ("png", "pdf")]
    layout = {"sv_pli_manifest.json": 2, "sv_plot_manifest.json": AF_PLOT_LAYOUT, "plot_manifest.json": 3}[manifest_name]
    if saved.get("plot_layout") == layout and valid_outputs(dest, saved["outputs"], names):
        return saved
    if manifest_name == "sv_pli_manifest.json":
        cols = ["sv_pli", "frac_recent_4500"]
    else:
        cols = ["chromosome", "position_0based", "frac_recent_4500"]
        if manifest_name == "sv_plot_manifest.json":
            cols.append("max_sv_af")
    frame = pd.read_csv(dest / table, sep="\t", usecols=cols)
    with tempfile.TemporaryDirectory(dir=dest) as folder:
        tmp = Path(folder)
        for render in renderers:
            render(frame, pop, tmp)
        saved["outputs"].update({n: digest(tmp / n) for n in names})
        saved["plot_layout"] = layout
        if manifest_name == "sv_plot_manifest.json":
            for key in ("zoom_xmax", "x_bin_width", "y_bin_width"):
                saved["inputs"].pop(key, None)
        (tmp / manifest_name).write_text(json.dumps(saved, indent=2))
        for name in [*names, manifest_name]:
            (tmp / name).replace(dest / name)
    return saved


def mask_files(args):
    base = args.output.parent if args.output.name == "partial_plots" else args.output
    folder = base / "sv_masks"
    folder.mkdir(exist_ok=True)
    hard = args.hardmask_bed
    if hard is None:
        from replay_tmrca_4500 import cloud_object
        fingerprint = subprocess.check_output(["gcloud", "storage", "objects", "describe", HARDMASK,
            "--format=value(generation,size,crc32c_hash)", *args.project_args], text=True).strip()
        staged = folder / HARDMASK.split("/")[-1]
        if not staged.is_file():
            first = next(base.glob("*_decode_4500/manifests/*/chr1.complete.json"), None)
            if first:
                spec = json.loads(first.read_text())["contract"].get("mask") or {}
                if spec.get("uri") == HARDMASK and spec.get("source_local_path"):
                    staged = Path(spec["source_local_path"])
        hard = cloud_object({"uri": HARDMASK, "cloud_fingerprint": fingerprint,
                             "local_path": str(staged)}, folder, args.project_args)
    repeats = args.giab_repeat_bed
    if repeats is None:
        repeats = folder / GIAB.split("/")[-1]
        def verified(path):
            if not path.is_file():
                return False
            with path.open("rb") as f:
                return hashlib.file_digest(f, "md5").hexdigest() == GIAB_MD5
        if not verified(repeats):
            with tempfile.TemporaryDirectory(dir=folder) as directory:
                path = Path(directory) / repeats.name
                subprocess.run(["curl", "-fsSL", "--retry", "3", GIAB, "-o", str(path)], check=True)
                if not verified(path):
                    raise ValueError(f"{GIAB}: checksum mismatch")
                path.replace(repeats)
    logging.info("SV exclusion tracks: hardmask=%s, GIAB repeats=%s", hard, repeats)
    return hard.expanduser().resolve(), repeats.expanduser().resolve()


def mask_index(paths):
    # Counts of starts before END minus ends at/before START give the overlap
    # count even for unsorted, nested or duplicated half-open BED intervals.
    parts = defaultdict(list)
    for path in paths:
        autosomal = False
        for frame in pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 1, 2],
                                 names=["chrom", "start", "end"], dtype={"chrom": str},
                                 chunksize=500_000):
            chrom = frame.chrom.str.removeprefix("chr")
            frame = frame.loc[chrom.isin([str(n) for n in range(1, 23)])]
            if frame.empty:
                continue
            autosomal = True
            if (not all(pd.api.types.is_integer_dtype(frame[c]) for c in ("start", "end"))
                    or (frame.start < 0).any() or (frame.end <= frame.start).any()):
                raise ValueError(f"{path}: invalid BED interval")
            for c, group in frame.groupby(chrom.loc[frame.index]):
                parts[int(c)].append(group[["start", "end"]].to_numpy())
        if not autosomal:
            raise ValueError(f"{path}: no autosomal BED intervals")
    index = {}
    for c in list(parts):
        intervals = np.concatenate(parts.pop(c))
        index[c] = (np.sort(intervals[:, 0]), np.sort(intervals[:, 1]))
    return index


def outside_mask(alleles, chrom, index):
    if chrom not in index:
        return np.ones(len(alleles), dtype=bool)
    starts, ends = index[chrom]
    return starts.searchsorted(alleles.end) == ends.searchsorted(alleles.start, side="right")


def filtered_plots(root, jobs, tracks, get_index, threads):
    pending = {}
    work = defaultdict(list)
    for pop, (af, pli) in jobs.items():
        dest = root / pop
        output = dest / "mask_filtered"
        output.mkdir(exist_ok=True)
        inputs = {"schema": 1, "plot_layout": AF_PLOT_LAYOUT, "tracks": tracks, "exclude": "any BED overlap with cached SV span",
                  "sv_run": af["inputs"], "genic_sv_pli_sha256": pli["outputs"]["genic_sv_pli.tsv.gz"],
                  "x_bin_width": .02, "tmrca_bin_width": .0025, "tmrca_zoom": .05, "manhattan_ymax": 1}
        manifest = output / "manifest.json"
        names = ["tmrca_4500_by_sv_af.tsv.gz", *[f"{stem}.{ext}" for stem in
                 ("tmrca_4500_by_sv_af", "tmrca_4500_by_sv_af_ymax5pct", "sv_af_vs_tmrca_4500", "sv_pli_vs_tmrca_4500") for ext in ("png", "pdf")]]
        if "panel_source" in af["inputs"]:
            inputs["candidates"] = {"top_n": 100, "population_af": ">0", "gene_score": "gene pLI",
                                    "regions": "rank to 100 disjoint loci; merge overlapping or touching members",
                                    "ties": "chromosome, start, gene ID", "reference_sha256": pli["inputs"]["reference_sha256"]}
            names.extend(candidates.FILES)
        if manifest.is_file():
            try:
                old = json.loads(manifest.read_text())
            except ValueError:
                old = {}
            previous = old.get("inputs", {})
            if (previous.get("plot_layout") in (3, AF_PLOT_LAYOUT) and
                    {**previous, "plot_layout": AF_PLOT_LAYOUT} == inputs and valid_outputs(output, old.get("outputs", {}), names)):
                if previous["plot_layout"] != AF_PLOT_LAYOUT:
                    refresh_af_style(output, pd.read_csv(output/names[0], sep="\t"), f"{pop} (mask-filtered SVs)", inputs, old)
                else:
                    logging.info("%s: verified cached filtered plots in %s", pop, output)
                continue
        grid = pd.read_csv(dest / "tmrca_4500.tsv.gz", sep="\t")
        shards = {Path(p).name: (Path(p), h) for p, h in af["inputs"]["sv_shards"].items()}
        for chrom, group in grid.groupby("chromosome"):
            shard, expected = shards[f"chr{chrom}.sv_af.tsv.gz"]
            if not shard.is_file() and "panel_source" not in af["inputs"]:
                shard = root / "unified_sv_af" / shard.name
            work[shard, expected, chrom].append((pop, group))
        pending[pop] = inputs, names
    if not pending:
        return
    index = get_index()

    def annotate(item):
        (path, expected, chrom), groups = item
        if digest(path) != expected:
            raise ValueError(f"{path}: AF shard checksum mismatch")
        alleles = read_sv_table(path, [p for p, _ in groups])
        if not alleles.chrom.eq(chrom).all():
            raise ValueError(f"{path}: unexpected chromosome")
        kept = alleles.loc[outside_mask(alleles, chrom, index)]
        logging.info("%s: retained %d/%d SVs for %s", path, len(kept), len(alleles), [p for p, _ in groups])
        results = []
        for pop, grid in groups:
            column = "af_" + pop.lower()
            distinct = "candidates" in pending[pop][0]
            observed = kept.loc[kept[column] > 0] if distinct else kept
            frame = annotate_chromosome(grid, observed, column, chromosome_present=True)
            hits = candidates.window_hits(frame, observed, pop, distinct=True) if distinct else None
            results.append((pop, frame, hits))
        return results

    annotated, window_results = defaultdict(list), defaultdict(list)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for result in pool.map(annotate, work.items()):
            for pop, frame, hits in result:
                annotated[pop].append(frame)
                if hits is not None:
                    window_results[pop].append(hits)
    genes = None
    for pop, (inputs, names) in pending.items():
        dest = root / pop
        output = dest / "mask_filtered"
        grid = pd.concat(annotated.pop(pop)).sort_values(["chromosome", "position_0based"])
        cols = {"chrom", "start", "end", "sv_pli", "frac_recent_4500"}
        if "candidates" in inputs:
            cols.update([*candidates.SV_COLUMNS, "gene_ids", "gene_symbols", "tmrca_valid_bp"])
        genic = pd.read_csv(dest / "genic_sv_pli.tsv.gz", sep="\t", usecols=list(cols),
                            dtype={"vcf_id": "string"})
        keep = np.zeros(len(genic), dtype=bool)
        for chrom, group in genic.groupby("chrom"):
            keep[group.index] = outside_mask(group, chrom, index)
        with tempfile.TemporaryDirectory(dir=output) as folder:
            tmp = Path(folder)
            grid.to_csv(tmp / names[0], sep="\t", index=False, na_rep="NA")
            label = f"{pop} (mask-filtered SVs)"
            manhattan(grid, label, tmp)
            heatmap(grid, label, tmp)
            pli_heatmap(genic.loc[keep], label, tmp)
            if "candidates" in inputs:
                if genes is None:
                    genes = pd.read_csv(pli_plots.REFERENCE, sep="\t", comment="#", keep_default_na=False,
                                        na_values={"pLI": ["NA"]})
                candidates.write_candidates(tmp, pop, genic.loc[keep], genes, window_results.pop(pop), distinct=True)
            (tmp / "manifest.json").write_text(json.dumps({
                "inputs": inputs, "threads": threads, "genic_svs": len(genic),
                "retained_genic_svs": int(keep.sum()), "window_counts": grid.sv_status.value_counts().to_dict(),
                "outputs": {n: digest(tmp / n) for n in names}}, indent=2))
            for name in [*names, "manifest.json"]:
                (tmp / name).replace(output / name)
        logging.info("%s: wrote filtered figures to %s", pop, output)


def comparison_plots(args, roots):
    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})

    @cache
    def paths():
        return mask_files(args)

    @cache
    def tracks():
        return [{"path": str(p), "source": source, "sha256": digest(p)} for p, source in
                zip(paths(), (str(args.hardmask_bed or HARDMASK), str(args.giab_repeat_bed or GIAB)))]

    @cache
    def index():
        return mask_index(paths())

    reference_hash = digest(pli_plots.REFERENCE)
    found = False
    completed_merged = set()
    for root in roots:
        pops = [p for p in args.populations or POPS if p not in completed_merged and (root / p / "sv_plot_manifest.json").is_file()]
        if not pops:
            continue
        found = True
        with plot_lock(root):
            af_runs = {}
            need_pli = []
            for pop in pops:
                dest = root / pop
                if getattr(args, "popped_panel", False):
                    recorded = json.loads((dest / "plot_manifest.json").read_text())["inputs"]
                    if "popped_inputs" not in recorded:
                        raise ValueError(f"{dest}: cached decodes do not use the original popped panel")
                if getattr(args, "merged_panel", False):
                    recorded = json.loads((dest / "plot_manifest.json").read_text())["inputs"]
                    if "unified_inputs" not in recorded:
                        raise ValueError(f"{dest}: expected a merged Truvari decode cache")
                tmrca = refresh_views(dest, pop, "plot_manifest.json")
                af = refresh_views(dest, pop, "sv_plot_manifest.json")
                if af["inputs"]["tmrca_sha256"] != tmrca["outputs"]["tmrca_4500.tsv.gz"]:
                    raise ValueError(f"{dest}: AF and TMRCA caches differ; refresh the population snapshot")
                pli_path = dest / "sv_pli_manifest.json"
                previous = json.loads(pli_path.read_text())["inputs"] if pli_path.is_file() else {}
                af_runs[pop] = af
                if (previous.get("reference_sha256") != reference_hash or
                        previous.get("sv_shards") != af["inputs"]["sv_shards"] or
                        previous.get("tmrca_sha256") != af["inputs"]["tmrca_sha256"]):
                    need_pli.append(pop)
            if need_pli:
                pli_plots.write_pli(root, need_pli, args.threads, digest)
            jobs = {p: (af_runs[p], refresh_views(root / p, p, "sv_pli_manifest.json")) for p in pops}
            if getattr(args, "merged_panel", False):
                from tmrca_merged_views import merged_views
                from tmrca_region_plots import regional_plots
                for pop, (af, pli) in jobs.items():
                    merged_views(root, pop, af, pli, tracks(), index, args)
                    regional_plots(root/pop, pop)
                    completed_merged.add(pop)
            else:
                filtered_plots(root, jobs, tracks(), index, args.threads)
                if getattr(args, "popped_panel", False):
                    from tmrca_merged_views import merged_views
                    from tmrca_region_plots import regional_plots
                    for pop, (af, pli) in jobs.items():
                        merged_views(root, pop, af, pli, tracks(), index, args, modes=("no_mask",))
                        regional_plots(root/pop, pop, source=root/pop/"mask_filtered")
    if not found:
        raise FileNotFoundError("No completed population SV plots found. Use --plot-completed to build a snapshot.")
