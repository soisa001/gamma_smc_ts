"""Plot the 4,500-year hard-call fraction from saved Workbench decodes."""

import argparse
import hashlib
import json
import logging
import os
import shutil
import subprocess
import tempfile
from collections import defaultdict
from contextlib import contextmanager, nullcontext
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

os.environ["MPLBACKEND"] = "Agg"
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from gamma_smc_aou import bitmatrix

TARGET = 10_000
STEP = 10_000
YEARS = 4_500
SEED = 1729
CHROMS = range(1, 23)
POPS = ("AFR", "AMR", "EAS", "EUR", "MID", "SAS")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def sync(source, dest, pattern, project_args):
    dest.mkdir(parents=True, exist_ok=True)
    command = ["gcloud", "storage", "rsync", source, str(dest), "--checksums-only",
               "--exclude", f"^(?!(?:{pattern})$).*", *project_args]
    logging.info("Staging %s", command)
    subprocess.run(command, check=True)


def check_record(record, pop, chrom):
    contract = record["contract"]
    decoder = contract["decoder"]
    size = record["pairs_manifest"]["n_pairs"]
    thresholds = decoder.get("threshold_years_all", [decoder["threshold_years"]])
    if contract["population"] != pop or contract["chromosome"] != chrom:
        raise ValueError(f"{pop} chr{chrom}: wrong completion record")
    if YEARS not in thresholds or decoder["recent_call"] != "mean":
        raise ValueError(f"{pop} chr{chrom}: saved thresholds={thresholds}, "
                         f"call={decoder['recent_call']}. Decode with --threshold-years "
                         "4500 --recent-call mean to obtain the requested calls.")
    if (decoder["pair_selection"] != "random_haplotype_pairs"
            or size != decoder["n_random_pairs"] or size < TARGET):
        raise ValueError(f"{pop} chr{chrom}: need at least {TARGET} random haplotype "
                         f"pairs, found {size} with mode {decoder['pair_selection']}")
    if decoder["stride_bp"] <= 0 or STEP % decoder["stride_bp"]:
        raise ValueError(f"{pop} chr{chrom}: saved stride cannot supply the 10-kb grid")
    return size


def chromosome_table(directory, record, chrom):
    stem = directory / f"chr{chrom}"
    path = stem.with_suffix(".gamma_smc.tsv")
    if digest(path) != record["summary"]["sha256"]:
        raise ValueError(f"{path}: checksum differs from completion record")
    cols = ["position_0based", "position_1based", "n_pairs", "n_recent_4500", "frac_recent_4500"]
    frame = pd.read_csv(path, sep="\t", usecols=cols)
    pos = frame.position_0based.to_numpy()
    stride = record["contract"]["decoder"]["stride_bp"]
    size = record["pairs_manifest"]["n_pairs"]
    valid = frame.n_pairs.to_numpy()
    recent = frame.n_recent_4500.to_numpy()
    if (len(pos) != record["summary"]["n_output_positions"] or not len(pos)
            or not np.array_equal(pos, np.arange(len(pos)) * stride)
            or not np.array_equal(pos + 1, frame.position_1based)
            or not np.issubdtype(valid.dtype, np.integer)
            or not np.issubdtype(recent.dtype, np.integer)
            or np.any((recent < 0) | (recent > valid) | (valid > size))):
        raise ValueError(f"{path}: invalid grid or pair counts")
    frac = recent / np.where(valid > 0, valid, np.nan)
    if not np.allclose(frac, frame.frac_recent_4500, equal_nan=True, rtol=1e-7, atol=1e-12):
        raise ValueError(f"{path}: count/fraction mismatch")
    if size > TARGET:
        bits = stem.with_suffix(".recent.bits")
        hashes = record["bitmatrix"]
        if (digest(bits) != hashes["sha256"]
                or digest(bitmatrix.meta_path(bits)) != hashes["metadata_sha256"]):
            raise ValueError(f"{bits}: data or metadata checksum mismatch")
        meta = bitmatrix.read_meta(bits)
        if (meta["n_pairs"] != size or meta["recent_call"] != "mean"
                or not np.array_equal(bitmatrix.output_positions(meta), pos)):
            raise ValueError(f"{bits}: inconsistent with summary")
        # A fixed draw of distinct manifest rows across all positions of this chromosome.
        chosen = np.random.default_rng(SEED).choice(size, TARGET, replace=False)
        counts = bitmatrix.position_counts(bits, meta, chosen)
        recent = counts[meta["thresholds_years"].index(YEARS)]
        # A zero bit can also mean invalid. Partial population denominators do
        # not identify which selected pairs were valid at that position.
        valid = np.where(valid == size, TARGET, np.where(valid == 0, 0, np.nan))
        frac = recent / np.where(valid > 0, valid, np.nan)
    table = pd.DataFrame(dict(chromosome=chrom, position_0based=pos, position_1based=pos+1,
                              n_pairs_selected=TARGET, n_pairs_valid=pd.array(valid, dtype="Int64"),
                              n_recent_4500=recent, frac_recent_4500=frac))
    return table.loc[pos % STEP == 0]


def plot(table, pop, dest, *, ymax=None):
    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(11, 6), layout="constrained")
    offset, ticks, labels = 0, [], []
    for chrom, group in table.groupby("chromosome", sort=True):
        pos = group.position_0based.to_numpy()
        ax.scatter((offset + pos) / 1e6, group.frac_recent_4500, s=1.4, linewidths=0,
                   color=("#205681" if chrom % 2 else "#69a7a1"), rasterized=False)
        ticks.append((offset + pos[-1] / 2) / 1e6)
        labels.append(str(chrom))
        offset += pos[-1] + STEP
    ax.set_xticks(ticks, labels, rotation=90, fontsize=12)
    ax.set(xlabel="Chromosome", ylabel="Fraction of valid pairs")
    fig.suptitle(f"{pop}   |   Pairwise TMRCA < 4,500 years")
    ax.set_xlim(-offset * .005 / 1e6, offset * 1.005 / 1e6)
    ax.spines[["right", "top"]].set_visible(False)
    from tmrca_sv_frequency import save_manhattan
    save_manhattan(fig, ax, table.frac_recent_4500, dest, "tmrca_4500", ymax)


def replot_cached_population(task):
    dest, pop = task
    from tmrca_sv_frequency import manhattan

    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})
    count = 0
    tmrca_sha = None
    for stem, receipt, render in (("tmrca_4500", "plot_manifest.json", plot),
                                  ("tmrca_4500_by_sv_af", "sv_plot_manifest.json", manhattan)):
        path = dest / f"{stem}.tsv.gz"
        if not path.is_file() or not (dest / receipt).is_file():
            continue
        saved = json.loads((dest / receipt).read_text())
        expected = saved["outputs"][path.name]
        if render is plot:
            tmrca_sha = expected
        elif tmrca_sha and saved["inputs"]["tmrca_sha256"] != tmrca_sha:
            logging.warning("Skipping older SV annotation for %s in %s", pop, dest)
            continue
        columns = ["chromosome", "position_0based", "frac_recent_4500"]
        if render is manhattan:
            columns.append("max_sv_af")
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                raise ValueError(f"{path}: checksum differs from {receipt}")
            handle.seek(0)
            table = pd.read_csv(handle, sep="\t", compression="gzip", usecols=columns)
        with tempfile.TemporaryDirectory(dir=dest) as directory:
            tmp = Path(directory)
            render(table, pop, tmp, ymax=.05)
            for ext in ("png", "pdf"):
                (tmp / f"{stem}.{ext}").replace(dest / f"{stem}_ymax5pct.{ext}")
        logging.info("%s: rendered %s_ymax5pct from %s (%d chromosomes; %d windows above 5%%)",
                     pop, stem, path, table.chromosome.nunique(), table.frac_recent_4500.gt(.05).sum())
        count += 1
    return count


def replot_cached(args):
    # A snapshot may be available before the full autosomal run finishes.
    tasks = [(root / pop, pop) for root in (args.output, args.output / "partial_plots")
             for pop in args.populations or POPS if (root / pop).is_dir()]
    with ProcessPoolExecutor(max_workers=args.threads) as pool:
        count = sum(pool.map(replot_cached_population, tasks))
    if not count:
        raise FileNotFoundError(f"No completed population plot tables found under {args.output} or partial_plots")
    logging.info("Saved %d capped PNG/PDF pairs alongside their cached tables", count)


def population(pop, args):
    source = f"{args.source}/{pop}/chromosomes"
    dest = args.output / pop
    dest.mkdir(parents=True, exist_ok=True)
    cloud = source.startswith("gs://")
    stage = dest / "inputs" if cloud else Path(source)
    with tempfile.TemporaryDirectory(dir=dest) as temporary:
        tmp = Path(temporary)
        if cloud:
            sync(source, tmp, r"chr[0-9]+\.complete\.json", args.project_args)
        markers = tmp if cloud else stage
        records = {}
        large = []
        for chrom in args.chromosomes:
            suffix = "plot-input.json" if args.redecode_4500 else "complete.json"
            record = json.loads((markers / f"chr{chrom}.{suffix}").read_text())
            if check_record(record, pop, chrom) > TARGET:
                large.append(str(chrom))
            records[chrom] = record
        # Completion records bind the inputs, ordered pair and sample manifests,
        # decoder settings, and file digests. Only relevant content drives reuse.
        signature = {"schema": 1, "source": source, "seed": SEED, "pairs": TARGET,
                     "step_bp": STEP, "threshold_years": YEARS,
                     "chromosomes": {str(c): {k: r[k] for k in
                         ("sample_selection", "pairs_manifest", "summary", "bitmatrix")}
                         | {"decoder": r["contract"]["decoder"]} for c, r in records.items()}}
        if args.redecode_4500:
            signature["popped_inputs" if args.popped_panel else "unified_inputs"] = {
                str(c): r.get("popped_sv_input", r["contract"]["input"]) for c, r in records.items()}
            origins = {str(c): r["decode_origin"] for c, r in records.items() if "decode_origin" in r}
            if origins:
                signature["reused_decodes"] = origins
        manifest = dest / "plot_manifest.json"
        names = ("tmrca_4500.tsv.gz", "tmrca_4500.png", "tmrca_4500.pdf",
                 "tmrca_4500_ymax5pct.png", "tmrca_4500_ymax5pct.pdf")
        if manifest.is_file():
            try:
                old = json.loads(manifest.read_text())
            except ValueError:
                old = {}
            if (old.get("inputs") == signature and (dest / names[0]).is_file()
                    and digest(dest / names[0]) == old.get("outputs", {}).get(names[0])):
                from tmrca_cached_views import refresh_views
                refresh_views(dest, pop, manifest.name)
                logging.info("%s: verified cached table and figures", pop)
                return
        pattern = r"chr[0-9]+\.gamma_smc\.tsv"
        if large:
            pattern += rf"|chr(?:{'|'.join(large)})\.recent\.bits(?:\.meta)?"
        if cloud:
            sync(source, stage, pattern, args.project_args)
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            pieces = list(pool.map(lambda c: chromosome_table(stage, records[c], c), args.chromosomes))
        table = pd.concat(pieces, ignore_index=True)
        table.insert(0, "population", pop)
        if not table.frac_recent_4500.notna().any():
            raise ValueError(f"{pop}: no positions have a usable pair denominator")
        table.to_csv(tmp / names[0], sep="\t", index=False, na_rep="NA")
        plot(table, pop, tmp)
        hashes = {n: digest(tmp / n) for n in names}
        (tmp / manifest.name).write_text(json.dumps({"plot_layout": 3, "inputs": signature, "outputs": hashes,
            "threads": args.threads, "output_dir": str(dest.resolve()),
            "missing_fractions": int(table.frac_recent_4500.isna().sum())}, indent=2))
        for name in (*names, manifest.name):
            (tmp / name).replace(dest / name)
        logging.info("%s: wrote %s (%d positions, %d missing)", pop, dest, len(table),
                     table.frac_recent_4500.isna().sum())


def snapshot_chromosome(task):
    pop, chrom, receipt, args = task
    saved = json.loads(receipt.read_text())
    settings = saved["inputs"]
    expected = dict(mode="original_popped" if args.popped_panel else "unified_truvari", cutoff_years=YEARS, step_bp=STEP,
                    n_selected=TARGET, seed=SEED, source=args.source)
    if any(settings.get(k) != v for k, v in expected.items()):
        raise ValueError(f"{receipt}: replay settings differ from the requested run")
    stem = f"chr{chrom}"
    folder = args.output / "inputs" / pop / "chromosomes"
    folder.mkdir(parents=True, exist_ok=True)
    # The decoder replaces files individually and commits the receipt last.
    # Pin the exact inputs so the ongoing run can safely replace its own copies.
    with tempfile.TemporaryDirectory(dir=folder) as directory:
        tmp = Path(directory)
        for suffix in ("plot-input.json", "gamma_smc.tsv", "samples.txt"):
            name = f"{stem}.{suffix}"
            shutil.copyfile(receipt.parent / name, tmp / name)
            if digest(tmp / name) != saved["outputs"][name]:
                raise ValueError(f"{receipt.parent / name}: checksum differs from {receipt}")
        record = json.loads((tmp / f"{stem}.plot-input.json").read_text())
        if check_record(record, pop, chrom) != TARGET or record.get("popped_sv_input", record["contract"]["input"]) != settings["input"]:
            raise ValueError(f"{receipt}: inconsistent plot inputs")
        if args.sv_panel and not args.popped_panel:
            panel = args.sv_panel.expanduser().resolve() / stem
            vcf = f"{stem}.unified.vcf.gz"
            merged_hash = json.loads((panel / "done.json").read_text())["artifacts"][vcf]
            if merged_hash != settings["input"]["sha256"]:
                raise ValueError(f"{receipt}: decode and SV frequencies use different merged panels")
        for path in tmp.iterdir():
            path.replace(folder / path.name)


@contextmanager
def plot_lock(root, *, blocking=True):
    import fcntl
    with (root / ".plot.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX if blocking else fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def plot_completed(args, root):
    pops = args.populations or POPS
    coverage = defaultdict(list)
    by_populations = defaultdict(list)
    tasks = []
    for chrom in CHROMS:
        ready = []
        for pop in pops:
            receipt = root / pop / "chromosomes" / f"chr{chrom}.replay.json"
            if receipt.is_file():
                tasks.append((pop, chrom, receipt, args))
                coverage[pop].append(chrom)
                ready.append(pop)
        if ready:
            by_populations[tuple(ready)].append(chrom)
    if not tasks:
        raise ValueError(f"No completed 4,500-year replay receipts under {root} for {', '.join(pops)}")
    with plot_lock(args.output, blocking=False):
        logging.info("Partial plot inputs=%s panel=%s output=%s threads=%d coverage=%s",
                     root, args.sv_panel, args.output, args.threads, dict(coverage))
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            list(pool.map(snapshot_chromosome, tasks))
        args.source = str(args.output / "inputs")
        args.redecode_4500 = True  # read the replay's plot-input.json schema
        by_chromosomes = defaultdict(list)
        for pop, chroms in coverage.items():
            args.chromosomes = chroms
            population(pop, args)
            by_chromosomes[tuple(chroms)].append(pop)
        if args.popped_panel:
            from tmrca_popped_panel import write_popped_plots
            write_popped_plots(coverage, args, digest)
        elif args.sv_panel:
            from tmrca_sv_frequency import write_sv_plots
            from tmrca_sv_pli import write_pli
            from tmrca_truvari_panel import panel_shards
            shards = {}
            for group, chroms in by_populations.items():
                args.chromosomes = chroms
                shards.update(zip(chroms, panel_shards(group, args, sync), strict=True))
            for chroms, group in by_chromosomes.items():
                args.chromosomes = chroms
                write_sv_plots(group, args, digest, [shards[c] for c in chroms])
            write_pli(args.output, list(coverage), args.threads, digest)
        manifest = args.output / ("coverage_" + "_".join(pops) + ".tsv"
                                  if getattr(args, "merged_panel", False) and args.populations else "coverage.tsv")
        tmp = manifest.with_suffix(".tmp")
        tmp.write_text("population\tn_chromosomes\tchromosomes\n" + "".join(
            f"{p}\t{len(coverage[p])}\t{','.join(map(str, coverage[p]))}\n" for p in pops))
        tmp.replace(manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--billing-project", help="Optional explicit gcloud billing project override")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--populations", choices=POPS, nargs="+")
    parser.add_argument("--sv-panel", type=Path, help="Panel directory (original BCF cache with --popped-panel)")
    parser.add_argument("--reuse-merged-decodes", type=Path,
                        help="Merged results root containing compatible unified_decode_4500 chromosome receipts")
    panels = parser.add_mutually_exclusive_group()
    panels.add_argument("--merged-panel", action="store_true",
                        help="Generate merged-panel candidate tables from the cached analysis")
    panels.add_argument("--popped-panel", action="store_true",
                        help="Use original popped BCFs, with --sv-panel pointing to a local BCF cache")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stacked-peak-genes", action="store_true",
                      help="Report RefSeq genes at peaks above each stacked panel's saved 99th percentile")
    mode.add_argument("--sv-allele-heatmap", action="store_true",
                      help="Count each observed popped SV allele at the TMRCA stride containing its start")
    mode.add_argument("--stack-manhattans", action="store_true",
                      help="Stack six cached popped-panel populations at 5%% with and without SV colors")
    mode.add_argument("--sv-af-histogram", action="store_true",
                      help="Compare masked and unmasked SV allele and window AF distributions for the selected panel")
    mode.add_argument("--cluster-cutoff", type=float, metavar="FRACTION",
                      help="Report consecutive above-threshold strides and overlapping genes from cached TMRCA")
    parser.add_argument("--annotate-peaks", action="store_true",
                        help="Label cluster summits on the 5%% Manhattan plot and include the ranked gene key")
    mode.add_argument("--replot-sv", action="store_true",
                      help="Update full and mask-filtered SV plots from cached final and partial population tables")
    parser.add_argument("--mask-filtered", action="store_true", help="Also generate mask-filtered SV plots")
    parser.add_argument("--hardmask-bed", type=Path, help="Local GRCh38 exclusion BED, optionally gzip compressed")
    parser.add_argument("--giab-repeat-bed", type=Path, help="Local GIAB GRCh38 tandem repeat/homopolymer BED")
    mode.add_argument("--replot-5pct", action="store_true",
                      help="Draw 0-5%% Manhattan views from cached final and partial plot tables")
    mode.add_argument("--pli-only", action="store_true", help="Add gene pLI using completed local SV/TMRCA tables")
    mode.add_argument("--plot-completed", action="store_true",
                      help="Plot completed local replays by population under OUTPUT/partial_plots")
    parser.add_argument("--redecode-4500", action="store_true",
                        help="Decode the selected --sv-panel at 4,500 years using population manifests from --source")
    args = parser.parse_args()
    if args.sv_allele_heatmap and not args.popped_panel:
        parser.error("--sv-allele-heatmap requires --popped-panel")
    if (args.stack_manhattans or args.stacked_peak_genes) and (not args.popped_panel or (args.populations and set(args.populations) != set(POPS))):
        parser.error("Stacked Manhattan analyses use the original popped panel and all six named populations")
    if args.sv_af_histogram and not (args.merged_panel or args.popped_panel):
        parser.error("--sv-af-histogram requires --merged-panel or --popped-panel")
    if args.reuse_merged_decodes and not args.popped_panel:
        parser.error("--reuse-merged-decodes requires --popped-panel")
    if args.annotate_peaks and args.cluster_cutoff is None:
        parser.error("--annotate-peaks requires --cluster-cutoff")
    if args.popped_panel and not args.sv_panel:
        parser.error("--popped-panel requires --sv-panel with the local BCF cache directory")
    if args.popped_panel and args.cluster_cutoff is None and not (args.redecode_4500 or args.plot_completed or args.replot_sv or args.pli_only or args.replot_5pct or args.sv_af_histogram or args.stack_manhattans or args.stacked_peak_genes or args.sv_allele_heatmap):
        parser.error("Use --redecode-4500 to prepare popped decodes or select a cached plotting mode")
    cloud = args.source.startswith("gs://")
    args.project_args = ["--billing-project", args.billing_project] if args.billing_project else []
    if args.threads < 1:
        parser.error("Use at least one thread")
    args.source = args.source.rstrip("/")
    replay_root = args.output / ("popped_decode_4500" if args.popped_panel else "unified_decode_4500")
    if args.plot_completed:
        args.output = args.output / "partial_plots"
    args.output.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(args.output / "run.log"), logging.StreamHandler()])
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    if args.stacked_peak_genes:
        from tmrca_cluster_report import stacked_peak_genes
        stacked_peak_genes(args.output, args.threads)
        return
    if args.sv_allele_heatmap:
        from tmrca_allele_heatmap import run
        run(args.output, args.populations or POPS, args.threads)
        return
    if args.stack_manhattans:
        from tmrca_stacked import stack_manhattans
        stack_manhattans(args.output, args.threads)
        return
    if args.sv_af_histogram:
        from tmrca_af_histogram import run_histograms
        run_histograms(args)
        return
    if args.cluster_cutoff is not None:
        from tmrca_cluster_report import report_clusters
        report_clusters(args)
        return
    if args.replot_sv:
        from tmrca_cached_views import comparison_plots
        comparison_plots(args, [args.output, args.output / "partial_plots"])
        return
    if args.replot_5pct:
        replot_cached(args)
        return
    if args.plot_completed:
        plot_completed(args, replay_root)
        if args.mask_filtered and args.sv_panel:
            from tmrca_cached_views import comparison_plots
            comparison_plots(args, [args.output])
        return
    if args.pli_only:
        from tmrca_sv_pli import write_pli
        with plot_lock(args.output):
            write_pli(args.output, args.populations, args.threads, digest)
        return
    pops = args.populations
    if not pops and cloud:
        listing = subprocess.check_output(["gcloud", "storage", "ls", args.source + "/",
                                           *args.project_args], text=True)
        entries = set(listing.splitlines())
        pops = [p for p in POPS if f"{args.source}/{p}/" in entries]
    elif not pops:
        pops = [p for p in POPS if (Path(args.source) / p / "chromosomes").is_dir()]
    if not pops:
        raise ValueError(f"No population directories found under {args.source}")
    args.chromosomes = list(CHROMS)
    if args.redecode_4500:
        if not cloud:
            parser.error("--redecode-4500 expects the original gs:// run as --source")
        if not args.sv_panel:
            parser.error("--redecode-4500 requires the panel directory via --sv-panel")
        import fcntl
        from replay_tmrca_4500 import prepare_replay
        # Hold the lock until the dependent plots have finished reading the new tables.
        lock = (args.output / ".replay.lock").open("a")
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        args.source, args.chromosomes = prepare_replay(pops, args)
    logging.info("source=%s output=%s populations=%s chromosomes=%s threads=%d "
                 "pairs=%d step_bp=%d threshold_years=%d seed=%d", args.source,
                 args.output.resolve(), pops, args.chromosomes, args.threads, TARGET, STEP, YEARS, SEED)
    with plot_lock(args.output) if args.sv_panel else nullcontext():
        for pop in pops:
            population(pop, args)
        if args.popped_panel:
            from tmrca_popped_panel import write_popped_plots
            write_popped_plots({pop: args.chromosomes for pop in pops}, args, digest)
        elif args.sv_panel:
            from tmrca_sv_frequency import write_sv_plots
            from tmrca_truvari_panel import panel_shards
            write_sv_plots(pops, args, digest, panel_shards(pops, args, sync))
            from tmrca_sv_pli import write_pli
            write_pli(args.output, pops, args.threads, digest)
    if args.mask_filtered and args.sv_panel:
        from tmrca_cached_views import comparison_plots
        comparison_plots(args, [args.output])


if __name__ == "__main__":
    main()
