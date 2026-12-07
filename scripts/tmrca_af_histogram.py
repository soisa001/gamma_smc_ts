"""Compare population ALT frequencies per merged SV allele and per heatmap window."""
import json
import logging
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import digest, mpl, plot_lock, plt
from tmrca_cached_views import mask_files, mask_index, outside_mask, valid_outputs
from tmrca_sv_frequency import annotate_chromosome, read_sv_table, save

EDGES = np.linspace(0, 1, 51)  # Identical to the TMRCA heatmap.
GRID = "tmrca_4500_by_sv_af.tsv.gz"
OUTPUTS = ["sv_af_histogram.png", "sv_af_histogram.pdf", "bins.tsv", "half_frequency.tsv", "comparison.txt"]
UNITS = ("alleles", "windows")
MODES = ("unmasked", "masked")


def tally(values):
    observed = np.asarray(values, dtype=float)
    observed = observed[np.isfinite(observed) & (observed > 0)]
    return np.r_[np.histogram(observed, bins=EDGES)[0], np.count_nonzero(observed == .5)]


def summarize(totals):
    bins, summary = [], []
    for (unit, mode), values in totals.items():
        counts, exact = values[:-1], int(values[-1])
        n = int(counts.sum())
        frac = counts / n if n else np.full(len(counts), np.nan)
        for lo, hi, count, share in zip(EDGES[:-1], EDGES[1:], counts, frac):
            bins.append((unit, mode, lo, hi, count, share))
        left, center, right = map(int, counts[24:27])
        summary.append((unit, mode, n, exact, exact/n if n else np.nan, left, center, right,
                        center > max(left, right) if n else None))
    return (pd.DataFrame(bins, columns=["unit","mask","af_lower","af_upper","count","fraction"]),
            pd.DataFrame(summary, columns=["unit","mask","total","exact_half","fraction_exact_half",
                         "count_0.48_to_0.50","count_0.50_to_0.52","count_0.52_to_0.54","local_peak"]))


def write_report(tmp, bins, stats, pop, chroms, panel):
    bins.to_csv(tmp/"bins.tsv", sep="\t", index=False, na_rep="NA")
    stats.to_csv(tmp/"half_frequency.tsv", sep="\t", index=False, na_rep="NA")
    lines = [f"{pop}, {panel} panel, chromosomes {','.join(map(str, chroms))}.",
             "A local peak means [0.50, 0.52) exceeds each adjacent 0.02-wide bin.",
             "Alleles count once each. Windows require finite TMRCA and a positive maximum AF."]
    for row in stats.itertuples(index=False):
        if row.total:
            verdict = "local peak" if row.local_peak else "no local peak"
            lines.append(f"{row.unit}, {row.mask}: {verdict}; {row.exact_half:,}/{row.total:,} "
                         f"({row.fraction_exact_half:.3%}) exactly at 0.5.")
        else:
            lines.append(f"{row.unit}, {row.mask}: no eligible observations.")
    for unit in UNITS:
        pair = stats.loc[stats.unit.eq(unit)].set_index("mask")
        if pair.total.gt(0).all():
            states = tuple(bool(pair.loc[mode, "local_peak"]) for mode in MODES)
            verdict = {(True, True): "persists after masking", (True, False): "disappears after masking",
                       (False, True): "appears only after masking", (False, False): "is absent in both views"}
            lines.append(f"For {unit}, the local peak {verdict[states]}.")
    (tmp/"comparison.txt").write_text("\n".join(lines) + "\n")
    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for col, (unit, title) in enumerate(zip(UNITS, ("One count per SV allele", "One count per 10-kb window"))):
        data = bins.loc[bins.unit.eq(unit)]
        axes[0,col].set_title(title, fontsize=19)
        for ax, lo, hi in [(axes[0,col], 0, 1), (axes[1,col], .44, .56)]:
            for mode, color, style in zip(MODES, ("#225b88", "#b64a1d"), ("-", "--")):
                part = data.loc[data["mask"].eq(mode) & data.af_lower.ge(lo-1e-10) & data.af_upper.le(hi+1e-10)]
                ax.stairs(part.fraction*100, np.r_[part.af_lower, part.af_upper.iloc[-1]],
                          color=color, linestyle=style, lw=2.1, label=mode.capitalize(), baseline=None)
            ax.set(xlim=(lo, hi), ylim=(0, None))
            if lo:
                ax.set_xticks(np.arange(44, 57, 2)/100)
            ax.spines[["right","top"]].set_visible(False)
        axes[1,col].set_xlabel("SV ALT allele frequency" if unit == "alleles" else "Highest overlapping SV ALT frequency")
    for ax in axes[:,0]:
        ax.set_ylabel("Observations per bin (%)")
    fig.suptitle(f"{pop}   |   {panel.capitalize()} SV allele frequencies", fontsize=22)
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="outside upper center", ncol=2, frameon=False,
               bbox_to_anchor=(.5, .965))
    # Reserve a band for the shared legend below the title.
    fig.get_layout_engine().set(rect=(0, 0, 1, .90))
    save(fig, tmp, "sv_af_histogram")


def run_population(args, root, dest, pop):
    af = json.loads((dest/"sv_plot_manifest.json").read_text())
    run = json.loads((dest/"plot_manifest.json").read_text())
    records = run["inputs"]["chromosomes"]
    chroms = sorted(map(int, records))
    popped = getattr(args, "popped_panel", False)
    panel = "original popped" if popped else "merged"
    if (("popped_inputs" if popped else "unified_inputs") not in run["inputs"] or
            ("panel_source" in af["inputs"]) != popped or af["inputs"]["population"] != pop or
            run["outputs"]["tmrca_4500.tsv.gz"] != af["inputs"]["tmrca_sha256"]):
        raise ValueError(f"{dest}: {panel} panel, population or TMRCA receipt mismatch")
    out = dest/"observed_sv"/"af_histogram"
    out.mkdir(parents=True, exist_ok=True)
    prior = (dest if popped else dest/"observed_sv")/"mask_filtered"/"manifest.json"
    prior_inputs = json.loads(prior.read_text())["inputs"] if prior.exists() else {}
    tracks = prior_inputs.get("tracks" if popped else "masks", [])
    if (args.hardmask_bed or args.giab_repeat_bed or len(tracks) != 2 or
            prior_inputs.get("sv_run" if popped else "af_run") != af["inputs"]):
        paths = mask_files(args)
        tracks = [{"path": str(p), "sha256": digest(p)} for p in paths]
    inputs = dict(schema=1, population=pop, chromosomes=chroms, af=af["inputs"], grid=af["outputs"][GRID],
                  masks=tracks, af_selection=">0", finite_tmrca_for_windows=True, bin_edges=EDGES.tolist())
    manifest = out/"manifest.json"
    try:
        old = json.loads(manifest.read_text())
    except (FileNotFoundError, ValueError):
        old = {}
    if old.get("inputs") == inputs and valid_outputs(out, old.get("outputs", {}), OUTPUTS):
        logging.info("Verified histogram cache at %s", out)
        return out
    paths = [Path(t["path"]) for t in tracks]
    if any(digest(p) != t["sha256"] for p,t in zip(paths,tracks)):
        raise ValueError(f"{dest}: mask checksum mismatch")
    index = mask_index(paths)
    if digest(dest/GRID) != inputs["grid"]:
        raise ValueError(f"{dest/GRID}: window checksum mismatch")
    grid = pd.read_csv(dest/GRID, sep="\t", float_precision="round_trip",
                       usecols=["chromosome","position_0based","frac_recent_4500","max_sv_af"])
    if sorted(grid.chromosome.unique()) != chroms:
        raise ValueError(f"{dest/GRID}: chromosome coverage differs from TMRCA receipt")
    masked_dir = dest/"mask_filtered"
    masked_manifest = masked_dir/"manifest.json"
    prior_grid = json.loads(masked_manifest.read_text()) if masked_manifest.exists() else {}
    cached_inputs = prior_grid.get("inputs", {})
    if (cached_inputs.get("sv_run") == af["inputs"] and
            [t["sha256"] for t in cached_inputs.get("tracks", [])] == [t["sha256"] for t in tracks] and
            valid_outputs(masked_dir, prior_grid.get("outputs", {}), [GRID])):
        keys = ["chromosome","position_0based"]
        masked_grid = pd.read_csv(masked_dir/GRID, sep="\t", usecols=[*keys,"max_sv_af"],
                                  float_precision="round_trip").rename(columns={"max_sv_af":"masked_max"})
        grid = grid.merge(masked_grid, on=keys, how="outer", validate="one_to_one", indicator=True)
        if not grid["_merge"].eq("both").all():
            raise ValueError(f"{masked_dir/GRID}: masked and unmasked grid positions differ")
    shards = {Path(p).name: (Path(p), sha) for p,sha in af["inputs"]["sv_shards"].items()}
    column = af["inputs"]["af_column"]
    def chromosome(item):
        chrom, group = item
        path, sha = shards[f"chr{chrom}.sv_af.tsv.gz"]
        if not path.exists() and not popped:
            path = root/"unified_sv_af"/path.name
        if digest(path) != sha:
            raise ValueError(f"{path}: AF checksum mismatch")
        alleles = read_sv_table(path, [pop])
        if not alleles.chrom.eq(chrom).all():
            raise ValueError(f"{path}: unexpected chromosome")
        kept = alleles.loc[(alleles[column] > 0) & outside_mask(alleles, chrom, index)]
        windows = group.loc[np.isfinite(group.frac_recent_4500)].sort_values("position_0based")
        masked_max = (windows.masked_max if "masked_max" in windows else
                      annotate_chromosome(windows, kept, column, chromosome_present=True).max_sv_af)
        return [tally(alleles[column]), tally(kept[column]), tally(windows.max_sv_af), tally(masked_max)]
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        summed = np.sum(list(pool.map(chromosome, grid.groupby("chromosome"))), axis=0)
    totals = dict(zip(((unit, mode) for unit in UNITS for mode in MODES), summed))
    bins, stats = summarize(totals)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        write_report(tmp, bins, stats, pop, chroms, panel)
        (tmp/manifest.name).write_text(json.dumps(dict(inputs=inputs, threads=args.threads,
            outputs={name: digest(tmp/name) for name in OUTPUTS}), indent=2))
        for name in [*OUTPUTS, manifest.name]:
            (tmp/name).replace(out/name)
    return out


def run_histograms(args):
    for pop in args.populations or ["EUR"]:
        for root in (args.output, args.output/"partial_plots"):
            dest = root/pop
            if (dest/"sv_plot_manifest.json").is_file():
                break
        else:
            raise FileNotFoundError(f"No {pop} SV plot cache under {args.output}")
        with plot_lock(root):
            out = run_population(args, root, dest, pop)
        print(f"{pop} histogram and comparison report: {out}")
