"""Six-population 5% Manhattan plots from the existing mask-filtered popped-panel grid."""
import json
import logging
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import CHROMS, POPS, STEP, YEARS, digest, mpl, plot_lock, plt
from tmrca_cached_views import valid_outputs
from tmrca_sv_frequency import AF_COLORS, AF_SCALE, UNMEASURED, ZOOM, save

GRID = "tmrca_4500_by_sv_af.tsv.gz"
STEMS = ("tmrca_4500_ymax5pct", "tmrca_4500_by_sv_af_ymax5pct")


def cached_grid(root, pop):
    for base in (root, root/"partial_plots"):
        dest = base/pop
        path = dest/"mask_filtered"/GRID
        if not path.is_file():
            continue
        tmrca = json.loads((dest/"plot_manifest.json").read_text())
        settings = tmrca["inputs"]
        if set(map(int, settings["chromosomes"])) != set(CHROMS):
            continue
        mask = json.loads((path.parent/"manifest.json").read_text())
        sv = mask["inputs"]["sv_run"]
        if ("popped_inputs" not in settings or (settings["threshold_years"], settings["step_bp"]) != (YEARS, STEP)
                or "panel_source" not in sv or sv["population"] != pop
                or sv["tmrca_sha256"] != tmrca["outputs"]["tmrca_4500.tsv.gz"]):
            raise ValueError(f"{path}: popped-panel TMRCA and SV receipts disagree")
        checksum = mask["outputs"][GRID]
        if digest(path) != checksum:
            raise ValueError(f"{path}: checksum mismatch")
        return {"path": str(path), "sha256": checksum, "tmrca_sha256": sv["tmrca_sha256"],
                "masks": mask["inputs"]["tracks"]}
    raise FileNotFoundError(f"{pop}: need a completed chr1–22 popped-panel mask_filtered/{GRID} under {root}")


def load_grid(source):
    frame = pd.read_csv(source["path"], sep="\t", float_precision="round_trip",
                        usecols=["chromosome", "position_0based", "frac_recent_4500", "max_sv_af"])
    if set(frame.chromosome.unique()) != set(CHROMS) or not frame.frac_recent_4500.dropna().between(0, 1).all():
        raise ValueError(f"{source['path']}: invalid chromosome coverage or TMRCA fractions")
    return frame


def draw(frames, cutoffs, tmp, with_sv):
    # Use the same chromosome offsets for every panel, even if terminal grid positions differ.
    widths = pd.concat([f.groupby("chromosome").position_0based.max() for f in frames], axis=1).max(axis=1) + STEP
    widths = widths.sort_index()
    offsets = widths.cumsum() - widths
    fig, axes = plt.subplots(len(POPS), 1, sharex=True, sharey=True, figsize=(13, 14))
    fig.subplots_adjust(left=.09, right=.985, top=.865 if with_sv else .92, bottom=.058, hspace=.37)
    subtitle = "Mask-filtered popped SVs" if with_sv else "Chromosome view"
    fig.suptitle(f"Pairwise TMRCA < 4,500 years   |   {subtitle}", y=.988, fontsize=21)
    for ax, pop, frame, cutoff in zip(axes, POPS, frames, cutoffs, strict=True):
        if with_sv:
            af = frame.max_sv_af.where(frame.max_sv_af.gt(0))
            ranked = af.sort_values(kind="stable", na_position="first")
            frame = frame.loc[ranked.index]
            colors = AF_COLORS(AF_SCALE(ranked.to_numpy()))
            colors[ranked.isna()] = mpl.colors.to_rgba(UNMEASURED)
            for chrom in widths.index[widths.index % 2 == 0]:
                ax.axvspan(offsets[chrom], offsets[chrom]+widths[chrom], color="#f3f4f6", zorder=0)
        else:
            colors = np.where(frame.chromosome % 2, "#205681", "#69a7a1")
        # Only omit off-scale points from the graphics. The cutoff uses the entire distribution.
        visible = frame.frac_recent_4500.between(0, ZOOM)
        x = frame.chromosome.map(offsets) + frame.position_0based
        ax.scatter(x[visible], frame.frac_recent_4500[visible], c=colors[visible], s=1.6, linewidths=0,
                   rasterized=False, zorder=3)
        ax.axhline(cutoff, ls="--", lw=1.25, color="#c62828", zorder=2)
        ax.set_title(pop, loc="left", fontsize=15, fontweight="bold", pad=3)
        label = f"99th percentile  {cutoff:.2%}" + ("  (above scale)" if cutoff > ZOOM else "")
        ax.set_title(label, loc="right", color="#a92125", fontsize=12, pad=3)
        ax.set(ylim=(0, ZOOM), yticks=[0, .025, .05])
        ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=1))
        ax.spines[["right", "top"]].set_visible(False)
    axes[-1].set_xticks(offsets+widths/2, widths.index, rotation=90)
    axes[-1].set(xlim=(0, widths.sum()), xlabel="Chromosome")
    fig.supylabel("Fraction of valid pairs", x=.008, fontsize=17)
    if with_sv:
        cax = fig.add_axes([.27, .932, .50, .011])
        bar = fig.colorbar(mpl.cm.ScalarMappable(norm=AF_SCALE, cmap=AF_COLORS), cax=cax, orientation="horizontal")
        bar.ax.set_title("Highest overlapping SV allele frequency", fontsize=14, pad=4)
        bar.solids.set_rasterized(False)
        dot = mpl.lines.Line2D([], [], marker="o", ls="", color=UNMEASURED, markersize=5)
        fig.legend([dot], ["No observed SV after masking"], loc="center", bbox_to_anchor=(.5,.894),
                   frameon=False, fontsize=12)
    save(fig, tmp, STEMS[int(with_sv)])


def stack_manhattans(root, threads):
    out = root/"stacked_manhattans"
    out.mkdir(exist_ok=True)
    with plot_lock(out), ThreadPoolExecutor(max_workers=threads) as pool:
        sources = list(pool.map(lambda pop: cached_grid(root, pop), POPS))
        inputs = dict(schema=1, sources=dict(zip(POPS, sources)), populations=list(POPS), ymax=ZOOM,
                      quantile=.99, quantile_method="linear")
        names = [f"{stem}.{ext}" for stem in STEMS for ext in ("png", "pdf")] + ["cutoffs.tsv"]
        manifest = out/"manifest.json"
        try:
            prior = json.loads(manifest.read_text())
        except (ValueError, FileNotFoundError):
            prior = {}
        if prior.get("inputs") == inputs and valid_outputs(out, prior.get("outputs", {}), names):
            print(f"Verified both cached Manhattan stacks in {out}")
            return
        frames = list(pool.map(load_grid, sources))
        cutoffs = [f.frac_recent_4500.quantile(.99, interpolation="linear") for f in frames]
        if not np.isfinite(cutoffs).all():
            raise ValueError("A population has no valid TMRCA windows for its 99th percentile")
        mpl.rcParams.update({"font.size": 13, "pdf.fonttype": 42, "ps.fonttype": 42})
        with tempfile.TemporaryDirectory(dir=out) as directory:
            tmp = Path(directory)
            for with_sv in (False, True):
                draw(frames, cutoffs, tmp, with_sv)
            pd.DataFrame(dict(population=POPS, valid_windows=[f.frac_recent_4500.count() for f in frames],
                              cutoff_fraction=cutoffs, cutoff_percent=np.asarray(cutoffs)*100)).to_csv(
                                  tmp/"cutoffs.tsv", sep="\t", index=False)
            (tmp/manifest.name).write_text(json.dumps(dict(inputs=inputs, threads=threads,
                outputs={name: digest(tmp/name) for name in names}), indent=2))
            for name in [*names, manifest.name]:
                (tmp/name).replace(out/name)
        logging.info("Saved stacked plots to %s", out)
        print(out)
