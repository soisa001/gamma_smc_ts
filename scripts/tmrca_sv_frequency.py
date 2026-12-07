"""Annotate the saved TMRCA grid with population-specific SV allele frequencies."""

import heapq
import json
import logging
import os
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

os.environ["MPLBACKEND"] = "Agg"
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FLANK = 5_000
STEP = 10_000
ZOOM = .05
AF_COLORS = mpl.colors.LinearSegmentedColormap.from_list(
    "sv_af", ["#314695", "#40a8de", "#67bd93", "#ffe46a", "#fa913f", "#bd2427"])
AF_SCALE = mpl.colors.Normalize(0, 1)
UNMEASURED = "#b7b7b7"
AF_PLOT_LAYOUT = 4


def read_sv_table(path, populations):
    cols = ["chrom", "start", "end", "panel_key", *["af_" + p.lower() for p in populations]]
    optional = {"vcf_pos_1based", "vcf_id", "alt_index", "sv_type", "sv_length_bp", "sv_ac", "sv_an"}
    wanted = set(cols) | optional
    frame = pd.read_csv(path, sep="\t", usecols=lambda col: col in wanted,
                        dtype={"panel_key": "string", "vcf_id": "string"})
    if missing := set(cols) - set(frame):
        raise ValueError(f"{path}: missing SV columns {sorted(missing)}")
    if frame.empty:
        return frame.astype({"chrom": int, "start": int, "end": int,
                             **{c: float for c in cols[4:]}})
    chrom = frame.chrom.astype(str).str.removeprefix("chr")
    keep = chrom.isin([str(i) for i in range(1, 23)])
    frame = frame.loc[keep].copy()
    frame["chrom"] = chrom[keep].astype(int)
    if frame.empty:
        raise ValueError(f"{path}: no autosomal SV records")
    if (not all(pd.api.types.is_integer_dtype(frame[c]) for c in ("start", "end"))
            or (frame.start < 0).any() or (frame.end <= frame.start).any()):
        raise ValueError(f"{path}: expected nonempty zero-based half-open SV intervals")
    if frame.panel_key.isna().any() or frame.duplicated(["chrom", "panel_key"]).any():
        raise ValueError(f"{path}: missing or repeated SV key within a chromosome")
    for col in cols[4:]:
        frame[col] = pd.to_numeric(frame[col], errors="raise")
        if not frame[col].dropna().between(0, 1).all():
            raise ValueError(f"{path}: {col} has values outside [0, 1]")
    return frame.sort_values(["chrom", "start", "panel_key"])


def annotate_chromosome(grid, variants, column, *, chromosome_present=False):
    """Sweep point-centered half-open windows and retain the highest callable AF."""
    grid = grid.copy()
    centers = grid.position_0based.to_numpy()
    left = np.maximum(0, centers - FLANK)
    right = centers + FLANK
    grid["window_start_0based"] = left
    grid["window_end_exclusive"] = right
    size = len(grid)
    maximum = np.full(size, np.nan)
    keys = np.full(size, None, dtype=object)
    starts = variants.start.to_numpy()
    ends = variants.end.to_numpy()
    af = variants[column].to_numpy(dtype=float)
    ids = variants.panel_key.to_numpy()
    # With half-open coordinates, touching endpoints are adjacent, not overlapping.
    overlaps = np.searchsorted(starts, right) - np.searchsorted(np.sort(ends), left, side="right")
    pending = []
    i = 0
    for row, (lo, hi) in enumerate(zip(left, right)):
        while i < len(starts) and starts[i] < hi:
            if np.isfinite(af[i]) and ends[i] > lo:
                heapq.heappush(pending, (-af[i], ids[i], ends[i]))
            i += 1
        while pending and pending[0][2] <= lo:
            heapq.heappop(pending)
        if pending:
            neg_af, keys[row], _ = pending[0]
            maximum[row] = -neg_af
    grid["n_overlapping_sv"] = overlaps
    grid["sv_status"] = np.where(np.isfinite(maximum), "measured",
                                np.where(overlaps > 0, "missing_af", "no_overlap"))
    if variants.empty and not chromosome_present:
        grid["sv_status"] = "chromosome_absent_from_table"
        grid["n_overlapping_sv"] = pd.NA
    grid["max_sv_af"] = maximum
    grid["max_sv_panel_key"] = keys
    return grid


def save(fig, dest, stem):
    for suffix in ("png", "pdf"):
        fig.savefig(dest / f"{stem}.{suffix}", dpi=240)
    plt.close(fig)


def save_manhattan(fig, ax, fractions, dest, stem, ymax):
    valid = np.asarray(fractions, dtype=float)
    valid = valid[np.isfinite(valid)]
    if valid.size:
        cutoff = float(np.quantile(valid, .99, method="linear"))
        ax.axhline(cutoff, color="#c62828", linestyle="--", linewidth=1.25,
                   label=f"99th percentile ({100*cutoff:.3g}%)", zorder=4)
        logging.info("%s/%s: empirical 99th percentile=%.10g across %d valid windows",
                     dest, stem, cutoff, valid.size)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), ncol=2, frameon=False, fontsize=12)
    views = [(stem, ymax)] if ymax is not None else [(stem, 1), (stem + "_ymax5pct", ZOOM)]
    for name, upper in views:
        ax.set_ylim(0, upper)
        if upper == ZOOM:
            ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=0))
        for ext in ("png", "pdf"):
            fig.savefig(dest / f"{name}.{ext}", dpi=240)
    plt.close(fig)


def manhattan(table, pop, dest, *, ymax=None, missing_label="No measured SV frequency"):
    fig, ax = plt.subplots(figsize=(11, 6), layout="constrained")
    offset, offsets, ticks = 0, {}, []
    for chrom, last in table.groupby("chromosome", sort=True).position_0based.max().items():
        width = last + STEP
        offsets[chrom] = offset
        if chrom % 2 == 0:
            ax.axvspan(offset, offset + width, color="#f3f4f6", zorder=0)
        ticks.append(offset + width / 2)
        offset += width
    # A single paint order also covers markers overlapping across chromosome boundaries.
    ranked = table.sort_values("max_sv_af", na_position="first", kind="stable")
    af = ranked.max_sv_af.to_numpy()
    colors = AF_COLORS(AF_SCALE(af))
    colors[~np.isfinite(af)] = mpl.colors.to_rgba(UNMEASURED)
    ax.scatter(ranked.chromosome.map(offsets) + ranked.position_0based, ranked.frac_recent_4500,
               c=colors, s=2, linewidths=0, rasterized=False, zorder=5)
    ax.set_xticks(ticks, list(offsets), rotation=90, fontsize=12)
    ax.set(xlim=(0, offset), xlabel="Chromosome", ylabel="Fraction of valid pairs")
    fig.suptitle(f"{pop}   |   Pairwise TMRCA < 4,500 years")
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=AF_SCALE, cmap=AF_COLORS), ax=ax,
                       location="top", shrink=.72, aspect=55, pad=.11)
    bar.set_label("Highest overlapping SV allele frequency")
    bar.solids.set_rasterized(False)
    ax.plot([], [], "o", color=UNMEASURED, label=missing_label)
    ax.spines[["top", "right"]].set_visible(False)
    save_manhattan(fig, ax, table.frac_recent_4500, dest, "tmrca_4500_by_sv_af", ymax)


def heatmap(table, pop, dest, *, x="max_sv_af", xlabel="Highest overlapping SV allele frequency",
            title="SV frequency and recent coalescence", unit="10-kb windows",
            stem="sv_af_vs_tmrca_4500", cmap=AF_COLORS):
    points = table[[x, "frac_recent_4500"]].dropna()
    xedges = np.linspace(0, 1, 51)
    yedges = np.linspace(0, 1, 401)
    counts = np.histogram2d(points[x], points.frac_recent_4500, bins=(xedges, yedges))[0].T
    zoom_edges = yedges[yedges <= ZOOM]
    zoom_counts = np.histogram2d(points[x], points.frac_recent_4500, bins=(xedges, zoom_edges))[0].T
    norm = mpl.colors.LogNorm(vmin=1, vmax=max(2, counts.max(), zoom_counts.max()))
    fig, axes = plt.subplots(1, 2, figsize=(11, 6), sharex=True, layout="constrained")
    for ax, edges, values, label in zip(axes, (zoom_edges, yedges), (zoom_counts, counts),
                                        ("Low TMRCA fractions", "Full range")):
        mesh = ax.pcolormesh(xedges, edges, np.ma.masked_equal(values, 0), norm=norm,
                             cmap=cmap, rasterized=False)
        ax.set(xlim=(0, 1), ylim=(0, edges[-1]), title=label)
        if points.empty:
            ax.text(.5, .5, "No observations with both values", ha="center", transform=ax.transAxes,
                    fontsize=12)
    axes[0].set_ylabel("Fraction of pairs with TMRCA < 4,500 years")
    fig.supxlabel(xlabel)
    fig.suptitle(f"{pop}   |   {title}")
    bar = fig.colorbar(mesh, ax=axes, location="top", shrink=.56, aspect=45, pad=.09)
    bar.set_label(f"{unit} per bin")
    bar.solids.set_rasterized(False)
    save(fig, dest, stem)


def write_sv_plots(pops, args, digest, shards):
    variants = None
    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})
    for pop in pops:
        dest = args.output / pop
        tmrca = dest / "tmrca_4500.tsv.gz"
        inputs = {"schema": 1, "sv_panel": str(args.sv_panel.expanduser().resolve()),
                  "sv_shards": {str(p): h for p, h in shards}, "population": pop,
                  "tmrca_table": str(tmrca.resolve()), "tmrca_sha256": digest(tmrca),
                  "af_column": "af_" + pop.lower(), "flank_bp": FLANK}
        if getattr(args, "popped_panel", False):
            from tmrca_popped_panel import AF_POLICY, SOURCE_TEMPLATE
            inputs.update(panel_source=SOURCE_TEMPLATE, sv_allele_selection=AF_POLICY)
        manifest = dest / "sv_plot_manifest.json"
        names = ["tmrca_4500_by_sv_af.tsv.gz", *[f"{stem}.{ext}"
                 for stem in ("tmrca_4500_by_sv_af", "tmrca_4500_by_sv_af_ymax5pct", "sv_af_vs_tmrca_4500") for ext in ("png", "pdf")]]
        try:
            saved = json.loads(manifest.read_text())
        except (FileNotFoundError, ValueError):
            saved = {}
        old_inputs = dict(saved.get("inputs", {}))
        for key in ("zoom_xmax", "x_bin_width", "y_bin_width"):
            old_inputs.pop(key, None)
        if (old_inputs == inputs and (dest / names[0]).is_file()
                and digest(dest / names[0]) == saved.get("outputs", {}).get(names[0])):
            from tmrca_cached_views import refresh_views
            refresh_views(dest, pop, manifest.name)
            logging.info("%s: verified cached SV annotation and figures", pop)
            continue
        logging.info("%s: annotating TMRCA windows: %s", pop, inputs)
        if variants is None:
            variants = pd.concat([read_sv_table(path, pops) for path, _ in shards], ignore_index=True)
        table = pd.read_csv(tmrca, sep="\t")
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            work = [pool.submit(annotate_chromosome, grid, variants.loc[variants.chrom == chrom],
                                inputs["af_column"], chromosome_present=getattr(args, "popped_panel", False)) for chrom, grid in table.groupby("chromosome")]
            joined = pd.concat([job.result() for job in work], ignore_index=True)
        with tempfile.TemporaryDirectory(dir=dest) as directory:
            tmp = Path(directory)
            joined.to_csv(tmp / names[0], sep="\t", index=False, na_rep="NA")
            manhattan(joined, pop, tmp)
            heatmap(joined, pop, tmp)
            status = joined.sv_status.value_counts().to_dict()
            (tmp / manifest.name).write_text(json.dumps({
                "plot_layout": AF_PLOT_LAYOUT, "inputs": inputs, "outputs": {n: digest(tmp/n) for n in names},
                "window_counts": status, "threads": args.threads,
                "heatmap_windows": int(joined[["max_sv_af", "frac_recent_4500"]].notna().all(axis=1).sum())
            }, indent=2))
            for n in [*names, manifest.name]:
                (tmp / n).replace(dest / n)
        logging.info("%s: wrote SV plots to %s; windows=%s", pop, dest, status)
