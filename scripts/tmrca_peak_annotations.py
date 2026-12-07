"""Annotate the 5% Manhattan view and key every above-threshold cluster by rank."""
import math
import os
import textwrap

os.environ["MPLBACKEND"] = "Agg"
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import numpy as np

CAP = .05
INK = "#203441"


def peak_figure(n):
    mpl.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})
    key_height = 1.12 + .36 * math.ceil(n / 2)
    height = 7.85 + key_height
    fig = plt.figure(figsize=(14.4, height))
    return fig, key_height / height


def draw_key(fig, split, rows, cutoff):
    ax = fig.add_axes([.035, .015, .94, split - .02])
    ax.axis("off")
    height = ax.get_position().height * fig.get_figheight()
    def y(inches):
        return 1 - inches / height
    ax.text(0, y(0), f"Clusters above {100 * cutoff:g}%",
            fontsize=17, weight="bold", color=INK, va="top")
    ax.text(0, y(.32), "Genes overlap the 10 kb summit window. Nearby ranks share a callout. "
            "Triangles mark summits above the 5% display limit.", fontsize=11.5, va="top")
    per_col = max(1, math.ceil(len(rows) / 2))
    for block in range(2):
        x = block * .515
        for dx, title in [(0, "Rank"), (.045, "Summit (GRCh38)"), (.194, "Pairs"), (.256, "Summit genes")]:
            ax.text(x+dx, y(.67), title, va="top", fontsize=11, weight="bold", color=INK)
        ax.plot([x, x+.48], [y(.91)]*2, lw=.7, color="#9fadb5")
        for i, row in enumerate(rows.iloc[block*per_col:(block+1)*per_col].itertuples()):
            ypos = y(.98 + .36*i)
            genes = str(row.peak_window_genes or "").replace("|", ", ")
            for dx, label in [(0, str(row.rank)), (.045, f"{row.chromosome}:{row.peak_position_1based:,}"),
                              (.194, f"{row.peak_fraction:.2%}"),
                              (.256, textwrap.fill(genes or "No gene overlap", width=35))]:
                ax.text(x+dx, ypos, label, fontsize=10, va="top", linespacing=1.0)
    ax.set(xlim=(0, 1), ylim=(0, 1))


def draw_peaks(ax, rows, x_by_rank):
    """Group nearby summit callouts within 3 Mb; keep each individual summit marker."""
    ordered = rows.sort_values(["chromosome", "peak_position_1based"])
    groups = (ordered.chromosome.diff().ne(0) | ordered.peak_position_1based.diff().gt(3_000_000)).cumsum()
    canvas = ax.figure.canvas
    canvas.draw()
    renderer = canvas.get_renderer()
    occupied = []
    stems = {}
    for p in rows.itertuples():
        x, y = ax.transData.transform((x_by_rank[p.rank], min(CAP, p.peak_fraction)))
        stems[p.rank] = Bbox.from_extents(x-2, ax.bbox.y0, x+2, y+2)
    for _, group in sorted(ordered.groupby(groups), key=lambda item: item[1]["rank"].min()):
        group = group.sort_values("rank")
        row = next(group.itertuples())
        for p in group.itertuples():
            clipped = p.peak_fraction > CAP
            ax.plot(x_by_rank[p.rank], min(CAP, p.peak_fraction), marker="^" if clipped else "D",
                    markersize=6 if clipped else 4, markeredgewidth=.9, markeredgecolor=INK,
                    markerfacecolor=INK if clipped else "white", clip_on=False, zorder=6)
        summit = (row.peak_window_genes or "No summit gene").replace("|", " / ")
        label = textwrap.fill(f"#{row.rank}  {summit}  {row.peak_fraction:.2%}", width=32)
        genes = set(row.overlapping_genes.split("|"))
        for symbols in [("LCT", "MCM6"), ("SH2B3", "ALDH2"), ("SLC24A5",)]:
            if set(symbols) <= genes:
                label += "\n" + " / ".join(symbols) + " region"
                break
        if len(group) > 1:
            nearby = "Nearby rank " if len(group) == 2 else "Nearby ranks "
            label += "\n" + nearby + ", ".join(map(str, group["rank"].iloc[1:]))
        x, peak = x_by_rank[row.rank], min(row.peak_fraction, CAP)
        fx = (x - ax.get_xlim()[0]) / np.ptp(ax.get_xlim())
        fy = peak / CAP
        # Place short leaders first, then try either side and staggered heights.
        candidates = []
        for lift in [.075, .16, .25, .34, -.09]:
            for direction in (1, -1, 0):
                tx = fx + direction*.012
                ty = np.clip(fy + lift, .16, .98)
                ha = {1: "left", -1: "right", 0: "center"}[direction]
                t = ax.text(tx, ty, label, transform=ax.transAxes, ha=ha, va="top",
                            fontsize=11, linespacing=1.15, color=INK, zorder=8)
                box = t.get_window_extent(renderer).expanded(1.04, 1.10)
                penalty = sum(box.overlaps(b) for b in occupied) + sum(box.overlaps(b) for b in stems.values())
                penalty += 10 * (box.x0 < ax.bbox.x0 or box.x1 > ax.bbox.x1)
                candidates.append((penalty, tx, ty, ha, box))
                t.remove()
                if not penalty:
                    break
            if not penalty:
                break
        _, tx, ty, ha, box = min(candidates, key=lambda c: c[0])
        occupied.append(box)
        ax.annotate(label, xy=(x, peak), xytext=(tx, ty), textcoords=ax.transAxes, ha=ha, va="top",
                    fontsize=11, color=INK, linespacing=1.15, zorder=7,
                    bbox=dict(boxstyle="round,pad=.18", fc="white", ec="none", alpha=.95),
                    arrowprops=dict(arrowstyle="-", lw=.85, color=INK, shrinkB=3))


def plot_clusters(grid, rows, pop, cutoff, dest):
    from plot_workbench_tmrca_4500 import STEP
    fig, split = peak_figure(len(rows))
    try:
        ax = fig.add_axes([.07, split + .105*(1-split), .92, .78*(1-split)])
        offset, ticks, labels, x_by_rank = 0, [], [], {}
        for chrom, part in grid.groupby("chromosome", sort=True):
            pos = part.position_0based.to_numpy()
            ax.scatter(offset + pos, part.frac_recent_4500, s=1.4, linewidths=0,
                       color="#205681" if chrom % 2 else "#69a7a1", rasterized=False)
            for row in rows.loc[rows.chromosome.eq(chrom)].itertuples():
                x_by_rank[row.rank] = offset + row.peak_position_1based - 1
            ticks.append(offset + pos.max()/2)
            labels.append(str(chrom))
            offset += pos.max() + STEP
        ax.set(xlim=(-offset*.005, offset*1.005), ylim=(0, CAP))
        ax.set_xticks(ticks, labels, rotation=90, fontsize=13)
        ax.tick_params(axis="y", labelsize=14)
        ax.set_xlabel("Chromosome", fontsize=15)
        ax.set_ylabel("Fraction of valid pairs", fontsize=15)
        ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=0))
        ax.spines[["right", "top"]].set_visible(False)
        q = grid.frac_recent_4500.quantile(.99)
        ax.axhline(q, color="#c62828", ls="--", lw=1.4, label=f"99th percentile ({q:.2%})")
        ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), frameon=False, fontsize=13)
        fig.text(.5, .992, f"{pop}   |   Pairwise TMRCA < 4,500 years", ha="center", va="top", fontsize=22)
        draw_peaks(ax, rows, x_by_rank)
        draw_key(fig, split, rows, cutoff)
        for ext in ("png", "pdf"):
            fig.savefig(dest.with_suffix("." + ext), dpi=220)
    finally:
        plt.close(fig)
