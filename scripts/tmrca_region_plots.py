"""Two-panel candidate views using the segment plots' GRCh38 ncbiRefSeq gene/exon tracks."""
import json
import logging
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import digest, mpl, plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.textpath import TextPath
from tmrca_cached_views import valid_outputs
from tmrca_sv_candidates import FILES
from tmrca_sv_frequency import FLANK

RESOURCES = Path(__file__).resolve().parents[1] / "resources"
TRACKS = [RESOURCES / f"hg38_ncbiRefSeq_{k}.bed.gz" for k in ("genes", "exons")]
RADIUS = 100_000
# GRCh38 primary autosome lengths, used only to clip the requested display interval.
LENGTH = (0, 248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
          145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189,
          90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468)
PURPLE = "#5e3c82"


def region_center(rows, grid):
    if "member_rank" in rows:
        rows = rows.loc[rows.member_rank.eq(rows.member_rank.min())]
    if "position_0based" in rows:
        return int(rows.position_0based.iloc[0]), "ranked TMRCA window"
    # A pLI rank belongs to a gene. Search only its intersections with candidate SVs.
    left = np.maximum(rows.region_start_0based, rows.sv_start_0based)
    right = np.minimum(rows.region_end_0based_exclusive, rows.sv_end_0based_exclusive)
    pos = grid.position_0based.to_numpy()
    diff = np.zeros(len(pos)+1, dtype=int)
    np.add.at(diff, np.searchsorted(pos+FLANK, left, side="right"), 1)
    np.add.at(diff, np.searchsorted(pos-FLANK, right), -1)
    eligible = grid.loc[(np.cumsum(diff[:-1]) > 0) & np.isfinite(grid.frac_recent_4500)]
    if len(eligible):
        return int(eligible.loc[eligible.frac_recent_4500.idxmax(), "position_0based"]), "highest SV-overlapping TMRCA window in gene"
    return int((left.iloc[0] + right.iloc[0]-1)//2), "SV overlap midpoint (no valid summit)"


def draw_region(path, pop, title, chrom, center, grid, genes, exons, percentile):
    lo, hi = max(0, center-RADIUS), min(LENGTH[chrom], center+RADIUS)
    label_size = 12
    endpoints, placed = [], []
    # As in the introgression track, reserve lanes for both gene bodies and label extents.
    for gene in genes.loc[(genes.start < hi) & (genes.end > lo)].sort_values(["start", "gene"]).itertuples():
        start, end = max(lo, gene.start), min(hi, gene.end)
        half = min((hi-lo)/2, (TextPath((0, 0), gene.gene, size=label_size).get_extents().width+9)
                   * (hi-lo) / (2*650))
        mid = np.clip((start+end)/2, lo+half, hi-half)
        left, right = min(start, mid-half), max(end, mid+half)
        lane = next((i for i, edge in enumerate(endpoints) if edge < left), len(endpoints))
        if lane == len(endpoints):
            endpoints.append(right)
        else:
            endpoints[lane] = right
        placed.append((gene.gene, start, end, mid, lane))
    lanes = max(1, len(endpoints))
    fig, (ax, track) = plt.subplots(2, 1, figsize=(11, 4.1+.52*lanes), sharex=True,
                                    height_ratios=[2.7, .5*lanes+.3], layout="constrained")
    points = grid.loc[(grid.position_0based+FLANK > lo) & (grid.position_0based-FLANK < hi)]
    pos = points.position_0based.to_numpy()
    xs = np.stack([np.maximum(lo, pos-FLANK), np.minimum(hi, pos+FLANK)], axis=1).ravel()/1e6
    ax.plot(xs, np.repeat(points.frac_recent_4500.to_numpy(), 2), color="#205681", lw=2)
    ax.axvline(center/1e6, linestyle=":", color="#444444", linewidth=1.3)
    if np.isfinite(percentile):
        ax.axhline(percentile, color="#c62828", ls="--", lw=1.2, label=f"{pop} 99th percentile ({100*percentile:.3g}%)")
        ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), fontsize=12, frameon=False)
    ax.set_ylim(bottom=0, top=max(.001, percentile if np.isfinite(percentile) else 0,
                                  points.frac_recent_4500.max() if points.frac_recent_4500.notna().any() else 0)*1.12)
    ax.set_ylabel("Pairs with TMRCA\n< 4,500 years")
    ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1))
    ax.grid(axis="y", alpha=.18)
    ax.spines[["right","top"]].set_visible(False)
    fig.suptitle(f"{pop}   |   {title}", fontsize=17)
    positions = {name: lane for name, _, _, _, lane in placed}
    track.add_collection(LineCollection([[(a/1e6, y), (b/1e6, y)] for _, a, b, _, y in placed],
                                       colors=PURPLE, linewidths=1.8))
    blocks = []
    for e in exons.loc[(exons.start < hi) & (exons.end > lo) & exons.gene.isin(positions)].itertuples():
        y, a, b = positions[e.gene], max(lo, e.start)/1e6, min(hi, e.end)/1e6
        blocks.append([(a,y-.18),(b,y-.18),(b,y+.18),(a,y+.18)])
    track.add_collection(PolyCollection(blocks, facecolors=PURPLE, edgecolors="none"))
    for name, _, _, mid, lane in placed:
        track.text(mid/1e6, lane+.22, name, ha="center", va="bottom", fontsize=label_size)
    if not placed:
        track.text(.5, .5, "No annotated genes in this window", transform=track.transAxes, ha="center")
    track.set(xlim=(lo/1e6, hi/1e6), ylim=(-.5, lanes-.12), yticks=[], ylabel="Genes",
              xlabel=f"GRCh38 chr{chrom} position (Mb)")
    track.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.3f"))
    track.spines[["left","top","right"]].set_visible(False)
    for suffix in ("png", "pdf"):
        fig.savefig(path.parent / f"{path.name}.{suffix}", dpi=240)
    plt.close(fig)


def regional_plots(dest, pop, *, source=None):
    source = source or dest / "observed_sv/mask_filtered"
    out = source / "regional_plots"
    out.mkdir(exist_ok=True)
    grid_path = dest / "tmrca_4500.tsv.gz"
    inputs = {"schema": 1, "population": pop, "tmrca_sha256": digest(grid_path), "radius_bp": RADIUS,
              "tables": {name: digest(source/name) for name in FILES}, "n_regions_per_table": 5,
              "gene_tracks": {p.name: digest(p) for p in TRACKS}}
    try:
        saved = json.loads((out / "manifest.json").read_text())
    except (ValueError, FileNotFoundError):
        saved = {}
    tables = {name: pd.read_csv(source/name, sep="\t") for name in FILES}
    names = [f"{Path(name).stem}.rank{rank:02d}.{ext}" for name, table in tables.items()
             for rank in sorted(table["rank"].unique())[:5] for ext in ("png","pdf")]
    if saved.get("inputs") == inputs and valid_outputs(out, saved.get("outputs", {}), names):
        logging.info("%s: verified %d cached regional figures", pop, len(names)//2)
        return
    grid = pd.read_csv(grid_path, sep="\t", usecols=["chromosome","position_0based","frac_recent_4500"])
    valid = grid.frac_recent_4500[np.isfinite(grid.frac_recent_4500)]
    percentile = np.quantile(valid, .99) if len(valid) else np.nan
    genes, exons = [pd.read_csv(p, comment="#", sep="\t", names=["chrom","start","end","gene"],
                                keep_default_na=False) for p in TRACKS]
    regions = []
    with tempfile.TemporaryDirectory(dir=out) as directory:
        tmp = Path(directory)
        for name, table in tables.items():
            for rank in sorted(table["rank"].unique())[:5]:
                rows = table.loc[table["rank"] == rank]
                row = rows.iloc[0]
                chrom = int(row.chromosome)
                curve = grid.loc[grid.chromosome == chrom].sort_values("position_0based")
                center, method = region_center(rows, curve)
                if "gene_name" in rows:
                    side = "Low" if name == FILES[0] else "High"
                    title = f"{side} pLI #{rank}   {row.gene_name} (pLI {row.gene_pli:.3g})"
                else:
                    title = f"TMRCA #{rank}   chr{chrom}:{center+1:,} ({row.frac_recent_4500:.2%})"
                if "n_members" in rows and row.n_members > 1:
                    title += f"   ({row.n_members} ranked {'genes' if 'gene_name' in rows else 'windows'})"
                stem = f"{Path(name).stem}.rank{rank:02d}"
                draw_region(tmp/stem, pop, title, chrom, center, curve, genes.loc[genes.chrom == f"chr{chrom}"],
                            exons.loc[exons.chrom == f"chr{chrom}"], percentile)
                regions.append(dict(table=name, rank=int(rank), chrom=chrom, center_0based=center, method=method))
        (tmp/"manifest.json").write_text(json.dumps(dict(inputs=inputs, regions=regions,
                outputs={n: digest(tmp/n) for n in names}), indent=2))
        for n in names:
            (tmp/n).replace(out/n)
        for table in FILES:
            for rank in range(1, 6):
                for ext in ("png","pdf"):
                    n = f"{Path(table).stem}.rank{rank:02d}.{ext}"
                    if n not in names:
                        (out/n).unlink(missing_ok=True)
        (tmp/"manifest.json").replace(out/"manifest.json")
    logging.info("%s: wrote %d regional figures under %s", pop, len(names)//2, out)
