"""Count each population-observed ALT allele at the TMRCA of its start window."""
import json
import logging
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import CHROMS, POPS, STEP, YEARS, digest, mpl, plot_lock, plt
from tmrca_cached_views import mask_index, outside_mask, valid_outputs
from tmrca_sv_frequency import AF_COLORS, FLANK, ZOOM, read_sv_table, save

AF_EDGES = np.linspace(0, 1, 51)
Y_EDGES = np.linspace(0, 1, 401)
VIEWS = {"zoom": Y_EDGES[Y_EDGES <= ZOOM], "full": Y_EDGES}
MODES = ("unmasked", "mask_filtered")


def source(root, pop):
    for base in (root, root/"partial_plots"):
        dest = base/pop
        if not (dest/"mask_filtered/manifest.json").is_file():
            continue
        tm = json.loads((dest/"plot_manifest.json").read_text())
        if set(map(int, tm["inputs"]["chromosomes"])) != set(CHROMS):
            continue
        af = json.loads((dest/"sv_plot_manifest.json").read_text())["inputs"]
        mask = json.loads((dest/"mask_filtered/manifest.json").read_text())["inputs"]
        table = dest/"tmrca_4500.tsv.gz"
        if ("popped_inputs" not in tm["inputs"] or "panel_source" not in af or af["population"] != pop
                or (tm["inputs"]["threshold_years"], tm["inputs"]["step_bp"]) != (YEARS, STEP)
                or af["tmrca_sha256"] != tm["outputs"][table.name] or af != mask["sv_run"]):
            raise ValueError(f"{dest}: panel, population, decode or mask receipts disagree")
        return dict(table=str(table), tmrca_sha256=af["tmrca_sha256"], af_run=af, masks=mask["tracks"])
    raise FileNotFoundError(f"{pop}: need completed chr1–22 popped-panel caches under {root}")


def count_chrom(alleles, grid, chrom, pop, index):
    column = "af_" + pop.lower()
    observed = alleles.loc[alleles[column].gt(0)]
    centers = ((observed.start.to_numpy() + FLANK) // STEP) * STEP
    lookup = grid.set_index("position_0based").frac_recent_4500
    if not lookup.index.is_unique or (lookup.index % STEP != 0).any() or not lookup.dropna().between(0, 1).all():
        raise ValueError(f"{pop} chr{chrom}: invalid TMRCA grid")
    y = lookup.reindex(centers).to_numpy(dtype=float)
    x = observed[column].to_numpy(dtype=float)
    found = np.isin(centers, lookup.index)
    counts, audit = {}, []
    for mode, keep in zip(MODES, (np.ones(len(x), dtype=bool), outside_mask(observed, chrom, index))):
        use = keep & np.isfinite(y)
        for view, edges in VIEWS.items():
            counts[mode, view] = np.histogram2d(y[use], x[use], bins=(edges, AF_EDGES))[0].astype(np.int64)
        audit.append(dict(population=pop, chromosome=chrom, mask=mode, observed=int(keep.sum()),
                          no_stride=int((keep & ~found).sum()), missing_tmrca=int((keep & found & ~use).sum()),
                          plotted=int(use.sum()), plotted_ymax5pct=int(counts[mode,"zoom"].sum())))
    return counts, audit


def draw(tmp, populations, totals, mode, norm):
    fig, axes = plt.subplots(len(populations), 2, figsize=(11, 2.4*len(populations)+2.2),
                             squeeze=False, sharex=True, sharey="col", layout="constrained")
    title = "Unmasked SVs" if mode == "unmasked" else "Mask-filtered SVs"
    fig.suptitle(f"SV allele frequency and recent coalescence   |   {title}", fontsize=18)
    for row, pop in enumerate(populations):
        for ax, (view, edges) in zip(axes[row], VIEWS.items()):
            counts = totals[pop][mode, view]
            ax.pcolor(AF_EDGES, edges, np.ma.masked_equal(counts, 0), cmap=AF_COLORS, norm=norm,
                      rasterized=False, edgecolors="none")
            ax.set(xlim=(0, 1), ylim=(0, edges[-1]))
            ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=0))
            if not counts.any():
                ax.text(.5, .5, "No alleles in this range", transform=ax.transAxes, ha="center")
        axes[row,0].set_ylabel(pop, weight="bold")
    axes[0,0].set_title("TMRCA fraction 0–5%")
    axes[0,1].set_title("TMRCA fraction 0–100%")
    fig.supxlabel("SV ALT allele frequency")
    fig.supylabel("Fraction of valid pairs with TMRCA < 4,500 years")
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=AF_COLORS), ax=axes.ravel().tolist(),
                       location="top", shrink=.58, aspect=50, pad=.025)
    bar.set_label("SV alleles per bin")
    bar.solids.set_rasterized(False)
    save(fig, tmp, f"sv_af_vs_tmrca_{mode}")


def run(root, populations, threads):
    populations = tuple(populations)
    out = root/"sv_allele_heatmaps"
    if populations != tuple(POPS):
        out = out/"_".join(populations)
    out.mkdir(parents=True, exist_ok=True)
    with plot_lock(out), ThreadPoolExecutor(max_workers=threads) as pool:
        sources = {p:source(root, p) for p in populations}
        inputs = dict(schema=1, populations=list(populations), sources=sources, anchor="cached SV start, 0-based",
                      flank_bp=FLANK, step_bp=STEP, af_selection=">0", af_bins=AF_EDGES.tolist(),
                      tmrca_bins=Y_EDGES.tolist(), zoom=ZOOM)
        names = [f"sv_af_vs_tmrca_{mode}.{ext}" for mode in MODES for ext in ("png","pdf")] + ["allele_counts.tsv"]
        manifest = out/"manifest.json"
        try:
            prior = json.loads(manifest.read_text())
        except (FileNotFoundError, ValueError):
            prior = {}
        if prior.get("inputs") == inputs and valid_outputs(out, prior.get("outputs", {}), names):
            print(f"Verified cached SV allele heatmaps in {out}")
            return
        totals, audit = {}, []
        last_masks = None
        for pop, src in sources.items():
            logging.info("Binning %s SV alleles using %s and %s", pop, src["table"], src["masks"])
            if src["masks"] != last_masks:
                paths = [Path(t["path"]) for t in src["masks"]]
                if len(paths) != 2 or any(digest(p) != t["sha256"] for p,t in zip(paths,src["masks"])):
                    raise ValueError(f"{pop}: missing or inconsistent mask tracks")
                index = mask_index(paths)
                last_masks = src["masks"]
            table = Path(src["table"])
            if digest(table) != src["tmrca_sha256"]:
                raise ValueError(f"{table}: checksum mismatch")
            grid = pd.read_csv(table, sep="\t", usecols=["chromosome","position_0based","frac_recent_4500"],
                               float_precision="round_trip")
            if set(grid.chromosome.unique()) != set(CHROMS):
                raise ValueError(f"{table}: incomplete chromosome grid")
            shards = {Path(p).name:(Path(p), h) for p,h in src["af_run"]["sv_shards"].items()}
            def analyze(item):
                chrom, group = item
                path, sha = shards[f"chr{chrom}.sv_af.tsv.gz"]
                if digest(path) != sha:
                    raise ValueError(f"{path}: AF checksum mismatch")
                alleles = read_sv_table(path, [pop])
                if not alleles.chrom.eq(chrom).all():
                    raise ValueError(f"{path}: unexpected chromosome")
                return count_chrom(alleles, group, chrom, pop, index)
            totals[pop] = {}
            for counts, rows in pool.map(analyze, grid.groupby("chromosome")):
                for key, matrix in counts.items():
                    if key in totals[pop]:
                        totals[pop][key] += matrix
                    else:
                        totals[pop][key] = matrix
                audit.extend(rows)
        vmax = max(matrix.max() for values in totals.values() for matrix in values.values())
        norm = mpl.colors.LogNorm(vmin=1, vmax=max(2, vmax))
        mpl.rcParams.update({"font.size": 13, "pdf.fonttype": 42, "ps.fonttype": 42})
        with tempfile.TemporaryDirectory(dir=out) as directory:
            tmp = Path(directory)
            for mode in MODES:
                draw(tmp, populations, totals, mode, norm)
            pd.DataFrame(audit).to_csv(tmp/"allele_counts.tsv", sep="\t", index=False)
            (tmp/manifest.name).write_text(json.dumps(dict(inputs=inputs, threads=threads,
                outputs={name:digest(tmp/name) for name in names}), indent=2))
            for name in [*names, manifest.name]:
                (tmp/name).replace(out/name)
        print(f"Saved SV allele heatmaps and counts in {out}")
