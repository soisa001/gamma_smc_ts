"""Associate genic SV alleles with gene pLI and population-specific recent coalescence."""

import json
import logging
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

from tmrca_sv_frequency import FLANK, STEP, heatmap, read_sv_table

REFERENCE = Path(__file__).resolve().parents[1]/"resources/gencode39_gnomad211_gene_pli.tsv.gz"
OUTPUTS = ("genic_sv_pli.tsv.gz", "sv_pli_summary.tsv", "sv_pli_vs_tmrca_4500.png",
           "sv_pli_vs_tmrca_4500.pdf")


def annotate_genes(variants, genes):
    """One row per allele, with aligned lists of all overlapping gene IDs, symbols and pLI."""
    variants = variants.sort_values("start").reset_index(drop=True)
    starts = variants.start.to_numpy()
    ends = variants.end.to_numpy()
    max_end = np.maximum.accumulate(ends)
    overlaps = defaultdict(list)
    genes = genes.sort_values(["start", "gene_id"]).reset_index(drop=True)
    for gene in genes.itertuples():
        lo = max_end.searchsorted(gene.start, side="right")
        hi = starts.searchsorted(gene.end)
        for idx in lo + np.flatnonzero(ends[lo:hi] > gene.start):
            overlaps[idx].append(gene.Index)
    ids = genes.gene_id.to_numpy()
    symbols = genes.gene_name.to_numpy()
    scores = genes.pLI.to_numpy(dtype=float)
    annotations = {}
    assignment = np.zeros(len(variants), dtype=int)
    rows = [(0, 0, "", "", "", np.nan)]
    for allele, hits in overlaps.items():
        key = tuple(hits)
        if key not in annotations:
            values = scores[hits]
            known = values[np.isfinite(values)]
            annotations[key] = len(rows)
            rows.append((len(hits), len(known), "|".join(ids[hits]), "|".join(symbols[hits]),
                         "|".join("NA" if np.isnan(v) else str(v) for v in values),
                         known.max() if known.size else np.nan))
        assignment[allele] = annotations[key]
    fields = pd.DataFrame(rows, columns=["n_genes", "n_scored_genes", "gene_ids", "gene_symbols",
                                         "gene_pli", "sv_pli"])
    return variants.join(fields.iloc[assignment].reset_index(drop=True))


def local_tmrca(alleles, grid):
    """Integrate piecewise-constant fractions over the valid portion of each SV span."""
    centers = grid.position_0based.to_numpy()
    if not len(centers) or not np.array_equal(centers, np.arange(len(centers))*STEP):
        raise ValueError("Expected the complete 10-kb TMRCA grid starting at zero")
    edges = np.r_[0, centers + FLANK]
    values = grid.frac_recent_4500.to_numpy(dtype=float)
    widths = np.diff(edges)

    def integral(positions, heights):
        prefix = np.r_[0, np.cumsum(widths * heights)]
        x = np.clip(positions, 0, edges[-1])
        bin_index = np.minimum(edges.searchsorted(x, side="right") - 1, len(values)-1)
        return prefix[bin_index] + (x - edges[bin_index]) * heights[bin_index]

    start, end = alleles.start.to_numpy(), alleles.end.to_numpy()
    valid = np.isfinite(values)
    bp = integral(end, valid) - integral(start, valid)
    finite = np.where(valid, values, 0)
    mass = integral(end, finite) - integral(start, finite)
    mean = np.divide(mass, bp, out=np.full(len(bp), np.nan), where=bp > 0)
    # Preserve exact ranks/ties for short alleles inside a single measured window.
    first = np.clip(edges.searchsorted(start, side="right")-1, 0, len(values)-1)
    last = np.clip(edges.searchsorted(end-1, side="right")-1, 0, len(values)-1)
    single = (first == last) & (bp > 0)
    mean[single] = values[first[single]]
    return bp, np.clip(mean, 0, 1)


def pli_heatmap(table, pop, dest):
    heatmap(table, pop, dest, x="sv_pli", xlabel="Highest overlapping gene pLI",
            title="Genic SVs and recent coalescence", unit="Genic SV alleles", stem="sv_pli_vs_tmrca_4500",
            cmap="viridis")


def write_population(pop, annotations, tmrca, dest, signature, digest, threads):
    af = "af_" + pop.lower()
    present = annotations.loc[annotations[af] > 0]
    genic = present.loc[present.n_genes > 0].copy()
    grid = pd.read_csv(tmrca, sep="\t", usecols=["chromosome", "position_0based", "frac_recent_4500"])
    genic["tmrca_valid_bp"] = 0
    genic["frac_recent_4500"] = np.nan
    for chrom, group in genic.groupby("chrom"):
        bp, mean = local_tmrca(group, grid.loc[grid.chromosome == chrom])
        genic.loc[group.index, "tmrca_valid_bp"] = bp
        genic.loc[group.index, "frac_recent_4500"] = mean
    genic = genic.rename(columns={af: "sv_af"}).drop(columns=[
        col for col in annotations if col.startswith("af_") and col != af])
    genic.insert(0, "population", pop)
    scored = genic.sv_pli.dropna()
    paired = genic.dropna(subset=["sv_pli", "frac_recent_4500"])
    rho = np.nan
    if paired.sv_pli.nunique() > 1 and paired.frac_recent_4500.nunique() > 1:
        rho = paired.sv_pli.corr(paired.frac_recent_4500, method="spearman")
    stats = {"population": pop, "panel_svs": len(annotations), "observed_svs": len(present),
             "genic_svs": len(genic), "multigene_svs": int((genic.n_genes > 1).sum()),
             "genic_svs_without_pli": len(genic)-len(scored), "scored_svs": len(scored),
             "mean_sv_pli": scored.mean(), "median_sv_pli": scored.median(),
             "n_pli_ge_0_9": int((scored >= .9).sum()), "fraction_pli_ge_0_9": (scored >= .9).mean(),
             "svs_in_plot": len(paired), "spearman_rho": rho}
    with tempfile.TemporaryDirectory(dir=dest) as temporary:
        tmp = Path(temporary)
        genic.to_csv(tmp/OUTPUTS[0], sep="\t", index=False, na_rep="NA")
        pd.DataFrame([stats]).to_csv(tmp/OUTPUTS[1], sep="\t", index=False, na_rep="NA")
        pli_heatmap(paired, pop, tmp)
        manifest = "sv_pli_manifest.json"
        (tmp/manifest).write_text(json.dumps({"plot_layout": 2, "inputs": signature, "threads": threads,
            "outputs": {name: digest(tmp/name) for name in OUTPUTS}}, indent=2))
        for name in (*OUTPUTS, manifest):
            (tmp/name).replace(dest/name)
    logging.info("%s: pLI outputs under %s (%d genic alleles, %d plotted)", pop, dest, len(genic), len(paired))


def write_pli(output, pops, threads, digest):
    """Use completed SV/TMRCA inputs; no genotype or decoder input is needed."""
    if pops is None:
        pops = sorted(p.parent.name for p in output.glob("*/sv_plot_manifest.json"))
    if not pops:
        raise ValueError(f"No completed population SV/TMRCA plots found under {output}")
    reference_hash = digest(REFERENCE)
    genes = pd.read_csv(REFERENCE, sep="\t", comment="#", keep_default_na=False, na_values={"pLI": ["NA"]})
    batches = defaultdict(list)
    verified = {}
    mpl.rcParams.update({"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42})
    for pop in pops:
        dest = output/pop
        saved = json.loads((dest/"sv_plot_manifest.json").read_text())["inputs"]
        tmrca = dest/"tmrca_4500.tsv.gz"
        if digest(tmrca) != saved["tmrca_sha256"]:
            raise ValueError(f"{tmrca}: TMRCA checksum differs from the SV run")
        shards = []
        for source, checksum in sorted(saved["sv_shards"].items()):
            path = Path(source)
            if not path.is_file() and "panel_source" not in saved:
                path = output/"unified_sv_af"/path.name
            if path not in verified:
                verified[path] = digest(path)
            if verified[path] != checksum:
                raise ValueError(f"{path}: SV checksum differs from the completed {pop} run")
            shards.append(path)
        signature = {"schema": 1, "population": pop, "reference": str(REFERENCE),
                     "reference_sha256": reference_hash, "sv_shards": saved["sv_shards"],
                     "tmrca_table": str(tmrca), "tmrca_sha256": saved["tmrca_sha256"],
                     "gene_score": "max finite gnomAD v2.1.1 gene pLI over GENCODE v39 gene bodies",
                     "selection": "bp-weighted mean of valid 4500-year fractions; 5000 bp flanks",
                     "population_filter": "AF > 0", "high_pli_threshold": .9}
        try:
            old = json.loads((dest/"sv_pli_manifest.json").read_text())
        except (FileNotFoundError, ValueError):
            old = {}
        if old.get("inputs") == signature and all((dest/n).is_file() and
                digest(dest/n) == old.get("outputs", {}).get(n) for n in OUTPUTS):
            if old.get("plot_layout") != 2:
                from tmrca_cached_views import refresh_views
                refresh_views(dest, pop, "sv_pli_manifest.json")
            logging.info("%s: verified cached pLI results", pop)
            continue
        batches[tuple(shards)].append((pop, signature))
    for shards, jobs in batches.items():
        def load(path):
            sv = read_sv_table(path, [p for p, _ in jobs])
            if sv.empty:
                return annotate_genes(sv, genes.iloc[:0])
            if sv.chrom.nunique() != 1:
                raise ValueError(f"{path}: expected one chromosome")
            return annotate_genes(sv, genes.loc[genes.chrom == sv.chrom.iloc[0]])
        with ThreadPoolExecutor(max_workers=threads) as pool:
            annotated = pd.concat(list(pool.map(load, shards)), ignore_index=True)
        for pop, signature in jobs:
            write_population(pop, annotated, Path(signature["tmrca_table"]), output/pop, signature, digest, threads)
