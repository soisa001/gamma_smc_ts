"""Rank SV-associated regions and report their overlapping alleles."""
import numpy as np
import pandas as pd

FILES = ("top100_lowest_gene_pli_with_sv.tsv", "top100_highest_gene_pli_with_sv.tsv",
         "top100_highest_tmrca_windows_with_sv.tsv")
SV_COLUMNS = ["panel_key", "vcf_pos_1based", "vcf_id", "alt_index", "start", "end",
              "sv_type", "sv_length_bp", "sv_ac", "sv_an", "sv_af"]
WINDOW_ORDER = ["frac_recent_4500", "chromosome", "position_0based"]


def region_hits(regions, alleles):
    """Return all SV overlaps, including boundary-spanning events, for ranked intervals."""
    columns = [col for col in SV_COLUMNS if col in alleles]
    pieces = []
    for chrom, group in regions.groupby("chromosome", sort=False):
        sv = alleles.loc[alleles.chrom == chrom].sort_values(["start", "panel_key"])
        starts, ends = sv.start.to_numpy(), sv.end.to_numpy()
        max_end = np.maximum.accumulate(ends)
        for row in group.itertuples():
            lo = max_end.searchsorted(row.region_start_0based, side="right")
            hi = starts.searchsorted(row.region_end_0based_exclusive)
            hits = sv.iloc[lo:hi].loc[ends[lo:hi] > row.region_start_0based, columns].copy()
            hits["_region"] = row.Index
            pieces.append(hits)
    links = pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame(columns=[*columns, "_region"])
    return regions.merge(links, left_index=True, right_on="_region", how="inner").drop(columns="_region")


def window_hits(grid, kept, pop):
    # The global first 100 must be among the first 100 from their chromosome.
    ranked = grid.loc[(grid.max_sv_af > 0) & np.isfinite(grid.frac_recent_4500)].sort_values(
        WINDOW_ORDER, ascending=[False, True, True]).head(100)
    ranked = ranked.rename(columns={"window_start_0based": "region_start_0based",
                                    "window_end_exclusive": "region_end_0based_exclusive"})
    cols = [*WINDOW_ORDER, "region_start_0based", "region_end_0based_exclusive", "max_sv_af",
            "n_pairs_valid", "n_recent_4500"]
    af = "af_" + pop.lower()
    return region_hits(ranked[cols], kept.loc[kept[af] > 0].rename(columns={af: "sv_af"}))


def candidate_tables(pop, genic, genes, window_results):
    # Score each gene independently even if another gene overlapping its SV has a higher pLI.
    ids = {gene for text in genic.gene_ids.dropna().unique() for gene in text.split("|")}
    eligible = genes.loc[genes.gene_id.isin(ids) & np.isfinite(genes.pLI)].rename(columns={
        "chrom": "chromosome", "start": "region_start_0based", "end": "region_end_0based_exclusive",
        "pLI": "gene_pli"})
    tables = {}

    def add(table, name):
        table = table.sort_values(["rank", "sv_af", "panel_key"], ascending=[True, False, True])
        table.insert(0, "population", pop)
        tables[name] = table.rename(columns={"start": "sv_start_0based", "end": "sv_end_0based_exclusive"})

    for name, ascending in zip(FILES[:2], [True, False]):
        regions = eligible.sort_values(["gene_pli", "chromosome", "region_start_0based", "gene_id"],
                                       ascending=[ascending, True, True, True]).drop_duplicates("gene_id").head(100).copy()
        regions.insert(0, "rank", np.arange(1, len(regions) + 1))
        hits = region_hits(regions, genic)
        local = genic[["chrom", "panel_key", "frac_recent_4500", "tmrca_valid_bp"]].rename(
            columns={"chrom": "chromosome", "frac_recent_4500": "sv_mean_frac_recent_4500"})
        add(hits.merge(local, on=["chromosome", "panel_key"], how="left", validate="many_to_one"), name)
    hits = pd.concat(window_results, ignore_index=True)
    windows = hits[WINDOW_ORDER].drop_duplicates().sort_values(WINDOW_ORDER, ascending=[False, True, True]).head(100)
    windows.insert(0, "rank", np.arange(1, len(windows) + 1))
    top = windows.merge(hits, on=WINDOW_ORDER)
    tags = genic[["chrom", "panel_key", "gene_ids", "gene_symbols", "sv_pli"]].rename(columns={"chrom": "chromosome"})
    add(top.merge(tags, on=["chromosome", "panel_key"], how="left", validate="many_to_one"), FILES[2])
    return tables


def write_candidates(folder, pop, genic, genes, window_results):
    for name, table in candidate_tables(pop, genic, genes, window_results).items():
        table.to_csv(folder / name, sep="\t", index=False, na_rep="NA")
