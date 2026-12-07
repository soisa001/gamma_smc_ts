import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import tmrca_sv_candidates as candidates


def test_top_100_distinct_windows_and_genes_report_all_observed_overlaps(tmp_path):
    n = 104
    pos = np.arange(n) * 10_000
    sv = pd.DataFrame({"chrom": 1, "start": pos, "end": pos+1, "panel_key": [f"v{i}" for i in range(n)],
                       "vcf_pos_1based": pos+1, "vcf_id": ".", "alt_index": 1, "sv_type": "INS",
                       "sv_length_bp": 201, "sv_ac": 1, "sv_an": 4, "af_eur": .25})
    extra = sv.iloc[[0, 1]].copy()
    extra["panel_key"] = ["second", "uncarried"]
    extra.loc[extra.panel_key == "uncarried", "af_eur"] = 0
    sv = pd.concat([sv, extra], ignore_index=True)
    grid = pd.DataFrame({"chromosome": 1, "position_0based": pos, "window_start_0based": np.maximum(0,pos-5000),
                         "window_end_exclusive": pos+5000, "max_sv_af": .25, "n_pairs_valid": 10000,
                         "n_recent_4500": 100, "frac_recent_4500": .01})
    grid.loc[n-1, ["n_recent_4500", "frac_recent_4500"]] = [1000, .1]
    genes = pd.DataFrame({"chrom": 1, "start": pos, "end": pos+1, "gene_name": [f"A{i}" for i in range(n)],
                          "gene_id": [f"g{i}" for i in range(n)], "pLI": np.arange(n)/n})
    hits = candidates.window_hits(grid, sv, "EUR")
    genic = sv[sv.af_eur > 0].rename(columns={"af_eur": "sv_af"}).merge(
        genes[["start","gene_id","gene_name","pLI"]], on="start").rename(
            columns={"gene_id":"gene_ids","gene_name":"gene_symbols","pLI":"sv_pli"})
    genic["frac_recent_4500"], genic["tmrca_valid_bp"] = .01, 1
    candidates.write_candidates(tmp_path, "EUR", genic, genes, [hits])
    low, high, windows = [pd.read_csv(tmp_path / n, sep="\t") for n in candidates.FILES]
    assert low.gene_id.nunique() == high.gene_id.nunique() == windows.position_0based.nunique() == 100
    assert low.iloc[0].gene_id == "g0" and high.iloc[0].gene_id == "g103"
    assert windows.iloc[0].position_0based == pos[-1] and windows.iloc[-1].position_0based == pos[98]
    assert set(windows[windows["rank"] == 2].panel_key) == {"v0", "second"}
    assert "uncarried" not in set(windows.panel_key)
    candidates.write_candidates(tmp_path, "EUR", genic.iloc[:0], genes, [hits.iloc[:0]])
    assert all(pd.read_csv(tmp_path / n, sep="\t").empty for n in candidates.FILES)
    # Four consecutive lower-score windows collapse into one locus. The remaining
    # isolated windows force the search past 100 members to fill 100 distinct ranks.
    shift = np.maximum(np.arange(n)-3, 0)*10_000
    for col in ["position_0based", "window_start_0based", "window_end_exclusive"]:
        grid[col] += shift
    for frame in (sv, genic, genes):
        delta = shift[frame.start.to_numpy() // 10_000]
        frame["start"] += delta
        frame["end"] += delta
    hits = candidates.window_hits(grid, sv, "EUR", distinct=True)
    result = candidates.candidate_tables("EUR", genic, genes, [hits], distinct=True)
    assert all(table["rank"].nunique() == 100 for table in result.values())
    window_table = result[candidates.FILES[2]]
    assert window_table.member_rank.nunique() == 103
    assert window_table.loc[window_table.n_members == 4, "position_0based"].nunique() == 4


def test_rank_100_loci_extends_past_first_100_and_merges_bridges():
    spans = [(1, 0, 10), (1, 20, 30), (1, 10, 20), (1, 1, 2), (2, 0, 10)]
    spans.extend((1, x, x+2) for x in range(40, 1200, 10))
    frame = pd.DataFrame(spans, columns=["chromosome","region_start_0based","region_end_0based_exclusive"])
    ranked = candidates.rank_regions(frame, True)
    assert ranked["rank"].nunique() == 100 and len(ranked) == 103
    assert ranked["rank"].iloc[:5].tolist() == [1,1,1,1,2]
    assert tuple(ranked.iloc[0][["locus_start_0based","locus_end_0based_exclusive","n_members"]]) == (0,30,4)
