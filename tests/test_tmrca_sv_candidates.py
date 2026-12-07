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
