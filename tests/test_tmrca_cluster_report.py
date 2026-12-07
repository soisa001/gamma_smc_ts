import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import plot_workbench_tmrca_4500 as runner
import tmrca_cluster_report as report


def test_cached_eur_clusters_strict_centered_and_disjoint(tmp_path, monkeypatch):
    dest = tmp_path / "partial_plots/EUR"
    dest.mkdir(parents=True)
    path = dest / "tmrca_4500.tsv.gz"
    grid = pd.DataFrame({
        "population": ["EUR"] * 9, "chromosome": [2]*8 + [13],
        "position_0based": [0,10000,20000,30000,40000,50000,60000,80000,114360000],
        "frac_recent_4500": [.013,.02,.02,.012,.03,None,.013,.014,.02],
    })
    grid["n_recent_4500"] = (grid.frac_recent_4500*10000).astype("Int64")
    grid["n_pairs_valid"] = 10000
    grid.to_csv(path, sep="\t", index=False)
    (dest/"plot_manifest.json").write_text(json.dumps({"inputs":{"unified_inputs":{}, "step_bp":10000,
        "threshold_years":4500, "chromosomes":{"2":{}, "13":{}}}, "outputs":{path.name:runner.digest(path)}}))
    bed = tmp_path/"genes.bed"
    bed.write_text("chr2\t1\t2\tA\nchr2\t5000\t6000\tB\nchr2\t25000\t35000\tTOUCH\n")
    monkeypatch.setattr(report,"TRACKS",[bed])
    monkeypatch.setattr(sys,"argv",["plot","--output",str(tmp_path),"--source","unused","--merged-panel",
                                    "--populations","EUR","--cluster-cutoff","0.012","--annotate-peaks"])
    runner.main()
    target = dest/"tmrca_clusters_gt1p2pct.tsv"
    result = pd.read_csv(target, sep="\t", keep_default_na=False)
    assert result.n_strides.tolist() == [1,3,1,1,1]
    assert result.iloc[0].peak_position_1based == 40001
    first = result.iloc[1]
    assert (first.start_1based, first.end_1based_inclusive, first.peak_position_1based) == (1,25000,10001)
    assert (first.overlapping_genes, first.peak_window_genes) == ("A|B","B")
    assert result.loc[result.chromosome == 13,"end_1based_inclusive"].item() == 114364328
    assert result.iloc[0].overlapping_genes == ""
    receipt = json.loads(target.with_suffix(".json").read_text())
    assert receipt["chromosomes"] == [2,13]
    for ext in (".png", ".pdf"):
        figure = dest / (target.stem + "_ymax5pct_annotated" + ext)
        assert receipt["figures"][figure.name] == runner.digest(figure)
    path.write_bytes(b"damaged")
    with pytest.raises(ValueError,match="checksum mismatch"):
        runner.main()
