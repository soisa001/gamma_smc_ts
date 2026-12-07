import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from plot_workbench_tmrca_4500 import digest, main
from tmrca_af_histogram import GRID


def test_cached_mask_comparison(tmp_path, monkeypatch):
    dest = tmp_path/"partial_plots"/"EUR"
    dest.mkdir(parents=True)
    hard, repeat = tmp_path/"hard.bed", tmp_path/"repeat.bed"
    hard.write_text("chr1\t29999\t30000\n")
    repeat.write_text("chr1\t35000\t35001\n")
    shard = tmp_path/"chr1.sv_af.tsv.gz"
    pd.DataFrame([
        (1, 1, 30000, "long", .5), (1, 45, 20000, "other", .49),
        (1, 30000, 35000, "touch", .52), (1, 35000, 35001, "repeat", .5),
        (1, 45000, 45001, "absent", 0), (1, 55000, 55001, "uncalled", None)
    ], columns=["chrom","start","end","panel_key","af_eur"]).to_csv(shard, sep="\t", index=False)
    pd.DataFrame(dict(chromosome=[1]*5, position_0based=[0,10000,20000,30000,40000],
        frac_recent_4500=[.01,.04,.1,None,.05], max_sv_af=[.5,.5,.5,.52,.5])).to_csv(dest/GRID, sep="\t", index=False)
    (dest/"sv_plot_manifest.json").write_text(json.dumps(dict(inputs=dict(population="EUR", tmrca_sha256="grid",
        af_column="af_eur", sv_shards={str(shard): digest(shard)}), outputs={GRID:digest(dest/GRID)})))
    (dest/"plot_manifest.json").write_text(json.dumps(dict(inputs=dict(unified_inputs={},chromosomes={"1":{}}),
        outputs={"tmrca_4500.tsv.gz":"grid"})))
    monkeypatch.setattr(sys, "argv", ["plot","--merged-panel","--sv-af-histogram","--source","unused","--output",
        str(tmp_path),"--hardmask-bed",str(hard),"--giab-repeat-bed",str(repeat)])
    main()
    out = dest/"observed_sv"/"af_histogram"
    stats = pd.read_csv(out/"half_frequency.tsv", sep="\t").set_index(["unit","mask"])
    assert list(stats.total) == [4,2,4,3]
    assert list(stats.exact_half) == [2,0,4,0]
    assert list(stats.local_peak) == [True,False,True,False]
    assert "For alleles, the local peak disappears after masking." in (out/"comparison.txt").read_text()
    receipt = json.loads((out/"manifest.json").read_text())
    assert all(digest(out/name) == sha for name,sha in receipt["outputs"].items())
    cached = dest/"mask_filtered"
    cached.mkdir()
    windows = pd.read_csv(dest/GRID, sep="\t")
    windows["max_sv_af"] = [.49,.49,.49,.52,None]
    windows.iloc[::-1].to_csv(cached/GRID, sep="\t", index=False)
    (cached/"manifest.json").write_text(json.dumps(dict(inputs=dict(sv_run=receipt["inputs"]["af"],
        tracks=receipt["inputs"]["masks"]), outputs={GRID:digest(cached/GRID)})))
    (out/"comparison.txt").write_text("damaged")
    def unexpected(*args, **kwargs):
        raise AssertionError("Should reuse the masked window grid")
    monkeypatch.setattr("tmrca_af_histogram.annotate_chromosome", unexpected)
    main()
    assert digest(out/"half_frequency.tsv") == receipt["outputs"]["half_frequency.tsv"]
    shard.unlink()
    main()  # Completed histogram can be reused without the chromosome AF table.
