import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("fcntl")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import tmrca_allele_heatmap as hm
from plot_workbench_tmrca_4500 import main


def test_one_count_per_alt_and_centered_boundaries(tmp_path, monkeypatch):
    monkeypatch.setattr(hm, "CHROMS", [1])
    hard, repeat = tmp_path/"hard.bed", tmp_path/"repeats.bed"
    hard.write_text("chr1\t14000\t14001\n")
    repeat.write_text("chr1\t3000\t3001\n")
    tracks = [dict(path=str(p), sha256=hm.digest(p)) for p in (hard, repeat)]
    for pop in hm.POPS:
        dest = tmp_path/pop
        (dest/"mask_filtered").mkdir(parents=True)
        grid = dest/"tmrca_4500.tsv.gz"
        pd.DataFrame(dict(chromosome=1, position_0based=[0,10000,20000,30000],
                          frac_recent_4500=[.01,.05,.2,np.nan])).to_csv(grid, sep="\t", index=False)
        af = dest/"chr1.sv_af.tsv.gz"
        pd.DataFrame(dict(chrom=1, panel_key=list("abcdefgh"),
                     start=[4999,5000,5000,15000,25000,35000,0,1],
                     end=[14400,5001,5001,15001,25001,35001,1,2],
                     **{"af_"+pop.lower():[.1,.5,.8,1,.7,.7,0,np.nan]})).to_csv(af, sep="\t", index=False)
        sv_run = dict(panel_source="original popped", population=pop, sv_shards={str(af):hm.digest(af)},
                      tmrca_sha256=hm.digest(grid))
        (dest/"plot_manifest.json").write_text(json.dumps(dict(inputs=dict(chromosomes={"1":{}},popped_inputs={},
            step_bp=10000,threshold_years=4500),outputs={grid.name:hm.digest(grid)})))
        (dest/"sv_plot_manifest.json").write_text(json.dumps(dict(inputs=sv_run)))
        (dest/"mask_filtered/manifest.json").write_text(json.dumps(dict(inputs=dict(sv_run=sv_run,tracks=tracks))))

    render = hm.draw
    def check(tmp, pops, totals, mode, norm):
        for pop in pops:
            full = totals[pop][mode,"full"]
            assert full[4,5] == int(mode == "unmasked")  # overlapping two windows, counted at start only
            assert full[20,25] == full[20,40] == full[80,49] == 1
            assert full.sum() == (4 if mode == "unmasked" else 3)
            assert totals[pop][mode,"zoom"][-1].sum() == 2  # includes y == 5%
        render(tmp, pops, totals, mode, norm)
    monkeypatch.setattr(hm, "draw", check)
    monkeypatch.setattr(sys, "argv", ["plot","--source","unused","--output",str(tmp_path),"--popped-panel",
                                     "--sv-panel","unused","--sv-allele-heatmap"])
    main()
    out = tmp_path/"sv_allele_heatmaps"
    counts = pd.read_csv(out/"allele_counts.tsv", sep="\t")
    assert counts.plotted.tolist() == [4,3]*6
    assert counts.no_stride.eq(1).all() and counts.missing_tmrca.eq(1).all()
    assert len(list(out.glob("*.pdf"))) == len(list(out.glob("*.png"))) == 2
    monkeypatch.setattr(hm, "read_sv_table", lambda *_: pytest.fail("reread alleles on cache hit"))
    main()
