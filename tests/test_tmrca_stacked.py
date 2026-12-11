import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("fcntl")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import tmrca_stacked as stack
from plot_workbench_tmrca_4500 import main


def test_six_stacks_include_unannotated_and_offscale_windows(tmp_path, monkeypatch):
    for i, pop in enumerate(stack.POPS):
        dest = tmp_path/pop
        masked = dest/"mask_filtered"
        masked.mkdir(parents=True)
        chrom = np.repeat(list(stack.CHROMS), 5)
        row = np.arange(len(chrom))
        frac = ((row*7 % 31)+i)/1000.
        frac[[5,6,7]] = [np.nan, .18 if i == 5 else .015, .25]
        data = pd.DataFrame(dict(chromosome=chrom, position_0based=row%5*10000,
                                 frac_recent_4500=frac, max_sv_af=np.where(row%3, row/110, np.nan)))
        data.loc[data.chromosome.eq(2), "position_0based"] += 135440000
        data["n_recent_4500"] = np.round(frac * 10000)
        data["n_pairs_valid"] = 10000
        path = masked/stack.GRID
        data.to_csv(path, sep="\t", index=False)
        tmrca = dict(inputs=dict(chromosomes=dict.fromkeys(map(str, stack.CHROMS)), popped_inputs={},
                                 threshold_years=4500, step_bp=10000), outputs={"tmrca_4500.tsv.gz":"grid"})
        (dest/"plot_manifest.json").write_text(json.dumps(tmrca))
        receipt = dict(inputs=dict(tracks=[], sv_run=dict(population=pop, panel_source="popped", tmrca_sha256="grid")),
                       outputs={stack.GRID:stack.digest(path)})
        (masked/"manifest.json").write_text(json.dumps(receipt))
    expected = [pd.read_csv(tmp_path/p/"mask_filtered"/stack.GRID, sep="\t").frac_recent_4500.quantile(.99)
                for p in stack.POPS]
    def inspect(fig, dest, stem):
        for idx, ax in enumerate(fig.axes[:6]):
            assert ax.get_title(loc="left") == stack.POPS[idx]
            assert ax.get_ylim() == (0, .05)
            assert ax.lines[0].get_ydata()[0] == pytest.approx(expected[idx])
            assert ax.lines[0].get_linestyle() == "--"
            points = ax.collections[0]
            assert len(points.get_offsets()) == len(chrom)-2-(idx == 5)
            if stem == stack.STEMS[1]:
                assert np.allclose(points.get_facecolors()[0], stack.mpl.colors.to_rgba(stack.UNMEASURED))
        assert [t.get_text() for t in fig.axes[5].get_xticklabels()] == list(map(str,stack.CHROMS))
        original_save(fig, dest, stem)
    original_save = stack.save
    monkeypatch.setattr(stack, "save", inspect)
    monkeypatch.setattr(sys, "argv", ["plot","--stack-manhattans","--popped-panel","--sv-panel","unused",
                                     "--output", str(tmp_path), "--source","unused"])
    main()
    output = tmp_path/"stacked_manhattans"
    assert len(list(output.glob("*.pdf"))) == len(list(output.glob("*.png"))) == 2
    stats = pd.read_csv(output/"cutoffs.tsv", sep="\t")
    np.testing.assert_allclose(stats.cutoff_fraction, expected)
    assert stats.valid_windows.eq(len(chrom)-1).all()
    monkeypatch.setattr(stack, "load_grid", lambda *_: pytest.fail("reread on cache hit"))
    main()
    monkeypatch.setattr(sys, "argv", ["plot","--stacked-peak-genes","--popped-panel","--sv-panel","unused",
                                     "--output", str(tmp_path), "--source","unused"])
    main()
    peaks = pd.read_csv(output/"peaks_above_p99.tsv", sep="\t")
    first = peaks.loc[peaks["rank"].eq(1)]
    assert first.population.tolist() == list(stack.POPS)
    assert first.peak_position_1based.eq(135460001).all() and first.peak_percent.eq(25).all()
    eur = first.loc[first.population.eq("EUR")].iloc[0]
    assert "ZRANB3" in eur.peak_window_genes.split("|") and eur.prior_locus_label == "LCT"
