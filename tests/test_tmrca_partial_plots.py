import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("fcntl")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import plot_workbench_tmrca_4500 as plotter


def test_cached_replot_caps_view_and_preserves_peaks(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    dest = tmp_path / "partial_plots" / "EUR"
    dest.mkdir(parents=True)
    table = pd.DataFrame(dict(chromosome=[1, 22], position_0based=[0, 0],
                              frac_recent_4500=[.02, .26], max_sv_af=[0, .9]))
    hashes = {}
    for stem, receipt in [("tmrca_4500", "plot_manifest.json"), ("tmrca_4500_by_sv_af", "sv_plot_manifest.json")]:
        path = dest / f"{stem}.tsv.gz"
        table.to_csv(path, sep="\t", index=False)
        hashes[path.name] = plotter.digest(path)
        (dest / receipt).write_text(json.dumps({"outputs": {path.name: hashes[path.name]},
            "inputs": {"tmrca_sha256": hashes["tmrca_4500.tsv.gz"]}}))

    def check_figure(fig, path, **kwargs):
        ax = fig.axes[0]
        assert ax.get_ylim() == (0, .05)
        cutoff, = [line for line in ax.lines if line.get_linestyle() == "--"]
        assert cutoff.get_color() == "#c62828"
        np.testing.assert_allclose(cutoff.get_ydata(), [.2576, .2576])
        if "by_sv_af" in Path(path).stem:
            assert ax.collections[0].get_zorder() > cutoff.get_zorder()
        assert max(group.get_offsets()[:, 1].max() for group in ax.collections) == .26
        Path(path).write_bytes(b"verified")

    monkeypatch.setattr(Figure, "savefig", check_figure)
    assert plotter.replot_cached_population((dest, "EUR")) == 2
    assert len(list(dest.glob("*_ymax5pct.*"))) == 4
    assert all(plotter.digest(dest / name) == sha for name, sha in hashes.items())


def test_plot_completed_uses_population_specific_receipts(tmp_path, monkeypatch):
    import tmrca_truvari_panel as panel

    root = tmp_path / "unified_decode_4500"
    merged = tmp_path / "panel"
    source = "gs://example/decodes"
    for pop, chrom in [("AFR", 1), ("EUR", 1), ("AFR", 22)]:
        folder = root / pop / "chromosomes"
        folder.mkdir(parents=True, exist_ok=True)
        stem = f"chr{chrom}"
        shard = merged / stem
        shard.mkdir(parents=True, exist_ok=True)
        (shard / "done.json").write_text(json.dumps({"artifacts": {f"{stem}.unified.vcf.gz": stem}}))
        inputs = dict(mode="unified_truvari", cutoff_years=4500, step_bp=10000, seed=1729,
                      n_selected=10000, source=source, input={"sha256": stem})
        samples = folder / f"{stem}.samples.txt"
        samples.write_text("sample-1\n")
        summary = folder / f"{stem}.gamma_smc.tsv"
        summary.write_text("position_0based\tposition_1based\tn_pairs\tn_recent_4500\tfrac_recent_4500\n"
                           "0\t1\t10000\t100\t0.01\n10000\t10001\t10000\t0\t0\n")
        decoder = dict(threshold_years=4500, recent_call="mean", stride_bp=10000,
                       n_random_pairs=10000, pair_selection="random_haplotype_pairs")
        record = folder / f"{stem}.plot-input.json"
        record.write_text(json.dumps(dict(
            contract=dict(population=pop, chromosome=chrom, input=inputs["input"], decoder=decoder),
            pairs_manifest={"n_pairs": 10000}, bitmatrix=None,
            summary=dict(n_output_positions=2, sha256=plotter.digest(summary)),
            sample_selection={"sha256": plotter.digest(samples)})))
        outputs = {p.name: plotter.digest(p) for p in (samples, summary, record)}
        (folder / f"{stem}.replay.json").write_text(json.dumps(dict(inputs=inputs, outputs=outputs)))
    pending = root / "EUR/chromosomes/chr22.gamma_smc.tsv"
    pending.write_text("in progress")
    group_calls = []

    def make_shards(pops, args, sync):
        group_calls.append((tuple(pops), tuple(args.chromosomes)))
        cache = args.output / "unified_sv_af"
        cache.mkdir(exist_ok=True)
        result = []
        for chrom in args.chromosomes:
            path = cache / f"chr{chrom}.sv_af.tsv.gz"
            frame = pd.DataFrame(dict(chrom=[chrom], start=[50], end=[9000], panel_key=["sv1"]))
            if chrom == 1:
                frame.loc[1] = [chrom, 399, 400, "unmasked"]
            for p in pops:
                frame["af_" + p.lower()] = [.8, .3] if chrom == 1 else [.8]
            frame.to_csv(path, sep="\t", index=False)
            result.append((path, plotter.digest(path)))
        return result

    import tmrca_sv_pli as pli
    reference = tmp_path / "genes.tsv"
    reference.write_text("chrom\tstart\tend\tgene_id\tgene_name\tpLI\n"
                         "1\t0\t10000\tg1\tA\t0.9\n22\t0\t10000\tg2\tB\t0.1\n")
    monkeypatch.setattr(pli, "REFERENCE", reference)
    monkeypatch.setattr(panel, "panel_shards", make_shards)
    monkeypatch.setattr(sys, "argv", ["plot", "--source", source, "--output", str(tmp_path),
                                     "--plot-completed", "--sv-panel", str(merged)])
    plotter.main()
    dest = tmp_path / "partial_plots"
    assert (dest / "coverage.tsv").read_text().splitlines()[1:] == [
        "AFR\t2\t1,22", "AMR\t0\t", "EAS\t0\t", "EUR\t1\t1", "MID\t0\t", "SAS\t0\t"]
    assert group_calls == [(("AFR", "EUR"), (1,)), (("AFR",), (22,))]
    for pop, chroms in [("AFR", {1, 22}), ("EUR", {1})]:
        frame = pd.read_csv(dest / pop / "tmrca_4500_by_sv_af.tsv.gz", sep="\t")
        assert set(frame.chromosome) == chroms
        for name in ["tmrca_4500", "tmrca_4500_by_sv_af", "sv_af_vs_tmrca_4500", "sv_pli_vs_tmrca_4500"]:
            for ext in ["png", "pdf"]:
                assert (dest / pop / f"{name}.{ext}").stat().st_size > 0
    assert pending.read_text() == "in progress"
    assert not (tmp_path / "AFR").exists()
    import tmrca_cached_views as views
    hard, repeats = tmp_path / "hard.bed", tmp_path / "repeats.bed"
    hard.write_text("chr1\t400\t401\n")
    repeats.write_text("22\t700\t701\n")
    options = ["plot", "--source", source, "--output", str(tmp_path), "--replot-sv",
               "--hardmask-bed", str(hard), "--giab-repeat-bed", str(repeats)]
    with monkeypatch.context() as patch:
        patch.setattr(sys, "argv", options)
        # Simulate a pre-axis-change cache. Migration must use the saved tables.
        for name in views.VIEWS:
            path = dest / "AFR" / name
            saved = json.loads(path.read_text())
            saved.pop("plot_layout")
            path.write_text(json.dumps(saved))
        plotter.main()
        filtered = dest / "AFR/mask_filtered"
        frame = pd.read_csv(filtered / "tmrca_4500_by_sv_af.tsv.gz", sep="\t")
        assert frame.loc[frame.chromosome.eq(1), "max_sv_panel_key"].dropna().tolist() == ["unmasked"]
        assert frame.loc[frame.chromosome.eq(22), "sv_status"].eq("no_overlap").all()
        saved = json.loads((filtered / "manifest.json").read_text())
        assert (saved["genic_svs"], saved["retained_genic_svs"]) == (3, 1)
        assert len(saved["outputs"]) == 9
        assert all(plotter.digest(filtered / n) == h for n, h in saved["outputs"].items())
        patch.setattr(views, "mask_index", lambda *a: pytest.fail("mask cache miss"))
        patch.setattr(views, "read_sv_table", lambda *a: pytest.fail("allele cache miss"))
        plotter.main()
    (root / "AFR/chromosomes/chr22.gamma_smc.tsv").write_text("corrupt")
    with pytest.raises(ValueError, match="checksum differs"):
        plotter.main()



def test_heatmaps_have_sv_on_x_and_tmrca_on_y(tmp_path, monkeypatch):
    from tmrca_sv_frequency import AF_COLORS, heatmap
    from matplotlib.figure import Figure

    def check(fig, *args, **kwargs):
        zoom, full = fig.axes[:2]
        assert zoom.get_xlim() == full.get_xlim() == (0, 1)
        assert zoom.get_ylim() == (0, .05) and full.get_ylim() == (0, 1)
        assert "TMRCA" in zoom.get_ylabel()
        assert "frequency" in fig._supxlabel.get_text()
        assert all(ax.collections[0].cmap is AF_COLORS for ax in (zoom, full))
        bins = np.asarray(zoom.collections[0].get_array().filled(0)).reshape(20, 50)
        assert bins[-1, 40] == 1 and bins.sum() == 1
    monkeypatch.setattr(Figure, "savefig", check)
    heatmap(pd.DataFrame({"max_sv_af": [.81, .4], "frac_recent_4500": [.05, .12]}), "EUR", tmp_path)


def test_manhattan_paints_global_af_order(tmp_path, monkeypatch):
    import tmrca_sv_frequency as sv

    def capture(fig, ax, *args):
        points, = ax.collections
        expected = [sv.mpl.colors.to_rgba(sv.UNMEASURED), *sv.AF_COLORS([.05, .6, 1.])]
        np.testing.assert_allclose(points.get_facecolors(), expected)
        np.testing.assert_array_equal(points.get_offsets()[:, 0], [0, 30000, 20000, 10000])
        assert [tick.get_text() for tick in ax.get_xticklabels()] == ["1", "2"]
        sv.plt.close(fig)

    monkeypatch.setattr(sv, "save_manhattan", capture)
    data = pd.DataFrame(dict(chromosome=[2,1,2,1], position_0based=[10000,10000,0,0],
                             max_sv_af=[.05,1.,.6,np.nan], frac_recent_4500=[.01]*4))
    sv.manhattan(data, "EUR", tmp_path)
