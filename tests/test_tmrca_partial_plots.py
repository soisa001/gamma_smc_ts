import json
from pathlib import Path
import sys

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
        assert ax.collections[-1].get_offsets()[0, 1] == .26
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
            for p in pops:
                frame["af_" + p.lower()] = 0.3
            frame.to_csv(path, sep="\t", index=False)
            result.append((path, plotter.digest(path)))
        return result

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
    (root / "AFR/chromosomes/chr22.gamma_smc.tsv").write_text("corrupt")
    with pytest.raises(ValueError, match="checksum differs"):
        plotter.main()
