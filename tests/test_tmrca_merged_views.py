import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

pysam = pytest.importorskip("pysam")
pytest.importorskip("fcntl")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import tmrca_cached_views as views
import tmrca_merged_views as merged
import tmrca_sv_pli as pli
from plot_workbench_tmrca_4500 import digest
from tmrca_sv_frequency import write_sv_plots
from tmrca_truvari_panel import frequency_shard
from tmrca_sv_candidates import FILES


def test_cached_merged_eur_both_masks_and_regional_plots(tmp_path, monkeypatch):
    root = tmp_path / "results"
    dest = root / "EUR"
    dest.mkdir(parents=True)
    panel = tmp_path / "panel"
    folder = panel / "chr1"
    folder.mkdir(parents=True)
    source = root / "unified_decode_4500/EUR/chromosomes"
    source.mkdir(parents=True)
    samples = source / "chr1.samples.txt"
    samples.write_text("S1\nS2\n")
    path = folder / "chr1.unified.vcf.gz"
    header = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n'
              '##INFO=<ID=UP_KEY,Number=1,Type=String,Description="Key">\n'
              '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n')
    locations = 1_000_000 + np.arange(8)*30_000
    with pysam.BGZFile(path, "wb") as f:
        f.write(header.encode())
        for i, pos in enumerate(locations):
            key = f"P.chr1.{i}" if i else "L.long"
            alt = "A"+"G"*61 if i else "<DEL>"
            info = f"UP_KEY={key}" + ("" if i else f";END={pos+12000}")
            gts = "0|1\t1|.\t0|0" if i != 7 else "0|0\t0|0\t1|1"
            f.write(f"chr1\t{pos}\tr{i}\tA\t{alt}\t.\tPASS\t{info}\tGT\t{gts}\n".encode())
    pysam.tabix_index(str(path), preset="vcf", csi=True)
    idx = Path(str(path)+".csi")
    stats = folder / "stats.json"
    stats.write_text(json.dumps({"rows": [dict(source="popped", sv_class="ALL", allele_records=7, AC_sum=14, AN_sum=36),
                                          dict(source="lenient", sv_class="ALL", allele_records=1, AC_sum=2, AN_sum=5)]}))
    (folder / "done.json").write_text(json.dumps({"artifacts": {p.name:digest(p) for p in [path,idx,stats]}}))
    cache = root / "unified_sv_af"
    cache.mkdir()
    shard = frequency_shard((panel, cache, 1, {"EUR": (samples,digest(samples))}))
    af_ref = tmp_path / "reference.tsv"
    pd.DataFrame(dict(chrom=1, start=locations-10, end=locations+40,
                      gene_id=[f"g{i}" for i in range(8)], gene_name=[f"G{i}" for i in range(8)],
                      pLI=np.arange(8)/10)).to_csv(af_ref, sep="\t", index=False)
    monkeypatch.setattr(pli,"REFERENCE",af_ref)
    pos = np.arange(140)*10_000
    grid = pd.DataFrame(dict(chromosome=1, position_0based=pos, frac_recent_4500=(pos % 170_000)/1e6,
                             n_pairs_valid=10000, n_recent_4500=(pos % 170_000)//100))
    tmrca = dest / "tmrca_4500.tsv.gz"
    grid.to_csv(tmrca,sep="\t",index=False)
    identity = dict(sha256=digest(path),size_bytes=path.stat().st_size,mtime_ns=path.stat().st_mtime_ns)
    (dest/"plot_manifest.json").write_text(json.dumps({"inputs": {
        "source": str(source), "unified_inputs":{"1":identity},
        "chromosomes":{"1":{"sample_selection":{"sha256":digest(samples)}}}}, "outputs":{tmrca.name:digest(tmrca)}}))
    hard, repeats = tmp_path / "hard.bed", tmp_path / "repeat.bed"
    hard.write_text(f"chr1\t{locations[5]}\t{locations[5]+1}\n")
    repeats.write_text(f"chr1\t{locations[6]}\t{locations[6]+1}\n")
    args = SimpleNamespace(output=root,sv_panel=panel,populations=["EUR"],threads=2,
                           merged_panel=True,hardmask_bed=hard,giab_repeat_bed=repeats)
    write_sv_plots(["EUR"],args,digest,[shard])
    views.comparison_plots(args,[root])
    observed = dest / "observed_sv"
    masked = observed / "mask_filtered"
    def read_manifest(d):
        return json.loads((d/"manifest.json").read_text())
    assert read_manifest(observed/"no_mask")["genic_svs"] == 7
    assert read_manifest(masked)["genic_svs"] == 5
    low, high, top = [pd.read_csv(masked / f, sep="\t") for f in FILES]
    assert low.gene_name.tolist() == high.gene_name.tolist()[::-1] == [f"G{i}" for i in range(5)]
    assert set(top.panel_key) == set(low.panel_key)
    assert low.sv_length_bp.tolist() == [12000,61,61,61,61]
    assert low.sv_ac.eq(2).all() and low.sv_an.eq(3).all()
    assert top.sv_af.tolist() == pytest.approx([2/3]*len(top))
    regions = masked/"regional_plots"
    manifest = read_manifest(regions)
    assert len(manifest["regions"]) == 15
    assert len(manifest["outputs"]) == 30
    assert all(digest(regions / n)==h for n,h in manifest["outputs"].items())
    assert not (root/"AFR").exists()
    def unexpected(*a,**kw):
        pytest.fail("re-read source or rendered on a cache hit")
    monkeypatch.setattr(merged, "candidate_details", unexpected)
    for out in (observed/"no_mask", masked):
        previous = read_manifest(out)
        previous["inputs"]["plot_layout"] = 3
        (out/"manifest.json").write_text(json.dumps(previous))
    views.comparison_plots(args,[root])
    assert read_manifest(masked)["inputs"]["plot_layout"] == merged.AF_PLOT_LAYOUT
    monkeypatch.setattr(merged, "read_sv_table", unexpected)
    monkeypatch.setattr(merged, "manhattan", unexpected)
    views.comparison_plots(args,[root])
