import base64
from itertools import combinations, islice
import json
from pathlib import Path
import random
import re
import shutil
import sys
from types import SimpleNamespace

import pytest

crc32c = pytest.importorskip("google_crc32c")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import replay_tmrca_4500 as replay


def test_full_autosomal_replay_requires_chr22_receipt_and_vcf(tmp_path):
    for chrom in range(1, 23):
        folder = tmp_path / f"chr{chrom}"
        folder.mkdir()
        if chrom < 22:
            (folder / "done.json").touch()
            (folder / f"chr{chrom}.unified.vcf.gz").touch()
    folder = tmp_path / "chr22"
    with pytest.raises(FileNotFoundError, match=re.escape(str(folder / "done.json"))):
        replay.merged_chromosomes(tmp_path)
    (folder / "done.json").touch()
    with pytest.raises(FileNotFoundError, match=re.escape(str(folder / "chr22.unified.vcf.gz"))):
        replay.merged_chromosomes(tmp_path)
    (folder / "chr22.unified.vcf.gz").touch()
    assert replay.merged_chromosomes(tmp_path) == list(range(1, 23))


@pytest.mark.parametrize("popped", [False, True], ids=["merged", "original-popped"])
def test_replay_uses_selected_panel_and_remaps_population_pairs(tmp_path, monkeypatch, popped):
    binary = Path(replay.__file__).resolve().parents[1] / "bin/gamma_smc"
    if sys.platform != "linux" or not binary.is_file():
        pytest.skip("Linux native decoder required")
    source = tmp_path/"original"
    remote = source/"results_10k/AFR/chromosomes"
    remote.mkdir(parents=True)
    samples = [f"S{i:03}" for i in range(76)]
    panel_names = list(reversed(samples[1:]))
    panel = tmp_path/"panel"
    (panel/"chr22").mkdir(parents=True)
    vcf = tmp_path/"unified.vcf"
    rng = random.Random(1729)
    with vcf.open("w") as handle:
        handle.write("##fileformat=VCFv4.2\n##contig=<ID=chr22,length=30001>\n"
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        handle.write('##INFO=<ID=UP_KEY,Number=1,Type=String,Description="Unified key">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(panel_names)+"\n")
        for pos in range(10, 30000, 2000):
            gts = [rng.choice(["0|0", "1|0", "0|1", "1|1"]) for s in panel_names]
            handle.write(f"chr22\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t"+"\t".join(gts)+"\n")
        handle.write("chr22\t29500\t.\tA\t" + "A"*60 + "\t.\tPASS\tUP_KEY=P.chr22.1\tGT\t"
                     + "\t".join(["0|1"] * len(panel_names))+"\n")
    pysam = pytest.importorskip("pysam")
    merged = panel/"chr22/chr22.unified.vcf.gz"
    pysam.tabix_compress(str(vcf), str(merged))
    pysam.tabix_index(str(merged), preset="vcf", csi=True)
    (merged.parent/"done.json").write_text(json.dumps({"artifacts": {merged.name: replay.sha256_file(merged)}}))
    sample_list = remote/"chr22.samples.txt"
    sample_list.write_text("\n".join(samples)+"\n")
    pairs = remote/"chr22.pairs.tsv"
    with pairs.open("w") as f:
        for a,b in islice(combinations(range(152), 2), 11_000):
            f.write(f"{a}\t{b}\t{samples[a//2]}.{a%2}\t{samples[b//2]}.{b%2}\n")
    decoder = dict(threshold_years=10000, threshold_years_all=[10000,50000], recent_call="mean",
                   n_random_pairs=11000, stride_bp=10000, pair_selection="random_haplotype_pairs",
                   theta=.00075, rho_over_theta=.8, mutation_rate=1.25e-8, generation_time=25,
                   cache_size_bp=1000, pair_block=256, exp10="accurate", backward_alignment="fixed",
                   exclude_within=False)
    original = dict(contract=dict(chromosome=22, population="AFR", decoder=decoder, mask=None,
                    input=dict(uri="gs://never-read/bubbles.bcf")),
                    pairs_manifest=dict(n_pairs=11000,sha256=replay.sha256_file(pairs)),
                    sample_selection=dict(sha256=replay.sha256_file(sample_list)),
                    summary=dict(n_output_positions=4), bitmatrix=None)
    hardmask = tmp_path/"excluded.bed"
    hardmask.write_text("chr22\t1\t4\n")
    callable_bed = tmp_path/"expected.bed"
    replay.build_workbench_callable_mask(hardmask_path=hardmask, contig="chr22", sequence_length=30001,
        output_path=callable_bed, audit_path=tmp_path/"expected.json")
    mask_crc = base64.b64encode(crc32c.value(hardmask.read_bytes()).to_bytes(4,"big")).decode()
    original["contract"]["mask"] = dict(uri="gs://data/excluded.bed", source_semantics="excluded_intervals_complemented",
        cloud_fingerprint=f"2 {hardmask.stat().st_size} {mask_crc}", source_local_path=str(hardmask),
        local_path=str(tmp_path/"absent.bed"))
    original["mask"] = dict(callable_sha256=replay.sha256_file(callable_bed), contig="chr22", sequence_length=30001)
    (remote/"chr22.complete.json").write_text(json.dumps(original))
    def sync(uri, dest, pattern, flags):
        folder = source/uri.removeprefix("gs://original/")
        assert folder == remote
        dest.mkdir(parents=True, exist_ok=True)
        for file in folder.iterdir():
            if re.fullmatch(pattern, file.name):
                shutil.copyfile(file, dest/file.name)
    monkeypatch.setattr(replay, "sync", sync)
    monkeypatch.setattr(replay, "CHROMS", [22])
    args = SimpleNamespace(output=tmp_path, source="gs://original/results_10k", project_args=[],
                           threads=2, sv_panel=panel)
    input_path = merged
    if popped:
        import tmrca_popped_panel as raw
        args.popped_panel = True
        uri = raw.SOURCE_TEMPLATE.format(chrom=22)
        input_path = panel / uri.split("/")[-1]
        with pysam.VariantFile(vcf) as reader, pysam.VariantFile(input_path, "wb", header=reader.header) as writer:
            for rec in reader:
                writer.write(rec)
        crc = base64.b64encode(crc32c.value(input_path.read_bytes()).to_bytes(4, "big")).decode()
        identity = {"uri": uri, "cloud_fingerprint": f"2 {input_path.stat().st_size} {crc}"}
        monkeypatch.setattr(raw, "source_identity", lambda c, flags: identity)
    if popped:
        from copy import copy
        merged_args = copy(args)
        merged_args.popped_panel = False
        merged_args.output = tmp_path/"donor"
        replay.prepare_replay(["AFR"], merged_args)
        args.reuse_merged_decodes = merged_args.output
    root, chroms = replay.prepare_replay(["AFR"], args)
    assert chroms == [22]
    result = Path(root)/"AFR/chromosomes"
    record = json.loads((result/"chr22.plot-input.json").read_text())
    if popped:
        assert record["popped_sv_input"] == identity
        assert record["decode_origin"]["input"]["path"] == str(merged)
        import pandas as pd
        af = pd.read_csv(tmp_path / "popped_sv_af/AFR/chr22.sv_af.tsv.gz", sep="\t")
        assert af.af_afr.tolist() == [.5]
        from plot_workbench_tmrca_4500 import plot_completed
        import tmrca_sv_pli as pli
        from tmrca_cached_views import comparison_plots
        ref = tmp_path / "genes.tsv"
        ref.write_text("chrom\tstart\tend\tgene_id\tgene_name\tpLI\n22\t29400\t30000\tg1\tLow\t0.1\n"
                       "22\t29000\t29900\tg2\tHigh\t0.99\n")
        monkeypatch.setattr(pli, "REFERENCE", ref)
        snapshot = SimpleNamespace(output=tmp_path / "partial_plots", source=args.source, sv_panel=panel,
                                   popped_panel=True, chromosomes=[22], populations=["AFR"], threads=2)
        snapshot.output.mkdir()
        plot_completed(snapshot, Path(root))
        assert (snapshot.output / "AFR/tmrca_4500_by_sv_af_ymax5pct.pdf").is_file()
        assert (snapshot.output / "AFR/sv_pli_vs_tmrca_4500.png").is_file()
        snapshot.hardmask_bed = snapshot.giab_repeat_bed = hardmask
        comparison_plots(snapshot, [snapshot.output])
        filtered = snapshot.output / "AFR/mask_filtered"
        high = pd.read_csv(filtered / "top100_highest_gene_pli_with_sv.tsv", sep="\t")
        low = pd.read_csv(filtered / "top100_lowest_gene_pli_with_sv.tsv", sep="\t")
        top = pd.read_csv(filtered / "top100_highest_tmrca_windows_with_sv.tsv", sep="\t")
        assert high.gene_id.tolist() == ["g2", "g1"] and low.gene_id.tolist() == ["g1", "g2"]
        assert high["rank"].tolist() == low["rank"].tolist() == [1, 1]
        assert (filtered/"regional_plots"/"top100_highest_gene_pli_with_sv.rank01.pdf").is_file()
        assert (snapshot.output/"AFR/observed_sv/no_mask/sv_af_vs_tmrca_4500.png").is_file()
        from tmrca_af_histogram import run_histograms
        from tmrca_cluster_report import report_clusters
        run_histograms(snapshot)
        assert "original popped panel" in (snapshot.output/"AFR/observed_sv/af_histogram/comparison.txt").read_text()
        snapshot.cluster_cutoff, snapshot.annotate_peaks = .012, True
        report_clusters(snapshot)
        assert (snapshot.output/"AFR/tmrca_clusters_gt1p2pct_ymax5pct_annotated.pdf").is_file()
        assert top.position_0based.tolist() == [30000]
        assert top.sv_length_bp.tolist() == [59] and top.sv_af.tolist() == [.5]
        assert top.sv_end_0based_exclusive.iloc[0] - top.sv_start_0based.iloc[0] == 1
    else:
        assert record["contract"]["input"]["path"] == str(merged)
    run = json.loads((result/"chr22.gamma_smc.tsv.run.json").read_text())
    assert run["input_path"] == str(merged)
    assert (result/"chr22.samples.txt").read_text().splitlines() == panel_names
    assert record["pairs_manifest"]["selection"] == "manifest_subset"
    def identities(path):
        return {frozenset(row.split("\t")[2:4]) for row in path.read_text().splitlines() if not row.startswith("#")}
    used = identities(result/"chr22.decoded_pairs.tsv")
    assert len(used) == 10000 and used <= identities(pairs)
    table = replay.chromosome_table(result, record, 22)
    assert table.frac_recent_4500.between(0, 1).all()
    assert len(table) == 4
    # Fewer transferable pairs than requested: draw exactly 10,000 on the matched panel.
    pairs.write_text("\n".join(pairs.read_text().splitlines()[:10000]) + "\n")
    original["pairs_manifest"] = dict(n_pairs=10000, sha256=replay.sha256_file(pairs))
    original["contract"]["decoder"]["n_random_pairs"] = 10000
    (remote/"chr22.complete.json").write_text(json.dumps(original))
    replay.prepare_replay(["AFR"], args)
    record = json.loads((result/"chr22.plot-input.json").read_text())
    assert record["pairs_manifest"]["selection"] == "new_panel_draw"
    assert len(identities(result/"chr22.decoded_pairs.tsv")) == 10000
    monkeypatch.setattr(replay, "replay_one", lambda *args: pytest.fail("replayed a completed chromosome"))
    replay.prepare_replay(["AFR"], args)
    if popped:
        monkeypatch.setattr(replay, "cloud_object", lambda *args: pytest.fail("restaged a cached chromosome"))
        monkeypatch.setattr(raw, "extract_af", lambda *args: pytest.fail("rescanned a cached BCF"))
        replay.prepare_replay(["AFR"], args)
        return
    with merged.open("ab") as f:
        f.write(b"corrupt")
    with pytest.raises(ValueError, match="checksum"):
        replay.prepare_replay(["AFR"], args)

def test_popped_allele_specific_af_and_size_bounds(tmp_path):
    import pandas as pd
    import pysam
    import tmrca_popped_panel as raw
    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=50000)
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("B")
    header.add_sample("A")
    bcf = tmp_path / "popped.bcf"
    with pysam.VariantFile(bcf, "wb", header=header) as writer:
        r = writer.new_record(contig="chr1", start=199, alleles=("G", "G"+"A"*50, "G"+"T"*9999,
                                                                   "G"+"C"*10000, "G"+"A"*49))
        r.samples["A"]["GT"] = (1, 2)
        r.samples["B"]["GT"] = (3, None)
        writer.write(r)
    sample = tmp_path / "samples"
    sample.write_text("A\nB\n")
    sig = {"EUR": {"samples": replay.sha256_file(sample)}}
    raw.extract_af(bcf, tmp_path, 1, sig, {"EUR": sample}, 2)
    result = pd.read_csv(tmp_path / "EUR/chr1.sv_af.tsv.gz", sep="\t")
    assert result.sv_length_bp.tolist() == [50, 9999]
    assert result.sv_an.tolist() == [3, 3] and result.sv_ac.tolist() == [1, 1]
    assert result.af_eur.tolist() == pytest.approx([1/3, 1/3])
    assert result.start.tolist() == [200, 200] and result.end.tolist() == [201, 201]
