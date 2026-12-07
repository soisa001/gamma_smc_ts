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


def test_replay_uses_merged_vcf_and_remaps_population_pairs(tmp_path, monkeypatch):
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
    root, chroms = replay.prepare_replay(["AFR"], args)
    assert chroms == [22]
    result = Path(root)/"AFR/chromosomes"
    record = json.loads((result/"chr22.plot-input.json").read_text())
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
    with merged.open("ab") as f:
        f.write(b"corrupt")
    with pytest.raises(ValueError, match="checksum"):
        replay.prepare_replay(["AFR"], args)
