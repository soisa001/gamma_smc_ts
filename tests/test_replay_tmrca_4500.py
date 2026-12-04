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


def test_missing_cutoff_replays_original_pairs_then_resumes(tmp_path, monkeypatch):
    binary = Path(replay.__file__).resolve().parents[1] / "bin/gamma_smc"
    if sys.platform != "linux" or not binary.is_file():
        pytest.skip("Linux native decoder required")
    source = tmp_path/"original"
    remote = source/"results_10k/AFR/chromosomes"
    remote.mkdir(parents=True)
    hist = source/"results/AFR/chromosomes"
    hist.mkdir(parents=True)
    samples = [f"S{i:03}" for i in range(74)]
    vcf = tmp_path/"original.vcf"
    rng = random.Random(1729)
    with vcf.open("w") as handle:
        handle.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=30001>\n"
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)+"\n")
        for pos in range(10, 30000, 2000):
            gts = [rng.choice(["0|0", "1|0", "0|1", "1|1"]) for s in samples]
            handle.write(f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t"+"\t".join(gts)+"\n")
    pysam = pytest.importorskip("pysam")
    bcf = tmp_path/"original.bcf"
    with pysam.VariantFile(vcf) as original, pysam.VariantFile(bcf, "wb", header=original.header) as out:
        for row in original:
            out.write(row)
    sample_list = remote/"chr1.samples.txt"
    sample_list.write_text("\n".join(samples)+"\n")
    pairs = remote/"chr1.pairs.tsv"
    with pairs.open("w") as f:
        for a,b in islice(combinations(range(148), 2), 10_300):
            f.write(f"{a}\t{b}\t{samples[a//2]}.{a%2}\t{samples[b//2]}.{b%2}\n")
    crc = base64.b64encode(crc32c.value(bcf.read_bytes()).to_bytes(4,"big")).decode()
    decoder = dict(threshold_years=10000, threshold_years_all=[10000,50000], recent_call="mean",
                   n_random_pairs=10300, stride_bp=10000, pair_selection="random_haplotype_pairs",
                   theta=.00075, rho_over_theta=.8, mutation_rate=1.25e-8, generation_time=25,
                   cache_size_bp=1000, pair_block=256, exp10="accurate", backward_alignment="fixed",
                   exclude_within=False)
    original = dict(contract=dict(chromosome=1, population="AFR", decoder=decoder, mask=None,
                    input=dict(uri="gs://data/chr1.bcf", local_path=str(bcf),
                               cloud_fingerprint=f"1 {bcf.stat().st_size} {crc}")),
                    pairs_manifest=dict(n_pairs=10300,sha256=replay.sha256_file(pairs)),
                    sample_selection=dict(sha256=replay.sha256_file(sample_list)),
                    summary=dict(n_output_positions=4), bitmatrix=None)
    hardmask = tmp_path/"excluded.bed"
    hardmask.write_text("chr1\t1\t4\n")
    callable_bed = tmp_path/"expected.bed"
    replay.build_workbench_callable_mask(hardmask_path=hardmask, contig="chr1", sequence_length=30001,
        output_path=callable_bed, audit_path=tmp_path/"expected.json")
    mask_crc = base64.b64encode(crc32c.value(hardmask.read_bytes()).to_bytes(4,"big")).decode()
    original["contract"]["mask"] = dict(uri="gs://data/excluded.bed", source_semantics="excluded_intervals_complemented",
        cloud_fingerprint=f"2 {hardmask.stat().st_size} {mask_crc}", source_local_path=str(hardmask),
        local_path=str(tmp_path/"absent.bed"))
    original["mask"] = dict(callable_sha256=replay.sha256_file(callable_bed), contig="chr1", sequence_length=30001)
    for dest in (remote,hist):
        (dest/"chr1.complete.json").write_text(json.dumps(original))
    def sync(uri, dest, pattern, flags):
        folder = source/uri.removeprefix("gs://original/")
        for file in folder.iterdir():
            if re.fullmatch(pattern, file.name):
                shutil.copyfile(file, dest/file.name)
    monkeypatch.setattr(replay, "sync", sync)
    monkeypatch.setattr(replay.subprocess, "check_output", lambda *a, **k: "gs://original/results/AFR/\n")
    monkeypatch.setattr(replay, "CHROMS", [1])
    args = SimpleNamespace(output=tmp_path, source="gs://original/results_10k", project_args=[], threads=2)
    result = Path(replay.prepare_replay(["AFR"], args))/"AFR/chromosomes"
    record = json.loads((result/"chr1.plot-input.json").read_text())
    assert replay.check_record(record, "AFR", 1) == 10000
    table = replay.chromosome_table(result, record, 1)
    assert table.frac_recent_4500.between(0, 1).all()
    assert len(table) == 4
    monkeypatch.setattr(replay, "replay_one", lambda *args: pytest.fail("replayed a completed chromosome"))
    replay.prepare_replay(["AFR"], args)
    # A matching historical 4,500-year summary takes priority over a new replay.
    record["contract"]["input"] = original["contract"]["input"]
    record["mask"] = original["mask"]
    (hist/"chr1.complete.json").write_text(json.dumps(record))
    shutil.copyfile(sample_list, hist/sample_list.name)
    shutil.copyfile(result/"chr1.gamma_smc.tsv", hist/"chr1.gamma_smc.tsv")
    replay.prepare_replay(["AFR"], args)
    assert json.loads((result/"chr1.replay.json").read_text())["inputs"]["mode"] == "reuse"
