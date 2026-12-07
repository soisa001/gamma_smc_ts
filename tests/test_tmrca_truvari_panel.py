import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pysam = pytest.importorskip("pysam")
pytest.importorskip("fcntl")
pytest.importorskip("isal")
pytest.importorskip("google_crc32c")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tmrca_truvari_panel import frequency_shard, sha


def test_full_merged_panel_includes_long_events_and_partial_calls(tmp_path):
    folder = tmp_path / "chr1"
    folder.mkdir()
    text = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50000>\n"
            '##INFO=<ID=UP_KEY,Number=1,Type=String,Description="Panel key">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
            "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1|1\t1|1\t1|1\n"
            f"chr1\t200\t.\tA\tA{'T'*60}\t.\tPASS\tUP_KEY=P.chr1.1\tGT\t0|1\t0|.\t1|1\n"
            "chr1\t5000\t.\tA\t<DEL>\t.\tPASS\tUP_KEY=L.2;SVTYPE=DEL;END=20000\tGT\t1|1\t1|.\t./.\n")
    path = folder / "chr1.unified.vcf.gz"
    with pysam.BGZFile(str(path), "wb") as handle:
        handle.write(text.encode())
    pysam.tabix_index(str(path), preset="vcf", csi=True)
    stats = folder / "stats.json"
    stats.write_text(json.dumps({"rows": [
        dict(source="popped", sv_class="ALL", allele_records=1, AC_sum=3, AN_sum=5),
        dict(source="lenient", sv_class="ALL", allele_records=1, AC_sum=3, AN_sum=3)]}))
    (folder / "done.json").write_text(json.dumps({"artifacts": {
        path.name: sha(path), stats.name: sha(stats)}}))
    cache = tmp_path / "cache"
    cache.mkdir()
    groups = {}
    for pop, value in [("EUR", "S2\nS1\n"), ("AFR", "S3\n")]:
        samples = tmp_path / f"{pop}.txt"
        samples.write_text(value)
        groups[pop] = (samples, sha(samples))
    task = (tmp_path, cache, 1, groups)
    output, checksum = frequency_shard(task)
    result = pd.read_csv(output, sep="\t")
    assert result.start.tolist() == [200, 5000]
    assert result.end.tolist() == [201, 20000]
    np.testing.assert_allclose(result.af_eur, [1/3, 1])
    np.testing.assert_allclose(result.af_afr, [1, np.nan])
    assert frequency_shard(task) == (output, checksum)
    # Requesting EUR alone reuses the verified shard containing both populations.
    assert frequency_shard((tmp_path, cache, 1, {"EUR": groups["EUR"]})) == (output, checksum)
    groups["EUR"][0].write_text("S3\n")
    with pytest.raises(ValueError, match="sample list checksum"):
        frequency_shard(task)
