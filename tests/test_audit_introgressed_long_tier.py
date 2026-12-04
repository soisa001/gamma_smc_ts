import csv
import gzip
from pathlib import Path
import sys

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import audit_introgressed_long_tier as audit


def test_carrier_containment_and_saved_tables(tmp_path, monkeypatch):
    chrom = "chr1"
    panel = tmp_path / "panel"
    root = panel / chrom
    root.mkdir(parents=True)
    pooled = tmp_path / "01_hotspots" / "arrays" / "chr1.tracts.tsv.gz"
    pooled.parent.mkdir(parents=True)
    with gzip.open(pooled, "wt") as out:
        out.write("sample_index\thap\tchrom\tstart\tend\tlength_bp\n")
        # Person a has a ten-base gap on h1, but continuous coverage on h2.
        for hap, start, end in [(1, 100, 15000), (1, 15010, 20000), (2, 100, 20000)]:
            out.write(f"0\t{hap}\tchr1\t{start}\t{end}\t{end - start}\n")
    tract_sha = audit.digest(pooled)
    audit.json_write(
        pooled.parent.parent / "complete.json", {"outputs": {"arrays/" + pooled.name: tract_sha}}
    )
    path = root / "chr1.unified.vcf.gz"
    with pysam.BGZFile(str(path), "w") as out:
        out.write(
            b"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=90000>\n"
            b'##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n"
        )

        def put(pos, ref, alt, key, gt, gt_b="0|0", info=""):
            row = ["chr1", str(pos), ".", ref, alt, ".", "PASS", "UP_KEY=" + key + info, "GT", gt, gt_b]
            out.write(("\t".join(row) + "\n").encode())

        put(100, "A" + "C" * 60, "A", "P.shortdel", "1|0")  # [100,160)
        put(100, "A", "A" + "G" * 50, "P.ins", "1|0")
        put(130, "A" + "C" * 10100, "A", "L.del", "1|0")
        put(10200, "A", "<DEL>", "L.symbolic", "0|1", info=";END=20500")  # crosses right end
        put(12000, "A", "<DEL>", "P.symbolic", "1|1", info=";END=15005")  # only h2 contains
        put(14980, "A" + "C" * 80, "A", "P.gap", "1|0")  # both endpoints covered on h1, gap within
        put(14999, "A", "A" + "G" * 10010, "L.ins", "1|0", "0|1")
        put(15000, "A", "A" + "G" * 55, "P.outins", "1|0")  # first base outside h1 tract
        put(19950, "A" + "C" * 50, "A", "P.enddel", "1|0")  # ends exactly with tract

    sha = audit.digest(path)
    stats = root / "stats.json"
    audit.json_write(
        stats,
        {
            "rows": [
                {
                    "source": "combined",
                    "sv_class": "simple_INS",
                    "unique_allele_keys": 3,
                    "allele_records": 3,
                }
            ]
        },
    )
    audit.json_write(root / "done.json", {"artifacts": {path.name: sha, stats.name: audit.digest(stats)}})
    out = tmp_path / "output"
    out.mkdir()
    task = (panel, tmp_path, out, chrom, {0: "a"}, "cohort_sha")
    rows = audit.chromosome(task)
    broad, strict = (rows[s] for s in audit.SCOPES)
    assert broad[audit.METRICS[0]]["combined_bp"] == 10060
    assert strict[audit.METRICS[0]]["combined_bp"] == 50
    assert broad[audit.METRICS[1]] == dict(
        short_alleles=2,
        long_alleles=1,
        short_bp=110,
        long_bp=10100,
        shared_bp=30,
        incremental_long_bp=10070,
        combined_bp=10180,
    )
    assert broad[audit.METRICS[2]]["combined_bp"] == 10180 + 3005
    assert strict[audit.METRICS[2]]["combined_bp"] == 10180
    # Reuse saved, checksummed tables with the two native output formats.
    data = [
        ("P.shortdel", "simple_DEL", 100, 160, 60),
        ("P.ins", "simple_INS", 100, 101, 50),
        ("L.del", "simple_DEL", 130, 10230, 10100),
        ("P.symbolic", "symbolic_DEL", 12000, 15005, 3005),
        ("L.ins", "simple_INS", 14999, 15000, 10010),
        ("P.enddel", "simple_DEL", 19950, 20000, 50),
    ]
    for strict_table in (False, True):
        if strict_table:
            fn = panel / "before_after_analysis" / chrom / "introgressed_only.tsv.gz"
            sig = {"panel": {path.name: sha}, "cohort": "cohort_sha", "tracts": tract_sha}
            fields = "stage chrom merged_panel_key original_class start0 end0 event_size_bp".split()
        else:
            fn = panel / "introgressed_sv_allele_table" / chrom / "sv_allele_frequencies.tsv.gz"
            sig = {"vcf": sha, "cohort": "cohort_sha", "tract_inputs": {"pooled": tract_sha}}
            fields = "chrom panel_key original_class start end bp".split()
        fn.parent.mkdir(parents=True)
        with gzip.open(fn, "wt", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(fields)
            for row in data:
                if strict_table and row[0] in {"P.symbolic", "L.ins"}:
                    continue
                writer.writerow((["after"] if strict_table else []) + [chrom, *row])
        audit.json_write(
            fn.parent / "done.json", {"inputs": dict(sig, schema=1), "outputs": {fn.name: audit.digest(fn)}}
        )
    (out / "chr1.json").unlink()
    monkeypatch.setattr(
        audit, "scan_missing", lambda *args: (_ for _ in ()).throw(AssertionError("rescanned"))
    )
    assert audit.chromosome(task) == rows


def test_historical_size_boundary_and_chr_filter(tmp_path):
    events = tmp_path / "unique_sv_events.tsv"
    events.write_text(
        "chrom\tcategory\tbreakpoint_start\tbreakpoint_end\tsv_length_bp\n"
        "chr1\tpure_literal_DEL\t0\t10000\t10000\n"
        "chr1\tpure_literal_DEL\t9000\t20000\t11000\n"
        "chr22\tpure_literal_INS\t80\t80\t20000\n"
    )
    stats = tmp_path / "per_chromosome.tsv"
    stats.write_text(
        "chrom\tpure_insertion_allele_length_sum_bp\texact_deleted_reference_bp\n"
        "chr1\t0\t20000\nchr22\t20000\t0\n"
    )
    audit.json_write(
        tmp_path / "complete.json", {"outputs": {p.name: audit.digest(p) for p in [stats, events]}}
    )
    old = audit.historical(tmp_path, ["chr1"])
    assert old["chr1"][audit.METRICS[1]]["incremental_long_bp"] == 10000
    assert old["chr1"][audit.METRICS[1]]["short_alleles"] == 1
    assert audit.summed(old.values(), audit.METRICS[0])["combined_bp"] == 20000


def test_all_autosomes_include_chr22_once_in_historical_and_current_counts(tmp_path, monkeypatch):
    panel, ashg, hist = (tmp_path / n for n in ("panel", "ashg", "historical"))
    cohort = ashg / "00_inputs" / "cohort.tsv"
    cohort.parent.mkdir(parents=True)
    cohort.write_text("sample_index\tsample_id\n0\ta\n")
    cohort_sha = audit.digest(cohort)
    audit.json_write(cohort.parent / "complete.json", {"outputs": {cohort.name: cohort_sha}})
    tracks = ashg / "01_hotspots" / "arrays"
    tracks.mkdir(parents=True)
    tracks_sha = {}
    # Only chr22 carries an SV. A 21-chromosome reduction would silently return zero.
    chroms = [f"chr{i}" for i in range(1, 23)]
    for c in chroms:
        track = tracks / f"{c}.tracts.tsv.gz"
        with gzip.open(track, "wt") as f:
            f.write(f"sample_index\thap\tchrom\tstart\tend\tlength_bp\n0\t1\t{c}\t0\t1000\t1000\n")
        tracks_sha["arrays/" + track.name] = audit.digest(track)
        folder = panel / c
        folder.mkdir(parents=True)
        path = folder / f"{c}.unified.vcf.gz"
        with pysam.BGZFile(str(path), "w") as f:
            f.write((f"##fileformat=VCFv4.2\n##contig=<ID={c},length=100000>\n"
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n").encode())
            if c == "chr22":
                for pos, ref, alt, key in [(100,"A","A"+"G"*10001,"L.ins"),(200,"A"+"T"*50,"A","P.del")]:
                    f.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tUP_KEY={key}\tGT\t1|0\n".encode())
        stats = folder / "stats.json"
        audit.json_write(stats, {"rows":[dict(source="combined",sv_class="simple_INS",
                        unique_allele_keys=int(c=="chr22"),allele_records=int(c=="chr22"))]})
        audit.json_write(folder / "done.json", {"artifacts":{p.name:audit.digest(p) for p in [path,stats]}})
    audit.json_write(tracks.parent / "complete.json", {"outputs":tracks_sha})
    hist.mkdir()
    events = hist / "unique_sv_events.tsv"
    events.write_text("chrom\tcategory\tbreakpoint_start\tbreakpoint_end\tsv_length_bp\n"
                      "chr22\tpure_literal_DEL\t200\t250\t50\n")
    lengths = hist / "per_chromosome.tsv"
    lengths.write_text("chrom\tpure_insertion_allele_length_sum_bp\texact_deleted_reference_bp\n"
                       +"".join(f"{c}\t0\t{50 if c=='chr22' else 0}\n" for c in chroms))
    audit.json_write(hist/"complete.json", {"contract":{"cohort_sha256":cohort_sha},
                     "outputs":{p.name:audit.digest(p) for p in [events,lengths]}})
    monkeypatch.setattr(sys, "argv", ["audit", "--panel", str(panel), "--ashg", str(ashg),
                                     "--historical", str(hist), "--jobs", "2"])
    audit.main()
    out = panel / "long_tier_bp_audit"
    with (out/"historical_simple_allele_counts.tsv").open() as f:
        counts = {r["sv_type"]:r for r in csv.DictReader(f, delimiter="\t")}
    total = counts["INS+DEL"]
    assert [int(total[k]) for k in ("historical","current_popped","current_lenient","current_combined","change")] == [1,1,1,2,1]
    with (out/"historical_comparison.tsv").open() as f:
        spans = {r["metric"]:r for r in csv.DictReader(f, delimiter="\t")}
    assert spans["simple_DEL_deleted_bp"]["historical_chr1_22_bp"] == "50"
    assert spans["simple_INS_inserted_bp"]["current_lenient_increment_bp"] == "10001"
