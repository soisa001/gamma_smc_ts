# /// script
# requires-python = ">=3.11"
# dependencies = ["pysam==0.24.1"]
# ///
"""Merge one chromosome from disjoint diploid cohorts using their fixed AF and INFO."""

import argparse
from contextlib import ExitStack
import fcntl
import gzip
import hashlib
from itertools import groupby, zip_longest
import json
import logging
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

import pysam


def site_groups(vcf):
    for coordinate, group in groupby(vcf, key=lambda r: (r.contig, r.pos)):
        sites = {}
        for record in group:
            if len(record.alleles) != 2 or record.alleles in sites:
                raise ValueError(f"Ambiguous or non-biallelic site at {coordinate} in {vcf.filename!r}")
            sites[record.alleles] = record
        yield coordinate, sites


def identity(record):
    return (record.id, record.info.get("ID"), record.info.get("RAF"), record.stop,
            *(record.info[tag] if tag in record.info else None for tag in ("SVLEN", "SVTYPE")))


def score(record, tag):
    value = record.info.get(tag)
    if isinstance(value, tuple) and len(value) == 1:
        value = value[0]
    if not isinstance(value, (float, int)) or not 0 <= value <= 1:
        raise ValueError(f"{record.contig}:{record.pos} has invalid {tag}={value!r}")
    return value


def pool(records, counts):
    afs = [score(r, "AF") for r in records]
    sizes = sum(counts)
    p = math.fsum(n * af for n, af in zip(counts, afs)) / sizes
    uncertainty = math.fsum(n * af * (1 - af) * (1 - score(r, "INFO"))
                            for n, af, r in zip(counts, afs, records))
    return p, 1 - uncertainty / (sizes * p * (1 - p)) if 0 < p < 1 else 1.0


def make_annotations(vcfs, counts, table):
    count = 0
    chrom = None
    with pysam.BGZFile(str(table), "wb") as out:
        for groups in zip_longest(*(site_groups(vcf) for vcf in vcfs)):
            if any(g is None for g in groups):
                raise ValueError("Inputs have different site counts")
            coord, first = groups[0]
            if chrom is None:
                chrom = coord[0]
            if coord[0] != chrom or any(c != coord or s.keys() != first.keys() for c, s in groups):
                raise ValueError(f"Expected one chromosome with identical allele sets at {coord}")
            for alleles in first:
                records = [s[alleles] for _, s in groups]
                if any(identity(r) != identity(records[0]) for r in records[1:]):
                    raise ValueError(f"Panel IDs, RAF or SV definitions differ at {coord} {alleles}")
                af, info = pool(records, counts)
                row = (*coord, *alleles, format(af, ".10g"), format(info, ".10g"))
                out.write(("\t".join(map(str, row)) + "\n").encode())
                count += 1
    if count == 0:
        raise ValueError("No shared sites")
    pysam.tabix_index(str(table), seq_col=0, start_col=1, end_col=1, csi=True)
    return count


def verify(output, table, samples, count):
    with pysam.VariantFile(output, drop_samples=True) as vcf, gzip.open(table, "rt") as rows:
        if list(vcf.header.samples) != samples:
            raise ValueError("Merged sample order differs from input manifests")
        expected = groupby((line.rstrip().split("\t") for line in rows), key=lambda x: (x[0], int(x[1])))
        checked = 0
        for actual, wanted in zip_longest(site_groups(vcf), expected):
            if actual is None or wanted is None or actual[0] != wanted[0]:
                raise ValueError("Merged coordinates differ from annotations")
            values = {tuple(row[2:4]): tuple(map(float, row[4:])) for row in wanted[1]}
            if values.keys() != actual[1].keys():
                raise ValueError(f"Merged alleles differ at {actual[0]}")
            for alleles, r in actual[1].items():
                for tag, value in zip(("AF", "INFO"), values[alleles]):
                    if not math.isclose(score(r, tag), value, rel_tol=1e-6, abs_tol=1e-12):
                        raise ValueError(f"Unexpected merged {tag} at {actual[0]} {alleles}")
                checked += 1
        if checked != count or next(vcf.fetch(), None) is None:
            raise ValueError("Output count or index validation failed")


def stamp(path):
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", nargs="+", type=Path, help="indexed, already-fixed chromosome VCFs/BCFs")
    cli.add_argument("-o", "--output", required=True, type=Path, help="merged .vcf.gz")
    cli.add_argument("--threads", type=int, default=4, help="bcftools output compression threads")
    cli.add_argument("--bcftools", default="bcftools")
    args = cli.parse_args()
    output = args.output.resolve()
    inputs = [p.resolve() for p in args.inputs]
    if len(inputs) < 2 or not output.name.endswith(".vcf.gz") or output in inputs or args.threads < 1:
        cli.error("Provide two or more inputs, a separate .vcf.gz output, and positive threads")
    bcf = shutil.which(args.bcftools)
    if not bcf:
        cli.error(f"Cannot find {args.bcftools}")
    version = subprocess.check_output([bcf, "--version"], text=True).splitlines()[0]
    output.parent.mkdir(parents=True, exist_ok=True)
    idx = Path(str(output) + ".csi")
    marker = Path(str(output) + ".pool.json")
    with ExitStack() as stack:
        lock = stack.enter_context(Path(str(output) + ".lock").open("a"))
        fcntl.flock(lock, fcntl.LOCK_EX)
        vcfs = [stack.enter_context(pysam.VariantFile(p, drop_samples=True)) for p in inputs]
        manifests = [list(v.header.samples) for v in vcfs]
        samples = [s for group in manifests for s in group]
        counts = list(map(len, manifests))
        if min(counts) == 0 or len(set(samples)) != len(samples):
            raise ValueError("Inputs must have nonempty, disjoint sample lists")
        for vcf in vcfs:
            if any(tag not in vcf.header.info for tag in ("ID", "RAF", "AF", "INFO")):
                raise ValueError(f"Missing fixed INFO headers in {vcf.filename!r}")
        source = dict(inputs=[stamp(p) for p in inputs], samples=counts,
                      manifest_sha256=[hashlib.sha256("\n".join(g).encode()).hexdigest() for g in manifests],
                      pooling="diploid-fixed-summary-v1")
        logging.info("output=%s inputs=%s threads=%s bcftools=%s (%s) pysam=%s",
                     output, source, args.threads, bcf, version, pysam.__version__)
        if marker.exists():
            prior = json.loads(marker.read_text())
            if (prior["source"] == source and output.exists() and idx.exists()
                    and prior["outputs"] == [stamp(output), stamp(idx)]):
                logging.info("Reusing verified result (%s sites)", prior["sites"])
                return
        if Path(str(output) + ".tbi").exists() or (not marker.exists() and (idx.exists() or output.exists())):
            raise ValueError("Existing output or index has no matching provenance. Choose a new output path.")
        tmp = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=output.parent)))
        table = tmp / "pooled.tsv.gz"
        count = make_annotations(vcfs, counts, table)
        logging.info("Pooling %d sites from %s samples per input", count, counts)
        result = tmp / "merged.vcf.gz"
        merge = [bcf, "merge", "-m", "none", "-Ou", *map(str, inputs)]
        annotate = [bcf, "annotate", "-a", str(table), "-c", "CHROM,POS,REF,ALT,INFO/AF,INFO/INFO",
                    "--threads", str(args.threads), "-Oz", "-o", str(result), "-"]
        with subprocess.Popen(merge, stdout=subprocess.PIPE) as proc:
            try:
                subprocess.run(annotate, stdin=proc.stdout, check=True)
            finally:
                proc.stdout.close()
            if proc.wait():
                raise RuntimeError("bcftools merge failed")
        subprocess.run([bcf, "index", "--threads", str(args.threads), str(result)], check=True)
        verify(result, table, samples, count)
        result_idx = Path(str(result) + ".csi")
        report = tmp / "complete.json"
        # Rename preserves size and mtime. Publishing the manifest first lets a retry
        # recognize our output and rebuild if interrupted between the two file renames.
        outputs = [[str(output), *stamp(result)[1:]], [str(idx), *stamp(result_idx)[1:]]]
        report.write_text(json.dumps(dict(source=source, sites=count, outputs=outputs,
                                          threads=args.threads, bcftools=version, pysam=pysam.__version__), indent=2))
        report.replace(marker)
        result.replace(output)
        result_idx.replace(idx)
        logging.info("Verified %s sites and %s samples in %s", count, len(samples), output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    main()
