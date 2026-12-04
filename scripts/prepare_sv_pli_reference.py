"""Build the portable public gene-body/pLI table from two versioned reference files."""

import argparse
import csv
import gzip
import hashlib
import math
import re
from pathlib import Path

GTF = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/grch38/gencode/gencode.v39.annotation.gtf.gz"
CONSTRAINT = "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"


def build(gtf, constraint, output):
    scores = {}
    with gzip.open(constraint, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            gene = row["gene_id"].split(".")[0]
            if row["pLI"] in ("NA", "", "."):
                continue
            value = float(row["pLI"])
            if gene in scores or not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"Duplicate or invalid gene pLI for {gene}")
            scores[gene] = row["pLI"]
    genes = []
    with gzip.open(gtf, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, _, _, attrs = line.rstrip().split("\t")
            if feature != "gene" or not re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2])", chrom):
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)";', attrs))
            gene = attrs["gene_id"].split(".")[0]
            genes.append((int(chrom[3:]), int(start)-1, int(end), gene,
                          attrs["gene_name"], scores.get(gene, "NA")))
    if len(set(g[3] for g in genes)) != len(genes) or not any(g[-1] != "NA" for g in genes):
        raise ValueError("Expected distinct autosomal genes and matched pLI values")
    with output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
        for url, src in ((GTF, gtf), (CONSTRAINT, constraint)):
            with src.open("rb") as f:
                sha = hashlib.file_digest(f, "sha256").hexdigest()
            out.write(f"# {url} sha256={sha}\n".encode())
        out.write(b"chrom\tstart\tend\tgene_id\tgene_name\tpLI\n")
        for row in sorted(genes):
            out.write(("\t".join(map(str, row))+"\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("gtf", "constraint", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    build(args.gtf, args.constraint, args.output)
