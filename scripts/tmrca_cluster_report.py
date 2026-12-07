"""Report adjacent above-threshold TMRCA strides and the RefSeq genes they overlap."""
import hashlib
import json
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from plot_workbench_tmrca_4500 import POPS, STEP, YEARS, digest
from tmrca_region_plots import LENGTH, TRACKS
from tmrca_sv_frequency import FLANK

FIELDS = ["chromosome", "start_1based", "end_1based_inclusive", "n_strides", "peak_position_1based",
          "peak_fraction", "peak_percent", "peak_recent_pairs", "peak_valid_pairs",
          "n_genes", "overlapping_genes", "peak_window_genes"]


def chromosome_clusters(grid, genes, chrom, cutoff):
    """A missing or nonqualifying stride separates consecutive runs."""
    grid = grid.sort_values("position_0based").reset_index(drop=True)
    pos = grid.position_0based
    if (not pd.api.types.is_integer_dtype(pos) or pos.duplicated().any() or
            (pos % STEP != 0).any() or (pos < 0).any() or (pos >= LENGTH[chrom]).any()):
        raise ValueError(f"chr{chrom}: invalid or duplicate stride positions")
    frac = grid.frac_recent_4500
    if not frac.dropna().between(0, 1).all():
        raise ValueError(f"chr{chrom}: invalid TMRCA fraction")
    hits = grid.loc[frac.gt(cutoff)]
    starts, ends = genes.start.to_numpy(), genes.end.to_numpy()
    symbols = genes.gene.to_numpy()

    def overlap(lo, hi):
        return sorted(set(symbols[(starts < hi) & (ends > lo)]))

    rows = []
    for _, group in hits.groupby(hits.position_0based.diff().ne(STEP).cumsum()):
        lo = max(0, int(group.position_0based.iloc[0]) - FLANK)
        hi = min(LENGTH[chrom], int(group.position_0based.iloc[-1]) + FLANK)
        peak = group.loc[group.frac_recent_4500.idxmax()]  # leftmost tied summit
        center = int(peak.position_0based)
        names = overlap(lo, hi)
        summit = overlap(max(0, center-FLANK), min(LENGTH[chrom], center+FLANK))
        rows.append([chrom, lo+1, hi, len(group), center+1, peak.frac_recent_4500,
                     100*peak.frac_recent_4500, peak.n_recent_4500, peak.n_pairs_valid,
                     len(names), "|".join(names), "|".join(summit)])
    return rows


def report_clusters(args):
    cutoff = args.cluster_cutoff
    if not 0 <= cutoff <= 1:
        raise ValueError("--cluster-cutoff must be a fraction in [0, 1]")
    genes = pd.read_csv(TRACKS[0], sep="\t", comment="#", names=["chrom", "start", "end", "gene"],
                        keep_default_na=False)
    for pop in args.populations or POPS:
        for root in [args.output, args.output / "partial_plots"]:
            dest = root / pop
            path = dest / "tmrca_4500.tsv.gz"
            manifest = dest / "plot_manifest.json"
            if path.is_file() and manifest.is_file():
                break
        else:
            if args.populations:
                raise FileNotFoundError(f"No completed {pop} TMRCA plot table under {args.output}")
            continue
        saved = json.loads(manifest.read_text())
        run = saved["inputs"]
        panel_key = "popped_inputs" if args.popped_panel else "unified_inputs"
        if panel_key not in run or (run["threshold_years"], run["step_bp"]) != (YEARS, STEP):
            raise ValueError(f"{manifest}: panel, TMRCA threshold or stride differs from this request")
        expected = saved["outputs"][path.name]
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                raise ValueError(f"{path}: checksum mismatch")
            handle.seek(0)
            grid = pd.read_csv(handle, sep="\t", compression="gzip", float_precision="round_trip",
                               usecols=["population", "chromosome", "position_0based", "frac_recent_4500",
                                        "n_recent_4500", "n_pairs_valid"])
        chroms = sorted(int(c) for c in run["chromosomes"])
        if (not grid.population.eq(pop).all() or sorted(grid.chromosome.unique()) != chroms or
                not set(chroms) <= set(range(1, 23))):
            raise ValueError(f"{path}: population or chromosome coverage differs from receipt")
        def cluster(item):
            chrom, group = item
            return chromosome_clusters(group, genes.loc[genes.chrom.eq(f"chr{chrom}")], chrom, cutoff)
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            rows = [row for block in pool.map(cluster, grid.groupby("chromosome")) for row in block]
        result = pd.DataFrame(rows, columns=FIELDS).sort_values(["peak_fraction", "chromosome", "start_1based"],
                                                                 ascending=[False, True, True])
        result.insert(0, "rank", np.arange(1, len(result)+1))
        result.insert(0, "population", pop)
        tag = np.format_float_positional(cutoff * 100, trim="-").replace(".", "p")
        target = dest / f"tmrca_clusters_gt{tag}pct.tsv"
        receipt = target.with_suffix(".json")
        with tempfile.TemporaryDirectory(dir=dest) as directory:
            tmp = Path(directory)
            result.to_csv(tmp/target.name, sep="\t", index=False, na_rep="NA")
            figures = {}
            if getattr(args, "annotate_peaks", False):
                from tmrca_peak_annotations import plot_clusters
                stem = tmp / f"{target.stem}_ymax5pct_annotated"
                plot_clusters(grid, result, pop, cutoff, stem)
                figures = {stem.with_suffix(ext).name: digest(stem.with_suffix(ext)) for ext in (".png", ".pdf")}
            (tmp/receipt.name).write_text(json.dumps(dict(
                source=str(path), tmrca_sha256=expected, genes=str(TRACKS[0]), genes_sha256=digest(TRACKS[0]),
                population=pop, chromosomes=chroms, source_panel=panel_key, tmrca_years=YEARS,
                reused_decodes=run.get("reused_decodes", {}),
                strict_cutoff=cutoff, step_bp=STEP, flank_bp=FLANK, allowed_missing_strides=0,
                peak_tie_break="leftmost", threads=args.threads, n_clusters=len(result),
                n_valid_strides=int(grid.frac_recent_4500.notna().sum()), output_sha256=digest(tmp/target.name),
                figures=figures), indent=2))
            for name in figures:
                (tmp/name).replace(dest/name)
                print(dest/name)
            (tmp/target.name).replace(target)
            (tmp/receipt.name).replace(receipt)
        print(f"{pop}: {len(result)} clusters above {cutoff:.2%}; chromosomes {','.join(map(str, chroms))}")
        print(target)
