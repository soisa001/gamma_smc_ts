"""Make observed-SV comparisons from cached merged-panel windows and population AF."""
import gzip
import json
import logging
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from build_unified_sv_panel import info_dict, profile
from gamma_smc_aou.workbench import read_sample_list
from plot_workbench_tmrca_4500 import digest
from tmrca_cached_views import outside_mask, refresh_af_style, valid_outputs
from tmrca_sv_candidates import FILES, WINDOW_ORDER, candidate_tables, window_hits
from tmrca_sv_frequency import AF_PLOT_LAYOUT, annotate_chromosome, heatmap, manhattan, read_sv_table
import tmrca_sv_pli as pli_plots

FIGURES = [f"{stem}.{ext}" for stem in ("tmrca_4500_by_sv_af", "tmrca_4500_by_sv_af_ymax5pct",
           "sv_af_vs_tmrca_4500", "sv_pli_vs_tmrca_4500") for ext in ("png", "pdf")]
DETAILS = ["chromosome", "panel_key", "vcf_pos_1based", "vcf_id", "alt_index", "sv_type",
           "sv_length_bp", "sv_ac", "sv_an"]


def candidate_details(task):
    chrom, wanted, pop, panel, run = task
    st = f"chr{chrom}"
    folder = panel / st
    vcf = folder / f"{st}.unified.vcf.gz"
    idx = Path(str(vcf) + ".csi")
    artifacts = json.loads((folder / "done.json").read_text())["artifacts"]
    original = run["unified_inputs"][str(chrom)]
    if artifacts[vcf.name] != original["sha256"]:
        raise ValueError(f"{vcf}: panel differs from the cached decode")
    stamp = vcf.stat()
    if (stamp.st_size, stamp.st_mtime_ns) != (original.get("size_bytes"), original.get("mtime_ns")):
        if digest(vcf) != artifacts[vcf.name]:
            raise ValueError(f"{vcf}: panel checksum mismatch")
    if digest(idx) != artifacts[idx.name]:
        raise ValueError(f"{idx}: index checksum mismatch")
    samples = Path(run["source"]) / f"{st}.samples.txt"
    if digest(samples) != run["chromosomes"][str(chrom)]["sample_selection"]["sha256"]:
        raise ValueError(f"{samples}: population sample checksum mismatch")
    selected = read_sample_list(samples)
    targets = wanted.set_index("panel_key").to_dict("index")
    # A trimmed insertion can lie immediately after the end of the VCF REF.
    intervals = []
    for start in sorted(wanted.sv_start_0based.unique()):
        lo, hi = max(0, int(start)-1), int(start)+1
        if intervals and lo <= intervals[-1][1] + 256:
            intervals[-1][1] = hi
        else:
            intervals.append([lo, hi])
    rows = {}
    with pysam.VariantFile(vcf, index_filename=str(idx)) as reader:
        reader.subset_samples(selected)
        for lo, hi in intervals:
            for rec in reader.fetch(st, lo, hi):
                key = rec.info.get("UP_KEY")
                if key not in targets or key in rows:
                    continue
                if len(rec.alts or ()) != 1:
                    raise ValueError(f"{key}: expected biallelic merged allele")
                # Use the same explicit INFO fields as the AF-shard builder. HTSlib
                # can infer record.stop even for a record with no declared END.
                tags = info_dict(str(rec).split("\t", 8)[7])
                kind, size, span, _, allele = profile(rec.pos, rec.ref, rec.alts[0], tags, already_sv=True)
                start, end = span or (allele[0], allele[0]+1)
                if kind.startswith("symbolic_"):
                    kind = kind.removeprefix("symbolic_")
                    if "SVLEN" not in tags and kind not in {"DEL", "DUP", "INV", "CNV"}:
                        size = None
                else:
                    _, ref, alt = allele
                    size = max(len(ref), len(alt))
                    kind = "DELINS" if ref and alt else "DEL" if ref else "INS"
                calls = [a for gt in rec.samples.values() for a in gt["GT"] if a is not None]
                ac, an = calls.count(1), len(calls)
                hit = targets[key]
                if ((start, end) != (hit["sv_start_0based"], hit["sv_end_0based_exclusive"]) or
                        not an or not np.isclose(ac/an, hit["sv_af"], rtol=1e-10, atol=1e-14)):
                    raise ValueError(f"{key}: coordinates or population AF differ from the cache")
                rows[key] = [chrom, key, rec.pos, rec.id or ".", 1, kind, size, ac, an]
    if len(rows) != len(targets):
        missing = set(targets) - rows.keys()
        raise ValueError(f"{vcf}: {len(missing)} ranked keys missing at cached coordinates")
    # Symbolic long insertions can carry their only measured length in the tier crosswalk.
    missing_size = {key for key, row in rows.items() if row[6] is None and key.startswith("L.")}
    if missing_size:
        cross = folder / "sv_mapping.jsonl.gz"
        if digest(cross) != artifacts[cross.name]:
            raise ValueError(f"{cross}: crosswalk checksum mismatch")
        with gzip.open(cross, "rt") as stream:
            for line in stream:
                entry = json.loads(line)
                key = entry.get("panel_key")
                if key in missing_size and key == "L." + str(entry["old"]["audit_ID"]):
                    rows[key][6] = abs(int(entry["old"]["length_bp"]))
                    missing_size.remove(key)
                    if not missing_size:
                        break
        if missing_size:
            raise ValueError(f"{cross}: missing representative lengths for {len(missing_size)} ranked alleles")
    logging.info("%s %s: recovered metadata and AC/AN for %d ranked merged alleles", pop, st, len(rows))
    return pd.DataFrame(rows.values(), columns=DETAILS)


def merged_views(root, pop, af, pli, tracks, get_index, args, *, modes=("no_mask", "mask_filtered")):
    dest = root / pop
    run = json.loads((dest / "plot_manifest.json").read_text())["inputs"]
    pending = {}
    for mode in modes:
        out = dest / "observed_sv" / mode
        out.mkdir(parents=True, exist_ok=True)
        names = FIGURES + (list(FILES) if mode == "mask_filtered" else [])
        inputs = dict(schema=1, af_run=af["inputs"], joined=af["outputs"]["tmrca_4500_by_sv_af.tsv.gz"],
                      genic=pli["outputs"]["genic_sv_pli.tsv.gz"], reference=pli["inputs"]["reference_sha256"],
                      population=pop, population_af=">0", masks=tracks if mode == "mask_filtered" else [],
                      top_n=100 if mode == "mask_filtered" else None, plot_layout=AF_PLOT_LAYOUT)
        try:
            saved = json.loads((out / "manifest.json").read_text())
        except (FileNotFoundError, ValueError):
            saved = {}
        previous = saved.get("inputs", {})
        if (previous.get("plot_layout") in (3, AF_PLOT_LAYOUT) and
                {**previous, "plot_layout": AF_PLOT_LAYOUT} == inputs and valid_outputs(out, saved.get("outputs", {}), names)):
            if previous["plot_layout"] == AF_PLOT_LAYOUT:
                logging.info("%s: verified %s", pop, out)
                continue
            pending[mode] = out, names, inputs, saved
        else:
            pending[mode] = out, names, inputs, None
    if not pending:
        return
    genic = None
    if any(saved is None for _, _, _, saved in pending.values()):
        genic = pd.read_csv(dest / "genic_sv_pli.tsv.gz", sep="\t")
        genic = genic.loc[genic.sv_af > 0]
    base = pd.read_csv(dest / "tmrca_4500_by_sv_af.tsv.gz", sep="\t")
    base["max_sv_af"] = base.max_sv_af.where(base.max_sv_af > 0)
    for mode, (out, names, inputs, saved) in pending.items():
        grid, genes_in_view = base, genic
        label = f"{pop} (unmasked observed SVs)"
        if mode == "mask_filtered":
            label = f"{pop} (mask-filtered SVs)"
            grid_path = dest / "mask_filtered" / "tmrca_4500_by_sv_af.tsv.gz"
            try:
                prior = json.loads((grid_path.parent / "manifest.json").read_text())
            except (FileNotFoundError, ValueError):
                prior = {}
            prev = prior.get("inputs", {})
            # Existing masked window maxima can be used verbatim wherever AF > 0.
            cached = (prev.get("sv_run") == af["inputs"] and prev.get("tracks") == tracks and
                      valid_outputs(grid_path.parent, prior.get("outputs", {}), [grid_path.name]))
            if cached:
                grid = pd.read_csv(grid_path, sep="\t")
                grid["max_sv_af"] = grid.max_sv_af.where(grid.max_sv_af > 0)
                if saved is not None:
                    refresh_af_style(out, grid, label, inputs, saved, missing_label=f"No observed {pop} SV")
                    continue
                ranked = grid.loc[grid.max_sv_af.notna() & np.isfinite(grid.frac_recent_4500)].sort_values(
                    WINDOW_ORDER, ascending=[False, True, True]).head(100)
            shards = {Path(p).name: (Path(p), h) for p, h in af["inputs"]["sv_shards"].items()}
            index = get_index()

            def chromosome(item):
                chrom, group = item
                shard, sha = shards[f"chr{chrom}.sv_af.tsv.gz"]
                if not shard.is_file():
                    shard = root / "unified_sv_af" / shard.name
                if digest(shard) != sha:
                    raise ValueError(f"{shard}: AF checksum mismatch")
                alleles = read_sv_table(shard, [pop])
                if not alleles.chrom.eq(chrom).all():
                    raise ValueError(f"{shard}: unexpected chromosome")
                column = "af_" + pop.lower()
                kept = alleles.loc[(alleles[column] > 0) & outside_mask(alleles, chrom, index)]
                frame = group if cached else annotate_chromosome(group, kept, column, chromosome_present=True)
                return frame, window_hits(frame, kept, pop) if saved is None else None

            with ThreadPoolExecutor(max_workers=args.threads) as pool:
                chunks = list(pool.map(chromosome, (ranked if cached else base).groupby("chromosome")))
            if not cached:
                grid = pd.concat([frame for frame, _ in chunks], ignore_index=True)
        if saved is not None:
            refresh_af_style(out, grid, label, inputs, saved, missing_label=f"No observed {pop} SV")
            continue
        if mode == "mask_filtered":
            keep = np.zeros(len(genic), dtype=bool)
            for chrom, group in genic.groupby("chrom"):
                keep[genic.index.get_indexer(group.index)] = outside_mask(group, chrom, index)
            genes_in_view = genic.loc[keep]
            hits = [hit for _, hit in chunks]
            if not hits:
                empty = pd.DataFrame(columns=["chrom", "start", "end", "panel_key", "af_"+pop.lower()])
                hits = [window_hits(grid.iloc[:0], empty, pop)]
            genes = pd.read_csv(pli_plots.REFERENCE, sep="\t", comment="#", keep_default_na=False,
                                na_values={"pLI": ["NA"]})
            tables = candidate_tables(pop, genes_in_view, genes, hits)
            columns = ["chromosome", "panel_key", "sv_start_0based", "sv_end_0based_exclusive", "sv_af"]
            unique = pd.concat([t[columns] for t in tables.values()], ignore_index=True).drop_duplicates()
            if unique.duplicated(["chromosome", "panel_key"]).any():
                raise ValueError(f"{pop}: candidate tables disagree on an allele")
            tasks = [(c, group, pop, args.sv_panel, run) for c, group in unique.groupby("chromosome")]
            with ThreadPoolExecutor(max_workers=args.threads) as pool:
                pieces = list(pool.map(candidate_details, tasks))
            details = pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame(columns=DETAILS)
        with tempfile.TemporaryDirectory(dir=out) as folder:
            tmp = Path(folder)
            manhattan(grid, label, tmp, missing_label=f"No observed {pop} SV")
            heatmap(grid, label, tmp)
            pli_plots.pli_heatmap(genes_in_view, label, tmp)
            if mode == "mask_filtered":
                for name, table in tables.items():
                    table.merge(details, on=["chromosome", "panel_key"], validate="many_to_one", how="left").to_csv(
                        tmp / name, sep="\t", index=False, na_rep="NA")
            (tmp / "manifest.json").write_text(json.dumps(dict(inputs=inputs, threads=args.threads,
                measured_windows=int(grid.max_sv_af.notna().sum()), genic_svs=len(genes_in_view),
                outputs={name: digest(tmp / name) for name in names}), indent=2))
            for name in [*names, "manifest.json"]:
                (tmp / name).replace(out / name)
        logging.info("%s: wrote %s", pop, out)
