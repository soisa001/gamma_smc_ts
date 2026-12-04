"""Resolve existing 4,500-year calls or replay a saved population on the Workbench VM."""

import base64
import json
import logging
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import google_crc32c
import numpy as np

from gamma_smc_aou.decoder import run_within_decoder
from gamma_smc_aou.workbench import (
    build_workbench_callable_mask, read_sample_list, sha256_file, validate_pairs_manifest,
)
from plot_workbench_tmrca_4500 import CHROMS, SEED, STEP, TARGET, YEARS, check_record, chromosome_table, sync


def cloud_object(record, folder, flags):
    uri = record["uri"]
    _, size, crc = record["cloud_fingerprint"].split()
    parent, name = uri.rsplit("/", 1)
    path = Path(record["local_path"])
    def matches(candidate):
        if not candidate.is_file() or candidate.stat().st_size != int(size):
            return False
        checksum = google_crc32c.Checksum()
        with candidate.open("rb") as handle:
            for block in iter(lambda: handle.read(8 << 20), b""):
                checksum.update(block)
        return base64.b64encode(checksum.digest()).decode() == crc

    if not matches(path):
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / name
        if shutil.disk_usage(folder).free < int(size):
            raise OSError(f"Insufficient space to stage {uri} ({size} bytes) under {folder}")
        subprocess.run(["gcloud", "storage", "rsync", parent, str(folder), "--checksums-only",
                        "--do-not-decompress", "--exclude", f"^(?!{re.escape(name)}$).*", *flags],
                       check=True)
        if not matches(path):
            raise ValueError(f"{path}: size or CRC32C differs from original input fingerprint")
    return path


def original_mask(record, scratch, flags):
    spec = record["contract"]["mask"]
    if not spec:
        return None
    metrics = record["mask"]
    mask = Path(spec["local_path"])
    if not mask.is_file() or sha256_file(mask) != metrics["callable_sha256"]:
        mask = scratch / "callable.bed"
        source = cloud_object({**spec, "local_path": spec["source_local_path"]}, scratch/"mask", flags)
        semantics = {"excluded_intervals_complemented": "excluded_intervals",
                     "included_intervals": "included_intervals"}[spec["source_semantics"]]
        build_workbench_callable_mask(hardmask_path=source, contig=metrics["contig"],
                                     sequence_length=metrics["sequence_length"], output_path=mask,
                                     audit_path=scratch/"mask.audit.json", source_semantics=semantics)
    if sha256_file(mask) != metrics["callable_sha256"]:
        raise ValueError("Rebuilt callable mask differs from original mask")
    return mask


def replay_one(original, dest, chrom, vcf, mask, binary, threads):
    st = f"chr{chrom}"
    d = original["contract"]["decoder"]
    pop = original["contract"]["population"]
    original_pairs = dest/f"{st}.pairs.tsv"
    samples = dest/f"{st}.samples.txt"
    names = read_sample_list(samples)
    size = original["pairs_manifest"]["n_pairs"]
    if (original["contract"]["chromosome"] != chrom or d["pair_selection"] != "random_haplotype_pairs"
            or size < TARGET or sha256_file(original_pairs) != original["pairs_manifest"]["sha256"]
            or sha256_file(samples) != original["sample_selection"]["sha256"]):
        raise ValueError(f"{pop} {st}: inconsistent original pair or sample manifest")
    validate_pairs_manifest(original_pairs, expected_samples=names,
                            pair_mode=d["pair_selection"], expected_count=size)
    rows = [line for line in original_pairs.read_text().splitlines() if line and not line.startswith("#")]
    chosen = (np.arange(size) if size == TARGET else
              np.sort(np.random.default_rng(SEED).choice(size, TARGET, replace=False)))
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        pairs = tmp/f"{st}.selected.tsv"
        pairs.write_text("".join(rows[i] + "\n" for i in chosen))
        observed = tmp/f"{st}.decoded_pairs.tsv"
        summary = tmp/f"{st}.gamma_smc.tsv"
        logging.info("Decoding %s %s: %s pairs, cutoff=%s yr, stride=%s bp, threads=%s",
                     pop, st, TARGET, YEARS, STEP, threads)
        run = run_within_decoder(binary, vcf, summary, input_format="vcf", samples=samples,
            pairs_file=pairs, pairs_manifest=observed, only_within=False, mask=mask,
            scaled_mutation_rate=d["theta"], recombination_to_mutation_ratio=d["rho_over_theta"],
            mutation_rate=d["mutation_rate"], generation_time=d["generation_time"],
            threshold_years=YEARS, recent_call="mean", output_at_stride=STEP, threads=threads,
            cache_size=d["cache_size_bp"], pair_block=d["pair_block"], exp10=d["exp10"],
            backward_alignment=d["backward_alignment"])
        validate_pairs_manifest(observed, expected_samples=names, pair_mode=d["pair_selection"],
                                expected_count=TARGET)
        decoded = [line.split("\t")[:2] for line in observed.read_text().splitlines()
                   if line and not line.startswith("#")]
        if decoded != [rows[i].split("\t")[:2] for i in chosen]:
            raise ValueError(f"{pop} {st}: decoder recorded different pairs")
        if d["stride_bp"] == STEP and run["n_output_positions"] != original["summary"]["n_output_positions"]:
            raise ValueError(f"{pop} {st}: output grid length changed")
        record = {"contract": {"population": pop, "chromosome": chrom, "decoder": {
                  **d, "threshold_years": YEARS, "threshold_years_all": [YEARS], "stride_bp": STEP,
                  "recent_call": "mean", "threads": threads, "n_random_pairs": TARGET}},
                  "pairs_manifest": {"n_pairs": TARGET, "sha256": sha256_file(observed)},
                  "bitmatrix": None, "sample_selection": original["sample_selection"],
                  "summary": {"sha256": sha256_file(summary), "n_output_positions": run["n_output_positions"]}}
        chromosome_table(tmp, record, chrom)
        for path in tmp.iterdir():
            path.replace(dest/path.name)
    return record


def prepare_replay(pops, args):
    """Stage manifests first. Keep at most one chromosome of temporary BCF inputs."""
    root = args.output / "decode_4500"
    root.mkdir(parents=True, exist_ok=True)
    primary = args.source
    historical = primary.removesuffix("_10k") if primary.endswith("/results_10k") else None
    sources = [primary] + ([historical] if historical else [])
    available = {}
    for i, source in enumerate(sources):
        available[source] = set(pops)
        if i:
            entries = subprocess.check_output(["gcloud", "storage", "ls", source + "/",
                                               *args.project_args], text=True).splitlines()
            available[source] = {p for p in pops if f"{source}/{p}/" in entries}
        for pop in pops:
            if pop not in available[source]:
                continue
            stage = root/"manifests"/str(i)/pop
            stage.mkdir(parents=True, exist_ok=True)
            # Use a fresh inventory so a removed remote completion is never selected.
            with tempfile.TemporaryDirectory(dir=stage) as directory:
                tmp = Path(directory)
                sync(f"{source}/{pop}/chromosomes", tmp, r"chr[0-9]+\.complete\.json", args.project_args)
                for chrom in CHROMS:
                    name = f"chr{chrom}.complete.json"
                    if (tmp/name).exists():
                        (tmp/name).replace(stage/name)
                    else:
                        (stage/name).unlink(missing_ok=True)
    repo = Path(__file__).resolve().parents[1]
    binary = repo/"bin/gamma_smc"
    ready = False
    for chrom in CHROMS:
        st = f"chr{chrom}"
        with tempfile.TemporaryDirectory(dir=root) as directory:
            scratch = Path(directory)
            inputs = {}
            masks = {}
            for pop in pops:
                dest = root/pop/"chromosomes"
                dest.mkdir(parents=True, exist_ok=True)
                marker = f"{st}.complete.json"
                baseline = json.loads((root/"manifests"/"0"/pop/marker).read_text())
                chosen, source, mode = baseline, primary, "replay"
                for i, candidate in enumerate(sources):
                    if pop not in available[candidate]:
                        continue
                    path = root/"manifests"/str(i)/pop/marker
                    if not path.is_file():
                        continue
                    r = json.loads(path.read_text())
                    d, original_d = r["contract"]["decoder"], baseline["contract"]["decoder"]
                    same_model = all(d[k] == original_d[k] for k in ("theta", "mutation_rate",
                        "rho_over_theta", "generation_time", "exclude_within", "exp10", "backward_alignment"))
                    if (not same_model or r["sample_selection"]["sha256"] != baseline["sample_selection"]["sha256"]
                            or r["contract"]["input"]["cloud_fingerprint"] != baseline["contract"]["input"]["cloud_fingerprint"]
                            or (r.get("mask") or {}).get("callable_sha256") !=
                               (baseline.get("mask") or {}).get("callable_sha256")):
                        continue
                    try:
                        check_record(r, pop, chrom)
                    except ValueError:
                        continue
                    chosen, source, mode = r, candidate, "reuse"
                    break
                signature = {"mode": mode, "source": source, "samples": chosen["sample_selection"]["sha256"],
                             "pairs": chosen["pairs_manifest"]["sha256"], "cutoff_years": YEARS,
                             "n_selected": TARGET, "step_bp": STEP, "subsampling_seed": SEED,
                             "input": chosen["contract"]["input"], "mask": chosen.get("mask"),
                             "decoder": chosen["contract"]["decoder"]}
                if mode == "reuse":
                    signature.update(summary=chosen["summary"]["sha256"], bitmatrix=chosen["bitmatrix"])
                receipt = dest/f"{st}.replay.json"
                try:
                    old = json.loads(receipt.read_text())
                except (ValueError, FileNotFoundError):
                    old = {}
                if old.get("inputs") == signature and old.get("outputs") and all(
                        (dest/name).is_file() and sha256_file(dest/name) == h for name,h in old["outputs"].items()):
                    logging.info("Verified %s %s %s cache", pop, st, mode)
                    continue
                suffixes = ["samples.txt"]
                if mode == "replay":
                    suffixes += ["pairs.tsv"]
                else:
                    suffixes += ["gamma_smc.tsv"]
                    if chosen["pairs_manifest"]["n_pairs"] > TARGET:
                        suffixes += ["recent.bits", "recent.bits.meta"]
                files = [f"{st}.{s}" for s in suffixes]
                sync(f"{source}/{pop}/chromosomes", dest, "|".join(map(re.escape, files)), args.project_args)
                if sha256_file(dest/files[0]) != signature["samples"]:
                    raise ValueError(f"{pop} {st}: downloaded sample manifest differs")
                if mode == "replay":
                    if not ready:
                        if not binary.is_file() or subprocess.run([str(binary), "--help"],
                                capture_output=True).returncode != 0:
                            subprocess.run(["bash", str(repo/"scripts/bootstrap_uv.sh"), "--skip-tests"], check=True)
                        ready = True
                    spec = chosen["contract"]["input"]
                    key = (spec["uri"], spec["cloud_fingerprint"])
                    if key not in inputs:
                        inputs[key] = cloud_object(spec, scratch/str(len(inputs)), args.project_args)
                    mask_key = json.dumps(chosen.get("mask"), sort_keys=True)
                    if mask_key not in masks:
                        mdir = scratch/f"mask{len(masks)}"
                        mdir.mkdir()
                        masks[mask_key] = original_mask(chosen, mdir, args.project_args)
                    record = replay_one(chosen, dest, chrom, inputs[key], masks[mask_key], binary, args.threads)
                    files += [f"{st}.{s}" for s in ("selected.tsv", "decoded_pairs.tsv", "gamma_smc.tsv",
                                                      "gamma_smc.tsv.run.json")]
                else:
                    record = chosen
                    logging.info("Reusing %s %s from %s", pop, st, source)
                plot_input = dest/f"{st}.plot-input.json"
                plot_input.write_text(json.dumps(record))
                files += [plot_input.name]
                temporary = receipt.with_suffix(".tmp")
                temporary.write_text(json.dumps({"inputs": signature,
                    "outputs": {name: sha256_file(dest/name) for name in files}}, indent=2))
                temporary.replace(receipt)
    return str(root)
