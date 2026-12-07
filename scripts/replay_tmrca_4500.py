"""Decode population haplotype pairs from the selected chromosome panel."""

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
import pysam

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


def panel_pairs(source, st, original, panel_names, output):
    """Translate ordered manifest haplotypes into the panel's sample order."""
    sample_path = source / f"{st}.samples.txt"
    pair_path = source / f"{st}.pairs.tsv"
    if (sha256_file(sample_path) != original["sample_selection"]["sha256"]
            or sha256_file(pair_path) != original["pairs_manifest"]["sha256"]):
        raise ValueError(f"{st}: population manifest checksum mismatch")
    old_names = read_sample_list(sample_path)
    wanted = set(old_names)
    names = [name for name in panel_names if name in wanted]
    new_index = {name: i for i, name in enumerate(names)}
    d = original["contract"]["decoder"]
    size = original["pairs_manifest"]["n_pairs"]
    if d["pair_selection"] != "random_haplotype_pairs":
        raise ValueError(f"{st}: expected a random within-population pair manifest")
    validate_pairs_manifest(pair_path, expected_samples=old_names, pair_mode=d["pair_selection"],
                            expected_count=size)
    candidates = []
    with pair_path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            a, b = map(int, line.split("\t", 2)[:2])
            i, j = new_index.get(old_names[a//2]), new_index.get(old_names[b//2])
            if i is not None and j is not None:
                candidates.append(sorted((2*i + a%2, 2*j + b%2)))
    samples = output / f"{st}.samples.txt"
    samples.write_text("".join(name + "\n" for name in names))
    if len(candidates) < TARGET:
        n = len(names)
        possible = n*(2*n-1) - (n if d["exclude_within"] else 0)
        if possible < TARGET:
            raise ValueError(f"{st}: only {possible} eligible pairs among {n} matched samples")
        return names, None, len(candidates)
    chosen = np.arange(TARGET) if len(candidates) == TARGET else np.sort(
        np.random.default_rng(SEED).choice(len(candidates), TARGET, replace=False))
    pairs = output / f"{st}.selected.tsv"
    pairs.write_text("".join(f"{candidates[k][0]}\t{candidates[k][1]}\n" for k in chosen))
    return names, pairs, len(candidates)


def replay_one(original, dest, source, chrom, vcf, identity, panel_names, length, mask, binary, threads):
    st = f"chr{chrom}"
    d = original["contract"]["decoder"]
    pop = original["contract"]["population"]
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        names, pairs, n_matched = panel_pairs(source, st, original, panel_names, tmp)
        samples = tmp / f"{st}.samples.txt"
        observed = tmp / f"{st}.decoded_pairs.tsv"
        summary = tmp / f"{st}.gamma_smc.tsv"
        logging.info("Decoding %s %s from %s: matched samples=%d, transferable pairs=%d, "
                     "selected pairs=%d, cutoff=%d years, stride=%d bp, threads=%d",
                     pop, st, vcf, len(names), n_matched, TARGET, YEARS, STEP, threads)
        run = run_within_decoder(binary, vcf, summary, input_format="vcf", samples=samples,
            pairs_file=pairs, n_random_pairs=0 if pairs else TARGET, pairs_seed=SEED,
            exclude_within=d["exclude_within"] if pairs is None else False,
            pairs_manifest=observed, only_within=False, mask=mask,
            scaled_mutation_rate=d["theta"], recombination_to_mutation_ratio=d["rho_over_theta"],
            mutation_rate=d["mutation_rate"], generation_time=d["generation_time"],
            threshold_years=YEARS, recent_call="mean", output_at_stride=STEP, threads=threads,
            cache_size=d["cache_size_bp"], pair_block=d["pair_block"], exp10=d["exp10"],
            backward_alignment=d["backward_alignment"])
        validate_pairs_manifest(observed, expected_samples=names, pair_mode=d["pair_selection"],
                                expected_count=TARGET)
        decoded = ["\t".join(line.split("\t")[:2]) for line in observed.read_text().splitlines()
                   if line and not line.startswith("#")]
        if pairs is not None and decoded != pairs.read_text().splitlines():
            raise ValueError(f"{pop} {st}: decoded haplotype identities changed")
        if pairs is None:
            (tmp/f"{st}.selected.tsv").write_text("\n".join(decoded) + "\n")
        if length and run["n_output_positions"] != (length + STEP - 1)//STEP:
            raise ValueError(f"{pop} {st}: incomplete panel coordinate grid")
        record = {"contract": {"population": pop, "chromosome": chrom, "input": identity, "decoder": {
                  **d, "threshold_years": YEARS, "threshold_years_all": [YEARS], "stride_bp": STEP,
                  "recent_call": "mean", "threads": threads, "n_random_pairs": TARGET, "pairs_seed": SEED}},
                  "pairs_manifest": {"n_pairs": TARGET, "sha256": sha256_file(observed),
                                     "selection": "manifest_subset" if pairs else "new_panel_draw",
                                     "transferable_pairs": n_matched, "seed": SEED},
                  "bitmatrix": None, "sample_selection": {"sha256": sha256_file(samples),
                      "n_samples": len(names), "source_sha256": original["sample_selection"]["sha256"]},
                  "summary": {"sha256": sha256_file(summary), "n_output_positions": run["n_output_positions"]}}
        chromosome_table(tmp, record, chrom)
        (tmp/f"{st}.plot-input.json").write_text(json.dumps(record))
        outputs = {path.name: sha256_file(path) for path in tmp.iterdir()}
        for name in outputs:
            (tmp/name).replace(dest/name)
    return outputs


def merged_chromosomes(panel):
    chroms = list(CHROMS)
    for chrom in chroms:
        folder = panel/f"chr{chrom}"
        for path in (folder/"done.json", folder/f"chr{chrom}.unified.vcf.gz"):
            if not path.is_file():
                raise FileNotFoundError(f"Missing merged panel input: {path}")
    return chroms


def borrow_decode(receipt, dest, pop, chrom, signature, matched_samples):
    """Import only decode outputs. Preserve the actual merged VCF identity in the record."""
    st = f"chr{chrom}"
    donor = json.loads(receipt.read_text())
    expected = dict(signature, mode="unified_truvari", input=donor["inputs"]["input"])
    if donor["inputs"] != expected:
        logging.info("%s: merged replay settings differ; decoding the popped BCF", receipt)
        return None
    hashes = donor["outputs"]
    if hashes[f"{st}.samples.txt"] != matched_samples:
        logging.info("%s: matched sample manifest differs; decoding the popped BCF", receipt)
        return None
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        suffixes = ["gamma_smc.tsv", "samples.txt", "selected.tsv", "decoded_pairs.tsv", "plot-input.json"]
        if f"{st}.gamma_smc.tsv.run.json" in hashes:
            suffixes.append("gamma_smc.tsv.run.json")
        for suffix in suffixes:
            name = f"{st}.{suffix}"
            shutil.copyfile(receipt.parent/name, tmp/name)
            if sha256_file(tmp/name) != hashes[name]:
                raise ValueError(f"{receipt}: {name} checksum mismatch")
        marker = tmp/f"{st}.plot-input.json"
        record = json.loads(marker.read_text())
        if (check_record(record, pop, chrom) != TARGET or record["contract"]["input"] != donor["inputs"]["input"] or
                record["pairs_manifest"]["sha256"] != hashes[f"{st}.decoded_pairs.tsv"] or
                record["sample_selection"]["sha256"] != matched_samples):
            raise ValueError(f"{receipt}: inconsistent merged decode metadata")
        record["popped_sv_input"] = signature["input"]
        record["decode_origin"] = {"panel": "merged", "receipt": str(receipt), "input": donor["inputs"]["input"]}
        chromosome_table(tmp, record, chrom)
        marker.write_text(json.dumps(record))
        outputs = {p.name: sha256_file(p) for p in tmp.iterdir()}
        for name in outputs:
            (tmp/name).replace(dest/name)
    return outputs


def prepare_replay(pops, args):
    panel = args.sv_panel.expanduser().resolve()
    popped = getattr(args, "popped_panel", False)
    if popped:
        import tmrca_popped_panel as raw
    chroms = list(CHROMS) if popped else merged_chromosomes(panel)
    root = args.output / ("popped_decode_4500" if popped else "unified_decode_4500")
    root.mkdir(parents=True, exist_ok=True)
    for pop in pops:
        dest = root/"manifests"/pop
        # Stage only the population definitions, pair identities, and decoder settings.
        sync(f"{args.source}/{pop}/chromosomes", dest,
             r"chr[0-9]+\.(?:complete\.json|pairs\.tsv|samples\.txt)", args.project_args)
    repo = Path(__file__).resolve().parents[1]
    binary = repo/"bin/gamma_smc"
    ready = False
    for chrom in chroms:
        st = f"chr{chrom}"
        if popped:
            identity = raw.source_identity(chrom, args.project_args)
            name = identity["uri"].split("/")[-1]
        else:
            vcf = panel/st/f"{st}.unified.vcf.gz"
            expected = json.loads((vcf.parent/"done.json").read_text())["artifacts"][vcf.name]
            stamp = vcf.stat()
            identity = {"path": str(vcf), "sha256": expected, "size_bytes": stamp.st_size,
                        "mtime_ns": stamp.st_mtime_ns}
        with tempfile.TemporaryDirectory(dir=root) as directory:
            if popped:
                vcf = None
                def stage():
                    local = panel / name
                    if not local.is_file():
                        prior = Path.home() / "popped_full_same_original_pos_p70" / st / "inputs" / name
                        if prior.is_file():
                            local = prior
                    return cloud_object({**identity, "local_path": str(local)},
                                        Path(directory) / "bcf", args.project_args)
                cache = args.output / "popped_sv_af"
                signatures, sample_paths = {}, {}
                for pop in pops:
                    source = root / "manifests" / pop
                    original = json.loads((source / f"{st}.complete.json").read_text())
                    sig = {"panel": identity, "population": pop, "samples": original["sample_selection"]["sha256"],
                           "af_policy": raw.AF_POLICY}
                    if not raw.cached_af(cache, pop, st, sig):
                        signatures[pop] = sig
                        sample_paths[pop] = source / f"{st}.samples.txt"
                if signatures:
                    logging.info("Preparing %s popped AF from %s for %s", st, identity, list(signatures))
                    vcf = stage()
                    raw.extract_af(vcf, cache, chrom, signatures, sample_paths, args.threads)
            masks = {}
            panel_names = None
            for pop in pops:
                dest = root/pop/"chromosomes"
                dest.mkdir(parents=True, exist_ok=True)
                source = root/"manifests"/pop
                original = json.loads((source/f"{st}.complete.json").read_text())
                contract = original["contract"]
                if (contract["population"], contract["chromosome"]) != (pop, chrom):
                    raise ValueError(f"{pop} {st}: unexpected source manifest")
                signature = {"mode": raw.MODE if popped else "unified_truvari", "source": args.source, "input": identity,
                             "samples": original["sample_selection"]["sha256"],
                             "pairs": original["pairs_manifest"]["sha256"], "cutoff_years": YEARS,
                             "n_selected": TARGET, "step_bp": STEP, "seed": SEED,
                             "mask": original.get("mask"), "decoder": contract["decoder"]}
                receipt = dest/f"{st}.replay.json"
                try:
                    old = json.loads(receipt.read_text())
                except (ValueError, FileNotFoundError):
                    old = {}
                donor_root = getattr(args, "reuse_merged_decodes", None) if popped else None
                donor = donor_root/"unified_decode_4500"/pop/"chromosomes"/receipt.name if donor_root else None
                origin = old.get("merged_receipt")
                reusable = origin is None or (donor and str(donor) == origin["path"] and
                            (not donor.is_file() or sha256_file(donor) == origin["sha256"]))
                if reusable and old.get("inputs") == signature and old.get("outputs") and all(
                        (dest/name).is_file() and sha256_file(dest/name) == h for name,h in old["outputs"].items()):
                    logging.info("Verified panel decode cache for %s %s", pop, st)
                    continue
                if donor and donor.is_file():
                    matched = json.loads((cache/pop/f"{st}.json").read_text())["matched_samples_sha256"]
                    donor_hash = sha256_file(donor)
                    outputs = borrow_decode(donor, dest, pop, chrom, signature, matched)
                    if outputs:
                        temporary = receipt.with_suffix(".tmp")
                        temporary.write_text(json.dumps(dict(inputs=signature, outputs=outputs,
                            merged_receipt=dict(path=str(donor), sha256=donor_hash)), indent=2))
                        temporary.replace(receipt)
                        logging.info("%s %s: reused SNV decode from %s", pop, st, donor)
                        continue
                if panel_names is None:
                    if popped and vcf is None:
                        vcf = stage()
                    if not popped and sha256_file(vcf) != expected:
                        raise ValueError(f"{vcf}: checksum differs from merged panel receipt")
                    with pysam.VariantFile(vcf) as reader:
                        panel_names = list(reader.header.samples)
                        length = reader.header.contigs[st].length
                if not ready:
                    if not binary.is_file() or subprocess.run([str(binary), "--help"],
                            capture_output=True).returncode != 0:
                        subprocess.run(["bash", str(repo/"scripts/bootstrap_uv.sh"), "--skip-tests"], check=True)
                    ready = True
                mask_key = json.dumps(original.get("mask"), sort_keys=True)
                if mask_key not in masks:
                    mdir = Path(directory)/f"mask{len(masks)}"
                    mdir.mkdir()
                    masks[mask_key] = original_mask(original, mdir, args.project_args)
                outputs = replay_one(original, dest, source, chrom, vcf, identity, panel_names,
                                     length, masks[mask_key], binary, args.threads)
                temporary = receipt.with_suffix(".tmp")
                temporary.write_text(json.dumps({"inputs": signature, "outputs": outputs}, indent=2))
                temporary.replace(receipt)
    return str(root), chroms
