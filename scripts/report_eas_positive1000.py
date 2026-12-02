"""Validate selected EAS simulation histories and calculate power against the frozen neutrals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from pathlib import Path
import shutil

import numpy as np
import report_eas_neutral1000 as neutral

base = neutral.base
pulse = neutral.pulse
RAW = Path.home() / "sim/eas_positive1000"
OUT = neutral.ROOT / "positive1000"


def read_arm(job):
    raw, model, window, strength, config, archived, target = job
    origin = "de_novo" if model == "de_novo" else "introgression"
    key = pulse.figures.key(model, window, strength)
    expected_copies = {"de_novo": 1, "introgression": 73, "introgression_2pct": 145}[model]
    years = np.arange(50000, -1, -25)
    coefficients = np.where(years <= config["selection_start_years"], strength, 0)
    curves, fixed, records = [], [], []
    for slot in range(archived, target):
        directory = raw / model / "groups" / origin / window / f"{slot:03d}" / f"s{strength:g}"
        rec = base.read(directory / "complete.json")
        assert rec["accepted"] and rec["cohort"] == "selected" and rec["stop_years_ago"] == 0
        assert (rec["origin"], rec["window"], rec["selection"], rec["slot"]) == (origin, window, strength, slot)
        assert rec["position"] == 500000 and rec["ancestry_start_years"] == 50000
        assert rec["seed_namespace"] == config["seed_namespace"]
        founder = base.read(directory / "onset_provenance.json")
        assert founder["onset_sha256"] == rec["onset_sha256"]
        assert founder["selected_initial_copies"] == expected_copies and founder["population_size"] == 3632
        if origin == "introgression":
            assert founder["split_years"] == 500000 and founder["donor_haplotypes"] == expected_copies
        af, coeff = pulse.prior.trajectory(directory / "trajectory.tsv", rec["trajectory_sha256"])
        np.testing.assert_array_equal(coeff, coefficients)
        assert af[-1] == rec["final_frequency"] and af[0] == expected_copies/7264
        assert base.sha(directory / "scores.npz") == rec["scores_sha256"]
        with np.load(directory / "scores.npz") as scores:
            np.testing.assert_array_equal(scores["cutoffs"], np.arange(1000, 50001, 1000))
            np.testing.assert_array_equal(scores["positions"], [500000])
            np.testing.assert_array_equal(scores["valid_pairs"], [1000])
            mass = scores["cdfs"][2, 0]
            assert mass.shape == (50,) and np.all((0 <= mass) & (mass <= 1)) and np.all(np.diff(mass) >= -1e-12)
        curves.append(mass)
        fixed.append(af[-1] == 1)
        records.append((key, slot, rec["unit"], rec["attempt"], rec["onset_sha256"], rec["trajectory_sha256"], rec["scores_sha256"]))
    return key, curves, fixed, records


def prepare(raw, workers):
    manifest = raw / "manifest.json"
    spec = base.read(manifest)
    archived, target = spec["archived"], spec["target"]
    assert (archived, target) == (100, 1000)
    assert spec["neutral_bank_sha256"] == base.sha(neutral.OUT / "banks.npz")
    OUT.mkdir(exist_ok=True)
    receipt = OUT / "inputs.json"
    if receipt.exists():
        saved = base.read(receipt)
        if saved["manifest"] == base.sha(manifest) and all(
                (OUT / p).exists() and base.sha(OUT / p) == h for p, h in saved["hashes"].items()):
            return
    data, founders, jobs = {}, {}, []
    for rel, expected in spec["selected_banks"].items():
        bank = neutral.ROOT / rel
        assert base.sha(bank) == expected
        index = base.read(bank.parent / "inputs.json")["records"]
        with np.load(bank) as pack:
            for model, windows in spec["configs"].items():
                for window, config in windows.items():
                    source = neutral.ROOT
                    if model == pulse.ORIGIN:
                        source = pulse.OUT if window == "10k" else neutral.ongoing.OUT
                    if bank.parent != source:
                        continue
                    for strength in spec["strengths"]:
                        key = pulse.figures.key(model, window, strength)
                        data[key], data[key+"_fixed"] = pack[key], pack[key+"_fixed"]
                        founders[key] = {r["founder"] for r in index if r.get("arm", r.get("case")) == key}
                        assert len(founders[key]) == len(data[key]) == archived
                        jobs.append((raw, model, window, strength, config, archived, target))
    assert len(jobs) == 72
    audit = OUT / "new_histories.tsv.gz"
    temp = audit.with_suffix(".tmp")
    with ProcessPoolExecutor(max_workers=workers) as pool, gzip.open(temp, "wt") as log:
        log.write("treatment\tslot\tunit\tattempt\tfounder_sha256\ttrajectory_sha256\tscores_sha256\n")
        for key, curves, fixed, records in pool.map(read_arm, jobs):
            founders[key].update(r[4] for r in records)
            assert len(founders[key]) == target
            data[key] = np.concatenate((data[key], curves))
            data[key+"_fixed"] = np.concatenate((data[key+"_fixed"], fixed))
            assert data[key].shape == (target, 50)
            for record in records:
                log.write("\t".join(map(str, record)) + "\n")
    temp.replace(audit)
    temp = OUT / "mass.tmp.npz"
    np.savez_compressed(temp, **data)
    temp.replace(OUT / "mass.npz")
    shutil.copyfile(manifest, OUT / "simulation_manifest.json")
    tmp = receipt.with_suffix(".tmp")
    base.save(tmp, dict(manifest=base.sha(manifest), hashes={
        p: base.sha(OUT / p) for p in ("mass.npz", audit.name, "simulation_manifest.json")}))
    tmp.replace(receipt)


def report():
    for name, digest in base.read(OUT / "inputs.json")["hashes"].items():
        assert base.sha(OUT / name) == digest
    manifest = base.read(OUT / "simulation_manifest.json")
    assert manifest["neutral_bank_sha256"] == base.sha(neutral.OUT / "banks.npz")
    neutral.report(selected_bank=OUT / "mass.npz", output=OUT)
    assert (OUT / "fpr.tsv").read_bytes() == (neutral.OUT / "fpr.tsv").read_bytes()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "report"))
    parser.add_argument("--raw", type=Path, default=RAW)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 21))
    args = parser.parse_args()
    if args.phase == "prepare":
        prepare(args.raw.resolve(), args.workers)
    else:
        report()
