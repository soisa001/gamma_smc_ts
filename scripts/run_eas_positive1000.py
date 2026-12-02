"""Expand the two ongoing EAS selection windows to 1,000 survivors per treatment."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import json
import os
from pathlib import Path
import shutil
import time

import run_eas_causal_50k as sim
import numpy as np

RAW = Path.home() / "sim/eas_positive1000"
MODELS = ("de_novo", "introgression", "introgression_2pct")
WINDOWS = ("10k", "50k")
FIRST = 100
TARGET = 1000


def archive(model, window):
    if model == "introgression_2pct":
        return sim.OUT / ("two_windows_pulse02" if window == "10k" else "ongoing_windows")
    return sim.OUT


def origin(model):
    return "de_novo" if model == "de_novo" else "introgression"


def prepare(raw):
    possible = np.column_stack(np.triu_indices(200, 1))
    chosen = np.sort(np.random.default_rng(1729).choice(len(possible), 1000, replace=False))
    pair_hash = json.loads((sim.series.OUT / "simulation_manifest.json").read_text())["input_sha256"]["pairs.tsv"]
    configs = {}
    banks = {}
    for model in MODELS:
        destination = raw / model
        destination.mkdir(exist_ok=True)
        for name, values in (("pairs.tsv", possible[chosen]), ("positions.txt", np.array([500000]))):
            path = destination / name
            if not path.exists():
                np.savetxt(path, values, fmt="%d", delimiter="\t")
            np.testing.assert_array_equal(np.loadtxt(path), values.squeeze())
        assert sim.base.digest(destination / "pairs.tsv") == pair_hash
        for window in WINDOWS:
            source = archive(model, window)
            bank = source / "mass.npz"
            if str(bank.relative_to(sim.OUT)) not in banks:
                digest = sim.base.digest(bank)
                assert digest == json.loads((source / "inputs.json").read_text())["hashes"]["mass.npz"]
                banks[str(bank.relative_to(sim.OUT))] = digest
            prior = json.loads((source / "simulation_manifest.json").read_text())
            assert tuple(prior["strengths"]) == sim.series.STRENGTHS and prior["target"] == FIRST
            cfg = dict(prior["configs"][window])
            for field, fallback in (("slim", ".native/bin/slim"), ("decoder", "bin/gamma_smc")):
                path = Path(os.environ.get("EAS_" + field.upper(), cfg[field]))
                if not path.exists():
                    path = sim.base.REPO / fallback
                assert sim.base.digest(path) == cfg[field + "_sha256"]
                cfg[field] = str(path)
            assert cfg["retain_fixation"] and cfg["allele_age_years"] == 50000
            assert cfg["selection_start_years"] == int(window[:-1]) * 1000 and cfg["selection_end_years"] == 0
            assert sim.base.digest(sim.base.REPO / "no_introgression_EAS_sim/resources/EAS.npz") == cfg["phlash_sha256"]
            configs[model, window] = cfg
    sources = {}
    for module in (sim, sim.arrays, sim.arrays.ancestor, sim.base, sim.series.grid.cached):
        path = Path(module.__file__)
        digest = sim.base.digest(path)
        sources[path.name] = digest
        dest = raw / "executed_sources" / (path.stem + "_" + digest[:12] + ".py")
        dest.parent.mkdir(exist_ok=True)
        if not dest.exists():
            shutil.copyfile(path, dest)
        assert sim.base.digest(dest) == digest
    manifest = dict(configs={m: {w: configs[m, w] for w in WINDOWS} for m in MODELS},
                    strengths=sim.series.STRENGTHS, archived=FIRST, target=TARGET,
                    first_new_slot=FIRST, last_new_slot=TARGET-1, selected_banks=banks,
                    pair_sha256=pair_hash, simulation_sources=sources,
                    neutral_bank_sha256=sim.base.digest(sim.OUT / "neutral1000/banks.npz"))
    path = raw / "manifest.json"
    if path.exists():
        assert json.loads(path.read_text()) == json.loads(json.dumps(manifest))
    else:
        sim.base.save(path, manifest)
    return configs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 21), default=4)
    parser.add_argument("--raw", type=Path, default=RAW)
    args = parser.parse_args()
    raw = args.raw.resolve()
    raw.mkdir(exist_ok=True, parents=True)
    with (raw / "workflow.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        configs = prepare(raw)
        slim = next(iter(configs.values()))["slim"]
        os.environ["LD_LIBRARY_PATH"] = str(Path(slim).parent.parent / "lib") + ":" + os.environ.get("LD_LIBRARY_PATH", "")
        print(f"{time.ctime()} | {raw} | {args.workers} workers | 7200 archived + 64800 new selected histories", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            jobs = [pool.submit(sim.group, raw / model, origin(model), window, slot, cfg)
                    for slot in range(FIRST, TARGET) for (model, window), cfg in configs.items()]
            for count, job in enumerate(as_completed(jobs), 1):
                job.result()
                print(f"{time.ctime()} | {count}/{len(jobs)} groups of 12 complete", flush=True)


if __name__ == "__main__":
    main()
