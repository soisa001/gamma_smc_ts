"""Audit ongoing s=0.01 detection using matched simulation truth and inferred curves."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np
from check_eas_origin_power import ROOT, PULSE2, MODELS, compare

OUT = ROOT/"ongoing_windows"
TRUTH = OUT/"s0010_true_pair_fractions.npz"
WINDOWS = {"10k":10,"50k":50}


def score_file(path):
    with np.load(path) as scores:
        ix, = np.flatnonzero(scores["positions"]==500000)
        np.testing.assert_array_equal(scores["cutoffs"], np.arange(1000,50001,1000))
        assert scores["valid_pairs"][ix]==1000
        return scores["cdfs"][:,ix,:]


def prepare(raw):
    truth = {}
    def store(key, scores, expected):
        assert scores.shape==(100,3,50)
        np.testing.assert_array_equal(scores[:,2],expected)
        truth[key]=scores[:,0]
    def group(pool, root, origin, role, s):
        paths=[root/"groups"/origin/role/f"{i:03d}"/f"s{s:g}"/"scores.npz" for i in range(100)]
        return np.stack(list(pool.map(score_file,paths)))
    with ThreadPoolExecutor(max_workers=4) as pool, np.load(ROOT/"mass.npz") as old, \
         np.load(PULSE2/"mass.npz") as two, np.load(OUT/"mass.npz") as ongoing, \
         np.load(ROOT.parent/"segregating_neutral_fpr_100_20261110/parameters.npz") as one_controls:
        for role in ("neutral","test"):
            field="reference" if role=="neutral" else role
            paths=[Path(path)/"scores.npz" for path in old[f"de_novo_{role}_ids"]]
            store(f"de_novo_{role}",np.stack(list(pool.map(score_file,paths))),old[f"de_novo_{role}"])
            np.testing.assert_array_equal(one_controls[field+"_ids"],old[f"introgression_{role}_ids"])
            store(f"introgression_{role}",one_controls[field+"_cdfs"],old[f"introgression_{role}"])
            store(f"{MODELS[2]}_{role}",group(pool,raw/"eas_causal_pulse02","introgression",field,0),two[field])
        for w in WINDOWS:
            for o in MODELS:
                source=old
                folder=raw/"eas_causal_50k_20261123"
                if o==MODELS[2]:
                    source=two if w=="10k" else ongoing
                    folder=raw/("eas_causal_pulse02" if w=="10k" else "eas_causal_pulse02_ongoing")
                k=f"{o}_{w}_s0.01"
                store(k,group(pool,folder,"de_novo" if o=="de_novo" else "introgression",w,.01),source[k])
    np.savez_compressed(TRUTH,**truth)


def report():
    rng=np.random.default_rng(1729)
    with (OUT/"power.tsv").open() as f:
        published={(r["window"],r["origin"]):r for r in csv.DictReader(f,delimiter="\t")
                   if float(r["s"])==.01 and float(r["alpha"])==.05}
    with np.load(TRUTH) as truth, np.load(ROOT/"mass.npz") as old, np.load(PULSE2/"mass.npz") as two, \
         np.load(OUT/"mass.npz") as ongoing, np.load(ROOT/"two_windows/trajectories.npz") as af, \
         np.load(PULSE2/"trajectories.npz") as af2:
        refs=np.stack([old["de_novo_neutral"],old["introgression_neutral"],two["reference"]])
        tests=np.stack([old["de_novo_test"],old["introgression_test"],two["test"]])
        for w,hi in WINDOWS.items():
            keys=[f"{o}_{w}_s0.01" for o in MODELS]
            scores=np.stack([old[keys[0]],old[keys[1]],(two if w=="10k" else ongoing)[keys[2]]])
            traces=np.stack([af[keys[0]],af[keys[1]],af2[keys[2]]]) if w=="10k" else None
            compare(w,slice(0,hi),scores,refs,tests,traces,rng,published)
            for o,k in zip(MODELS,keys):
                cutoff=np.sort(truth[o+"_neutral"][:,:hi],axis=0)[-5]
                print(o, "true-TMRCA TPR / FPR (counts of 100)",
                      *[int((truth[key][:,:hi]>cutoff).any(axis=1).sum()) for key in (k,o+"_test")])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare",action="store_true",help="Build the portable truth curves from the original scores")
    p.add_argument("--raw",type=Path,default=Path.home()/"sim")
    args=p.parse_args()
    if args.prepare:
        prepare(args.raw)
    report()
