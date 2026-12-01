"""Check the s=0.01 origin comparison using the completed EAS arrays."""
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]/"docs/results/eas_causal_50k_20261123"
PULSE2 = ROOT/"two_windows_pulse02"
MODELS = ("de_novo", "introgression", "introgression_2pct")


def compare(window, cutoffs, selected, references, held_out, trajectories, rng, published):
    # With 100 references and strict p < 0.05, the query must exceed the fifth largest.
    scores = selected[:, :, cutoffs]
    banks = references[:, :, cutoffs]
    thresholds = np.sort(banks, axis=1)[:, -5]
    def counts(queries):
        above = queries[:, :, None, :] > thresholds[None, None, :, :]
        return above.any(axis=-1).sum(axis=1)
    print(f"\n{window}: reference columns and query rows in model order {MODELS}")
    calls = counts(scores)
    false_calls = counts(held_out[:, :, cutoffs])
    for col, model in enumerate(MODELS):
        row = published[window,model]
        assert calls[col,col] == int(row["tp"]) and false_calls[col,col] == int(row["fp"])
    print("Selected call counts:\n", calls)
    print("Held-out neutral call counts:\n", false_calls)
    print("Threshold at last cutoff (% posterior mass):", np.round(thresholds[:,-1]*100,2))
    if trajectories is not None:
        print("Median AF at origin, selection onset, selection end, present (%):")
        time_indices = [0,400,500,500] if window=="10k" else [0,0,200,500]
        print(np.round(np.median(trajectories[:,:,time_indices],axis=1)*100,2))

    # Independently resample entire replicate curves within each bank/cohort.
    # Each reference draw supplies one threshold curve for all 100 queries.
    draws = []
    for model in range(len(MODELS)):
        batch_counts = []
        for _ in range(100):
            refs = banks[model][rng.integers(100,size=(50,100))]
            threshold = np.partition(refs,95,axis=1)[:,95]
            queries = scores[model][rng.integers(100,size=(50,100))]
            batch_counts.extend((queries>threshold[:,None,:]).any(axis=2).sum(axis=1))
        draws.append(np.array(batch_counts))
    print("Matched power difference in percentage points, bootstrap middle 95%:")
    for i,j in ((0,1),(2,1)):
        print(MODELS[i], "minus", MODELS[j], np.percentile(draws[i]-draws[j],[2.5,97.5]))


def main():
    rng = np.random.default_rng(1729)
    with (PULSE2/"power.tsv").open() as f:
        published = {(r["window"],r["origin"]):r for r in csv.DictReader(f,delimiter="\t")
                     if float(r["s"])==.01 and float(r["alpha"])==.05}
    with np.load(ROOT/"mass.npz") as old, np.load(PULSE2/"mass.npz") as new, \
         np.load(ROOT/"two_windows/trajectories.npz") as af, np.load(PULSE2/"trajectories.npz") as af2:
        refs = np.stack([old["de_novo_neutral"],old["introgression_neutral"],new["reference"]])
        tests = np.stack([old["de_novo_test"],old["introgression_test"],new["test"]])
        for window,cutoffs in (("10k",slice(0,10)),("50_30k",slice(29,50))):
            keys = [f"{model}_{window}_s0.01" for model in MODELS]
            selected = np.stack([old[keys[0]],old[keys[1]],new[keys[2]]])
            trajectories = np.stack([af[keys[0]],af[keys[1]],af2[keys[2]]])
            compare(window,cutoffs,selected,refs,tests,trajectories,rng,published)


if __name__=="__main__":
    main()
