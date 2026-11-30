"""Assemble and report the 2% introgression extension to the EAS two-window array."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
import shutil

import report_eas_two_windows as figures
import numpy as np

prior = figures.prior
base = prior.base
OUT = prior.OUT/"two_windows_pulse02"
RAW = Path.home()/"sim/eas_causal_pulse02"
ORIGIN = "introgression_2pct"
LABELS = {**figures.ORIGINS, ORIGIN:"2% introgression"}


def read_arm(raw, window, strength):
    selected = window in prior.previous.WINDOWS
    name = figures.key(ORIGIN,window,strength) if selected else window
    years = np.arange(50000,-1,-25)
    start,end = figures.WINDOWS.get(window,(50,0))
    active = (years<=start*1000) & ((years>end*1000) if end else True)
    curves, traces, records = [], [], []
    for slot in range(100):
        directory = raw/"groups"/"introgression"/window/f"{slot:03d}"/f"s{strength:g}"
        record = base.read(directory/"complete.json")
        assert record["window"]==window and record["slot"]==slot and record["selection"]==strength
        assert record["cohort"]==("selected" if selected else window)
        assert record["accepted"] and record["position"]==500000 and record["ancestry_start_years"]==50000
        assert record["seed_namespace"]==f"eas-causal-pulse02-v1:{window}:"
        pulse = base.read(directory/"onset_provenance.json")
        copies = round(.02 * 2 * pulse["population_size"])
        assert pulse["donor_haplotypes"]==pulse["selected_initial_copies"]==copies
        assert len(set(pulse["carrier_slim_ids"]))==copies and pulse["split_years"]==500000
        assert pulse["onset_sha256"]==record["onset_sha256"]
        assert record["initial_frequency"]==pulse["pulse_fraction_realized"]==copies/(2*pulse["population_size"])
        af,coef = prior.trajectory(directory/"trajectory.tsv",record["trajectory_sha256"])
        np.testing.assert_allclose(coef,np.where(active,strength,0))
        assert af[0]==record["initial_frequency"] and af[-1]==record["final_frequency"]
        assert record["stop_years_ago"]==0 and record["trajectory_rows"]==2001
        assert base.sha(directory/"scores.npz")==record["scores_sha256"]
        with np.load(directory/"scores.npz") as d:
            np.testing.assert_array_equal(d["positions"],[500000])
            np.testing.assert_array_equal(d["cutoffs"],np.arange(1000,50001,1000))
            np.testing.assert_array_equal(d["valid_pairs"],[1000])
            curves.append(d["cdfs"][2,0])
        traces.append(af[::4])
        records.append(dict(arm=name,slot=slot,attempt=record["attempt"],unit=record["unit"],
                            founder=record["onset_sha256"],scores=record["scores_sha256"],
                            trajectory=record["trajectory_sha256"]))
    return name,np.stack(curves),np.stack(traces),records


def prepare(raw,workers):
    manifest = raw/"manifest.json"
    contract = base.read(manifest)
    assert contract["target"]==100 and contract["neutral_cohorts"]=={"reference":100,"test":100}
    assert set(contract["configs"])=={"10k","50_30k","reference","test"}
    for cfg in contract["configs"].values():
        assert cfg["pulse_fraction"]==.02 and cfg["pulse_years"]==cfg["allele_age_years"]==50000
        assert cfg["retain_fixation"]
    arms=[(w,s) for w in figures.WINDOWS for s in contract["strengths"]] + [("reference",0.),("test",0.)]
    receipt=OUT/"inputs.json"
    if receipt.exists():
        saved=base.read(receipt)
        if saved["raw_manifest"]==base.sha(manifest) and all((OUT/p).exists() and base.sha(OUT/p)==h for p,h in saved["hashes"].items()):
            return
    af,curves,index={}, {}, []
    founders={}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(read_arm,raw,w,s) for w,s in arms]
        for job in jobs:
            name,cdf,trace,records=job.result()
            founders[name]={r["founder"] for r in records}
            assert len(founders[name])==100
            curves[name]=cdf
            curves[name+"_fixed"]=trace[:,-1]==1
            if name!="reference":
                af[ORIGIN+"_neutral" if name=="test" else name]=trace
            index.extend(records)
    for neutral in ("reference","test"):
        for arm,ids in founders.items():
            if arm!=neutral: assert founders[neutral].isdisjoint(ids)
    OUT.mkdir(parents=True,exist_ok=True)
    for filename, values in [("mass",curves),("trajectories",dict(years=figures.YEARS,**af))]:
        temp=OUT/f"{filename}.tmp.npz"
        np.savez_compressed(temp,**values)
        temp.replace(OUT/f"{filename}.npz")
    shutil.copyfile(manifest,OUT/"simulation_manifest.json")
    base.save(receipt,dict(raw_manifest=base.sha(manifest),records=index,hashes={
        p:base.sha(OUT/p) for p in ("mass.npz","trajectories.npz","simulation_manifest.json")}))


def window_rates(window,strengths,bank,selected):
    """Count one call per history at any cutoff inside the treatment window."""
    low,high=prior.previous.WINDOWS[window]
    reference=bank["reference"]
    p_null=prior.previous.rank_p(reference,bank["test"])
    rows=[]
    nulls=[]
    for alpha in (.05,.01):
        fp=int((p_null[:,low-1:high]<alpha).any(axis=1).sum())
        nulls.append(dict(origin=ORIGIN,window=window,alpha=alpha,fp=fp,n=100,fpr=fp/100))
        for s in strengths:
            k=figures.key(ORIGIN,window,s)
            p=prior.previous.rank_p(reference,selected[k])
            called=(p[:,low-1:high]<alpha).any(axis=1)
            fixed=selected[k+"_fixed"]
            rows.append(dict(origin=ORIGIN,window=window,s=s,alpha=alpha,tp=int(called.sum()),n=100,
                             tpr=called.mean(),fixed=int(fixed.sum()),fixed_calls=int(called[fixed].sum()),
                             fp=fp,neutral_n=100,fpr=fp/100))
    return rows,nulls


def report(workers):
    meta=base.read(OUT/"inputs.json")
    for path,digest in meta["hashes"].items():
        assert base.sha(OUT/path)==digest
    assert len(meta["records"])==2600
    strengths=base.read(OUT/"simulation_manifest.json")["strengths"]
    rows=[]
    nulls=[]
    with np.load(OUT/"mass.npz") as data:
        for window in figures.WINDOWS:
            window_rows,window_nulls=window_rates(window,strengths,data,data)
            rows.extend(window_rows)
            nulls.extend(window_nulls)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(partial(figures.draw_case,out=OUT,origins=LABELS),
                      [(w,ORIGIN,s) for w in figures.WINDOWS for s in strengths]))
    prior.previous.write_table(OUT/"fpr_2pct.tsv",nulls)
    figures.tables(strengths,rows,OUT,LABELS)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("prepare","report"))
    p.add_argument("--raw",type=Path,default=RAW)
    p.add_argument("--workers",type=int,default=4,choices=range(1,21))
    a=p.parse_args()
    if a.phase=="prepare":
        prepare(a.raw.resolve(),a.workers)
    else:
        report(a.workers)
