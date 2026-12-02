"""Assemble expanded survival-conditioned neutral banks and recalibrate the ongoing EAS tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
import shutil

import numpy as np
import report_eas_ongoing_windows as ongoing
import check_eas_ongoing_origin_power as diagnostic

pulse=ongoing.pulse
base=pulse.base
ROOT=pulse.prior.OUT
OUT=ROOT/"neutral1000"
RAW=Path.home()/"sim/eas_neutral1000"
MODELS=diagnostic.MODELS
ROLES=("reference","test")


def read_new(item):
    raw,model,role,slot=item
    origin="de_novo" if model=="de_novo" else "introgression"
    name=f"{model}_{role}"
    directory=raw/"groups"/origin/name/f"{slot:03d}"/"s0"
    rec=base.read(directory/"complete.json")
    assert rec["accepted"] and rec["slot"]==slot and rec["cohort"]==rec["window"]==name
    assert rec["origin"]==origin and rec["selection"]==0 and rec["seed_namespace"]==f"eas-neutral1000-v1:{name}:"
    assert rec["ancestry_start_years"]==50000 and rec["stop_years_ago"]==0 and rec["position"]==500000
    pulse_info=base.read(directory/"onset_provenance.json")
    assert pulse_info["onset_sha256"]==rec["onset_sha256"]
    copies={"de_novo":1,"introgression":73,"introgression_2pct":145}[model]
    assert pulse_info["selected_initial_copies"]==copies and pulse_info["population_size"]==3632
    assert pulse_info["donor_haplotypes"]==(0 if origin=="de_novo" else copies)
    if origin=="introgression": assert pulse_info["split_years"]==500000
    af,coef=pulse.prior.trajectory(directory/"trajectory.tsv",rec["trajectory_sha256"])
    assert (coef==0).all() and af[0]==copies/7264 and af[-1]==rec["final_frequency"]
    assert base.sha(directory/"scores.npz")==rec["scores_sha256"]
    with np.load(directory/"scores.npz") as d:
        np.testing.assert_array_equal(d["cutoffs"],np.arange(1000,50001,1000))
        np.testing.assert_array_equal(d["positions"],[500000])
        np.testing.assert_array_equal(d["valid_pairs"],[1000])
        truth,_,mass=d["cdfs"][:,0]
    audit=dict(model=model,role=role,slot=slot,unit=rec["unit"],attempt=rec["attempt"],
               founder=rec["onset_sha256"],trajectory=rec["trajectory_sha256"],scores=rec["scores_sha256"])
    return truth,mass,af[-1]==1,audit


def prepare(raw,workers):
    contract=base.read(raw/"manifest.json")
    assert (contract["target_per_bank"],contract["reused_per_bank"])==(1000,100)
    signature=base.sha(raw/"manifest.json")
    for name,digest in contract["source_banks"].items():
        assert base.sha(ROOT/name)==digest
    OUT.mkdir(parents=True,exist_ok=True)
    path=OUT/"inputs.json"
    if path.is_file():
        meta=base.read(path)
        if meta["manifest"]==signature and all((OUT/k).is_file() and base.sha(OUT/k)==v for k,v in meta["hashes"].items()):
            return
    arrays={}
    audits=[]
    archived_ids={}
    old_pulse=base.read(pulse.OUT/"inputs.json")["records"]
    with np.load(ROOT/"neutral_reference.npz") as old,np.load(pulse.OUT/"mass.npz") as two, \
         np.load(diagnostic.TRUTH) as truth, ThreadPoolExecutor(max_workers=workers) as pool:
        for model in MODELS:
            for role in ROLES:
                k=f"{model}_{role}"
                legacy=f"{model}_{'neutral' if role=='reference' else 'test'}"
                if model==pulse.ORIGIN:
                    historic=two[role]; fixed=two[role+"_fixed"]
                    archived_ids[k]=[r["unit"] for r in old_pulse if r["arm"]==role]
                else:
                    historic=old[legacy]; fixed=np.zeros(100,dtype=bool)
                    archived_ids[k]=old[legacy+"_ids"].tolist()
                assert len(set(archived_ids[k]))==100
                results=list(pool.map(read_new,[(raw,model,role,s) for s in range(100,1000)]))
                true,score,fixed_new,audit=zip(*results)
                arrays[k]=np.concatenate([historic,score])
                arrays[k+"_truth"]=np.concatenate([truth[legacy],true])
                arrays[k+"_fixed"]=np.r_[fixed,fixed_new]
                assert arrays[k].shape==arrays[k+"_truth"].shape==(1000,50)
                audits.extend(audit)
            assert set(archived_ids[model+"_reference"]).isdisjoint(archived_ids[model+"_test"])
    assert len({r["founder"] for r in audits})==len({r["unit"] for r in audits})==len(audits)==5400
    assert not {r["founder"] for r in audits}.intersection(r["founder"] for r in old_pulse)
    temp=OUT/"banks.tmp.npz"
    np.savez_compressed(temp,**arrays)
    temp.replace(OUT/"banks.npz")
    shutil.copyfile(raw/"manifest.json",OUT/"simulation_manifest.json")
    meta=dict(manifest=signature,archived_ids=archived_ids,new_records=audits,hashes={
              p:base.sha(OUT/p) for p in ("banks.npz","simulation_manifest.json")})
    tmp=path.with_suffix(".tmp")
    base.save(tmp,meta)
    tmp.replace(path)


def report(selected_bank=None, output=OUT):
    meta=base.read(OUT/"inputs.json")
    for name,digest in meta["hashes"].items(): assert base.sha(OUT/name)==digest
    for d in (ROOT,pulse.OUT,ongoing.OUT):
        assert base.sha(d/"mass.npz")==base.read(d/"inputs.json")["hashes"]["mass.npz"]
    strengths=base.read(ongoing.OUT/"simulation_manifest.json")["strengths"]
    rows,nulls=[],[]
    with np.load(OUT/"banks.npz") as b,np.load(ROOT/"mass.npz") as old, \
         np.load(pulse.OUT/"mass.npz") as two,np.load(ongoing.OUT/"mass.npz") as extended, \
         (np.load(selected_bank) if selected_bank is not None else nullcontext()) as expanded:
        for model in MODELS:
            ref=b[model+"_reference"];test=b[model+"_test"]
            assert ref.shape==test.shape==(1000,50)
            p_test=pulse.prior.previous.rank_p(ref,test)
            for w,(_,high) in pulse.prior.previous.WINDOWS.items():
                if w not in ongoing.WINDOWS: continue
                source=old
                if model==pulse.ORIGIN: source=two if w=="10k" else extended
                if expanded is not None: source=expanded
                for alpha in (.05,.01):
                    fp=int((p_test[:,:high]<alpha).any(axis=1).sum())
                    nulls.append(dict(origin=model,window=w,alpha=alpha,fp=fp,n=len(test),fpr=fp/len(test)))
                    for s in strengths:
                        k=pulse.figures.key(model,w,s)
                        selected=source[k]
                        called=(pulse.prior.previous.rank_p(ref,selected)[:,:high]<alpha).any(axis=1)
                        fixed=source[k+"_fixed"]
                        rows.append(dict(origin=model,window=w,s=s,alpha=alpha,tp=int(called.sum()),n=len(called),
                            tpr=called.mean(),fixed=int(fixed.sum()),fixed_calls=int(called[fixed].sum()),
                            fp=fp,neutral_n=len(test),fpr=fp/len(test),reference_n=len(ref)))
    pulse.prior.previous.write_table(output/"power.tsv",rows)
    pulse.prior.previous.write_table(output/"fpr.tsv",nulls)
    ongoing.heatmap.plot_tables(output,output,ongoing.WINDOWS)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("prepare","report"))
    p.add_argument("--raw",type=Path,default=RAW)
    p.add_argument("--workers",type=int,default=4,choices=range(1,21))
    a=p.parse_args()
    if a.phase=="prepare": prepare(a.raw.resolve(),a.workers)
    else: report()
