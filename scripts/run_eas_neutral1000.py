"""Top up the three EAS neutral reference and held-out banks to 1,000 survivors each."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import time
import fcntl

import run_eas_causal_50k as sim
import numpy as np

RAW = Path.home()/"sim/eas_neutral1000"
MODELS = {"de_novo":0., "introgression":.01, "introgression_2pct":.02}
ROLES = ("reference","test")


def group_name(model,role):
    return f"{model}_{role}"


def prepare(raw):
    source=sim.OUT
    old=json.loads((source/"simulation_manifest.json").read_text())["configs"]["10k"]
    configs={}
    for model,fraction in MODELS.items():
        for role in ROLES:
            name=group_name(model,role)
            cfg=dict(old,pulse_fraction=fraction,seed_namespace=f"eas-neutral1000-v1:{name}:",
                     ancestry_source_sha256=sim.base.digest(sim.arrays.ancestor.__file__),
                     null_condition="Original focal allele present today, including fixation")
            cfg["slim"]=os.environ.get("EAS_SLIM",cfg["slim"] if Path(cfg["slim"]).is_file() else str(sim.base.REPO/".native/bin/slim"))
            cfg["decoder"]=os.environ.get("EAS_DECODER",str(sim.base.REPO/"bin/gamma_smc"))
            configs[name]=cfg
    for field in ("slim","decoder"):
        assert sim.base.digest(cfg[field])==cfg[field+"_sha256"]
    assert sim.base.digest(sim.base.REPO/"no_introgression_EAS_sim/resources/EAS.npz")==cfg["phlash_sha256"]
    pairs=np.column_stack(np.triu_indices(200,1))
    chosen=np.sort(np.random.default_rng(1729).choice(len(pairs),1000,replace=False))
    for path,expected in [(raw/"pairs.tsv",pairs[chosen]),(raw/"positions.txt",np.array([500000]))]:
        if not path.exists():
            np.savetxt(path,expected,fmt="%d",delimiter="\t")
        np.testing.assert_array_equal(np.loadtxt(path,ndmin=expected.ndim),expected)
    pair_hash=json.loads((sim.series.OUT/"simulation_manifest.json").read_text())["input_sha256"]["pairs.tsv"]
    assert sim.base.digest(raw/"pairs.tsv")==pair_hash
    contract=dict(configs=configs,models=MODELS,roles=ROLES,target_per_bank=1000,reused_per_bank=100,
                  new_slots_inclusive=[100,999],selection=0.,pairs_sha256=pair_hash,
                  source_banks={str(p.relative_to(source)):sim.base.digest(p) for p in
                                [source/"neutral_reference.npz",source/"two_windows_pulse02/mass.npz"]},
                  founder_rule="Independent de novo founder per slot, fresh pulse founder per proposal",
                  scoring="Original site at 500000 bp, 1000 sample pairs, 50 cumulative cutoffs 1..50 kya")
    manifest=raw/"manifest.json"
    if manifest.exists():
        assert json.loads(manifest.read_text())==json.loads(json.dumps(contract))
    else:
        sim.base.save(manifest,contract)
    return configs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,21),default=4)
    parser.add_argument("--raw",type=Path,default=RAW)
    args=parser.parse_args()
    raw=args.raw.resolve()
    raw.mkdir(exist_ok=True,parents=True)
    with (raw/"workflow.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        configs=prepare(raw)
        for f in (Path(__file__),Path(sim.__file__),Path(sim.arrays.__file__),Path(sim.arrays.ancestor.__file__),Path(sim.base.__file__)):
            dest=raw/"executed_sources"/(f.stem+"_"+sim.base.digest(f)[:12]+".py")
            dest.parent.mkdir(exist_ok=True)
            if not dest.exists(): shutil.copyfile(f,dest)
        slim=next(iter(configs.values()))["slim"]
        os.environ["LD_LIBRARY_PATH"]=str(Path(slim).parent.parent/"lib")+":"+os.environ.get("LD_LIBRARY_PATH","")
        print(f"{time.ctime()} | {raw} | {args.workers} workers | 5400 new, 600 archived",flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            jobs=[]
            for slot in range(100,1000):
                for model in MODELS:
                    origin="de_novo" if model=="de_novo" else "introgression"
                    for role in ROLES:
                        name=group_name(model,role)
                        jobs.append(pool.submit(sim.group,raw,origin,name,slot,configs[name],(0.,)))
            for i,job in enumerate(as_completed(jobs),1):
                job.result()
                if i%25==0: print(f"{time.ctime()} | {i}/{len(jobs)} slots complete",flush=True)


if __name__=="__main__":
    main()
