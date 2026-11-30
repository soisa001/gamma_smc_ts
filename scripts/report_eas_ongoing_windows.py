"""Power at the causal site for EAS selection continuing from 10 or 50 kya to present."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import shutil

import numpy as np
import plot_eas_power_by_origin as heatmap
import report_eas_pulse02 as pulse

OUT = pulse.prior.OUT/"ongoing_windows"
WINDOWS = {"10k":(10,0), "50k":(50,0)}
RAW = Path.home()/"sim/eas_causal_pulse02_ongoing"


def prepare(raw,workers):
    manifest=raw/"manifest.json"
    cfg=pulse.base.read(manifest)
    assert set(cfg["configs"])=={"50k"} and cfg["target"]==100 and cfg["origins"]==["introgression"]
    settings=cfg["configs"]["50k"]
    assert settings["selection_start_years"]==settings["allele_age_years"]==settings["pulse_years"]==50000
    assert settings["selection_end_years"]==0 and settings["pulse_fraction"]==.02 and settings["retain_fixation"]
    assert cfg["reused_neutral_bank_sha256"]==pulse.base.sha(pulse.OUT/"mass.npz")
    signature=pulse.base.sha(manifest)
    OUT.mkdir(parents=True,exist_ok=True)
    receipt=OUT/"inputs.json"
    if receipt.exists():
        meta=pulse.base.read(receipt)
        if meta["manifest"]==signature and all((OUT/f).exists() and pulse.base.sha(OUT/f)==h for f,h in meta["hashes"].items()):
            return
    archived=pulse.base.read(pulse.OUT/"inputs.json")
    other_founders={r["founder"] for r in archived["records"]}
    curves,records={},[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(pulse.read_arm,raw,"50k",s) for s in cfg["strengths"]]
        for job in jobs:
            name,mass,trace,index=job.result()
            founders={r["founder"] for r in index}
            assert len(founders)==100 and founders.isdisjoint(other_founders)
            curves[name]=mass
            curves[name+"_fixed"]=trace[:,-1]==1
            records.extend(index)
    assert len(records)==1200
    temp=OUT/"mass.tmp.npz"
    np.savez_compressed(temp,**curves)
    temp.replace(OUT/"mass.npz")
    shutil.copyfile(manifest,OUT/"simulation_manifest.json")
    pulse.base.save(receipt,dict(manifest=signature,records=records,hashes={
        f:pulse.base.sha(OUT/f) for f in ("mass.npz","simulation_manifest.json")}))


def report():
    meta=pulse.base.read(OUT/"inputs.json")
    for f,h in meta["hashes"].items():
        assert pulse.base.sha(OUT/f)==h
    cfg=pulse.base.read(OUT/"simulation_manifest.json")
    assert pulse.base.sha(pulse.OUT/"mass.npz")==cfg["reused_neutral_bank_sha256"]
    with np.load(OUT/"mass.npz") as selected,np.load(pulse.OUT/"mass.npz") as bank:
        new_rows,_=pulse.window_rates("50k",cfg["strengths"],bank,selected)
    with (pulse.OUT/"power.tsv").open() as f:
        rows=[r for r in csv.DictReader(f,delimiter="\t") if r["window"]=="10k"]
    with (pulse.prior.OUT/"power.tsv").open() as f:
        rows.extend(r for r in csv.DictReader(f,delimiter="\t") if r["window"]=="50k")
    rows.extend(new_rows)
    assert len(rows)==144 and len({(r["window"],r["origin"],float(r["s"]),float(r["alpha"])) for r in rows})==144
    pulse.prior.previous.write_table(OUT/"power.tsv",rows)
    heatmap.plot_tables(OUT,OUT,WINDOWS)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("prepare","report"))
    p.add_argument("--raw",type=Path,default=RAW)
    p.add_argument("--workers",type=int,default=4,choices=range(1,21))
    args=p.parse_args()
    if args.phase=="prepare":
        prepare(args.raw.resolve(),args.workers)
    else:
        report()
