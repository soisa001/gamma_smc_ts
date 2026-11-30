"""Build the two-window power table and one AF figure per EAS treatment."""
import argparse
import csv
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["MPLBACKEND"] = "Agg"
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import report_eas_causal_50k as prior

OUT = prior.OUT / "two_windows"
WINDOWS = {"10k": (10, 0), "50_30k": (50, 30)}
ORIGINS = {"de_novo": "De novo", "introgression": "1% introgression"}
YEARS = np.arange(50000, -1, -100)
STYLE = {"font.size": 15, "pdf.fonttype": 42, "ps.fonttype": 42}
COLUMNS = [(w, o) for w in WINDOWS for o in ORIGINS]


def key(origin, window, strength):
    return f"{origin}_{window}_s{strength:g}"


def read_case(args):
    raw, window, origin, strength, records = args
    case = key(origin, window, strength)
    years = np.arange(50000, -1, -25)
    start, end = WINDOWS[window]
    selected = (years <= start*1000) & ((years > end*1000) if end else True)
    traces = []
    assert len(records) == 100
    for slot, record in enumerate(records):
        assert record["case"] == case and record["slot"] == slot
        directory = raw/"groups"/origin/window/f"{slot:03d}"/f"s{strength:g}"
        af, coefficient = prior.trajectory(directory/"trajectory.tsv", record["trajectory"])
        np.testing.assert_allclose(coefficient, np.where(selected, strength, 0))
        traces.append(af[::4])
    return case, np.stack(traces)


def prepare(raw, strengths, workers):
    manifest = prior.OUT/"inputs.json"
    reference = prior.OUT/"neutral_reference.npz"
    signature = dict(selected_manifest=prior.base.sha(manifest), neutral=prior.base.sha(reference),
                     years_before_present=[50000,0], step_years=100, windows=WINDOWS,
                     strengths=strengths, origins=list(ORIGINS), target=100)
    cache = OUT/"trajectories.npz"
    receipt = OUT/"trajectories.json"
    if receipt.is_file():
        info = prior.base.read(receipt)
        if info["inputs"] == json.loads(json.dumps(signature)) and cache.is_file() and prior.base.sha(cache)==info["sha256"]:
            return
    records = {}
    for row in prior.base.read(manifest)["records"]:
        records.setdefault(row["case"], []).append(row)
    tasks = [(raw, w, o, s, sorted(records[key(o,w,s)], key=lambda r:r["slot"]))
             for w,o in COLUMNS for s in strengths]
    banks = prior.neutral_banks()
    data = {o+"_neutral": banks[o+"_test_af"][:,::4] for o in ORIGINS}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        data.update(pool.map(read_case,tasks))
    assert all(a.shape==(100,len(YEARS)) and np.isfinite(a).all() for a in data.values())
    with np.load(prior.OUT/"mass.npz") as scores:
        for w,o in COLUMNS:
            for s in strengths:
                name = key(o,w,s)
                np.testing.assert_array_equal(data[name][:,-1]==1, scores[name+"_fixed"])
    tmp = cache.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, years=YEARS, **data)
    tmp.replace(cache)
    prior.base.save(receipt, dict(inputs=signature, sha256=prior.base.sha(cache)))


def save(fig, name, out=OUT):
    for ext in ("pdf","png"):
        fig.savefig(out/f"{name}.{ext}", dpi=150, metadata={"Creator":"EAS causal-site selection study"})
    plt.close(fig)


def draw_case(args, out=OUT, origins=ORIGINS):
    w, origin, s = args
    name = key(origin,w,s)
    with np.load(out/"trajectories.npz") as d:
        np.testing.assert_array_equal(d["years"], YEARS)
        neutral, selected = d[origin+"_neutral"],d[name]
    start,end = WINDOWS[w]
    plt.rcParams.update(STYLE)
    fig,axes = plt.subplots(2,1,figsize=(11,8.5),sharex=True,sharey=True)
    fig.subplots_adjust(left=.12,right=.97,bottom=.11,top=.80,hspace=.38)
    fig.suptitle(f"{origins[origin]}   ·   Selection {start}–{end} kya   ·   s = {s:.3f}", y=.965, fontsize=22)
    fig.legend([Line2D([],[],color="#536675",lw=.8),Line2D([],[],color="#384755",lw=2.5),Patch(color="#f8e6ca")],
               ["Individual replicate","Pointwise median","Selection window"], ncol=3,
               frameon=False,loc="upper center",bbox_to_anchor=(.53,.91))
    for ax,a,title,color in zip(axes,(neutral,selected),("Neutral","Selected"),("#4f697d","#9c4224")):
        if title=="Selected":
            ax.axvspan(end,start,color="#f8e6ca",zorder=0)
        ax.plot(YEARS/1000,a.T,color=color,lw=.65,alpha=.25)
        ax.plot(YEARS/1000,np.median(a,axis=0),color=color,lw=2.6)
        ax.set_title(f"{title}  ·  100 replicates",loc="left",fontsize=16)
        ax.set(xlim=(50,0),ylim=(-.02,1.025),ylabel="Allele frequency",yticks=[0,.25,.50,.75,1])
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.grid(axis="y",alpha=.15)
        ax.spines[["top","right"]].set_visible(False)
    axes[-1].set_xlabel("Time before present (kya)")
    save(fig,"af_"+name,out)


def tables(strengths, extra_rows=(), out=OUT, origins=ORIGINS):
    with (prior.OUT/"power.tsv").open() as stream:
        rows = [r for r in csv.DictReader(stream,delimiter="\t") if r["window"] in WINDOWS]
    rows.extend(extra_rows)
    columns = [(w,o) for w in WINDOWS for o in origins]
    assert len(rows) == 2*len(strengths)*len(columns) and all(int(r["n"])==int(r["neutral_n"])==100 for r in rows)
    prior.previous.write_table(out/"power.tsv",rows)
    index = ["# Allele-frequency trajectories and within-window detection", "",
             "Each percentage in the treatment rows opens its allele-frequency PDF. Individual PNGs have the same filename stem. Each figure shows 100 surviving selected histories and 100 origin-matched held-out neutrals from 50 kya to present at 100-year plotting intervals. The shaded interval marks selection.", ""]
    for alpha in (.05,.01):
        vals = {(r["window"],r["origin"],float(r["s"])):r for r in rows if float(r["alpha"])==alpha}
        rates = np.array([[int(vals[w,o,s]["tp"]) for w,o in columns] for s in strengths])
        fpr = [int(vals[w,o,strengths[0]]["fp"]) for w,o in columns]
        assert all(int(vals[w,o,s]["fp"])==fpr[i] for i,(w,o) in enumerate(columns) for s in strengths)
        headers = [f"{WINDOWS[w][0]}–{WINDOWS[w][1]} kya · {origins[o]}" for w,o in columns]
        index.extend([f"## Pointwise p < {alpha:g}", "", "| s | "+" | ".join(headers)+" |",
                      "|"+ "---:|"*(1+len(columns))])
        for s, row in zip(strengths,rates):
            links=[]
            for (w,o),v in zip(columns,row):
                folder = OUT if o in ORIGINS else out
                link = Path(os.path.relpath(folder/f"af_{key(o,w,s)}.pdf", out)).as_posix()
                links.append(f"[{v}%]({link})")
            index.append("| "+" | ".join([f"{s:.3f}",*links])+" |")
        index.extend(["| Neutral FPR | "+" | ".join(f"{v}%" for v in fpr)+" |",""])
        plt.rcParams.update(STYLE)
        fig,ax=plt.subplots(figsize=(10 if len(origins)==2 else 12.5,8.5))
        fig.subplots_adjust(left=.19,right=.96,top=.78,bottom=.11)
        fig.suptitle(f"Within-window detection at pointwise p < {alpha:g}",fontsize=21,y=.97)
        for i,title in enumerate(("10–0 kya","50–30 kya")):
            ax.text(i*len(origins)+(len(origins)-1)/2,-1.48,title,ha="center",va="center",fontsize=18,weight="bold",clip_on=False)
        grid=np.vstack([rates,fpr])
        for y,row in enumerate(grid):
            for x,v in enumerate(row):
                cmap=plt.get_cmap("Oranges" if y==len(strengths) else "Blues")
                ax.add_patch(plt.Rectangle((x-.5,y-.5),1,1,color=cmap(.08+.88*v/100),ec="white"))
                ax.text(x,y,f"{v}%",ha="center",va="center",color="white" if v>=60 else "#142634",fontsize=13)
        ax.axvline(len(origins)-.5,color="white",lw=4)
        ax.set(xlim=(-.5,len(columns)-.5),ylim=(len(strengths)+.5,-.5),xticks=range(len(columns)),
               xticklabels=[origins[o] for w,o in columns],yticks=range(len(grid)),
               yticklabels=[f"{s:.3f}" for s in strengths]+["Neutral FPR"],ylabel="Selection coefficient")
        ax.xaxis.tick_top()
        ax.tick_params(length=0,pad=6,labelsize=13)
        for sp in ax.spines.values(): sp.set_visible(False)
        fig.text(.5,.045,"Each percentage is a count out of 100 replicates.",ha="center",fontsize=14)
        save(fig,f"power_{alpha:g}",out)
    (out/"README.md").write_text("\n".join(index),encoding="utf-8")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,default=prior.RAW)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    assert 1<=args.workers<=24
    OUT.mkdir(exist_ok=True)
    strengths=prior.base.read(prior.OUT/"simulation_manifest.json")["strengths"]
    prepare(args.raw,strengths,args.workers)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(draw_case,[(w,o,s) for w,o in COLUMNS for s in strengths]))
    tables(strengths)
    print(f"{OUT} | 48 AF figures | 2 power tables | {args.workers} workers")


if __name__=="__main__":
    main()
