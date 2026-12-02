"""Display both EAS selection windows within each origin-specific heatmap."""
import csv
import os

os.environ["MPLBACKEND"] = "Agg"
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

import report_eas_two_windows as figures

SOURCE = figures.prior.OUT/"two_windows_pulse02"
OUT = SOURCE/"by_origin"
ORIGINS = {**figures.ORIGINS, "introgression_2pct": "2% introgression"}


def draw_panel(ax, origin, strengths, rows, windows):
    for y,s in enumerate([*strengths,None]):
        for x,w in enumerate(windows):
            row = rows[origin,w,s or strengths[0]]
            count, total = ("tp","n") if s is not None else ("fp","neutral_n")
            assert 0<=int(row[count])<=int(row[total]) and int(row[total])>0
            value = 100*int(row[count])/int(row[total])
            color = plt.get_cmap("Blues" if s is not None else "Oranges")(.08+.88*value/100)
            ax.add_patch(Rectangle((x,y),1,1,facecolor=color,edgecolor="white",linewidth=1))
            ax.text(x+.5,y+.5,f"{value:g}%",ha="center",va="center",fontsize=13,
                    color="white" if value>=60 else "#152635")
    ax.set(xlim=(0,2),ylim=(1+len(strengths),0),xticks=[.5,1.5],
           xticklabels=[f"{start}–{end} kya" for start,end in windows.values()],yticks=np.arange(len(strengths)+1)+.5,
           yticklabels=[f"{s:.3f}" for s in strengths]+["Neutral FPR"])
    ax.xaxis.tick_top()
    ax.tick_params(axis="both",length=0,labelsize=13,pad=6)
    for sp in ax.spines.values():
        sp.set_visible(False)


def render(alpha, models, strengths, rows, windows, out):
    combined = len(models)>1
    width = 12 if combined else 5.6
    fig,axs=plt.subplots(1,len(models),figsize=(width,8.5),sharey=True,squeeze=False)
    fig.subplots_adjust(left=.12 if combined else .31,right=.98,top=.80,bottom=.095,wspace=.12)
    title="Within-window detection" if combined else ORIGINS[models[0]]
    fig.suptitle(title,y=.98,fontsize=23,weight="bold")
    n, = {int(r["n"]) for r in rows.values()}
    neutral_n, = {int(r["neutral_n"]) for r in rows.values()}
    sizes=f"{n} replicates per cell" if n==neutral_n else f"{n} selected   ·   {neutral_n:,} test neutrals"
    separator="\n" if not combined and n!=neutral_n else "   ·   "
    fig.text(.5,.915,f"Pointwise p < {alpha:g}{separator}{sizes}",ha="center",va="center",fontsize=14)
    for ax,origin in zip(axs[0],models):
        draw_panel(ax,origin,strengths,rows,windows)
        if combined: ax.set_title(ORIGINS[origin],fontsize=17,pad=28)
    axs[0,0].set_ylabel("Selection coefficient",fontsize=15)
    fig.text(.52,.035,"Blue = selected TPR      Orange = neutral FPR",ha="center",fontsize=13)
    name="comparison" if combined else models[0]
    figures.save(fig,f"{name}_p{alpha:g}",out)


def plot_tables(source=SOURCE,out=OUT,windows=figures.WINDOWS):
    out.mkdir(exist_ok=True)
    with (source/"power.tsv").open() as f:
        data=list(csv.DictReader(f,delimiter="\t"))
    assert len(data)==144
    strengths=sorted({float(row["s"]) for row in data})
    assert len(strengths)==12
    plt.rcParams.update(figures.STYLE)
    for alpha in (.05,.01):
        rows={(r["origin"],r["window"],float(r["s"])):r for r in data if float(r["alpha"])==alpha}
        assert len(rows)==72
        for origin in ORIGINS:
            for w in windows:
                assert len({rows[origin,w,s]["fp"] for s in strengths})==1
            render(alpha,[origin],strengths,rows,windows,out)
        render(alpha,list(ORIGINS),strengths,rows,windows,out)


if __name__=="__main__":
    plot_tables()
