"""Draw the measured growth, core clocks and signed fluxes of the weak kick."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from score import HERE, REPO, load_trace

WEAK = "#006969"
FINE = "#695195"
FULL = "#8f6847"
GOLD = "#f3db9d"


def set_panel(ax, title):
    ax.set_title(title, loc="left", fontsize=13, fontweight="bold", pad=9)
    ax.spines[["right","top"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#a9b3b6")
    ax.grid(axis="y", color="#e3e9e8", lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--results",type=Path,default=HERE/"results")
    parser.add_argument("--tiny192",type=Path,default=HERE/"results/tenth-n192.csv.gz")
    parser.add_argument("--tiny256",type=Path,default=HERE/"results/tenth-n256.csv.gz")
    args=parser.parse_args()
    scores=json.loads((args.results/"scores.json").read_text())
    with (args.results/"windows.csv").open() as f:
        windows=list(csv.DictReader(f))
    fig,axes=plt.subplots(2,2,figsize=(12.4,7.5),layout="constrained")
    fig.get_layout_engine().set(hspace=.10,wspace=.05)
    spin,clock,rate,flux=axes.ravel()
    for ax,title in zip(axes.ravel(),("How much spin stays inside radius 15?",
            "When does the core reach 0.557?","Spin growth between times 3,500 and 4,500",
            "Flux contributions during the same window")):
        set_panel(ax,title)
    first=scores["tenth192"]["crossing"]["200"].get("time")
    visible_stop=min(12000,first+1000) if first is not None else 12000
    visible_frequencies=[]
    records=(("full192","Full kick, 192³",FULL,REPO/"isolated-spin/runs/m13_n192.csv",4500),
             ("tenth192","Tenth kick, 192³",WEAK,args.tiny192,12000),
             ("tenth256","Tenth kick, 256³",FINE,args.tiny256,4500))
    for label,legend,color,path,end in records:
        trace=load_trace(path,end)
        mask=trace["t"]<=visible_stop
        t,j=trace["t"][mask],trace["L15"][mask]
        # Twenty-five unit running mean for display only. The fits use all raw samples.
        j=np.convolve(j,np.ones(25)/25,mode="valid")
        spin.plot(t[12:-12:8],j[::8],color=color,lw=1.8,label=legend)
        if label=="tenth192" and first is not None:
            spin.scatter(first,np.interp(first,t[12:-12],j),s=38,color=WEAK,edgecolor="white",
                         zorder=4,label="First 0.557 crossing, tenth kick")
        rows=[r for r in windows if r["run"]==label and r["width"]=="200"]
        clock.plot([float(r["time"]) for r in rows],[float(r["omega"]) for r in rows],
                   color=color,lw=1.7,label=legend)
        visible_frequencies.extend(float(r["omega"]) for r in rows if float(r["time"])<=visible_stop)
    for ax in (spin,clock):
        ax.axvspan(3500,4500,color=GOLD,alpha=.55,zorder=0,lw=0,
                   label="Fixed test interval" if ax is spin else None)
        ax.set_xlabel("Simulation time")
    spin.set_yscale("symlog",linthresh=1)
    spin.axhline(0,color="#495257",lw=.85)
    spin.set_ylabel("Signed enclosed spin")
    spin.legend(frameon=False,fontsize=8,loc="best")
    clock.axhline(.557,color="#343850",ls="--",lw=1.2,label="0.557 crossing")
    clock.set_ylabel("Measured angular frequency")
    if first is not None:
        clock.scatter([first],[.557],s=36,color=WEAK,edgecolor="white",zorder=4)
        clock.set_xlim(1400,visible_stop)
    clock.set_ylim(min(visible_frequencies)-.002,max(visible_frequencies)+.003)
    clock.legend(frameon=False,fontsize=8,loc="best")
    labels=("full192","tenth192","full256","tenth256")
    xpos=np.arange(len(labels))
    for i,lab in enumerate(labels):
        y=[1e3*scores[lab]["late"][str(r)]["log_slope"] for r in (15,22)]
        color=FULL if lab.startswith("full") else WEAK if lab=="tenth192" else FINE
        rate.plot([i-.10,i+.10],y,color=color,linewidth=1)
        rate.scatter(i-.10,y[0],color=color,s=46,label="Radius 15" if i==0 else None)
        rate.scatter(i+.10,y[1],facecolor="white",edgecolor=color,s=46,label="Radius 22" if i==0 else None)
    rate.axhline(.5,color="#44495e",lw=1.3,ls="--",label="Slowdown forecast")
    rate.axhline(0,color="#495257",lw=.85)
    rate.set_xticks(xpos,["Full\n192³","Tenth\n192³","Full\n256³","Tenth\n256³"])
    rate.set_xlim(-.65,3.65)
    rate.set_ylabel("Log spin slope (10⁻³ per unit time)")
    rate.legend(frameon=False,fontsize=8,loc="best")
    pos=np.arange(5)
    for lab,dx,color in (("tenth192",-.18,WEAK),("tenth256",.18,FINE)):
        late=scores[lab]["late"]["15"]
        vals=late["contributions_per_time"]
        heights=[1e3*vals[k] for k in ("m2","m4","m6","residual")]+[1e3*late["log_slope"]]
        flux.bar(pos+dx,heights,.33,color=color,label=lab[-3:]+"³")
    flux.axhline(0,color="#495257",lw=.85)
    flux.set_xticks(pos,["m = 2","m = 4","m = 6","Residual","Net fit"])
    flux.set_ylabel("Rate per unit enclosed spin (10⁻³)")
    flux.legend(frameon=False,fontsize=8)
    fig.savefig(args.output,dpi=150,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
