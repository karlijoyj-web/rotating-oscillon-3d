"""Plot the signed-current records and the three outer-boundary comparisons."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from audit import one, records, trace


def draw(results, path):
    traces=records(results,"signed-traces.csv")
    matrices=records(results,"multipliers.csv")
    poles=records(results,"outgoing-poles.csv")
    teal, amber, gray, ink = "#006d71", "#b15317", "#62687d", "#1c2933"
    plt.rcParams.update({"font.size":10,"axes.titlesize":13,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":ink,"ytick.color":ink,"axes.spines.right":False,
                         "axes.spines.top":False,"axes.edgecolor":"#a0a9aa","savefig.facecolor":"white"})
    fig=plt.figure(figsize=(10.2,7.1),layout="constrained")
    grid=fig.add_gridspec(2,2,height_ratios=[1.35,0.72])
    spin=fig.add_subplot(grid[0,0])
    spectrum=fig.add_subplot(grid[0,1])
    flux=fig.add_subplot(grid[1,:])
    fig.suptitle("A rotating perturbation on a repeating oscillon",fontsize=18,fontweight="bold")
    beats=np.arange(161)
    y=trace(traces)
    frozen=trace(traces,frozen=1)
    curves=np.array([trace(traces,radius=r)[:,0] for r in (32,40,48)])
    curves=curves/curves[:,[0]]
    spin.fill_between(beats,curves.min(axis=0),curves.max(axis=0),color=teal,alpha=0.16,
                      label="Three cavity sizes")
    spin.plot(beats,y[:,0]/y[0,0],color=teal,lw=2.4,label="Repeating field, radius-40 cavity")
    spin.plot(beats,frozen[:,0]/frozen[0,0],color=gray,lw=2,ls="--",label="Time-averaged restoring force")
    spin.set(xlim=(0,160),ylim=(0,14.5),xlabel="Complete beats",ylabel="Enclosed spin / starting spin")
    spin.set_title("Spin inside radius 15",loc="left",fontweight="bold")
    spin.legend(frameon=False,loc="upper left",fontsize=8.6)
    radii=np.array([32,40,48])
    for w, marker, color, label, offset in ((0,"s",gray,"Reflecting wall",-0.65),
                                            (8,"o",teal,"Absorbing layer",0)):
        gain=[float(one(matrices,radius=r,spacing=0.125,harmonics=31,half_steps=256,
                        sponge_width=w,sponge_strength=2 if w else 0,spatial_order=4)["multiplier_per_beat"])-1
              for r in radii]
        spectrum.scatter(radii+offset,gain,s=52,marker=marker,color=color,label=label)
    exact=[float(one(poles,background_radius=r,background_spacing=0.125,match_radius=22,spacing=0.0625,
                     sidebands_each_side=8,taper=4)["multiplier_per_beat"])-1 for r in radii]
    spectrum.scatter(radii+0.7,exact,s=67,marker="x",linewidths=2,color=amber,label="Outgoing exterior")
    spectrum.set_title("Amplitude gained per beat",loc="left",fontweight="bold")
    spectrum.set(xlim=(29.5,50.5),ylim=(0,0.051),xticks=radii,xlabel="Radius of background cavity")
    spectrum.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    spectrum.legend(frameon=False,loc="center right",fontsize=8.6)
    for ax in (spin,spectrum):
        ax.grid(axis="y",alpha=0.20); ax.set_axisbelow(True)
    flux.set_title("Signed angular momentum over 160 beats",loc="left",fontweight="bold")
    for j,(label,offset) in enumerate((("Radius 15",0),("Radius 22",4))):
        pos=y[-1,offset]-y[0,offset]
        neg=y[-1,offset+1]
        flux.barh(j,neg,height=0.40,color=amber)
        flux.barh(j,pos,height=0.40,color=teal)
        flux.text(neg/2,j,f"{neg:+.2f}   outward flux",ha="center",va="center",color="white",fontsize=10)
        flux.text(pos/2,j,f"{pos:+.2f}   gained inside",ha="center",va="center",color="white",fontsize=10)
    flux.axvline(0,color=ink,lw=1)
    flux.set(yticks=[0,1],yticklabels=["Radius 15","Radius 22"],ylim=(1.65,-0.7),
             xlim=(-35,35),xlabel="Linear perturbation units, common normalization")
    fig.savefig(path,dpi=155)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    draw(args.results,args.output)
