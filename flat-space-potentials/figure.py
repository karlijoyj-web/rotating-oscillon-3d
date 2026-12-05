"""Plot the two seeded experiments from the recorded trajectories."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from audit import read

fig,axes = plt.subplots(1,2,figsize=(10.8,4.3),layout="constrained")
fig.set_constrained_layout_pads(w_pad=.13,h_pad=.15,wspace=.08)
for ax,model,title,reference in zip(
        axes,("phi6","tmodel"),("Polynomial $\\phi^6$", "T-model"),
        ("d3_3d_phi6_l2.csv", "d3_3d_tmodel_l2.csv")):
    p = read("reference",reference)
    d = read("runs",f"{model}-refined.csv")
    ax.plot(p["t"],p["Lz15"],color="#765494",lw=1.8,label="Reference · 112³")
    ax.plot(d["t"],d["L15"],color="#137d78",lw=1.8,label="Independent · 192³")
    ax.axhline(p["Lz15"][0],color="#627080",lw=.85,ls=(0,(3,3)),label="Reference start")
    ax.set_title(title,loc="left",fontsize=15,pad=10)
    ax.set_xlabel("Time (simulation units)")
    ax.set_xlim(left=0,right=1400 if model=="phi6" else 2400)
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.grid(axis="y",color="#c9d0d4",alpha=.55)
    ax.spines[["right","top"]].set_visible(False)
axes[0].legend(frameon=False,fontsize=9,loc="upper left")
axes[0].set_ylabel("Angular momentum inside radius 15")
fig.savefig(Path(__file__).with_name("spin-comparison.png"),dpi=150,facecolor="white")
