"""Draw the periodic rate scans and their comparisons with the archived 3D traces."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid

from compare import ARCHIVE, HERE, checked_interp, column, curve, read_windows, selected

TEAL = "#006d70"
ORANGE = "#ad4b1b"
BLUE = "#405b9c"
GRAY = "#697784"
GOLD = "#f2d9a5"
DARK = "#1b2b37"


def style(ax, title):
    ax.set_title(title, loc="left", pad=9, fontweight="bold", color=DARK, fontsize=13)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#b9c3c8")
    ax.grid(axis="y", color="#e3e8e9", linewidth=.7)
    ax.set_axisbelow(True)
    ax.tick_params(colors=DARK, labelsize=9)


def line(ax, results, name, **kwargs):
    omega, rate = curve(results/(name+".jsonl"))
    ax.plot(omega, 1e3*rate, **kwargs)


def rate_panels(axes, results, windows):
    mono, polynomial = axes
    style(mono, "Monodromy · the periodic mode keeps growing")
    mono.axvspan(.547, .557, color=GOLD, alpha=.62, label="Predicted edge interval")
    for radius in (32, 48):
        line(mono, results, f"mono-R{radius}", color=GRAY, alpha=.53, lw=1, ls="--",
             label="Periodic, R = 32 and 48" if radius==32 else None)
    line(mono, results, "mono-R40", color=TEAL, lw=2.4, marker=".", label="Periodic, R = 40")
    for n, color in ((112, ORANGE), (256, BLUE)):
        subset = [r for r in selected(windows, "monodromy", n, 200) if float(r["time"]) >= 500]
        mono.plot(column(subset,"center_omega"), 1e3*column(subset,"spin_rate"),
                  lw=1.3, color=color, label=f"Radiating 3D, {n}³")
    mono.set(xlim=(.499, .581), ylim=(-.46, 2.14))
    mono.legend(loc="lower left", frameon=False, fontsize=8)

    style(polynomial, "Polynomial φ⁶ · a sign change near 0.7873")
    polynomial.axvspan(.787, .788, color=GOLD, alpha=.65)
    for radius, pattern in ((32,":"), (48,"--")):
        line(polynomial, results, f"phi-R{radius}", color=GRAY, alpha=.85, ls=pattern,
             label=f"Wall, R = {radius}")
    line(polynomial, results, "phi-R40", color=BLUE, lw=1.7, label="Wall, R = 40")
    line(polynomial, results, "phi-standingfine", color=TEAL, lw=2.4,
         label="Fixed standing tail, R = 40")
    time_check = [r for r in read_windows(results/"phi-propagation-fine.csv") if r["beat"]=="0"]
    polynomial.scatter(column(time_check,"omega"), 1e3*column(time_check,"time_domain_rate"),
                       marker="x", color=ORANGE, s=42, lw=1.7, zorder=5, label="Time evolution, R = 40 core")
    polynomial.set(xlim=(.774, .793), ylim=(-3.4, 7.8))
    polynomial.legend(loc="upper left", frameon=False, fontsize=8, ncols=2)
    for ax in axes:
        ax.axhline(0, color=DARK, lw=.9, zorder=1)
        ax.set_xlabel("Core angular frequency")
        ax.set_ylabel("Spin growth rate (10⁻³ per unit time)")


def time_panels(axes, results, windows):
    mono, polynomial = axes
    style(mono, "The finest monodromy run gains 5% over this interval")
    subset = [r for r in selected(windows, "monodromy", 256, 200)
              if 3500 <= float(r["time"]) <= 4350]
    time = column(subset, "time")
    spin = column(subset, "mean_spin")
    rates = checked_interp(column(subset, "center_omega"), *curve(results/"mono-R40.jsonl"))
    prediction = np.exp(cumulative_trapezoid(rates, time, initial=0.))
    mono.plot(time, prediction, color=TEAL, lw=2, ls="--", label="Periodic rate along measured beat")
    mono.plot(time, spin/spin[0], color=BLUE, lw=2.5, label="Measured 3D spin, 256³")
    for y, color in ((prediction[-1],TEAL), (spin[-1]/spin[0],BLUE)):
        mono.annotate(f"{y:.2f}×", (time[-1],y), xytext=(6,0), textcoords="offset points",
                      color=color, weight="bold", va="center")
    mono.set(xlim=(3490,4460), ylim=(.94,2.84), xlabel="Simulation time",
             ylabel="Spin relative to time 3,500")
    mono.legend(frameon=False, fontsize=9, loc="upper left")

    style(polynomial, "Two fine φ⁶ boxes turn over near the crossing")
    crossings = read_windows(results/"turnover.csv")
    for n, color in ((192, ORANGE), (240, BLUE), (180, GRAY)):
        raw = np.genfromtxt(ARCHIVE/"flat-space-potentials"/"half-seed"/f"independent{n}-long.csv",
                            delimiter=",", names=True)
        normalized = raw["L15"]/max(raw["L15"])
        # Average over four time units for the curve. Peak markers use the raw samples.
        smoothed = np.convolve(normalized, np.ones(9)/9., mode="valid")
        polynomial.plot(raw["t"][4:-4], smoothed, color=color, lw=1.6,
                        label=f"{n}³"+(" (coarser)" if n==180 else ""))
        times = [float(r["first_crossing_time"]) for r in crossings if r["grid"]==str(n)]
        polynomial.axvspan(min(times), max(times), color=color, alpha=.17, lw=0)
        i = np.argmax(raw["L15"])
        polynomial.plot(raw["t"][i], normalized[i], "o", ms=4, color=color)
    polynomial.text(.03,.10,"Shading marks the estimated edge crossings", transform=polynomial.transAxes,
                    fontsize=8, color=DARK, bbox={"facecolor":"white","edgecolor":"none","alpha":.80})
    polynomial.set(xlim=(950,1660), ylim=(0,1.10), xlabel="Simulation time",
                   ylabel="Spin / largest value in that run")
    polynomial.legend(frameon=False, fontsize=8, loc="upper left", ncols=3)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--results", type=Path, default=HERE/"results")
    args = parser.parse_args()
    windows = read_windows(args.results/"windows.csv")
    with plt.rc_context({"font.family":"DejaVu Sans", "axes.labelcolor":DARK, "font.size":10}):
        fig, axes = plt.subplots(2,2, figsize=(12.8,8.1), layout="constrained")
        fig.get_layout_engine().set(hspace=.11, wspace=.05)
        rate_panels(axes[0], args.results, windows)
        time_panels(axes[1], args.results, windows)
        fig.savefig(args.output, dpi=145, facecolor="white")
        plt.close(fig)
