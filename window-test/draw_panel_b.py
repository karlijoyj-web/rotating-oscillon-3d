"""Print-sized rendering of Panel B using the same points and comparison lines."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MultipleLocator

ROOT = Path(__file__).resolve().parent


def draw(destination):
    data = json.loads((ROOT / "window_results.json").read_text())
    runs = data["runs"]
    fig, ax = plt.subplots(figsize=(8.2, 2.35), layout="constrained")
    ink, gray, teal = "#183439", "#52696e", "#0e756e"
    ax.axhline(0, color=gray, lw=1.2, ls="--", label="Isolated linear prediction")
    series = (
        ("end_a8_112_T10k", "w1000", "Reference, 112³", "o-", teal),
        ("end_a8_fine168_T6k", "w1000", "Fine grid, 168³", "o", "#d57d0a"),
        ("probe_a8_T10k", "w1000", "Box width 64", "^-", "#cb385d"),
        ("blind_b70_v15_T8k", "windows", "Impact offset 7", "v-", "#774ab0"),
    )
    for name, group, label, style, color in series:
        pts = runs[name][group]
        fine = group == "w1000" and name.startswith("end_a8_fine")
        ax.plot([row["t_mid"] for row in pts], [row["delta_pct"] for row in pts], style,
                label=label, color=color, mfc="none" if fine else color,
                mew=1.7 if fine else 0.6, ms=7.5 if fine else 4.3,
                lw=1.8, zorder=5 if fine else 3)
    lone = next(row for row in data["lone_3d_checks"] if row["name"] == "late_chiral_e055")
    ax.axhline(lone["delta_pct"], color="#077457", lw=1.4, ls=":", label="Hand-spun core")
    ax.set(xlim=(550,10000), ylim=(-2.38,0.20), xlabel="Window midpoint (simulation time)",
           ylabel="Offset from linear beat (%)")
    ax.yaxis.set_major_locator(MultipleLocator(.5))
    ax.xaxis.set_major_locator(MultipleLocator(2000))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.grid(axis="y", color="#dce5e4", lw=.7, zorder=0)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["bottom","left"]].set_color("#b8c9c6")
    ax.tick_params(labelsize=9.5, colors=gray)
    ax.xaxis.label.set_color(ink)
    ax.yaxis.label.set_color(ink)
    ax.legend(loc="center left", bbox_to_anchor=(1.005, .5), frameon=False,
              labelcolor=ink, fontsize=9, handlelength=2.3)
    fig.savefig(destination, dpi=200, facecolor="white", metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
