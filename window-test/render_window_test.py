import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from scipy.interpolate import PchipInterpolator

OUT_DIR = Path(__file__).resolve().parent

with open(OUT_DIR / "window_results.json") as f:
    res = json.load(f)

rad_rows = sorted(res["radial_branch"], key=lambda r: r["w0_phi"])
uniq = []
for r in rad_rows:
    if not uniq or (r["w0_phi"] - uniq[-1]["w0_phi"]) > 3e-4:
        uniq.append(r)

w0_grid = np.array([r["w0_phi"] for r in uniq])
dw_grid = np.array([r["dw_lin"] for r in uniq])
cs_dw = PchipInterpolator(w0_grid, dw_grid)
w0_dense = np.linspace(0.555, 0.835, 400)
dw_dense = cs_dw(w0_dense)

base16 = res["runs"]["end_a8_112_T10k"]["w1600"]
base10 = res["runs"]["end_a8_112_T10k"]["w1000"]
fine10 = res["runs"]["end_a8_fine168_T6k"]["w1000"]
probe16 = res["runs"]["probe_a8_T10k"]["w1600"]
probe10 = res["runs"]["probe_a8_T10k"]["w1000"]
blind = res["runs"]["blind_b70_v15_T8k"]["windows"]
a10 = res["runs"]["probe_a10_T3500"]["windows"]
a4 = res["runs"]["gap_a4_b90_v15_T3k"]["windows"]
a5 = res["runs"]["gap_a5_b90_v22"]["windows"]
a6 = res["runs"]["gap_a6_b90_v22"]["windows"]
headon = res["runs"]["ctrl_a8_b0_v08_merge"]["windows"][0]
lone3d = res.get("lone_3d_checks", [])

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "-",
    "axes.edgecolor": "#444444",
    "axes.linewidth": 0.9,
})

fig = plt.figure(figsize=(13.8, 8.8), dpi=200, facecolor="white")
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.20, 1.0], hspace=0.33, wspace=0.25,
              left=0.068, right=0.975, top=0.912, bottom=0.072)

c_iso   = "#1f2937"
c_base  = "#0f766e"
c_fine  = "#d97706"
c_probe = "#e11d48"
c_blind = "#7c3aed"
c_sec   = "#2563eb"
c_ho    = "#991b1b"
c_lone  = "#047857"

# ==============================================================================
# PANEL A: Full monodromy 1/2 branch (w0, 2*Omega) + clean under-arch zoom inset
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])
axA.plot(w0_dense, dw_dense, color=c_iso, lw=2.3, zorder=2, label="Isolated-core linear $l=2$ curve")

axA.plot([x["w0"] for x in a10], [x["beat_slope"] for x in a10], "s--", color="#0284c7", ms=5.2, lw=1.3, zorder=3, label="Deeper $a_{10}$ ($0.4\\to 3.4$k)")
axA.plot([a6[0]["w0"], a5[0]["w0"], a4[0]["w0"], a4[1]["w0"]],
         [a6[0]["beat_slope"], a5[0]["beat_slope"], a4[0]["beat_slope"], a4[1]["beat_slope"]],
         "D", color=c_sec, ms=5.6, zorder=4, label="Other mergers ($a_6, a_5, a_4$)")

axA.annotate("$a_{10}$", (a10[0]["w0"], a10[0]["beat_slope"]), xytext=(5, -10), textcoords="offset points", fontsize=8.5, color="#0284c7", fontweight="bold")
axA.annotate("$a_6$", (a6[0]["w0"], a6[0]["beat_slope"]), xytext=(7, -3), textcoords="offset points", fontsize=8.5, color=c_sec, fontweight="bold")
axA.annotate("$a_5$", (a5[0]["w0"], a5[0]["beat_slope"]), xytext=(-14, 7), textcoords="offset points", fontsize=8.5, color=c_sec, fontweight="bold")
axA.annotate("$a_4$", (a4[1]["w0"], a4[1]["beat_slope"]), xytext=(6, 4), textcoords="offset points", fontsize=8.5, color=c_sec, fontweight="bold")

axA.plot([x["w0"] for x in base16], [x["beat_slope"] for x in base16], "-o", color=c_base, ms=4.8, lw=2.0, zorder=5, label="Ref. grazing $112^3$ ($0.4\\to 10$k)")
axA.plot([x["w0"] for x in probe16], [x["beat_slope"] for x in probe16], "-^", color=c_probe, ms=4.2, lw=1.3, alpha=0.85, zorder=4, label="Shell box $L=64$ ($0.4\\to 10$k)")
axA.plot([x["w0"] for x in blind], [x["beat_slope"] for x in blind], "-v", color=c_blind, ms=4.4, lw=1.3, alpha=0.85, zorder=4, label="Offset $b=7$ ($0.4\\to 8$k)")
axA.plot(headon["w0"], headon["beat_slope"], "*", color=c_ho, ms=9.5, zorder=6, label="Head-on pendulum ($L_z=0$)")

# Highlight zoomed region box on main plot
rect = Rectangle((0.6065, 0.2124), 0.6312 - 0.6065, 0.2214 - 0.2124,
                 fill=False, ec="#64748b", ls=":", lw=1.1, zorder=6)
axA.add_patch(rect)

axA.set_xlim(0.558, 0.822)
axA.set_ylim(0.198, 0.2335)
axA.set_xlabel("Core carrier frequency $\\omega_0$ (rad / time)", fontsize=10)
axA.set_ylabel("Twofold shape beat $2\\Omega$ or $\\Delta\\omega$ (rad / time)", fontsize=10)
axA.set_title("A. Mergers track the isolated-core $l=2$ branch (including its peak)", fontsize=10.6, fontweight="bold", loc="left")
axA.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dddddd", ncol=1)

# Clean zoom inset inside the empty under-arch region
axin = inset_axes(axA, width="100%", height="100%",
                  bbox_to_anchor=(0.39, 0.08, 0.45, 0.47), bbox_transform=axA.transAxes, borderpad=0)
w_z = np.linspace(0.605, 0.632, 120)
axin.plot(w_z, cs_dw(w_z), color=c_iso, lw=2.0, zorder=2)
axin.plot([x["w0"] for x in base16], [x["beat_slope"] for x in base16], "-o", color=c_base, ms=4.2, lw=1.7, zorder=5)
axin.plot([x["w0"] for x in fine10], [x["beat_slope"] for x in fine10], "o", mfc="none", mec=c_fine, mew=1.3, ms=6.0, zorder=6)
axin.plot([x["w0"] for x in probe16], [x["beat_slope"] for x in probe16], "-^", color=c_probe, ms=3.6, lw=1.1, alpha=0.85, zorder=4)
axin.plot([x["w0"] for x in blind], [x["beat_slope"] for x in blind], "-v", color=c_blind, ms=3.6, lw=1.1, alpha=0.85, zorder=4)
for l in lone3d:
    if l["is_chiral"]:
        axin.plot(l["w0"], l["beat"], "P", color=c_lone, ms=6.8, mec="white", mew=0.6, zorder=7)
axin.annotate("0.4–2k", (base16[0]["w0"], base16[0]["beat_slope"]), xytext=(5, -8), textcoords="offset points", fontsize=7.2, color=c_base, fontweight="bold")
axin.annotate("8.4–10k", (base16[-1]["w0"], base16[-1]["beat_slope"]), xytext=(-26, -20), textcoords="offset points", fontsize=7.2, color=c_base, fontweight="bold")
axin.set_xlim(0.6065, 0.6312)
axin.set_ylim(0.2124, 0.2214)
axin.tick_params(labelsize=7.0)
axin.set_title("Zoom: settling corridor (+ fine rings, lone +)", fontsize=7.5, fontweight="bold", pad=2)
axin.set_facecolor("#fafafa")
for sp in axin.spines.values():
    sp.set_visible(True)
    sp.set_edgecolor("#94a3b8")
    sp.set_linewidth(0.8)

# ==============================================================================
# PANEL B: Fractional offset delta(t) vs simulation time
# ==============================================================================
axB = fig.add_subplot(gs[0, 1])
axB.axhline(0.0, color=c_iso, ls="--", lw=1.4, label="Isolated-core linear $l=2$ ($0\\%$)")

axB.plot([x["t_mid"] for x in base10], [x["delta_pct"] for x in base10], "-o", color=c_base, lw=2.2, ms=5.5, zorder=5,
         label="Ref. grazing $112^3$, $L=56$ ($-2.18\\%\\to -0.62\\%$)")
axB.plot([x["t_mid"] for x in fine10], [x["delta_pct"] for x in fine10], "o", mfc="none", mec=c_fine, mew=1.8, ms=8.5, zorder=6,
         label="Fine grazing $168^3$, $L=56$ (matches to $0.03\\%$)")
axB.plot([x["t_mid"] for x in probe10], [x["delta_pct"] for x in probe10], "-^", color=c_probe, lw=1.8, ms=5.0, zorder=4,
         label="Shell box $L=64$ ($-2.15\\%\\to -0.25\\%$)")
axB.plot([x["t_mid"] for x in blind], [x["delta_pct"] for x in blind], "-v", color=c_blind, lw=1.8, ms=5.5, zorder=4,
         label="Offset $b=7$ ($-0.93\\%\\to -0.16\\%$)")

for l in lone3d:
    if l["name"] == "late_chiral_e055":
        axB.axhline(l["delta_pct"], color=c_lone, ls=":", lw=1.7, zorder=3,
                    label=f"Lone 3D chiral core ($q_2={l['q2']:.3f}$, ${l['delta_pct']:+.2f}\\%$)")

axB.annotate("Merger settling\n(drops 66% by 4k)", xy=(2500, -1.11), xytext=(2800, -1.85),
             arrowprops=dict(arrowstyle="->", color="#444444", lw=1.1),
             fontsize=8.4, color="#333333", bbox=dict(boxstyle="round,pad=0.25", fc="#fffbeb", ec="#f59e0b", lw=0.8))
axB.annotate("Locked finite-$q_2$ track\n($q_2\\approx 0.10$ holds $-0.65\\%$)", xy=(6800, -0.71), xytext=(4700, -1.33),
             arrowprops=dict(arrowstyle="->", color=c_base, lw=1.1),
             fontsize=8.2, color=c_base, bbox=dict(boxstyle="round,pad=0.25", fc="#f0fdfa", ec=c_base, lw=0.8))

axB.set_xlim(500, 10000)
axB.set_ylim(-2.45, 0.25)
axB.set_xlabel("Window midpoint simulation time $t$", fontsize=10)
axB.set_ylabel("Offset $(2\\Omega - \\Delta\\omega_{\\mathrm{lin}})/\\Delta\\omega_{\\mathrm{lin}}$ (%)", fontsize=10)
axB.set_title("B. Offset from isolated linear curve shrinks as remnants settle", fontsize=10.6, fontweight="bold", loc="left")
axB.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dddddd")

# ==============================================================================
# PANEL C: Offset delta(%) vs q2^2 — Mergers vs Hand-Spun Lone Cores
# ==============================================================================
axC1 = fig.add_subplot(gs[1, 0])
axC1.axhline(0.0, color=c_iso, ls="--", lw=1.2)

all_q2sq, all_del = [], []
for run_pts, col, mk, lbl in [
    (base16, c_base, "o", "Ref. grazing $112^3$ (1,600-unit wins)"),
    (probe16, c_probe, "^", "Shell box $L=64$ (1,600-unit wins)"),
    (blind, c_blind, "v", "Offset $b=7$ (1,600-unit wins)"),
]:
    q2s = [x["q2"]**2 for x in run_pts]
    ds  = [x["delta_pct"] for x in run_pts]
    all_q2sq.extend(q2s); all_del.extend(ds)
    axC1.plot(q2s, ds, mk, color=col, ms=6.2, alpha=0.9, zorder=4, label=lbl)

all_q2sq = np.array(all_q2sq); all_del = np.array(all_del)
b_fit, a_fit = np.polyfit(all_q2sq, all_del, 1)
r2_fit = 1.0 - np.sum((all_del - (a_fit + b_fit*all_q2sq))**2) / np.sum((all_del - np.mean(all_del))**2)
xf = np.linspace(0.0, 0.0215, 100)
axC1.plot(xf, a_fit + b_fit*xf, "-", color="#64748b", lw=1.6, alpha=0.8, zorder=2,
          label=f"Merger fit: ${a_fit:+.2f}\\% {b_fit:+.0f}\\%\\,q_2^2$ ($R^2={r2_fit:.3f}$)")

ch_q, ch_d, st_q, st_d = [], [], [], []
late_ch = None
for l in lone3d:
    if l["is_chiral"]:
        ch_q.append(l["q2"]**2); ch_d.append(l["delta_pct"])
        if l["name"] == "late_chiral_e055":
            late_ch = l
    else:
        st_q.append(l["q2"]**2); st_d.append(l["delta_pct"])
if st_q:
    axC1.plot(st_q, st_d, "s", color="#10b981", mec="#065f46", mew=1.0, ms=6.8, zorder=6, label="Lone 3D standing squeeze ($L_z=0$)")
if ch_q:
    axC1.plot(ch_q, ch_d, "P", color=c_lone, mec="white", mew=0.8, ms=9.5, zorder=7, label="Lone 3D hand-spun chiral oval")
if late_ch is not None:
    axC1.annotate("Late-state lone chiral\n(0.21942 vs 0.21921, 0.10%)",
                  xy=(late_ch["q2"]**2, late_ch["delta_pct"]),
                  xytext=(0.0112, -0.18),
                  arrowprops=dict(arrowstyle="->", color=c_lone, lw=1.1),
                  fontsize=8.0, color=c_lone, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.22", fc="#ecfdf5", ec=c_lone, lw=0.8))

axC1.set_xlim(-0.0006, 0.0218)
axC1.set_ylim(-2.15, 0.60)
axC1.set_xlabel("Mean squared equatorial elongation $q_2^2$", fontsize=10)
axC1.set_ylabel("Offset $(2\\Omega - \\Delta\\omega_{\\mathrm{lin}})/\\Delta\\omega_{\\mathrm{lin}}$ (%)", fontsize=10)
axC1.set_title("C. Residual offset scales tightly with $q_2^2$ across all 3 long mergers", fontsize=10.6, fontweight="bold", loc="left")
axC1.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dddddd")

# ==============================================================================
# PANEL D: Core Energy Excess E_core - E_iso(w0) vs Time
# ==============================================================================
axC2 = fig.add_subplot(gs[1, 1])
axC2.axhline(0.0, color=c_iso, ls="--", lw=1.3, label="Isolated spherical energy $E_{\\mathrm{iso}}(\\omega_0)$")

axC2.plot([x["t_mid"] for x in base10], [x["E_excess_pct"] for x in base10], "-o", color=c_base, lw=2.1, ms=5.5, zorder=5,
          label="Ref. grazing $112^3$ ($+0.29\\%\\to -0.04\\%$)")
axC2.plot([x["t_mid"] for x in fine10], [x["E_excess_pct"] for x in fine10], "o", mfc="none", mec=c_fine, mew=1.8, ms=8.5, zorder=6,
          label="Fine grazing $168^3$")
axC2.plot([x["t_mid"] for x in probe10], [x["E_excess_pct"] for x in probe10], "-^", color=c_probe, lw=1.7, ms=4.8, zorder=4,
          label="Shell box $L=64$ ($E_{\\mathrm{near}}, r \\leq 15$)")
axC2.plot(1200, 100.0*(4366.2-4366.1)/4366.1, "*", color=c_lone, ms=10, zorder=7,
          label="Single-seed control ($+0.002\\%$)")

axC2.set_xlim(500, 10000)
axC2.set_ylim(-0.18, 0.36)
axC2.set_xlabel("Window midpoint simulation time $t$", fontsize=10)
axC2.set_ylabel("Energy excess $(E_{\\mathrm{core}} - E_{\\mathrm{iso}}(\\omega_0))/E_{\\mathrm{iso}}$ (%)", fontsize=10)
axC2.set_title("D. Core energy settles straight onto the isolated $E(\\omega_0)$ curve", fontsize=10.6, fontweight="bold", loc="left")
axC2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#dddddd")

fig.suptitle("Windowed Settling Audit: Grazing 3D Merger Remnants vs. Isolated-Core $l=2$ Branch (Monodromy 1/2)",
             fontsize=12.8, fontweight="bold", y=0.972, color="#111827")
destination = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT_DIR / "window_test_settling.png"
fig.savefig(destination, dpi=200)
print("Saved:", destination)
