import glob
import os
import struct
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import analyze_3d as a3
import analyze_radial as ar

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.4,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#fcfbf8",
    "axes.facecolor": "#fcfbf8",
})

# 1. Load 1D radial curves
rad_m12, rad_m13 = [], []
for f in sorted(glob.glob("radial_scan/*_trace.csv")):
    name = os.path.basename(f).replace("_trace.csv", "")
    if name.endswith("_fine"):
        continue
    d = np.loadtxt(f, delimiter=",", skiprows=1)
    t = d[:, 0]
    m = (t >= 400.0) & (t <= 2000.0)
    w0, _ = ar.peak_freq(t[m], d[m, 1], 0.30, 0.99)
    dw, _ = ar.peak_freq(t[m], d[m, 6], 0.05, 0.45)
    rec = (w0, dw, np.mean(d[m, 2]))
    if name.startswith("m12_"):
        rad_m12.append(rec)
    elif name.startswith("m13_"):
        rad_m13.append(rec)
rad_m12 = sorted(rad_m12, key=lambda x: x[0])
rad_m13 = sorted(rad_m13, key=lambda x: x[0])

# 2. Analyze all 3D runs
res3d = {}
for f in sorted(glob.glob("runs3d/*.csv")):
    name = os.path.basename(f).replace(".csv", "")
    if "168" in name or "144" in name:
        res3d[name] = a3.analyze_file(f, tmin=100.0, tmax=550.0)
    elif "sphere" in name:
        res3d[name] = a3.analyze_file(f, tmin=100.0, tmax=800.0)
    else:
        res3d[name] = a3.analyze_file(f, tmin=400.0, tmax=1600.0)

fig = plt.figure(figsize=(14.4, 9.6), dpi=180)

TEAL   = "#0e6b66"
PLUM   = "#8c2d52"
AMBER  = "#c96a1b"
SLATE  = "#34495e"
INK    = "#1e272e"

fig.suptitle("Ringing a Lone 3+1D Spherical Oscillon (Zero Collision) vs. Merger Beats",
             fontsize=14.2, fontweight="bold", color=INK, y=0.968)
fig.text(0.5, 0.935,
         "V(φ) = √(1 + φ²) − 1  ·  Sealed advance prediction (±5% around 0.2133)  ·  1D exact linear l = 2 spectrum + full 3+1D squeezes",
         ha="center", fontsize=9.8, color="#4a5568")

# Explicit non-overlapping layout boxes
axA = fig.add_axes([0.06, 0.55, 0.41, 0.34])
axB = fig.add_axes([0.55, 0.55, 0.42, 0.34])
axD = fig.add_axes([0.66, 0.08, 0.31, 0.36])

# ---------------- PANEL A ----------------
w12 = np.array([r[0] for r in rad_m12])
dw12 = np.array([r[1] for r in rad_m12])
w13 = np.array([r[0] for r in rad_m13])
dw13 = np.array([r[1] for r in rad_m13])

wg = np.linspace(0.72, 0.96, 100)
axA.plot(wg, 1.0 - wg, "--", color="#7f8c8d", lw=1.2, label="Mass-gap threshold (ω₀ + Δω = 1)")
axA.fill_between(wg, 1.0 - wg, 0.28, color="#cbd5e0", alpha=0.28)
axA.text(0.848, 0.244, "Radiative\n(ω₀+Δω > 1)", fontsize=8.0, color="#4a5568", ha="center")

axA.plot(w12, dw12, "-o", color=TEAL, lw=2.0, ms=4.5, label="Monodromy α=1/2 (1D linear l=2)")
axA.plot(w13, dw13, "-s", color=AMBER, lw=1.8, ms=4.2, alpha=0.9, label="Monodromy α=1/3 (1D linear l=2)")

if "stand_112_e03" in res3d:
    r = res3d["stand_112_e03"]
    axA.scatter([r["w0"]], [r["dw_sm"]], s=75, facecolors="none", edgecolors=INK, lw=1.8, zorder=6,
                label="3D lone squeeze (ε=0.03, no crash)")
if "stand_112_e10" in res3d:
    r = res3d["stand_112_e10"]
    axA.scatter([r["w0"]], [r["dw_sm"]], s=75, marker="^", color=AMBER, edgecolors=INK, lw=0.8, zorder=6,
                label="3D lone squeeze (ε=0.10, merger q₂)")
if "chiral_112_e05" in res3d:
    r = res3d["chiral_112_e05"]
    axA.scatter([r["w0"]], [r["slope_2Om"]], s=80, marker="D", color="#2b7bba", edgecolors=INK, lw=0.8, zorder=6,
                label="3D lone chiral spin (2Ω, no crash)")

axA.scatter([0.609, 0.609], [0.2133, 0.2137], s=95, marker="*", color=PLUM, zorder=7,
            label="Repo 4 collisions (0.2133 / 0.2137)")
axA.scatter([0.594], [0.2287], s=85, marker="*", color="#b93a1d", zorder=7,
            label="Repo 4 α=1/3 collision (~0.2287)")

axA.set_xlim(0.52, 0.96)
axA.set_ylim(0.06, 0.265)
axA.set_xlabel("Oscillon carrier frequency ω₀")
axA.set_ylabel("Quadrupole beat frequency Δω (rad / time)")
axA.set_title("A. The egg's own l = 2 note across the oscillon family")
axA.grid(True, alpha=0.22)
axA.legend(loc="lower left", fontsize=7.4, frameon=True, facecolor="#fcfbf8", framealpha=0.92)

# ---------------- PANEL B ----------------
def load_smooth_Q(path, t0=680.0, t1=800.0):
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    t = d[:, 0]
    dQ = a3.smooth_box(d[:, 2] - d[:, 3], 17)
    Qxy = a3.smooth_box(2.0 * d[:, 5], 17)
    m = (t >= t0) & (t <= t1)
    s = np.max(np.hypot(dQ[m], Qxy[m])) + 1e-30
    return t[m], dQ[m] / s, Qxy[m] / s

if os.path.exists("runs3d/stand_112_e03.csv"):
    ts, y_st, _ = load_smooth_Q("runs3d/stand_112_e03.csv")
    axB.plot(ts, y_st, color=PLUM, lw=2.1, label="Lone standing squeeze (Qxx−Qyy, Lz = 0)")
    pk = np.argmax(y_st[:60])
    t_pk = ts[pk]
    axB.plot(ts, np.cos(0.2133 * (ts - t_pk)), ":", color="#4a5568", lw=1.4,
             label="Grazing collision beat 0.2133 (reference)")

if os.path.exists("runs3d/chiral_112_e05.csv"):
    tc, yc_dQ, yc_xy = load_smooth_Q("runs3d/chiral_112_e05.csv")
    axB.plot(tc, yc_dQ, color=TEAL, lw=2.0, alpha=0.92, label="Lone chiral spin: Qxx−Qyy (Lz = +75.7)")
    axB.plot(tc, yc_xy, "--", color="#2b7bba", lw=1.6, alpha=0.88, label="Lone chiral spin: 2·Qxy (90° quadrature)")

axB.set_xlim(680, 800)
axB.set_ylim(-1.12, 1.56)
axB.set_xlabel("Simulation time")
axB.set_ylabel("Scaled quadrupole moment")
axB.set_title("B. Zero-collision pendulum vs. zero-collision spinner (t = 680–800)")
axB.axhline(0, color="#aaa", lw=0.6)
axB.grid(True, alpha=0.2)
axB.legend(loc="upper center", ncol=2, fontsize=7.5, frameon=True, facecolor="#fcfbf8", framealpha=0.94)

# ---------------- PANEL C: 4 fast-cycle-averaged z=0 slices of Chiral Lone Spinner ----------------
slice_files = sorted(glob.glob("slices/chiral_s*.bin"))
def read_slice(path):
    with open(path, "rb") as f:
        N_s = struct.unpack("i", f.read(4))[0]
        L_s = struct.unpack("d", f.read(8))[0]
        t_s = struct.unpack("d", f.read(8))[0]
        emap = np.frombuffer(f.read(N_s * N_s * 8), dtype=np.float64).reshape((N_s, N_s))
    return N_s, L_s, t_s, emap

all_slices = [read_slice(p) for p in slice_files]
ch_csv = np.loadtxt("runs3d/chiral_112_e05.csv", delimiter=",", skiprows=1)
ch_t = ch_csv[:, 0]
ch_dQ = a3.smooth_box(ch_csv[:, 2] - ch_csv[:, 3], 17)
ch_xy = a3.smooth_box(2.0 * ch_csv[:, 5], 17)

centers = [1, 5, 9, 13]  # t = 1002, 1010, 1018, 1026 (averaging 3 slices = 1 fast energy cycle)
left_c = 0.045
w_tile = 0.104
gap_c = 0.008
bot_c = 0.13
h_tile = 0.25

for p_i, c_idx in enumerate(centers):
    ax = fig.add_axes([left_c + p_i * (w_tile + gap_c), bot_c, w_tile, h_tile])
    N_s, L_s, t_s, _ = all_slices[c_idx]
    # Cycle average over [c_idx-1, c_idx, c_idx+1] (dt = 4 ~ 1 fast pulse)
    emap = (all_slices[c_idx-1][3] + all_slices[c_idx][3] + all_slices[c_idx+1][3]) / 3.0
    dx_s = L_s / N_s
    coords = (np.arange(N_s) + 0.5 - 0.5 * N_s) * dx_s
    m_xy = np.abs(coords) <= 10.5
    sub = emap[np.ix_(m_xy, m_xy)]
    csub = coords[m_xy]
    vmax = np.max(sub)
    ax.imshow(sub, origin="lower", extent=[csub[0], csub[-1], csub[0], csub[-1]],
              cmap="magma", vmin=0.0, vmax=vmax)
    ax.contour(csub, csub, sub, levels=[0.12*vmax, 0.42*vmax], colors=["#e8d5b7"], linewidths=0.75, alpha=0.85)
    k_t = np.argmin(np.abs(ch_t - t_s))
    ang = 0.5 * np.arctan2(ch_xy[k_t], ch_dQ[k_t])
    R_rod = 7.4
    ax.plot([-R_rod*np.cos(ang), R_rod*np.cos(ang)],
            [-R_rod*np.sin(ang), R_rod*np.sin(ang)],
            color="#7ef9ef", lw=1.7, marker="o", ms=3.0)
    ax.set_title(f"t = {t_s:.0f}", fontsize=9.2, fontweight="normal", pad=4)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

fig.text(0.265, 0.448, "C. Lone chiral lump turning with zero collision (cycle-averaged z = 0 slice)",
         ha="center", fontsize=10.4, fontweight="bold", color=INK)
fig.text(0.265, 0.088, "27.40 full CCW turns (mono = 1.000), filled core (center/peak = 0.988), V/I = +0.921",
         ha="center", fontsize=8.4, color="#4a5568")

# ---------------- PANEL D ----------------
items = [
    ("Grazing merger 2Ω (Repo 4)",     0.21330, PLUM,     "*"),
    ("Head-on swing (Repo 4)",         0.21370, PLUM,     "*"),
    ("1D exact l=2 (dr=0.05/0.025)",   0.21725, SLATE,    "s"),
    ("3D lone ε=0.015 (112³)",         res3d["stand_112_e015"]["dw_sm"], TEAL,     "o"),
    ("3D lone ε=0.030 (112³)",         res3d["stand_112_e03"]["dw_sm"],  TEAL,     "o"),
    ("3D lone ε=0.030 (168³ fine)",    res3d["stand_168_fine"]["dw_sm"], "#0a4f4b","D"),
    ("3D lone ε=0.030 (144³ L=72)",    res3d["stand_144_wide"]["dw_sm"], "#1a8a83","D"),
    ("3D lone ε=0.10 (merger q₂)",     res3d["stand_112_e10"]["dw_sm"],  AMBER,    "^"),
    ("3D lone chiral 2Ω (no crash)",   res3d["chiral_112_e05"]["slope_2Om"], "#2b7bba", "D"),
]

y_pos = np.arange(len(items))[::-1]
axD.axvspan(0.2026, 0.2240, color="#d5f0ec", alpha=0.55, label="Sealed ±5% pass band")
axD.axvline(0.2133, color=PLUM, ls=":", lw=1.2)
axD.axvline(0.21725, color=SLATE, ls="--", lw=1.0, alpha=0.7)

for y, (lbl, val, col, mk) in zip(y_pos, items):
    ms = 9.5 if mk == "*" else 7.0
    axD.plot(val, y, marker=mk, color=col, ms=ms, zorder=5)
    pct = 100.0 * (val - 0.2133) / 0.2133
    axD.text(val + 0.0005, y, f"{val:.4f} ({pct:+.1f}%)", va="center", fontsize=8.0, color=INK)

axD.set_yticks(y_pos)
axD.set_yticklabels([it[0] for it in items], fontsize=8.3)
axD.set_xlim(0.201, 0.2295)
axD.set_xlabel("Quadrupole beat frequency Δω or 2Ω (rad / time)")
axD.set_title("D. Sealed prediction & convergence scoreboard")
axD.grid(True, axis="x", alpha=0.25)
axD.legend(loc="lower left", fontsize=7.8, frameon=True, facecolor="#fcfbf8")

plt.savefig("lone_lump_ring_audit.png", dpi=180)
print("Re-saved polished lone_lump_ring_audit.png")
