"""Append isolated-core measurements to the matched-window results."""
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from window_test import centered_mean, hann_peak

OUT_DIR = Path(__file__).resolve().parent
LONE_DIR = OUT_DIR.parent / "lone-lump"


def peak(*args, **kwargs):
    return hann_peak(*args, **kwargs)[0]


def add_lone_checks(res):
    rad_rows = sorted(res["radial_branch"], key=lambda r: r["w0_phi"])
    uniq = []
    for r in rad_rows:
        if not uniq or (r["w0_phi"] - uniq[-1]["w0_phi"]) > 3e-4:
            uniq.append(r)
    cs_dw = CubicSpline([r["w0_phi"] for r in uniq], [r["dw_lin"] for r in uniq])
    cs_E  = CubicSpline([r["w0_phi"] for r in uniq], [r["E16"] for r in uniq])

    # Check fine radial w_A105_fine
    df = np.loadtxt(OUT_DIR / "radial_dense" / "w_A105_fine_trace.csv", delimiter=",", skiprows=1)
    tf = df[:, 0]; mf = (tf >= 400) & (tf <= 2000)
    w0_f = peak(tf[mf], df[mf, 1], 0.3, 0.99)
    dw_f = peak(tf[mf], df[mf, 6], 0.04, 0.45)
    dc = np.loadtxt(OUT_DIR / "radial_dense" / "w_A105_trace.csv", delimiter=",", skiprows=1)
    tc = dc[:, 0]; mc = (tc >= 400) & (tc <= 2000)
    w0_c = peak(tc[mc], dc[mc, 1], 0.3, 0.99)
    dw_c = peak(tc[mc], dc[mc, 6], 0.04, 0.45)
    print(f"w_A105 dr=0.05  : w0={w0_c:.6f}, dw_lin={dw_c:.6f}")
    print(f"w_A105 dr=0.025 : w0={w0_f:.6f}, dw_lin={dw_f:.6f}  (diff={100*(dw_f-dw_c)/dw_c:+.5f}%)\n")

    # Analyze all lone-core 3D runs (early + late!)
    lone_specs = [
        ("early_stand_e015", LONE_DIR / "runs3d/stand_112_e015.csv", 400, 1200, False),
        ("early_stand_e03",  LONE_DIR / "runs3d/stand_112_e03.csv",  400, 1600, False),
        ("early_stand_e10",  LONE_DIR / "runs3d/stand_112_e10.csv",  400, 1200, False),
        ("early_chiral_e05", LONE_DIR / "runs3d/chiral_112_e05.csv", 400, 1600, True),
        ("late_stand_e03",   OUT_DIR / "lone_late_stand03.csv",      400, 1200, False),
        ("late_chiral_e055", OUT_DIR / "lone_late_chiral055.csv",    400, 1200, True),
    ]
    lone_out = []
    print(f"{'Lone 3D run':18s} {'E16':>7s} {'Lz':>6s} {'q2':>7s} {'w0':>8s} {'beat':>8s} {'dw_iso':>8s} {'delta%':>8s}")
    for name, path, a, b, is_chiral in lone_specs:
        d = np.loadtxt(path, delimiter=",", skiprows=1)
        t = d[:, 0]; dt = float(np.median(np.diff(t))); half = round(8.0 / dt) // 2
        dQ = centered_mean(d[:, 2] - d[:, 3], half)
        Qxy = centered_mean(d[:, 5], half)
        Qsum = centered_mean(d[:, 2] + d[:, 3], half)
        mom = dQ + 2j * Qxy
        q2 = np.abs(mom) / Qsum
        ph = np.unwrap(np.angle(mom))
        m = (t >= a) & (t <= b)
        ts = t[m]
        w0 = peak(ts, d[m, 10], 0.30, 0.99)
        if is_chiral:
            beat = float(np.polyfit(ts, ph[m], 1)[0])
        else:
            beat = peak(ts, dQ[m], 0.05, 0.45, detrend_quad=True)
        dw_iso = float(cs_dw(w0))
        delta = 100.0 * (beat - dw_iso) / dw_iso
        E_m = float(np.mean(d[m, 1]))
        L_m = float(np.mean(d[m, 8]))
        q_m = float(np.mean(q2[m]))
        print(f"{name:18s} {E_m:7.1f} {L_m:6.1f} {q_m:7.4f} {w0:8.5f} {beat:8.5f} {dw_iso:8.5f} {delta:+7.3f}%")
        lone_out.append({
            "name": name, "E16": E_m, "Lz": L_m, "q2": q_m, "w0": w0,
            "beat": beat, "dw_iso": dw_iso, "delta_pct": delta, "is_chiral": is_chiral
        })

    res["lone_3d_checks"] = lone_out
    res["w_A105_fine_check"] = {"w0_coarse": w0_c, "dw_coarse": dw_c, "w0_fine": w0_f, "dw_fine": dw_f, "rel_pct": 100.0*(dw_f-dw_c)/dw_c}
    return res
