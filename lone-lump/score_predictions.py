import json
import os
import numpy as np
import analyze_3d as a3
import analyze_radial as ar

def main():
    out = {}

    # 1D linear l=2 results
    for key, fname in [
        ("rad_m12_1140", "radial_scan/m12_A1140_trace.csv"),
        ("rad_m12_1140_fine", "radial_scan/m12_A1140_fine_trace.csv"),
        ("rad_m13_1000", "radial_scan/m13_A1000_trace.csv"),
    ]:
        if os.path.exists(fname):
            d = np.loadtxt(fname, delimiter=",", skiprows=1)
            t = d[:, 0]; m = (t >= 400.0) & (t <= 2000.0)
            w0, _ = ar.peak_freq(t[m], d[m, 1], 0.30, 0.99)
            dw, _ = ar.peak_freq(t[m], d[m, 6], 0.05, 0.45)
            out[key] = {
                "E16": float(np.mean(d[m, 2])),
                "x2": float(np.mean(d[m, 3])),
                "w0": float(w0),
                "dw_lin": float(dw),
                "w0_plus_dw": float(w0 + dw),
            }

    # 3D runs
    runs = [
        ("sphere_112",     "runs3d/sphere_112.csv",      100.0,  800.0),
        ("stand_112_e015", "runs3d/stand_112_e015.csv",  400.0, 1200.0),
        ("stand_112_e03",  "runs3d/stand_112_e03.csv",   400.0, 1600.0),
        ("stand_112_e03_w550", "runs3d/stand_112_e03.csv", 100.0, 550.0),
        ("stand_112_e10",  "runs3d/stand_112_e10.csv",   400.0, 1200.0),
        ("chiral_112_e05", "runs3d/chiral_112_e05.csv",  400.0, 1600.0),
        ("stand_168_fine", "runs3d/stand_168_fine.csv",  100.0,  550.0),
        ("stand_144_wide", "runs3d/stand_144_wide.csv",  100.0,  550.0),
    ]
    out["runs3d"] = {}
    print(f"{'Run':<20} {'win':<10} {'E16':>7} {'<x2>':>6} {'w0':>7} {'dw_sm':>8} {'2Om_ph':>8} {'turns':>6} {'mono':>6} {'q2_lt':>7} {'Lz':>8} {'c/pk':>6} {'V/I':>7}")
    print("-" * 118)
    for tag, path, t0, t1 in runs:
        if not os.path.exists(path):
            continue
        r = a3.analyze_file(path, tmin=t0, tmax=t1)
        out["runs3d"][tag] = r
        win = f"{int(t0)}-{int(min(t1, r['t_end']))}"
        print(f"{tag:<20} {win:<10} {r['E16']:7.1f} {r['x2']:6.3f} {r['w0']:7.4f} {r['dw_sm']:8.5f} {r['slope_2Om']:8.5f} {r['turns']:6.2f} {r['mono']:6.3f} {r['q2_late']:7.4f} {r['Lz_mean']:8.3f} {r['cp_late']:6.3f} {r['V_over_I']:+7.4f}")

    # Sphere exact check
    if os.path.exists("runs3d/sphere_112.csv"):
        ds = np.loadtxt("runs3d/sphere_112.csv", delimiter=",", skiprows=1)
        out["sphere_max_q2"] = float(np.max(ds[:, 6]))
        out["sphere_max_Lz"] = float(np.max(np.abs(ds[:, 8])))

    with open("results_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved results_summary.json")

if __name__ == "__main__":
    main()
