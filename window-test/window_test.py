from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

STUDY = Path(__file__).resolve().parent
REPO_DATA = STUDY.parent / "data"
RADIAL_DIR = STUDY.parent / "lone-lump" / "radial_scan"
DENSE_DIR = STUDY / "radial_dense"

def centered_mean(x, half):
    n = len(x)
    i = np.arange(n)
    lo = np.maximum(0, i - half)
    hi = np.minimum(n, i + half + 1)
    sums = np.concatenate(([0.0], np.cumsum(x, dtype=np.float64)))
    return (sums[hi] - sums[lo]) / (hi - lo)

def hann_peak(t, y, fmin, fmax, detrend_quad=False):
    y = np.asarray(y, dtype=float)
    t0 = t - t[0]
    if detrend_quad:
        trend = np.polyval(np.polyfit(t0, y, 2), t0)
        y = y - trend
    else:
        y = y - np.mean(y)
    dt = float(np.median(np.diff(t)))
    w = np.hanning(len(y))
    nfft = 1 << 20
    spec = np.abs(np.fft.rfft(y * w, n=nfft))
    freqs = 2.0 * np.pi * np.fft.rfftfreq(nfft, d=dt)
    idxs = np.where((freqs >= fmin) & (freqs <= fmax))[0]
    k = idxs[np.argmax(spec[idxs])]
    if 0 < k < len(spec) - 1:
        y0 = np.log(spec[k - 1] + 1e-30)
        y1 = np.log(spec[k] + 1e-30)
        y2 = np.log(spec[k + 1] + 1e-30)
        delta = 0.5 * (y0 - y2) / (y0 - 2.0 * y1 + y2)
        f_peak = freqs[k] + delta * (freqs[1] - freqs[0])
    else:
        f_peak = freqs[k]
    return float(f_peak), float(freqs[k])

def load_radial_branch():
    rows = []
    files = sorted(RADIAL_DIR.glob("m12_*_trace.csv")) + sorted(DENSE_DIR.glob("*_trace.csv"))
    for f in files:
        name = f.name.replace("_trace.csv", "")
        if name.endswith("_fine"):
            continue
        d = np.loadtxt(f, delimiter=",", skiprows=1)
        t = d[:, 0]
        m = (t >= 400.0) & (t <= 2000.0)
        ts = t[m]
        phi0 = d[m, 1]
        E16 = float(np.mean(d[m, 2]))
        x2 = float(np.mean(d[m, 3]))
        psi2 = d[m, 4] + d[m, 5]
        Qlin = d[m, 6]

        # Direct phi0 fundamental
        w0_phi, _ = hann_peak(ts, phi0, 0.30, 0.99)
        # Reconstructed central energy density e(0,t) = 0.5*phit0^2 + sqrt(1+phi0^2) - 1
        phit0 = np.gradient(phi0, ts)
        e0 = 0.5 * phit0 * phit0 + np.sqrt(1.0 + phi0 * phi0) - 1.0
        w2e, _ = hann_peak(ts, e0, 0.80, 2.00)
        w0_e = 0.5 * w2e

        dw_lin, _ = hann_peak(ts, Qlin, 0.04, 0.45)
        w2_hi, _ = hann_peak(ts, psi2, w0_phi + 0.04, min(1.30, w0_phi + 0.45))

        rows.append({
            "name": name,
            "E16": E16,
            "x2": x2,
            "w0_phi": w0_phi,
            "w0_e": w0_e,
            "parity_pct": 100.0 * abs(w0_e - w0_phi) / w0_phi,
            "dw_lin": dw_lin,
            "w2_hi": w2_hi,
        })
    rows.sort(key=lambda r: r["w0_phi"])
    # Deduplicate any points closer than 3e-4 in w0 for clean cubic spline
    uniq = []
    for r in rows:
        if not uniq or (r["w0_phi"] - uniq[-1]["w0_phi"]) > 3e-4:
            uniq.append(r)
        else:
            # Check consistency between duplicate R_init seeds landing at same w0!
            print(f"  [Duplicate-w0 check] {uniq[-1]['name']} ({uniq[-1]['w0_phi']:.5f}, dw={uniq[-1]['dw_lin']:.5f}) vs {r['name']} ({r['w0_phi']:.5f}, dw={r['dw_lin']:.5f})")
    w0s = np.array([r["w0_phi"] for r in uniq])
    dws = np.array([r["dw_lin"] for r in uniq])
    Es = np.array([r["E16"] for r in uniq])
    x2s = np.array([r["x2"] for r in uniq])
    cs_dw = CubicSpline(w0s, dws)
    cs_E = CubicSpline(w0s, Es)
    cs_x2 = CubicSpline(w0s, x2s)
    return rows, cs_dw, cs_E, cs_x2

def load_csv(name):
    return np.genfromtxt(REPO_DATA / f"{name}.csv", delimiter=",", names=True)

def analyze_window(d, start, stop, cs_dw, cs_E, cs_x2, is_headon=False):
    t = d["t"]
    dt = float(np.median(np.diff(t)))
    half = round(8.0 / dt) // 2
    dQ_sm = centered_mean(d["Qxx"] - d["Qyy"], half)
    Qxy_sm = centered_mean(d["Qxy"], half)
    Qsum_sm = centered_mean(d["Qxx"] + d["Qyy"], half)
    ec_sm = centered_mean(d["e_center"], half)
    em_sm = centered_mean(d["e_max"], half)
    moment = dQ_sm + 2j * Qxy_sm
    phase = np.unwrap(np.angle(moment))
    q2 = np.abs(moment) / Qsum_sm
    fill = ec_sm / em_sm

    m = (t >= start) & (t <= stop)
    if np.sum(m) < 20:
        return None
    ts = t[m]
    e_c = d["e_center"][m]
    w2e, w2e_bin = hann_peak(ts, e_c, 0.80, 2.00)
    w0 = 0.5 * w2e

    E_col = "E_core" if "E_core" in d.dtype.names else "E_near"
    L_col = "Lz_core" if "Lz_core" in d.dtype.names else "Lz_near"
    E_mean = float(np.mean(d[E_col][m]))
    L_mean = float(np.mean(d[L_col][m]))
    x2_mean = float(np.mean((d["Qxx"][m] + d["Qyy"][m] + d["Qzz"][m]) / (3.0 * d[E_col][m])))
    q2_mean = float(np.mean(q2[m]))
    fill_mean = float(np.mean(fill[m]))

    if is_headon:
        D = centered_mean(d["Qxx"] - 0.5 * (d["Qyy"] + d["Qzz"]), half)[m]
        beat_fft, _ = hann_peak(ts, D, 0.05, 0.50, detrend_quad=True)
        beat_slope = beat_fft
        beat_parity_pct = 0.0
    else:
        beat_slope = float(np.polyfit(ts, phase[m], 1)[0])
        beat_fft, _ = hann_peak(ts, dQ_sm[m], 0.05, 0.50, detrend_quad=True)
        beat_parity_pct = 100.0 * abs(beat_fft - beat_slope) / abs(beat_slope)

    dw_iso = float(cs_dw(w0))
    E_iso = float(cs_E(w0))
    x2_iso = float(cs_x2(w0))
    delta_pct = 100.0 * (beat_slope - dw_iso) / dw_iso

    return {
        "window": [start, stop],
        "t_mid": 0.5 * (start + stop),
        "E_core": E_mean,
        "E_iso_at_w0": E_iso,
        "E_excess_pct": 100.0 * (E_mean - E_iso) / E_iso,
        "x2": x2_mean,
        "x2_iso_at_w0": x2_iso,
        "Lz": L_mean,
        "q2": q2_mean,
        "fill": fill_mean,
        "w0": w0,
        "beat_slope": beat_slope,
        "beat_fft": beat_fft,
        "beat_parity_pct": beat_parity_pct,
        "dw_iso": dw_iso,
        "delta_pct": delta_pct,
        "w0_plus_beat": w0 + beat_slope,
    }

def main():
    rad_rows, cs_dw, cs_E, cs_x2 = load_radial_branch()
    print("=== W4 INSTRUMENT PARITY ON ISOLATED RADIAL CORES ===")
    max_par = max(r["parity_pct"] for r in rad_rows)
    for r in rad_rows:
        if 0.54 <= r["w0_phi"] <= 0.85:
            print(f"  {r['name']:10s} E={r['E16']:7.1f} w0_phi={r['w0_phi']:.5f} w0_e={r['w0_e']:.5f} diff={r['parity_pct']:.4f}% dw_lin={r['dw_lin']:.5f}")
    print(f"  Max carrier parity error across {len(rad_rows)} radial recordings: {max_par:.5f}%\n")

    wins_1600 = [(400, 2000), (2000, 3600), (3600, 5200), (5200, 6800), (6800, 8400), (8400, 10000)]
    wins_1000 = [(400, 1400), (1000, 2000), (2000, 3000), (3000, 4000), (4000, 5000),
                 (5000, 6000), (6000, 7000), (7000, 8000), (8000, 9000), (9000, 10000)]

    results = {"radial_branch": rad_rows, "runs": {}}

    for run_name in ["end_a8_112_T10k", "end_a8_fine168_T6k", "ver_a8_L72_144", "probe_a8_T10k"]:
        d = load_csv(run_name)
        t_end = float(d["t"][-1])
        r1600 = [analyze_window(d, a, b, cs_dw, cs_E, cs_x2) for a, b in wins_1600 if b <= t_end + 1.0]
        r1000 = [analyze_window(d, a, b, cs_dw, cs_E, cs_x2) for a, b in wins_1000 if b <= t_end + 1.0]
        results["runs"][run_name] = {"t_end": t_end, "w1600": r1600, "w1000": r1000}

        print(f"=== {run_name} (t_end={t_end:.1f}) — 1,600-unit windows ===")
        print(f"{'Window':>12s} {'E_core':>7s} {'E_iso':>7s} {'Lz':>6s} {'q2':>6s} {'w0':>8s} {'2Om_slp':>8s} {'2Om_fft':>8s} {'dw_iso':>8s} {'delta%':>8s}")
        for x in r1600:
            wstr = f"{x['window'][0]}-{x['window'][1]}"
            print(f"{wstr:>12s} {x['E_core']:7.1f} {x['E_iso_at_w0']:7.1f} {x['Lz']:6.1f} {x['q2']:6.4f} {x['w0']:8.5f} {x['beat_slope']:8.5f} {x['beat_fft']:8.5f} {x['dw_iso']:8.5f} {x['delta_pct']:+7.3f}%")
        print(f"=== {run_name} — 1,000-unit windows ===")
        for x in r1000:
            wstr = f"{x['window'][0]}-{x['window'][1]}"
            print(f"{wstr:>12s} {x['E_core']:7.1f} {x['E_iso_at_w0']:7.1f} {x['Lz']:6.1f} {x['q2']:6.4f} {x['w0']:8.5f} {x['beat_slope']:8.5f} {x['beat_fft']:8.5f} {x['dw_iso']:8.5f} {x['delta_pct']:+7.3f}%")
        print()

    # Secondary runs across the monodromy 1/2 branch
    sec_specs = [
        ("blind_b70_v15_T8k", [(400, 2000), (2000, 3600), (3600, 5200), (5200, 6800), (6800, 8000)], False),
        ("probe_a10_T3500", [(400, 1400), (1400, 2400), (2400, 3400)], False),
        ("gap_a4_b90_v15_T3k", [(600, 1600), (1600, 2800)], False),
        ("gap_a5_b90_v22", [(600, 1600)], False),
        ("gap_a6_b90_v22", [(600, 1600)], False),
        ("ctrl_a8_b0_v08_merge", [(400, 2000)], True),
    ]
    print("=== SECONDARY MONODROMY 1/2 RUNS ===")
    print(f"{'Run':>22s} {'Window':>11s} {'E_core':>7s} {'Lz':>6s} {'q2':>6s} {'w0':>8s} {'beat':>8s} {'dw_iso':>8s} {'delta%':>8s}")
    for name, wins, is_ho in sec_specs:
        d = load_csv(name)
        t_end = float(d["t"][-1])
        out = []
        for a, b in wins:
            if b <= t_end + 1.0:
                x = analyze_window(d, a, b, cs_dw, cs_E, cs_x2, is_headon=is_ho)
                out.append(x)
                wstr = f"{a}-{b}"
                print(f"{name:>22s} {wstr:>11s} {x['E_core']:7.1f} {x['Lz']:6.1f} {x['q2']:6.4f} {x['w0']:8.5f} {x['beat_slope']:8.5f} {x['dw_iso']:8.5f} {x['delta_pct']:+7.3f}%")
        results["runs"][name] = {"t_end": t_end, "windows": out}

    # Single-seed control
    d_s = load_csv("ctrl_a8_single")
    t_s = d_s["t"]
    m_s = (t_s >= 400) & (t_s <= 2000)
    w0_s = 0.5 * hann_peak(t_s[m_s], d_s["e_center"][m_s], 0.80, 2.00)[0]
    E_s = float(np.mean(d_s["E_core"][m_s]))
    print(f"\nSingle seed control (ctrl_a8_single, 400-2000): E_core={E_s:.1f}, E_iso(w0)={float(cs_E(w0_s)):.1f}, w0={w0_s:.5f}")

    # Score W1-W5
    base16 = results["runs"]["end_a8_112_T10k"]["w1600"]
    w0_arr = np.array([x["w0"] for x in base16])
    beat_arr = np.array([x["beat_slope"] for x in base16])
    iso_arr = np.array([x["dw_iso"] for x in base16])
    r_w1 = float(np.corrcoef(beat_arr, iso_arr)[0, 1])

    d_early = abs(base16[0]["delta_pct"])
    d_late = abs(base16[-1]["delta_pct"])
    red_frac = (d_early - d_late) / d_early

    # W3 grid/box consistency
    fine10 = results["runs"]["end_a8_fine168_T6k"]["w1000"]
    base10 = results["runs"]["end_a8_112_T10k"]["w1000"]
    probe16 = results["runs"]["probe_a8_T10k"]["w1600"]
    fine_w0_max = max(100.0 * abs(f["w0"] - b["w0"]) / b["w0"] for f, b in zip(fine10, base10))
    fine_bt_max = max(100.0 * abs(f["beat_slope"] - b["beat_slope"]) / b["beat_slope"] for f, b in zip(fine10, base10))
    probe_w0_max = max(100.0 * abs(p["w0"] - b["w0"]) / b["w0"] for p, b in zip(probe16, base16))
    probe_bt_max = max(100.0 * abs(p["beat_slope"] - b["beat_slope"]) / b["beat_slope"] for p, b in zip(probe16, base16))

    # W4 beat parity
    max_beat_par = max(x["beat_parity_pct"] for x in base16 + base10)

    print("\n=== SEALED PREDICTION SCORECARD ===")
    print(f"W1 (r > 0.80):                  r = {r_w1:.5f}  -> {'PASS' if r_w1 > 0.80 else 'FAIL'}")
    print(f"W2 (shrink>=30%, late<=1.3%):   early={base16[0]['delta_pct']:+.3f}% -> late={base16[-1]['delta_pct']:+.3f}% (reduction={100*red_frac:+.1f}%) -> {'PASS' if (red_frac >= 0.30 and d_late <= 1.3) else 'FAIL'}")
    print(f"W3 (fine<=0.3%, probe<=0.5%):   fine max=({fine_w0_max:.4f}%, {fine_bt_max:.4f}%), probe max=({probe_w0_max:.4f}%, {probe_bt_max:.4f}%) -> {'PASS' if (max(fine_w0_max,fine_bt_max)<=0.3 and max(probe_w0_max,probe_bt_max)<=0.5) else 'FAIL'}")
    print(f"W4 (car<=0.05%, beat<=0.10%):   carrier={max_par:.5f}%, beat={max_beat_par:.5f}% -> {'PASS' if (max_par<=0.05 and max_beat_par<=0.10) else 'FAIL'}")

    results["scorecard"] = {
        "W1_r": r_w1,
        "W2_early_pct": base16[0]["delta_pct"],
        "W2_late_pct": base16[-1]["delta_pct"],
        "W2_reduction_pct": 100.0 * red_frac,
        "W3_fine_w0_max_pct": fine_w0_max,
        "W3_fine_beat_max_pct": fine_bt_max,
        "W3_probe_w0_max_pct": probe_w0_max,
        "W3_probe_beat_max_pct": probe_bt_max,
        "W4_carrier_parity_max_pct": max_par,
        "W4_beat_parity_max_pct": max_beat_par,
    }
    return results

if __name__ == "__main__":
    main()
