"""Rescore the registered window predictions. Use --check to repeat the trace analysis."""
import argparse
import contextlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

from window_test import centered_mean, hann_peak, load_csv

STUDY = Path(__file__).resolve().parent
BASE = "end_a8_112_T10k"
FINE = "end_a8_fine168_T6k"
SHELL = "probe_a8_T10k"
OFFSET = "blind_b70_v15_T8k"
DEEP = "probe_a10_T3500"
BRANCH_RUNS = (BASE, OFFSET, DEEP, "gap_a4_b90_v15_T3k", "gap_a5_b90_v22", "gap_a6_b90_v22")


def windows(run):
    return {tuple(row["window"]): row for key in ("w1000", "w1600", "windows")
            for row in run.get(key, [])}


def grid_differences(base, replica):
    shared = sorted(base.keys() & replica.keys())
    return {field: max(100 * abs(replica[w][field] / base[w][field] - 1) for w in shared)
            for field in ("w0", "beat_slope")}


def projection_check(run_name, bounds):
    """Compare both quadrupole components and an amplitude-normalized real projection."""
    data = load_csv(run_name)
    time = data["t"]
    half = round(8.0 / np.median(np.diff(time))) // 2
    z = centered_mean(data["Qxx"] - data["Qyy"], half) + 2j * centered_mean(data["Qxy"], half)
    select = (time >= bounds[0]) & (time <= bounds[1])
    phase = np.unwrap(np.angle(z))
    t, z = time[select], z[select]
    slope = np.polyfit(t, phase[select], 1)[0]
    real = hann_peak(t, z.real, 0.05, 0.50, detrend_quad=True)[0]
    normalized = hann_peak(t, (z / abs(z)).real, 0.05, 0.50, detrend_quad=True)[0]
    tau = t - np.mean(t)
    tapered = np.hanning(len(t)) * (z - np.polyval(np.polyfit(tau, z, 2), tau))

    def negative_power(omega):
        return -abs(np.dot(tapered, np.exp(-1j * omega * tau))) ** 2

    peak = minimize_scalar(negative_power, bounds=(slope - 0.008, slope + 0.008),
                           method="bounded", options={"xatol": 1e-12})
    if not peak.success:
        raise RuntimeError("Could not locate the two-component quadrupole peak")
    return {name: 100 * abs(float(measured / slope - 1)) for name, measured in
            (("real", real), ("unit_real", normalized), ("complex", peak.x))}


def summarize(data):
    calls = json.loads((STUDY / "prediction-public.json").read_text())["predictions"]
    runs = data["runs"]
    base = runs[BASE]["w1600"]
    short = runs[BASE]["w1000"]
    shell = runs[SHELL]["w1600"]
    offset = runs[OFFSET]["windows"]
    alone = next(x for x in data["lone_3d_checks"] if x["name"] == "late_chiral_e055")

    def residual(row):
        return 100 * (row["beat_slope"] / row["dw_iso"] - 1)

    first, last = residual(base[0]), residual(base[-1])
    reduction = 1 - abs(last / first)
    correlation = np.corrcoef([x["beat_slope"] for x in base], [x["dw_iso"] for x in base])[0, 1]
    lookup = windows(runs[BASE])
    fine_diff = grid_differences(lookup, windows(runs[FINE]))
    shell_diff = grid_differences(lookup, windows(runs[SHELL]))
    grazing = [(name,x) for name, run in runs.items() if name != "ctrl_a8_b0_v08_merge"
               for x in windows(run).values()]
    worst_name, worst = max(grazing, key=lambda item: item[1]["beat_parity_pct"])
    carrier_error = max(x["parity_pct"] for x in data["radial_branch"])
    branch = [residual(x) for name in BRANCH_RUNS for x in windows(runs[name]).values()]
    fit = base + shell + offset
    q_squared = np.asarray([x["q2"]**2 for x in fit])
    delta = np.asarray([residual(x) for x in fit])
    coeff, intercept = np.polyfit(q_squared, delta, 1)
    r_squared = 1 - np.sum((delta - (coeff * q_squared + intercept))**2) / np.sum((delta - delta.mean())**2)
    small = [x["delta_pct"] for x in data["lone_3d_checks"] if not x["is_chiral"] and x["q2"] < 0.025]
    w2 = calls["W2_offset_shrinks_with_settling"]
    w3 = calls["W3_grid_and_box_consistency"]
    w4 = calls["W4_instrument_parity"]
    passed = {
        "W1": correlation > calls["W1_codrift_along_branch"]["pass_min_r"]
              and all(b["w0"] > a["w0"] and b["E_core"] < a["E_core"] for a,b in zip(base, base[1:])),
        "W2": reduction >= w2["min_fractional_reduction"] and abs(last) <= w2["late_max_abs_pct"],
        "W3": max(fine_diff.values()) <= w3["fine_max_pct"] and max(shell_diff.values()) <= w3["probe_max_pct"],
        "W4": carrier_error <= w4["carrier_parity_max_pct"] and worst["beat_parity_pct"] <= w4["beat_parity_max_pct"],
        "W5": max(map(abs, branch)) <= calls["W5_cross_amplitude_branch"]["max_abs_pct"],
    }
    return {
        "passed": {name: bool(value) for name, value in passed.items()},
        "base": base, "shell_last": shell[-1], "offset_last": offset[-1], "lone": alone,
        "first": first, "last": last, "reduction": 100 * reduction, "correlation": correlation,
        "first_gap": abs(first), "mid_gap": abs(residual(base[2])), "last_gap": abs(last),
        "short_first": residual(short[0]), "short_last": residual(short[-1]),
        "lone_match": 100 * (alone["beat"] / base[-1]["beat_slope"] - 1),
        "q_fit": {"n": len(fit), "slope": coeff, "intercept": intercept, "r_squared": r_squared},
        "weak_low": min(small), "weak_high": max(small), "fine_diff": fine_diff, "shell_diff": shell_diff,
        "carrier_error": carrier_error, "worst_run": worst_name, "worst_window": worst["window"],
        "real_error": worst["beat_parity_pct"],
        "w5_low": min(branch), "w5_high": max(branch),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="rebuild measurements from every recording")
    parser.add_argument("--json", action="store_true", help="print the derived page and score values")
    args = parser.parse_args()
    data = json.loads((STUDY / "window_results.json").read_text())
    if args.check:
        from check_late_lone import add_lone_checks
        from window_test import main
        sys.path.insert(0, str(STUDY.parent / "analysis"))
        from recompute import compare
        with contextlib.redirect_stdout(sys.stderr):
            fresh = add_lone_checks(main())
        compare(data, fresh)
        data = fresh
    result = summarize(data)
    result["projection"] = projection_check(result["worst_run"], result["worst_window"])
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        print("  ".join(f"{name} {'PASS' if ok else 'MISS'}" for name, ok in result["passed"].items()))
        print(f"Reference offset {result['first']:+.3f}% to {result['last']:+.3f}%. "
              f"Late lone-minus-merger difference {result['lone_match']:+.5f}%.")
        print("Single-projection discrepancy in the missed window (percent):", result["projection"])
