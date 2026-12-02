"""Score the five advance tests from the radial and 3D single-core recordings."""
import argparse
import json
from pathlib import Path

import numpy as np

from analyze_3d import analyze_file
from analyze_radial import peak_freq

ROOT = Path(__file__).resolve().parent


def radial(name):
    series = np.genfromtxt(ROOT / "radial_scan" / f"{name}_trace.csv",
                           names=True, delimiter=",")
    series = series[(series["t"] >= 400) & (series["t"] <= 2000)]
    time = series["t"]
    carrier = peak_freq(time, series["phi0"], 0.30, 0.99)[0]
    beat = peak_freq(time, series["Qlin"], 0.05, 0.45)[0]
    field = series["psi2_r2"] + series["psi2_r4"]
    upper = peak_freq(time, field, carrier + 0.04, min(1.30, carrier + 0.45))[0]
    return {"carrier": float(carrier), "beat": float(beat), "upper_field_line": float(upper)}


def standing(name, first, last):
    return analyze_file(ROOT / "runs3d" / f"{name}.csv", first, last)


def full_count():
    series = np.genfromtxt(ROOT / "runs3d/chiral_112_e05.csv", names=True, delimiter=",")
    moment = (series["Qxx"] - series["Qyy"]) + 2j * series["Qxy"]
    smooth = np.convolve(moment, np.ones(17) / 17, mode="valid")
    phase = np.unwrap(np.angle(smooth))
    steps = np.diff(phase)
    return {
        "first_center": float(series["t"][8]), "last_center": float(series["t"][-9]),
        "turns": float((phase[-1] - phase[0]) / (4 * np.pi)),
        "positive_steps": int(np.count_nonzero(steps > 0)), "steps": len(steps),
    }


def within(value, limits):
    return limits[0] <= value <= limits[1]


def score():
    prediction = json.loads((ROOT / "prediction-public.json").read_text())
    target = prediction["reference_targets_from_draft"]
    calls = prediction["predictions"]
    primary_target = target["grazing_beat_2Omega"]
    other_target = target["monodromy_1_3_approx_beat_from_turns"]

    lin = radial("m12_A1140")
    lin_fine = radial("m12_A1140_fine")
    second = radial("m13_A1000")
    stand = standing("stand_112_e03", 400, 1600)
    half = standing("stand_112_e015", 400, 1200)
    matched = standing("stand_112_e03", 400, 1200)
    finite = standing("stand_112_e10", 400, 1200)
    grid_names = ("stand_112_e03", "stand_168_fine", "stand_144_wide")
    grids = [float(standing(name, 100, 550)["dw_sm"]) for name in grid_names]
    spin = standing("chiral_112_e05", 400, 1600)
    count = full_count()
    sphere = np.genfromtxt(ROOT / "runs3d/sphere_112.csv", names=True, delimiter=",")
    max_control_q = float(abs(sphere["q2"]).max())

    beat = float(stand["dw_sm"])
    turning_beat = float(spin["slope_2Om"])
    amp_shift = abs(half["dw_sm"] / matched["dw_sm"] - 1)
    grid_shifts = [abs(value / grids[0] - 1) for value in grids[1:]]
    p2 = calls["P2_linear_1d_l2_mode"]
    p3 = calls["P3_chiral_spin_without_collision"]
    p4 = calls["P4_convergence_and_controls"]
    passed = {
        "P1": abs(lin["carrier"] - 0.609) <= 0.003
              and within(beat, calls["P1_standing_3d_squeeze"]["pass_interval"])
              and stand["Lz_maxabs"] < 1e-6,
        "P2": lin["upper_field_line"] < 1 and lin["carrier"] + lin["beat"] < 1
              and within(lin["beat"], p2["pass_interval_vs_grazing"])
              and abs(lin["beat"] / beat - 1) <= p2["pass_rel_diff_vs_3d"],
        "P3": within(turning_beat, p3["pass_interval_vs_grazing"])
              and abs(turning_beat / beat - 1) <= p3["pass_rel_diff_vs_stand"]
              and count["positive_steps"] == count["steps"],
        "P4": max(amp_shift, *grid_shifts) < p4["max_rel_shift"]
              and max_control_q < p4["control_max_q2"],
        "P5": within(second["beat"], calls["P5_monodromy_1_3_cross_check"]["pass_interval"]),
    }
    return {
        "pass": {name: bool(result) for name, result in passed.items()},
        "target": primary_target, "linear": lin, "linear_fine": lin_fine,
        "standing": beat, "standing_spin": float(stand["Lz_maxabs"]),
        "standing_offset_pct": 100 * (beat / primary_target - 1),
        "linear_standing_diff_pct": 100 * abs(lin["beat"] / beat - 1),
        "chiral": turning_beat, "chiral_offset_pct": 100 * (turning_beat / primary_target - 1),
        "chiral_fit_window_turns": float(spin["turns"]), "full": count,
        "center_peak": float(spin["cp_late"]), "mean_spin": float(spin["Lz_mean"]),
        "half_squeeze": float(half["dw_sm"]), "matched_standard": float(matched["dw_sm"]),
        "half_shift_pct": 100 * float(amp_shift), "grid_beats": grids,
        "strong_squeeze": float(finite["dw_sm"]), "strong_late_q": float(finite["q2_late"]),
        "max_control_q": max_control_q, "max_control_spin": float(abs(sphere["Lz"]).max()),
        "second": second, "second_target": other_target,
        "second_offset_pct": 100 * (second["beat"] / other_target - 1),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="print raw measurements as JSON")
    args = parser.parse_args()
    result = score()
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        for name, passed in result["pass"].items():
            print(f"{name} {'PASS' if passed else 'MISS'}")
        print(f"Radial {result['linear']['beat']:.5f}, standing {result['standing']:.5f}, "
              f"turning {result['chiral']:.5f}.")
        count = result["full"]
        print(f"{count['turns']:.5f} physical rotations, {count['positive_steps']} positive "
              f"steps of {count['steps']} from t = {count['first_center']:g} to {count['last_center']:g}.")
    if not all(result["pass"].values()):
        raise SystemExit(1)
