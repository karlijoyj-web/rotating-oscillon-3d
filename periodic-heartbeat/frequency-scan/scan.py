"""Continue the localized quadrupole on spherical periodic reference fields."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy import linalg
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import background as bg
from floquet import damping, half_map
from outgoing import pole
import standing

MODELS = {
    "monodromy": (bg.SEED, bg.force, bg.curvature),
    "phi6": (HERE.parents[1] / "flat-space-potentials/reference/seed-phi6.dat",
             lambda x: x * (1 - x*x + 0.25*x**4),
             lambda x: 1 - 3*x*x + 1.25*x**4),
}


def periodic(model, omega, radius, spacing, harmonics, boundary="wall"):
    seed, force, curvature = MODELS[model]
    r = spacing * np.arange(1, round(radius / spacing) + int(boundary == "standing"))
    sr, sf, _ = np.loadtxt(seed).T
    initial = np.sign(sf[0]) * np.interp(r, sr, sf, right=0.)
    a = (r * initial)[:, None]
    for k in sorted({min(n, harmonics) for n in (1, 3, 7, 15, 31, harmonics)}):
        if boundary == "standing":
            a = standing.fit(r, a, k, omega, force, curvature)
        else:
            a = bg.fit(r, spacing, a, k, omega, force, curvature)
    return r, a


def field_checks(r, a, model, omega):
    phase = (np.arange(353) + 0.213) * np.pi / 353
    cosine = bg.cosines(phase, a.shape[1]).T
    odd = np.arange(1, 2 * a.shape[1], 2)
    u = a @ cosine
    utt = -(a * (omega * odd)**2) @ cosine
    error = utt - bg.laplacian(len(r), r[0]) @ u + r[:, None] * MODELS[model][1](u / r[:, None])
    core = r < 15
    peak = a.sum(axis=1) / r
    amplitude = (4*peak[0] - peak[1])/3
    frac = np.sum(a[core, 0]**2) / np.sum(a[:, 0]**2)
    if amplitude < (3 if model == "monodromy" else 1) or frac < .85:
        raise ValueError(f"Background failed positive localized-core test: center {amplitude}, fraction {frac}")
    return dict(center_peak=amplitude, fundamental_fraction=frac,
                core_equation_residual=np.linalg.norm(error[core])/np.linalg.norm(utt[core]))


def absorbed_modes(r, a, curvature, omega, steps):
    phase = np.linspace(0, np.pi, steps + 1)
    phi = (a/r[:, None]) @ bg.cosines(phase, a.shape[1]).T
    potential = (6/r[:, None]**2 + curvature(phi)).T.copy()
    return matrix_modes(r, potential, damping(r, 8), omega)


def matrix_modes(r, potential, gamma, omega, min_fraction=.35):
    half = np.pi / omega
    matrix = half_map(bg.laplacian(len(r), r[0]), potential, gamma, half)
    mu, vectors = linalg.eig(matrix, check_finite=False)
    q, v = np.split(vectors, 2)
    density = abs(q)**2 + abs(v)**2 + abs(np.gradient(q, r, axis=0))**2
    lap_q = bg.laplacian(len(r), r[0], order=2) @ q
    radial_rms = np.sqrt(np.maximum(0., -np.sum((q.conj()*lap_q).real, axis=0)) /
                         np.sum(abs(q)**2, axis=0))
    core = r < 15
    fractions = density[core].sum(axis=0) / density.sum(axis=0)
    rows = []
    for i in np.flatnonzero((mu.imag > 1e-8) & (fractions > min_fraction) & (radial_rms < 3)):
        rows.append(dict(mode_frequency=np.angle(mu[i])/half, spin_rate=2*np.log(abs(mu[i]))/half,
                         core_fraction=fractions[i], radial_rms=radial_rms[i]))
    return sorted(rows, key=lambda row: -row["spin_rate"])


def solve(args, omega):
    r, a = periodic(args.model, omega, args.radius, args.spacing, args.harmonics, args.boundary)
    result = field_checks(r, a, args.model, omega)
    curve = MODELS[args.model][2]
    modes = absorbed_modes(r, a, curve, omega, args.steps)
    if args.guess:
        guess = args.guess
    elif args.model == "monodromy":
        guess = 0.312 + .75*(omega - bg.OMEGA)
    else:
        guess = .555 + 1.2*(omega-.78)
    candidates = [v for v in modes if v["core_fraction"] >= .5]
    mode = min(candidates, key=lambda v: abs(v["mode_frequency"] - guess)) if candidates else None
    if mode is not None and abs(mode["mode_frequency"]-guess) < .04:
        seed = complex(mode["spin_rate"]/2, mode["mode_frequency"])
    else:
        seed = complex(.0001, guess)
    result.update(absorbed=mode, resolved_modes=modes[:10])
    out, u = pole(r, a, args.match, args.pole_spacing, args.sidebands, seed, args.taper,
                  omega=omega, curvature_fn=curve, allow_decay=True)
    if abs(out["frequency"] - guess) > .085:
        raise ValueError(f"Pole left the tracked frequency neighborhood: {out['frequency']:.6f} vs {guess:.6f}")
    step = out["spacing"]
    rows = np.arange(1, len(u)+1)*step
    shape = np.sum(abs(u)**2, axis=1)
    result.update(spin_rate=2*out["growth_per_time"], mode_frequency=out["frequency"],
                  outgoing_residual=out["max_equation_residual"],
                  outgoing_core_fraction=shape[rows < 15].sum()/shape.sum())
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=MODELS)
    p.add_argument("output", type=Path)
    p.add_argument("frequencies", nargs="+", type=float)
    p.add_argument("--radius", type=float, default=40)
    p.add_argument("--boundary", choices=("wall","standing"), default="wall")
    p.add_argument("--spacing", type=float, default=.25)
    p.add_argument("--harmonics", type=int, default=15)
    p.add_argument("--steps", type=int, default=128)
    p.add_argument("--match", type=float, default=22)
    p.add_argument("--pole-spacing", type=float, default=.125)
    p.add_argument("--sidebands", type=int, default=6)
    p.add_argument("--taper", type=float, default=4)
    p.add_argument("--guess", type=float)
    args = p.parse_args()
    settings = {k:v for k,v in vars(args).items() if k not in ("output","frequencies")}
    with threadpool_limits(limits=1), args.output.open("x") as stream:
        for omega in args.frequencies:
            row = dict(**settings, omega=omega)
            try:
                row.update(solve(args, omega))
                print(args.model, omega, f"spin={row['spin_rate']:+.6g} mode_frequency={row['mode_frequency']:.5f}", flush=True)
            except (ValueError, RuntimeError) as error:
                row["error"] = str(error)
                print(args.model, omega, "unresolved:", error, flush=True)
            stream.write(json.dumps(row, allow_nan=False) + "\n")
            stream.flush()


if __name__ == "__main__":
    main()
