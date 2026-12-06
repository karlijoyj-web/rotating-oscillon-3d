"""Harmonic balance and independent time-domain recurrence of a spherical core."""

from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import spsolve


SEED = Path(__file__).resolve().parents[1] / "isolated-spin/reference/seed_m13_A110.dat"
OMEGA = 0.53319631
PERIOD = 2 * np.pi / OMEGA


def force(phi):
    return phi / (1 + phi**2)**(2 / 3)


def curvature(phi):
    return (1 - phi**2 / 3) / (1 + phi**2)**(5 / 3)


def laplacian(size, spacing, order=4):
    # The regular fields u=r*phi and w=r*delta_phi_2 vanish at both ends.
    second = sparse.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(size, size), format="csr") / spacing**2
    if order == 2:
        return second
    return (second - spacing**2 / 12 * (second @ second)).tocsr()


def cosines(phase, count):
    return np.cos(np.outer(phase, np.arange(1, 2 * count, 2)))


def fit(r, spacing, previous, count, omega=OMEGA, force_fn=force, curvature_fn=curvature):
    size = len(r)
    lap = laplacian(size, spacing)
    harmonics = np.arange(1, 2 * count, 2)
    square_frequency = (omega * harmonics)**2
    samples = max(96, 6 * count)
    phase = (np.arange(samples) + 0.5) * np.pi / (2 * samples)
    cosine = cosines(phase, count)
    projection = (2.0 / samples) * cosine
    values = np.zeros((size, count))
    values[:, :previous.shape[1]] = previous
    radial_jac = sparse.kron(lap, sparse.eye(count), format="csc")

    def residual(a):
        phi = (a / r[:, None]) @ cosine.T
        return lap @ a + a * square_frequency - r[:, None] * (force_fn(phi) @ projection)

    for iteration in range(36):
        error = residual(values)
        if np.max(np.abs(error)) < 2e-10:
            return values
        phi = (values / r[:, None]) @ cosine.T
        local = np.diag(square_frequency) - (curvature_fn(phi)[:, None, :] * projection.T) @ cosine
        jacobian = radial_jac + sparse.block_diag(local, format="csc")
        step = spsolve(jacobian, -error.ravel(), permc_spec="NATURAL").reshape(values.shape)
        current = np.linalg.norm(error)
        for trial in range(18):
            candidate = values + step * 0.5**trial
            if np.linalg.norm(residual(candidate)) < current:
                values = candidate
                break
        else:
            raise RuntimeError(f"Newton stalled at K={count}, residual={current:.6g}")
    raise RuntimeError(f"No convergence at K={count}")


def solve(radius, spacing, count):
    cells = round(radius / spacing)
    assert np.isclose(cells * spacing, radius)
    r = np.arange(1, cells) * spacing
    seed_r, seed_phi, _ = np.loadtxt(SEED).T
    a = (r * np.interp(r, seed_r, seed_phi, right=0))[:, None]
    for k in sorted({j for j in (1, 3, 7, 15, 31, count) if j <= count}):
        a = fit(r, spacing, a, k)
    if a[0].sum() / r[0] < 5:
        raise RuntimeError("The localized, positive-center branch was lost")
    return r, a


def core_norm(r, u, p):
    phi = u / r
    return np.sqrt(np.sum(r**2 * (phi**2 + (p / r)**2 + np.gradient(phi, r, edge_order=2)**2)))


def return_series(r, a, beats, damping=None):
    """Release a solved profile and measure its distance from the initial state at full beats."""
    total = len(r)
    field = a.sum(axis=1)
    lap = laplacian(total, r[0])
    inside = r < 15
    drag = np.zeros_like(r) if damping is None else damping
    core_initial = core_norm(r[inside], field[inside], np.zeros(inside.sum()))
    full_initial = core_norm(r, field, np.zeros(total))

    def rhs(t, state):
        q, p = state[:total], state[total:]
        return np.r_[p, lap @ q - r * force(q / r) - drag * p]

    times = PERIOD * np.asarray(beats)
    evolved = solve_ivp(rhs, (0, times[-1]), np.r_[field, np.zeros(total)], method="DOP853",
                        rtol=2e-11, atol=2e-12, t_eval=times)
    assert evolved.success
    records = []
    for beat, state in zip(beats, evolved.y.T):
        q, p = np.split(state, 2)
        records.append({
            "beat": beat,
            "core_mismatch": core_norm(r[inside], (q-field)[inside], p[inside]) / core_initial,
            "full_mismatch": core_norm(r, q-field, p) / full_initial,
            "core_norm_ratio": core_norm(r[inside], q[inside], p[inside]) / core_initial,
        })
    return records


def free_return(r, a, beats=1):
    record = return_series(r, a, [beats])[0]
    return record["core_mismatch"], record["full_mismatch"]


def archived_cycles():
    h = 0.125
    r = np.arange(1, round(128 / h)) * h
    sr, sf, sp = np.loadtxt(SEED).T
    initial = np.r_[r * np.interp(r, sr, sf, right=0), r * np.interp(r, sr, sp, right=0)]
    lap = laplacian(len(r), h)

    def rhs(t, state):
        u, p = np.split(state, 2)
        return np.r_[p, lap @ u - r * force(u/r)]

    def center(t, state):
        return (8*state[0] - state[1])/(6*h)

    center.direction = 1
    solution = solve_ivp(rhs,(0,60),initial,method="DOP853",rtol=2e-10,atol=2e-11,
                         events=center,t_eval=[60])
    assert solution.success
    times = solution.t_events[0]
    states = solution.y_events[0][times >= 15][:4]
    times = times[times >= 15][:4]
    assert len(times)==4
    inside = r<15
    errors = []
    for first, second in zip(states,states[1:]):
        u,p = np.split(first,2)
        du,dp = np.split(second-first,2)
        errors.append(core_norm(r[inside],du[inside],dp[inside])/core_norm(r[inside],u[inside],p[inside]))
    return {"crossings":times.tolist(),"relative_changes":errors}


def verify(r, a):
    h = r[0]
    count = a.shape[1]
    lap = laplacian(len(r), h)
    core = r < 15
    odd = np.arange(1, 2 * count, 2)
    # Disjoint sampling phases evaluate the full nonlinear equation without projection.
    phase = (np.arange(601) + 0.213) * 2 * np.pi / 601
    samples = cosines(phase, count)
    u = a @ samples.T
    utt = -(a * (OMEGA * odd)**2) @ samples.T
    error = utt - lap @ u + r[:, None] * force(u / r[:, None])
    field = a.sum(axis=1)

    return_core, return_all = free_return(r,a)
    sr, sf, sp = np.loadtxt(SEED).T
    initial_q = r * np.interp(r, sr, sf, right=0)
    initial_p = r * np.interp(r, sr, sp, right=0)
    return {
        "radius": float(r[-1] + h), "spacing": h, "harmonics": count,
        "center_peak": float((4 * field[0] / r[0] - field[1] / r[1]) / 3),
        "fundamental_core_fraction": np.sum(a[core, 0]**2) / np.sum(a[:, 0]**2),
        "equation_core_rms": np.linalg.norm(error[core]) / np.linalg.norm(utt[core]),
        "equation_all_rms": np.linalg.norm(error) / np.linalg.norm(utt),
        "return_core": return_core, "return_all": return_all,
        "distance_to_seed": core_norm(r[core], (field - initial_q)[core], initial_p[core]) /
                            core_norm(r[core], initial_q[core], initial_p[core]),
    }
