"""One-period quadrupole spectrum in a reflecting cavity or with an outer absorber."""

import numpy as np
from scipy import linalg
from scipy.integrate import solve_ivp
from scipy.optimize import linear_sum_assignment

from background import OMEGA, PERIOD, cosines, curvature, laplacian


def damping(r, width, strength=2.0):
    if width == 0:
        return np.zeros_like(r)
    radius = r[-1] + r[0]
    return strength * (np.maximum(r - (radius - width), 0) / width)**3


def potential(r, a, times):
    phi = (a / r[:, None]) @ cosines(OMEGA * times, a.shape[1]).T
    return (6 / r[:, None]**2 + curvature(phi)).T.copy()


def half_map(lap, potentials, gamma, duration):
    steps = len(potentials) - 1
    dt = duration / steps
    state = np.eye(2 * len(gamma))
    q, p = np.split(state, 2)
    damp = np.exp(-0.5 * dt * gamma)[:, None]
    for left, right in zip(potentials, potentials[1:]):
        p *= damp
        p += (dt / 2) * (lap @ q - left[:, None] * q)
        q += dt * p
        p += (dt / 2) * (lap @ q - right[:, None] * q)
        p *= damp
    return state


def analyze(r, a, steps, width, strength=2.0, order=4):
    half = PERIOD / 2
    times = np.linspace(0, half, steps + 1)
    lap = laplacian(len(r), r[0], order)
    gamma = damping(r, width, strength)
    matrix = half_map(lap, potential(r, a, times), gamma, half)
    eigenvalues, vectors = linalg.eig(matrix, check_finite=False)
    # The full background repeats in T. The curvature repeats in T/2.
    candidates = np.flatnonzero(eigenvalues.imag >= 0)
    idx = candidates[np.argmax(np.abs(eigenvalues[candidates]))]
    mu = eigenvalues[idx]
    vector = vectors[:, idx]
    q, p = np.split(vector, 2)
    density = abs(q)**2 + abs(p)**2 + abs(np.gradient(q, r))**2
    core_fraction = density[r < 15].sum() / density.sum()

    frequencies = OMEGA * np.arange(1, 2 * a.shape[1], 2)
    coefficients = a / r[:, None]

    def rhs(t, state):
        q, p = np.split(state, 2)
        v = 6 / r**2 + curvature(coefficients @ np.cos(t * frequencies))
        return np.r_[p, lap @ q - v * q - gamma * p]

    check = solve_ivp(rhs, (0, half), vector, method="DOP853", rtol=3e-10, atol=2e-12,
                      t_eval=[half])
    assert check.success
    defect = np.linalg.norm(check.y[:, -1] - mu * vector)
    result = {
        "radius": r[-1] + r[0], "spacing": r[0], "harmonics": a.shape[1],
        "half_steps": steps, "sponge_width": width, "sponge_strength": strength if width else 0,
        "spatial_order": order, "multiplier_per_beat": abs(mu)**2,
        "growth_per_time": np.log(abs(mu)) / half, "phase_per_beat": np.angle(mu**2),
        "half_real": mu.real, "half_imag": mu.imag, "mode_core_fraction": core_fraction,
        "independent_mode_defect": defect,
    }
    return result, eigenvalues, vector


def controls():
    r = np.arange(1, 60) * 0.25
    lap = laplacian(len(r), r[0])
    vacuum = 6 / r**2 + 1
    stiffness = np.diag(vacuum) - lap.toarray()
    modes = linalg.eigvalsh(stiffness)
    half = PERIOD / 2
    steps = 160
    dt = half / steps
    constant = np.broadcast_to(vacuum, (steps + 1, len(r)))
    matrix = half_map(lap, constant, np.zeros_like(r), half)
    actual = linalg.eigvals(matrix)
    angles = steps * np.arccos(1 - dt**2 * modes / 2)
    expected = np.exp(1j * np.r_[angles, -angles])
    distance = abs(actual[:, None] - expected)
    idx = linear_sum_assignment(distance)
    free_error = distance[idx].max()
    assert free_error < 1e-10

    # A spatially uniform time modulation decouples the radial eigenmodes.
    # Drive the lowest exactly at twice its frequency, then check the gain
    # against an independent scalar initial-value calculation.
    omega = np.sqrt(modes[0])
    duration = np.pi / omega
    t = np.linspace(0, duration, 4 * steps + 1)
    amplitude = 0.10
    pump = amplitude * np.cos(2 * omega * t)
    matrix = half_map(lap, vacuum + pump[:, None], np.zeros_like(r), duration)
    gain = max(abs(linalg.eigvals(matrix)))

    def oscillator(t, state):
        x, p = state.reshape(2, 2)
        return np.r_[p, -(omega**2 + amplitude * np.cos(2 * omega * t)) * x]

    solved = solve_ivp(oscillator, (0, duration), np.eye(2).ravel(), method="DOP853",
                       rtol=2e-12, atol=1e-14, t_eval=[duration])
    exact = max(abs(linalg.eigvals(solved.y[:, -1].reshape(2, 2))))
    assert solved.success and gain > 1.05 and abs(gain - exact) < 1e-6
    return {"vacuum_spectrum_error": free_error, "driven_matrix_gain": gain,
            "driven_scalar_gain": exact}
