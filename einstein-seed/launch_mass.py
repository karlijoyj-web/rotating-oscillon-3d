"""Compare the relativistic launch mass with the scalar energy on flat space."""

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def flat_energy(radius, field, momentum, kick, polar_nodes):
    """Integrate the flat scalar Hamiltonian on the supplied radial cells."""
    step = radius[1] - radius[0]
    np.testing.assert_allclose(radius, (np.arange(len(radius)) + 0.5) * step)
    envelope = radius**2 * np.exp(-radius**2 / 25) / 16
    amplitude = abs(kick) * envelope
    radial_derivative = abs(kick) * np.exp(-radius**2 / 25) * (2 * radius - 2 * radius**3 / 25) / 16
    # The real angular patterns sin²(theta) cos(2 phi) and sin²(theta) sin(2 phi)
    # each average to zero, have mean square 4/15, and have degree two.
    kinetic = momentum**2 + (4 / 15) * (0.55 * kick * envelope)**2
    gradient = np.gradient(field, step)**2 + (4 / 15) * (radial_derivative**2 + 6 * amplitude**2 / radius**2)

    mu, weights = np.polynomial.legendre.leggauss(polar_nodes)
    azimuth = np.arange(4 * polar_nodes) * (2 * np.pi / (4 * polar_nodes))
    potential = np.zeros_like(radius)
    for cosine, weight in zip(mu, weights):
        pattern = (1 - cosine**2) * np.cos(2 * azimuth)
        phi = field[:, None] + amplitude[:, None] * pattern
        potential += (weight / 2) * (phi**2 / (np.sqrt(1 + phi**2) + 1)).mean(axis=1)
    return float(4 * np.pi * step * np.sum(radius**2 * ((kinetic + gradient) / 2 + potential)))


def main():
    launch = json.loads((HERE / "results/refined-fine/launch.json").read_text())
    spin = json.loads((HERE / "results/launch-spin.json").read_text())
    profile = HERE.parent / "isolated-spin/reference/seed_wA145.dat"
    assert hashlib.sha256(profile.read_bytes()).hexdigest() == launch["seed_sha256"]
    assert (launch["G"], launch["kick"], launch["initial"]["ADM_mass_length"]) == (
        spin["G"], spin["kick"], spin["ADM_mass_length"]
    )
    radius, field, momentum = np.loadtxt(profile).T
    spherical = flat_energy(radius, field, momentum, 0, 8)
    seeded = flat_energy(radius, field, momentum, launch["kick"], 8)
    np.testing.assert_allclose(seeded, flat_energy(radius, field, momentum, launch["kick"], 16), rtol=1e-12)
    flat_mass = launch["G"] * seeded
    adm_mass = spin["ADM_mass_length"]
    angular_momentum = spin["ADM_J_length_squared"]
    print(json.dumps({
        "G": launch["G"],
        "kick": launch["kick"],
        "flat_spherical_energy": spherical,
        "flat_seeded_energy": seeded,
        "G_times_flat_spherical_energy": launch["G"] * spherical,
        "G_times_flat_seeded_energy": flat_mass,
        "initial_ADM_mass": adm_mass,
        "ADM_over_G_times_flat_seeded_energy": adm_mass / flat_mass,
        "initial_J_over_ADM_mass_squared_percent": 100 * angular_momentum / adm_mass**2,
        "initial_J_over_flat_mass_squared_percent": 100 * angular_momentum / flat_mass**2,
    }, indent=2))


if __name__ == "__main__":
    main()
