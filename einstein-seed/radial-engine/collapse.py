"""Evolve one of the 3D collision's original radial seeds in spherical GR.

Units set the field mass, the field scale and c to 1. The dimensionless G
therefore varies gravity relative to the scalar self-interaction. The saved
field velocity is the normal derivative on the initial spatially flat slice.
The metric is ds² = -N² dt² + (dr + N u dt)² + r² dΩ², with N=1 at the
outer boundary. Initial data solve both radial Einstein constraints.

Field equations, P = normal derivative, Q = radial derivative:
  dot(phi) = N (P + u Q)
  dot(P) = div_r[N (Q + u P)] - N dV/dphi
  dm/dr = 4 pi G r² [rho + u P Q], u² = 2m/r
  d(log N)/dr = -4 pi G r P Q / u
Here m includes G. Outgoing radial light has dr/dt = N(1-u). Ingoing radial
light has dr/dt = -N(1+u). A sphere with u>1 is future trapped.

See Ziprick & Kunstatter, arXiv:0812.0993 for the PG formulation and
Nazari et al., arXiv:2010.05933, Eq. 11 for the potential used here.
"""
import ctypes
import hashlib
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
SEED = HERE.parent.parent / "seeds/mono_a8.bin"


def load_metric():
    source = HERE / "metric.c"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()[:16]
    cache = Path(tempfile.gettempdir()) / ("oscillon-pg-metric-" + digest)
    cache.mkdir(exist_ok=True)
    library = cache / "metric.so"
    if not library.exists():
        with tempfile.TemporaryDirectory(dir=cache) as staging:
            fresh = Path(staging) / "metric.so"
            subprocess.run(["cc", "-std=c99", "-O2", "-shared", "-fPIC",
                            str(source), "-o", str(fresh), "-lm"], check=True)
            fresh.replace(library)
    radial = ctypes.CDLL(str(library)).radial_metric
    vector = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    radial.argtypes = [ctypes.c_size_t, ctypes.c_double, ctypes.c_double,
                       vector, vector, vector, vector, ctypes.POINTER(ctypes.c_double)]
    radial.restype = ctypes.c_int
    return radial


def energy_density(phi, p, q):
    # Stable evaluation of sqrt(1 + phi²) - 1 in the tail.
    return 0.5*(p*p + q*q) + phi**2/(np.sqrt(1+phi**2)+1)


class RadialSeed:
    def __init__(self, step, outer, gravity, radial):
        self.h = step
        self.gravity = gravity
        self.radial = radial
        self.n = int(round(outer / step))
        self.faces = np.arange(self.n + 1) * step
        self.r = self.faces[:-1] + step/2
        self.volume = step * (self.r**2 + step**2/12)
        with SEED.open("rb") as handle:
            n, dr, model, _, _, _, _ = struct.unpack("<ididddd", handle.read(48))
            profile = np.fromfile(handle, "<f8").reshape(2, n)
        assert model == 1
        # Smooth, even radial interpolation at the origin. The stored tail is zeroed
        # outside its original grid; the comparison also varies the outer boundary.
        nodes = np.arange(n)*dr
        spline = CubicSpline(nodes, profile, axis=1,
                             bc_type=((1, np.zeros(2)), "natural"))
        self.state = spline(np.minimum(self.r, nodes[-1]))
        self.state[:, self.r > nodes[-1]] = 0
        self.state = np.ascontiguousarray(self.state)

    def geometry(self, state):
        phi, p = state
        q = np.empty_like(phi)
        q[1:-1] = (phi[2:] - phi[:-2]) / (2*self.h)
        q[0] = (phi[1] - phi[0]) / (2*self.h)
        q[-1] = (phi[-1] - phi[-2]) / (2*self.h)
        density = energy_density(phi, p, q)
        if self.gravity == 0:
            return q, np.zeros_like(phi), np.ones_like(phi), 4*np.pi*(density @ self.volume)
        u, lapse = np.empty_like(phi), np.empty_like(phi)
        mass = ctypes.c_double()
        ok = self.radial(self.n, self.h, 4*np.pi*self.gravity, density, p*q,
                         u, lapse, ctypes.byref(mass))
        if ok or not np.isfinite(lapse).all():
            raise ArithmeticError("Invalid radial constraint solution")
        return q, u, lapse, mass.value/self.gravity

    def rhs(self, state, metric):
        phi, p = state
        q, u, lapse, _ = metric
        flux = np.zeros(self.n+1)
        lapse_face = 0.5*(lapse[1:] + lapse[:-1])
        shift_p = lapse*u*p
        flux[1:-1] = lapse_face*np.diff(phi)/self.h + 0.5*(shift_p[1:]+shift_p[:-1])
        # Reflection symmetry at the origin and zero radial flux at the distant
        # outer face. The time windows end before a reflected core wave can return.
        dp = np.diff(self.faces**2 * flux)/self.volume - lapse*phi/np.sqrt(1+phi*phi)
        return np.stack((lapse*(p+u*q), dp))


def evolve(step, outer, gravity, end_time, radial, sample_times=()):
    sim = RadialSeed(step, outer, gravity, radial)
    state = sim.state
    t = 0.0
    history = []
    profiles = []
    samples = iter(sample_times)
    next_sample = next(samples, None)
    crossing = None
    initial_profile = None
    metric = sim.geometry(state)
    while True:
        q, u, lapse, mass = metric
        compactness = u*u
        peak = int(np.argmax(compactness))
        # The time component of Einstein's mass equation is independent of
        # the spatial constraints used in the step. Check its balance at r=4.
        gate_mass = 0.0
        gate_flow = 0.0
        if gravity:
            p = state[1]
            gate_mass = np.interp(4.0, sim.r, sim.r*compactness/(2*gravity))
            flow = 4*np.pi*sim.r**2*lapse*(p+u*q)*(q+u*p)
            gate_flow = np.interp(4.0, sim.r, flow)
        history.append((t, compactness[peak], sim.r[peak], mass, state[0, 0],
                        gate_mass, gate_flow))
        if next_sample is not None and abs(t-next_sample) < 1e-10:
            profiles.append(np.stack((energy_density(*state, q), compactness, lapse*(1-u))))
            next_sample = next(samples, None)
        if initial_profile is None:
            initial_profile = compactness.copy()
        if crossing is None and compactness[peak] >= 1.0:
            if len(history) == 1:
                raise ValueError("This seed was trapped initially")
            previous = history[-2]
            fraction = (1-previous[1])/(compactness[peak]-previous[1])
            crossing = previous[0] + fraction*(t-previous[0])
        if t >= end_time or (crossing is not None and t >= crossing+0.12):
            break
        dt = min(0.26*step / max(1.0, np.max(lapse*(1+u))), end_time-t)
        if next_sample is not None:
            dt = min(dt, next_sample-t)
        k1 = sim.rhs(state, metric)
        halfway = state + 0.5*dt*k1
        k2 = sim.rhs(halfway, sim.geometry(halfway))
        halfway = state + 0.5*dt*k2
        k3 = sim.rhs(halfway, sim.geometry(halfway))
        trial = state + dt*k3
        k4 = sim.rhs(trial, sim.geometry(trial))
        state = state + (dt/6)*(k1+2*k2+2*k3+k4)
        t += dt
        metric = sim.geometry(state)
    series = np.asarray(history)
    gate_residual = None
    if gravity:
        time_step = np.diff(series[:, 0])
        predicted = np.cumsum(time_step*(series[1:, 6]+series[:-1, 6])/2)
        actual = series[1:, 5] - series[0, 5]
        gate_residual = float(np.max(abs(actual-predicted))/np.max(abs(actual)))
    return {"r": sim.r, "start": initial_profile, "finish": compactness,
            "outgoing": lapse*(1-u), "series": series, "crossing": crossing,
            "gate_balance_error": gate_residual, "profiles": np.asarray(profiles),
            "relative_mass_drift": float(np.max(abs(series[:, 3]/series[0, 3]-1)))}


if __name__ == "__main__":
    # One stdout-only run, with G, dr, end time and outer radius as arguments.
    gravity, step, end_time, outer = map(float, sys.argv[1:])
    run = evolve(step, outer, gravity, end_time, load_metric())
    last = run["series"][-1]
    print(f"G={gravity:g} dr={step:g} max start={run['start'].max():.6f} "
          f"crossing={run['crossing']} last t={last[0]:.5f} "
          f"max 2m/r={last[1]:.6f} relative mass drift={run['relative_mass_drift']:.3g}")
