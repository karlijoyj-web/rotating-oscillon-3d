"""Signed core spin and same-radius flux from the separate RK4 implementation."""

import ctypes
from pathlib import Path
import subprocess

import numpy as np

from background import OMEGA, PERIOD
from floquet import damping, potential


def compile_trace(directory):
    source = Path(__file__).with_name("spin_trace.c")
    library = Path(directory) / "spin_trace.so"
    subprocess.run(["cc", "-std=c99", "-O3", "-shared", "-fPIC", str(source),
                    "-o", str(library), "-lm"], check=True)
    run = ctypes.CDLL(str(library)).trace
    array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    run.restype = ctypes.c_int
    run.argtypes = [ctypes.c_int]*3 + [ctypes.c_double]*2 + [array]*4
    return run


def launch(r, a, kind, amplitude=1.0, handedness=1, mode=None):
    if kind == "eigenmode":
        q, p = np.split(mode, 2)
        y = np.array([q.real, p.real, q.imag, p.imag])
        inside = r <= 15
        if np.sum((y[2]*y[1] - y[0]*y[3])[inside]) < 0:
            y[2:] *= -1
        y /= np.max(np.hypot(y[0], y[2]))
    else:
        field = a.sum(axis=1) / r
        shape = r**2 * np.gradient(field, r, edge_order=2) * np.exp(-0.25*np.maximum(r-18, 0)**2)
        shape /= max(abs(shape))
        speed = min(0.95, OMEGA + 0.22) if kind == "rotating" else 0
        y = np.array([shape, np.zeros_like(r), np.zeros_like(r), -speed*shape])
    y[2:] *= handedness
    return np.ascontiguousarray(amplitude*y)


def evolve(run, r, potentials, gamma, initial, beats=160):
    steps = len(potentials)//2
    assert np.isclose(15/r[0], round(15/r[0])) and np.isclose(22/r[0], round(22/r[0]))
    rows = np.empty((beats+1, 8))
    status = run(len(r), steps, beats, r[0], PERIOD/(2*steps),
                 np.ascontiguousarray(potentials), np.ascontiguousarray(gamma), initial, rows)
    assert status == 0 and np.isfinite(rows).all()
    return rows


def coefficients(r, a, steps, width, strength=2.0, frozen=False):
    t = np.arange(2*steps)*PERIOD/(4*steps)
    v = potential(r, a, t)
    if frozen:
        v[:] = v.mean(axis=0)
    return v, damping(r, width, strength)
