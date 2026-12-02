"""Short independent 3D evolution of the supplied mono_a8 radial seed.

Usage: python3 replay.py mono_a8.bin /path/to/advance.dylib output.csv
The single real field has V = sqrt(1 + phi**2) - 1. Units have wave speed and mass 1.
"""
import csv
import ctypes
import struct
import sys
from pathlib import Path

import numpy as np

seed, library, output = map(Path, sys.argv[1:])
n, span, dt = 112, 56.0, 0.10
dx = span / n
block_steps, end_time = 20, 1000
with seed.open("rb") as handle:
    count, dr, model, _, omega, _, _ = struct.unpack("<ididddd", handle.read(48))
    radial_field, radial_velocity = np.fromfile(handle, "<f8").reshape(2, count)
assert model == 1
r_nodes = np.arange(count) * dr
radial_gradient = np.gradient(radial_field, dr)
coord = (np.arange(n) + 0.5) * dx - 0.5 * span
z, y, x = np.ogrid[0:n, 0:n, 0:n]
z, y, x = coord[z], coord[y], coord[x]
field = np.zeros((n, n, n))
velocity = np.zeros_like(field)

# Match the supplied near-harmonic boosted initial data for this comparison.
for sign in (-1, 1):
    cx, cy, vx = sign * 11.0, sign * 5.5, -sign * 0.22
    gamma = 1 / np.sqrt(1 - vx**2)
    xp = gamma * (x - cx)
    radius = np.sqrt(xp*xp + (y - cy)**2 + z*z)
    f = np.interp(radius, r_nodes, radial_field)
    p = np.interp(radius, r_nodes, radial_velocity)
    fr = np.interp(radius, r_nodes, radial_gradient)
    tprime = -vx * xp
    cosine, sine = np.cos(omega * tprime), np.sin(omega * tprime)
    fade = np.clip((radius - 18.0) / 4.0, 0.0, 1.0)
    taper = 1 - 3*fade**2 + 2*fade**3
    field += taper * (f*cosine + p*sine/omega)
    velocity += taper * gamma * (p*cosine - omega*f*sine - vx*fr*xp*cosine/radius)

radius = np.sqrt(x*x + y*y + z*z)
damping = 0.4 * np.clip((radius - 22.0) / 6.0, 0.0, 1.0)**3
retention = (1 - 0.5*dt*damping) / (1 + 0.5*dt*damping)
laplacian = sum(np.roll(field, 1, axis) + np.roll(field, -1, axis) - 2*field
                for axis in range(3)) / dx**2
before = field - dt*velocity + 0.5*dt**2 * (
    laplacian - field/np.sqrt(1 + field**2) - damping*velocity)
for arr in (field, before):
    arr[[0, -1], :, :] = 0
    arr[:, [0, -1], :] = 0
    arr[:, :, [0, -1]] = 0

calculate = ctypes.CDLL(str(library.resolve())).advance
grid_type = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags="C_CONTIGUOUS")
calculate.argtypes = [grid_type, grid_type, grid_type, ctypes.c_int, ctypes.c_int,
                      ctypes.c_double, ctypes.c_double, ctypes.c_int]
calculate.restype = None
assert block_steps % 2 == 0
crop = np.flatnonzero(abs(coord) < 16.0 + dx)
region = (slice(crop[0], crop[-1]+1),) * 3
positions = coord[crop][1:-1]
gz, gy, gx = np.meshgrid(positions, positions, positions, indexing="ij", sparse=True)
ball = gx*gx + gy*gy + gz*gz <= 16.0**2
center = slice(len(positions)//2-1, len(positions)//2+1)
inside = (slice(1, -1),) * 3

with output.open("x", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("t", "moment_real", "moment_imag", "moment_trace", "Lz_core",
                     "E_core", "center_over_peak"))
    for last_step in range(block_steps, round(end_time / dt) + 1, block_steps):
        calculate(field, before, retention, n, block_steps, dx, dt, 6)
        mid = 0.5 * (field[region] + before[region])
        p = (field[region][inside] - before[region][inside]) / dt
        f = mid[inside]
        fz, fy, fx = (gradient[inside] for gradient in np.gradient(mid, dx))
        density = 0.5*(p*p + fx*fx + fy*fy + fz*fz) + np.sqrt(1 + f*f) - 1
        weight = dx**3 * density * ball
        real = np.sum(weight * (gx*gx - gy*gy))
        imag = np.sum(weight * (2*gx*gy))
        trace = np.sum(weight * (gx*gx + gy*gy))
        spin = -dx**3 * np.sum(p * (gx*fy - gy*fx) * ball)
        fill = density[center,center,center].mean() / density[ball].max()
        writer.writerow(((last_step-0.5)*dt, real, imag, trace, spin, weight.sum(), fill))
