"""Evolve either archived isolated core using the independent 19-point update."""
import argparse
import csv
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent / 'deep-rebound'
sys.path.insert(0, str(ENGINE))
from diagnostics import DOUBLE, Probes

SEEDS = {
    'm13': ('seed_m13_A110.dat', '9c8ddd9384e29770ef075eed353e1b8db92b9f05627fe10d0ae03f02841cc209', 1),
    'm12': ('seed_m12_A130.dat', 'ea23e2a48ff8b7ced566c3823082bdb4dfd779f243758f5711e4ac30684f2ff7', 0),
}


def substitute_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f'Unexpected source at {old!r}')
    return source.replace(old, new)


def build(folder, third):
    update = (ENGINE / 'isotropic.c').read_text()
    probes = (ENGINE / 'observe.c').read_text()
    if third:
        # V' = f/(1+f²)^(2/3). The original half-power engine is used verbatim otherwise.
        update = substitute_once(update, 'f/sqrt(1+f*f)', 'third_force(f)')
        update = '#include <math.h>\nstatic inline double third_force(double f) {\n' \
                 '    double c = cbrt(1.0 + f*f);\n    return f/(c*c);\n}\n' + update
        # Rationalize cbrt(1+f²)-1 for small f, using (c-1)(c²+c+1)=f².
        probes = substitute_once(probes, 'f*f/(sqrt(1.0+f*f)+1.0)', 'third_energy(f)')
        probes = '#include <math.h>\nstatic inline double third_energy(double f) {\n' \
                 '    double c = cbrt(1.0 + f*f);\n    return 1.5*f*f/(c*c+c+1);\n}\n' + probes
    (folder / 'advance.c').write_text(update)
    (folder / 'observe.c').write_text(probes)
    mac = sys.platform == 'darwin'
    flags = ['-dynamiclib'] if mac else ['-shared', '-fPIC']
    parallel = [] if mac else ['-fopenmp']
    if mac:
        for omp in (Path('/opt/homebrew/opt/libomp'), Path('/usr/local/opt/libomp')):
            if (omp / 'lib/libomp.dylib').exists():
                parallel = ['-Xpreprocessor', '-fopenmp', f'-I{omp}/include',
                            f'-L{omp}/lib', f'-Wl,-rpath,{omp}/lib', '-lomp']
                break
    binary = folder / 'evolution.so'
    compiler = [os.environ.get('CC', 'cc'), '-O3', '-fno-math-errno', *flags]
    sources = [str(folder / 'advance.c'), str(folder / 'observe.c'), '-lm', '-o', str(binary)]
    if not parallel or subprocess.run(compiler + parallel + sources).returncode:
        subprocess.run(compiler + sources, check=True)
    lib = ctypes.CDLL(str(binary))
    lib.advance_isotropic.argtypes = [DOUBLE, DOUBLE, DOUBLE, ctypes.c_int, ctypes.c_int,
                                      ctypes.c_double, ctypes.c_double, ctypes.c_int]
    lib.advance_isotropic.restype = None
    return lib


def seed_grid(path, kick, n, width, third):
    with path.open() as source:
        header = dict(item.split('=') for item in source.readline().lstrip('# ').split())
        nodes, f, p = np.loadtxt(source).T
    if int(header['pot']) != int(third) or len(f) != int(header['N']):
        raise ValueError('Profile and potential disagree')
    omega = float(header['w0'])
    dx = width / n
    axis = (np.arange(n) + 0.5 - n / 2) * dx
    z, y, x = np.meshgrid(axis, axis, axis, indexing='ij', sparse=True)
    radius2 = x*x + y*y + z*z
    radius = np.sqrt(radius2)
    dr = float(header['dr'])
    active = radius < (len(f) - 3)*dr
    low = radius < nodes[0]

    def interpolate(profile):
        values = np.interp(radius, nodes, profile, right=0.0)
        if np.any(low):
            curvature = (profile[1] - profile[0]) / (nodes[1]**2 - nodes[0]**2)
            values[low] = profile[0] + curvature*(radius2[low] - nodes[0]**2)
        return values*active

    grad = np.interp(radius, nodes, np.gradient(f, dr), right=0.0)
    grad[low] = 2*radius[low]*(f[1] - f[0])/(nodes[1]**2 - nodes[0]**2)
    angular = radius*grad*active*np.exp(-(radius/18)**4)/radius2
    taper = np.exp(-.25*np.maximum(radius-22, 0)**2)
    field = taper*(interpolate(f) + abs(kick)*angular*(x*x-y*y))
    velocity = taper*(interpolate(p) - kick*min(.95, omega+.22)*angular*(2*x*y))
    damping = .4*np.clip((radius-(width/2-6))/6, 0, 1)**3
    return field, velocity, damping, omega


def run(args):
    name, digest, third = SEEDS[args.seed]
    path = HERE / 'reference' / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Profile hash mismatch for {name}')
    n, width = args.n, args.width
    steps = args.steps
    if n < 16 or steps < 2 or args.end < 1 or args.threads < 1 or not np.isfinite([args.kick, width]).all() or width <= 0:
        raise ValueError('Need a finite perturbation, positive width, valid grid, duration and thread count')
    dx, dt = width/n, 1/steps
    if n%2 or steps%2 or dt/dx > 1/np.sqrt(3) or width/2-6 <= 22:
        raise ValueError('Invalid spatial or temporal grid')
    output = args.output.resolve()
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory() as tmp:
        lib = build(Path(tmp), third)
        probe = Probes(lib, n, width)
        f, v, damp, omega = seed_grid(path, args.kick, n, width, third)
        for a in (f, v):
            a[[0,-1],:,:] = 0
            a[:,[0,-1],:] = 0
            a[:,:,[0,-1]] = 0
        keep = (1-.5*dt*damp)/(1+.5*dt*damp)
        faces = sum(np.roll(f, 1, i) + np.roll(f,-1,i) - 2*f for i in range(3))
        edges = sum(np.roll(f, (u,vv),(i,j))-f for i,j in ((0,1),(0,2),(1,2))
                    for u in (-1,1) for vv in (-1,1))
        lap = (2*faces+edges)/(6*dx**2)
        grad_v = f / (np.cbrt(1+f*f)**2 if third else np.sqrt(1+f*f))
        prev = f - dt*v + .5*dt**2*(lap-grad_v-damp*v)
        prev[[0,-1],:,:] = 0
        prev[:,[0,-1],:] = 0
        prev[:,:,[0,-1]] = 0
        first = probe.measure(f+.5*dt*v, f-.5*dt*v, dt)
        middle = (n//2-1,)*3
        first['center'] = f[middle]
        del v, damp, faces, edges, lap, grad_v
        print(json.dumps(dict(seed=name, sha256=digest, omega=omega, epsilon=args.kick,
                              n=n, width=width, dx=dx, dt=dt, end=args.end, threads=args.threads,
                              L15=first['L15'], E15=first['E15'])), flush=True)
        started = time.monotonic()
        with output.open('x',newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['t', *first])
            writer.writerow([0, *first.values()])
            for end in range(1,args.end+1):
                lib.advance_isotropic(f,prev,keep,n,steps,dx,dt,args.threads)
                obs = probe.measure(f,prev,dt)
                obs['center'] = .5*(f[middle]+prev[middle])
                writer.writerow([end-.5*dt, *[format(value,'.12g') for value in obs.values()]])
                if end%250 == 0 or end == args.end:
                    stream.flush()
                    print(f"{end}/{args.end}  L15={obs['L15']:.6f}  {time.monotonic()-started:.1f}s", flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('seed', choices=SEEDS)
    cli.add_argument('kick', type=float, help='Signed quadrupole perturbation. Negative gives positive initial spin.')
    cli.add_argument('output', type=Path)
    cli.add_argument('--n', type=int, default=112)
    cli.add_argument('--width', type=float, default=64)
    cli.add_argument('--steps', type=int, default=8)
    cli.add_argument('--end', type=int, default=2500)
    cli.add_argument('--threads', type=int, default=7)
    run(cli.parse_args())
