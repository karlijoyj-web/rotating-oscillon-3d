"""Run the spherical field and its rotating linear perturbation from the archived seed."""
import argparse
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scan import MODELS


def evolve(model, spacing, dt, radius, sponge, end):
    nodes, phi, pi = np.loadtxt(MODELS[model][0]).T
    r = np.arange(round(radius/spacing)+1)*spacing
    field = np.zeros((3,len(r)))
    velocity = np.zeros_like(field)
    field[0] = r*np.interp(r, nodes, phi, right=0.)
    velocity[0] = r*np.interp(r, nodes, pi, right=0.)
    if model == "phi6":
        scale = .65*5
        field[1] = r**3*np.exp(-(r/scale)**2)/scale**2
        velocity[2] = -.8150554039395956*field[1]
    else:
        derivative = np.interp(r, nodes, np.gradient(phi, nodes), right=0.)
        field[1] = r**2*derivative*np.exp(-np.maximum(r-18, 0.)**2/4)
        velocity[2] = -(.53319631+.22)*field[1]
    field[:, [0,-1]] = 0.
    velocity[:, [0,-1]] = 0.
    stride = round(.125/dt)
    steps = round(end/dt)
    if not np.isclose(stride*dt,.125) or steps%stride or dt > spacing/3:
        raise ValueError("Grid must resolve the step and output interval.")
    output = np.zeros((steps//stride+1,5))
    with tempfile.TemporaryDirectory() as d:
        lib = Path(d)/"radial.so"
        src = Path(__file__).with_name("radial.c")
        subprocess.run([os.environ.get("CC","cc"),"-std=c99","-O3","-shared","-fPIC",str(src),"-lm","-o",str(lib)],check=True)
        fn = ctypes.CDLL(str(lib)).radial
        array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        integer, real = ctypes.c_int, ctypes.c_double
        fn.argtypes = [integer,integer,real,real,integer,integer,real,array,array,array]
        status = fn(int(model=="phi6"),len(r),spacing,dt,steps,stride,sponge,field,velocity,output)
        if status or not np.isfinite(output).all():
            raise RuntimeError("Radial evolution failed")
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=MODELS)
    p.add_argument("output", type=Path)
    p.add_argument("--spacing", type=float, default=.1)
    p.add_argument("--dt", type=float, default=.025)
    p.add_argument("--radius", type=float, default=72.)
    p.add_argument("--sponge", type=float, default=48.)
    p.add_argument("--end", type=float, default=1800.)
    args = p.parse_args()
    values = evolve(args.model,args.spacing,args.dt,args.radius,args.sponge,args.end)
    with args.output.open("x") as f:
        np.savetxt(f,values,delimiter=",",header="t,center,J15,J22,norm15",comments="",fmt="%.12g")
