"""Replay the isolated, rotating quadrupole in two flat-space potentials.

The C update and integrals come from deep-rebound. Only the scalar potential
and force change. A supplied spherical profile is shared with the reference run.
"""
import argparse
import csv
import ctypes
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def c_library(repo, temp, model, array_type):
    engine = repo / "deep-rebound"
    update = (engine / "isotropic.c").read_text()
    probes = (engine / "observe.c").read_text()
    if model == "phi6":
        force = "double f2=f*f; return f*(1-f2+0.25*f2*f2);"
        energy = "double f2=f*f; return f2*(0.5+f2*(-0.25+f2/24.0));"
    else:
        force = "double h=tanh(f); return h*(1-h*h);"
        energy = "double h=tanh(f); return 0.5*h*h;"
    force_marker = "f/sqrt(1+f*f)"
    energy_marker = "f*f/(sqrt(1.0+f*f)+1.0)"
    if update.count(force_marker) != 1 or probes.count(energy_marker) != 1:
        raise ValueError("Unexpected evolution or diagnostic source")
    (temp / "step.c").write_text("#include <math.h>\nstatic inline double dv(double f) {" +
                                  force + "}\n" + update.replace(force_marker, "dv(f)"))
    (temp / "probes.c").write_text("#include <math.h>\nstatic inline double pot(double f) {" +
                                    energy + "}\n" + probes.replace(energy_marker, "pot(f)"))
    lib = temp / "step.so"
    mac = sys.platform == "darwin"
    flags = ["-dynamiclib"] if mac else ["-shared", "-fPIC"]
    parallel = [] if mac else ["-fopenmp"]
    if mac:
        for omp in (Path("/opt/homebrew/opt/libomp"), Path("/usr/local/opt/libomp")):
            if (omp / "lib/libomp.dylib").exists():
                parallel = ["-Xpreprocessor", "-fopenmp", f"-I{omp}/include", f"-L{omp}/lib",
                            f"-Wl,-rpath,{omp}/lib", "-lomp"]
                break
    compiler = [os.environ.get("CC", "cc"), "-O3", "-fno-math-errno", *flags]
    sources = ["step.c", "probes.c", "-lm", "-o", str(lib)]
    if not parallel or subprocess.run(compiler+parallel+sources, cwd=temp).returncode:
        subprocess.run(compiler+sources, cwd=temp, check=True)
    dll = ctypes.CDLL(str(lib))
    dll.advance_isotropic.argtypes = [array_type]*3 + [ctypes.c_int]*2 + [ctypes.c_double]*2 + [ctypes.c_int]
    dll.advance_isotropic.restype = None
    return dll


def pin(field):
    field[[0, -1], :, :] = 0
    field[:, [0, -1], :] = 0
    field[:, :, [0, -1]] = 0


def initial(args, dt):
    with args.seed.open() as f:
        omega = float(f.readline().split("=")[1])
        nodes, profile, velocity = np.loadtxt(f).T
    dx = args.width/args.n
    axis = (np.arange(args.n)+0.5-args.n/2)*dx
    z,y,x = np.meshgrid(axis,axis,axis,indexing="ij",sparse=True)
    r = np.sqrt(x*x+y*y+z*z)
    scale = 0.65*(5 if args.model == "phi6" else 7)
    env = np.exp(-(r/scale)**2)/scale**2
    f = np.interp(r,nodes,profile,right=0.0) + abs(args.kick)*env*(x*x-y*y)
    p = np.interp(r,nodes,velocity,right=0.0) - args.kick*omega*env*(2*x*y)
    pin(f)
    pin(p)
    damping = 2*np.clip((r-args.sponge)/(args.width/2-0.5-args.sponge),0,1)**3
    keep = (1-0.5*dt*damping)/(1+0.5*dt*damping)
    faces = sum(np.roll(f,1,i)+np.roll(f,-1,i)-2*f for i in range(3))
    edges = sum(np.roll(f,(a,b),(i,j))-f for i,j in ((0,1),(0,2),(1,2))
                for a in (-1,1) for b in (-1,1))
    if args.model == "phi6":
        dv = f*(1-f*f+0.25*f**4)
    else:
        h = np.tanh(f)
        dv = h*(1-h*h)
    prev = f-dt*p+0.5*dt**2*((2*faces+edges)/(6*dx**2)-dv-damping*p)
    pin(prev)
    return f,p,prev,keep


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("model", choices=["phi6","tmodel"])
    cli.add_argument("seed", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    cli.add_argument("--n",type=int,default=112)
    cli.add_argument("--width",type=float,default=64)
    cli.add_argument("--sponge",type=float,default=24)
    cli.add_argument("--kick",type=float,required=True)
    cli.add_argument("--end",type=int,required=True)
    cli.add_argument("--steps",type=int,default=8,help="Even steps per unit time")
    cli.add_argument("--sample",type=float,default=2,help="Time between shell measurements")
    cli.add_argument("--threads",type=int,default=5)
    args = cli.parse_args()
    dx,dt = args.width/args.n,1/args.steps
    stride = round(args.sample*args.steps)
    if (args.n < 16 or args.n%2 or args.steps%2 or args.steps<2 or args.threads<1
            or not 22 < args.sponge < args.width/2-0.5 or args.end<2 or args.end%2
            or stride <= 0 or stride%2 or not np.isclose(stride,args.sample*args.steps)
            or args.end*args.steps%stride or dt/dx>1/np.sqrt(3) or not np.isfinite(args.kick)):
        cli.error("Invalid grid, timestep, sponge, end time, threads or seed amplitude")
    if args.output.exists():
        raise FileExistsError(args.output)
    sys.path.insert(0,str(args.repo/"deep-rebound"))
    from diagnostics import DOUBLE, Probes
    with tempfile.TemporaryDirectory() as tmp:
        lib = c_library(args.repo,Path(tmp),args.model,DOUBLE)
        probes = Probes(lib,args.n,args.width)
        f,p,prev,keep = initial(args,dt)
        first = probes.measure(f+0.5*dt*p,f-0.5*dt*p,dt)
        del p
        cols = ("L15","L22","E15","E22","F15","F22","Qcos","Qsin","Qtrace")
        with args.output.open("x",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(["t",*cols])
            writer.writerow([0,*[first[c] for c in cols]])
            for step in range(stride,args.end*args.steps+1,stride):
                lib.advance_isotropic(f,prev,keep,args.n,stride,dx,dt,args.threads)
                end = step/args.steps
                obs = probes.measure(f,prev,dt)
                writer.writerow([end-0.5*dt,*[format(obs[c],".12g") for c in cols]])
                if end%200==0 or end==args.end:
                    stream.flush()
                    print(f"{args.model} {args.n} {end}/{args.end} L15={obs['L15']:.6g}",flush=True)


if __name__ == "__main__":
    main()
