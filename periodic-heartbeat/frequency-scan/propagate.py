"""Propagate the outgoing mode as a time-domain initial condition on a long grid."""
import argparse
import csv
from pathlib import Path
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from threadpoolctl import threadpool_limits

from scan import MODELS, bg, periodic, pole
from spin import compile_trace


def launch(run, model, omega, h, radius, beats):
    br, a = periodic(model,omega,40.,.125,31)
    match, source_h, bands = 22., .03125, 10
    guess = .554+omega-.787 if model=="phi6" else .312+.75*(omega-.5332)
    result, modes = pole(br,a,match,source_h,bands,.0001+1j*guess,omega=omega,
                         curvature_fn=MODELS[model][2],allow_decay=True)
    s = result["growth_per_time"] + 1j*result["frequency"]
    z = s+2j*omega*np.arange(-bands,bands+1)
    k = np.sqrt(1+z*z)
    k = np.where((abs(z.imag)>1)&(k.imag*z.imag<0),-k,k)
    r = h*np.arange(1,round(radius/h))
    inner = r<=match
    u = np.empty((len(r),len(z)),complex)
    source_r = source_h*np.arange(len(modes)+1)
    regular_modes = np.vstack([np.zeros(len(z), complex), modes])
    u[inner] = CubicSpline(source_r, regular_modes, axis=0)(r[inner])
    kr = r[~inner,None]*k
    tail = 1+3/kr+3/kr**2
    at = 1+3/(k*match)+3/(k*match)**2
    u[~inner] = modes[-1]*np.exp(-k*(r[~inner,None]-match))*tail/at
    # Compactly taper initial exterior beyond the causal domain of both detectors.
    period = 2*np.pi/omega
    if radius-20-match <= beats*period:
        raise ValueError("Increase outer radius to keep the taper out of causal reach")
    u *= (.5+.5*np.cos(np.pi*np.clip((r-radius+20)/16,0,1)))[:,None]
    q = u.sum(axis=1)
    p = u@z
    y = np.ascontiguousarray([q.real,p.real,q.imag,p.imag])
    if np.sum((y[2]*y[1]-y[0]*y[3])[r<15])<0:
        y[2:]*=-1
    steps = int(np.ceil(period/(.6*h)))
    phase = np.arange(2*steps)*np.pi/(2*steps)
    v = np.ones((len(r),len(phase)))
    spline=CubicSpline(np.r_[0.,br],np.vstack([np.zeros(a.shape[1]),a]),axis=0)
    phi = (spline(r[inner])/r[inner,None]) @ bg.cosines(phase,a.shape[1]).T
    blend = .5*(1+np.cos(np.pi*np.clip((r[inner]-(match-4))/4,0,1)))
    v[inner] += blend[:,None]*(MODELS[model][2](phi)-1)
    potentials = np.ascontiguousarray((v+6/r[:,None]**2).T)
    data=np.empty((beats+1,8))
    status=run(len(r),steps,beats,h,period/(2*steps),potentials,np.zeros_like(r),y,data)
    if status or not np.isfinite(data).all():
        raise RuntimeError("Time-domain evolution failed")
    times = period*np.arange(beats+1)
    cut = beats//2
    if np.any(data[cut:,0] <= 0):
        raise ValueError("Enclosed spin must stay positive throughout the logarithmic fit")
    rate = np.polyfit(times[cut:],np.log(data[cut:,0]),1)[0]
    return [dict(model=model,omega=omega,spacing=h,radius=radius,beat=i,time=t,
                 spin15=row[0],flux15=row[1],spin22=row[4],flux22=row[5],
                 pole_rate=2*s.real,time_domain_rate=rate) for i,(t,row) in enumerate(zip(times,data))]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",choices=MODELS)
    p.add_argument("output",type=Path)
    p.add_argument("omega",nargs="+",type=float)
    p.add_argument("--spacing",type=float,default=.125)
    p.add_argument("--radius",type=float,default=350)
    p.add_argument("--beats",type=int,default=24)
    args=p.parse_args()
    with threadpool_limits(limits=1), tempfile.TemporaryDirectory() as tmp, args.output.open("x",newline="") as stream:
        run=compile_trace(tmp)
        writer=None
        for w in args.omega:
            rows=launch(run,args.model,w,args.spacing,args.radius,args.beats)
            if writer is None:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
                writer.writeheader()
            writer.writerows(rows);stream.flush()
            print(w,rows[-1]["pole_rate"],rows[-1]["time_domain_rate"],flush=True)
