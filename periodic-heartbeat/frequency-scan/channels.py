"""Resolve the period-averaged angular current into outgoing frequency channels."""
import argparse
import csv
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from scan import MODELS, periodic, pole
from outgoing import outgoing_ratio


def currents(model, omega):
    r, a = periodic(model, omega, 40., .125, 31)
    guess = .312+.75*(omega-.5332) if model=="monodromy" else .554+omega-.787
    R, h, k = 22., .03125, 10
    row, u = pole(r, a, R, h, k, .0001+1j*guess, omega=omega,
                  curvature_fn=MODELS[model][2], allow_decay=True)
    s = row["growth_per_time"] + 1j*row["frequency"]
    n = np.arange(-k,k+1)
    nu = s.imag+2*omega*n
    # Period average after dividing out exp(2*Re(s)*t). The spatial sum and
    # last face use the same second-order stencil as the outgoing pole.
    J = -h*np.sum(abs(u)**2*nu)
    next_u = u[-1]*outgoing_ratio(s,n,R,h,omega)
    flux = np.imag(np.conj(u[-1])*next_u)/h
    gains = -flux/J
    if abs(2*s.real-gains.sum())>1e-8:
        raise ValueError("Channel sum failed the discrete current balance")
    return [dict(model=model,omega=omega,sideband=int(n[j]),wave_frequency=nu[j],
                 open_channel=int(abs(nu[j])>1),spin_rate=2*s.real,
                 contribution=gains[j],current=flux[j],signed_core_spin=J)
            for j in range(len(n))]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",choices=MODELS)
    p.add_argument("output",type=Path)
    p.add_argument("omega",nargs="+",type=float)
    args=p.parse_args()
    with args.output.open("x",newline="") as f, threadpool_limits(limits=1):
        writer=None
        for w in args.omega:
            rows=currents(args.model,w)
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
                writer.writeheader()
            writer.writerows(rows);f.flush()
            print(w,[(r["sideband"],round(1e3*r["contribution"],4)) for r in rows if abs(r["contribution"])>1e-4],flush=True)
