"""Measure core frequencies and spin in the archived 3D records and radial controls."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import detrend

REPO = Path(__file__).resolve().parents[2]


def rising_clock(t, center):
    ids = np.flatnonzero((center[:-1]<=0) & (center[1:]>0))
    z = t[ids] - center[ids]*np.diff(t)[ids]/np.diff(center)[ids]
    return 2*np.pi*(len(z)-1)/(z[-1]-z[0])


def energy_clock(t, column, lo, hi):
    # Energy density is even in phi. Isolate its second harmonic, then divide by two.
    dt = np.median(np.diff(t))
    if not np.allclose(np.diff(t), dt, atol=.001) or 2*hi >= np.pi/dt:
        raise ValueError("Carrier estimate requires uniformly sampled, unaliased data")
    taper = np.hanning(len(t))
    y = taper*detrend(column)
    fft_size = 8*2**int(np.ceil(np.log2(len(t))))
    f = np.pi*np.fft.rfftfreq(fft_size,dt)
    power = abs(np.fft.rfft(y,fft_size))**2
    ids = np.flatnonzero((f>lo)&(f<hi))
    peak = ids[np.argmax(power[ids])]
    def objective(omega):
        return -abs(np.dot(y, np.exp(-2j*omega*(t-t.mean()))))**2
    fitted = minimize_scalar(objective,bounds=(f[peak-1],f[peak+1]),method="bounded",
                             options={"xatol":1e-11})
    return fitted.x


def window(data, mid, width, model):
    m = abs(data['t']-mid)<=width/2
    x = data[m]
    t = x['t']
    spin = x["L15"] if "L15" in data.dtype.names else x["J15"]
    if np.min(spin) <= 0:
        raise ValueError("Signed spin crosses zero in a log-fit window")
    row = dict(time=mid,width=width,spin_rate=np.polyfit(t,np.log(spin),1)[0],
               mean_spin=np.mean(spin),center_omega=None,energy15_omega=None,
               energy22_omega=None,moment_omega=None)
    if "center" in data.dtype.names:
        row["center_omega"] = rising_clock(t,x["center"])
    lo,hi = (.46,.62) if model=="monodromy" else (.72,.94)
    for col, key in [("Qtrace","moment_omega"),("E15","energy15_omega"),("E22","energy22_omega")]:
        if col in data.dtype.names:
            row[key] = energy_clock(t,x[col],lo,hi)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--radial",type=Path,nargs="*",default=[])
    args=p.parse_args()
    mono = REPO/"isolated-spin/runs"
    phi = REPO/"flat-space-potentials/half-seed"
    runs=[("monodromy","3D",grid,mono/name) for grid,name in
          ((112,"m13_full.csv"),(144,"m13_n144.csv"),(192,"m13_n192.csv"),(256,"m13_n256.csv"))]
    runs += [("phi6","3D",n,phi/f"independent{n}-long.csv") for n in (180,192,240)]
    for path in args.radial:
        model = "phi6" if path.name.startswith("phi") else "monodromy"
        runs.append((model, "radial", Path(path.name.removesuffix(".gz")).stem, path))
    with args.output.open("x",newline="") as out:
        writer=None
        for model,kind,grid,f in runs:
            a=np.genfromtxt(f,delimiter=",",names=True)
            for width in (100,200):
                for mid in np.arange(125,np.max(a["t"])-width/2,25):
                    row=dict(model=model,kind=kind,grid=grid,**window(a,mid,width,model))
                    if writer is None:
                        writer=csv.DictWriter(out,fieldnames=list(row),lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)


if __name__=="__main__":
    main()
