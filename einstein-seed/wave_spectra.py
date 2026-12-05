"""Measure the two frequencies reported for the source proxy in polar curvature.

For a locally outgoing wave E_TT is proportional to the second derivative of
strain. At a fixed frequency the Stokes ratio is unchanged, and relative
energy flux scales as (|E_plus|²+|E_cross|²)/omega². Read the radii and
times from each run. The output is directional and uses u=t-r.
"""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
from wave_score import read

FREQUENCIES = (.220, 1.282)

def line_fit(t, field):
    weights = np.hanning(len(t))
    x = t - t.mean()
    design = np.column_stack([np.ones(len(t)), x / np.ptp(t)] +
                             [f(w*x) for w in FREQUENCIES for f in (np.cos,np.sin)])
    basis = design * np.sqrt(weights[:,None])
    signal = field * np.sqrt(weights[:,None])
    coef = np.linalg.lstsq(basis,signal,rcond=None)[0]
    residual = np.sum((signal-basis@coef)**2)
    energy = np.sum(weights[:,None]*(field-np.average(field,axis=0,weights=weights))**2)
    for i,frequency in enumerate(FREQUENCIES):
        j=2+2*i
        plus,cross = coef[j] - 1j*coef[j+1]
        intensity = abs(plus)**2+abs(cross)**2
        reduced=np.delete(basis,[j,j+1],axis=1)
        other=np.linalg.lstsq(reduced,signal,rcond=None)[0]
        partial=(np.sum((signal-reduced@other)**2)-residual)/energy if energy else 0
        yield frequency, intensity/frequency**2, 2*(plus.conjugate()*cross).imag/intensity if intensity else 0, partial

def band(t,field):
    dt=t[1]-t[0]
    x=field-field.mean(axis=0)
    taper=np.hanning(len(x))
    h=np.fft.rfft(taper[:,None]*x,axis=0)*np.sqrt(2/(len(x)*(taper@taper)))
    omega=2*np.pi*np.fft.rfftfreq(len(x),dt)
    use=(omega>=.12)&(omega<=2.5);slow=(omega>=.05)&(omega<=.60)
    energy=np.zeros_like(omega)
    energy[1:]=(abs(h[1:,0])**2+abs(h[1:,1])**2)/omega[1:]**2
    return energy[use].sum(),omega[use][np.argmax(energy[use])],energy[slow].sum()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    args=parser.parse_args()
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('run r u0 u1 omega cycles energy_proxy relative_line_energy VI line_fraction band_energy relative_band_energy band_peak_omega slow_band_energy relative_slow_band_energy'.split())
    for path in sorted(args.root.iterdir()):
        if not (path/'waves.csv').is_file():continue
        for r,a in read(path).items():
            for duration in (16,28,48):
                ref={}
                for i in range(5):
                    start=i*duration
                    u=np.arange(start,start+duration,.25)
                    if u[0]+r<a['t'][0] or u[-1]+r>a['t'][-1]:break
                    field=np.column_stack([r*np.interp(u+r,a['t'],a[k]) for k in ('electric_plus','electric_cross')])
                    if not np.isfinite(field).all():break
                    total,peak,slow=band(u,field)
                    for w,power,vi,part in line_fit(u,field):
                        if i==0:ref[w]=power;ref['band']=total;ref['slow']=slow
                        writer.writerow([path.name,r,start,start+duration,w,w*duration/(2*np.pi),power,
                                         power/ref[w] if ref[w] else None,vi,part,total,total/ref['band'] if ref['band'] else None,
                                         peak,slow,slow/ref['slow'] if ref['slow'] else None])
if __name__=='__main__':
    main()
