"""Compare outgoing and incoming transverse curvature on whole finite-radius spheres."""
import csv
import json
from pathlib import Path
import sys
import numpy as np


def read(folder):
    with np.load(folder/'sky.npz') as f:
        data = {k:f[k] for k in f.files}
    data['launch'] = json.loads((folder/'launch.json').read_text())
    return data


def components(fields, radius):
    E, C, B, D, area = np.moveaxis(fields,-1,0)
    scale = radius*np.sqrt(area)/2
    outgoing = np.stack([scale*(E-D),scale*(C+B)],axis=-1)
    incoming = np.stack([scale*(E+D),scale*(C-B)],axis=-1)
    return outgoing, incoming


def quadrupole(values, weights, order):
    """Project plus minus i cross on the two normalized spin-weight -2 harmonics."""
    mu = np.repeat(np.polynomial.legendre.leggauss(order)[0], 2*order)
    phi = np.tile(np.arange(2*order)*np.pi/order,order)
    coef = np.sqrt(5/(64*np.pi))
    modes = np.column_stack([coef*(1+mu)**2*np.exp(2j*phi),coef*(1-mu)**2*np.exp(-2j*phi)])
    np.testing.assert_allclose(modes.conj().T@(weights[:,None]*modes),np.eye(2),atol=1e-12)
    projected = (values[:,:,0]-1j*values[:,:,1])@(weights[:,None]*modes.conj())
    return np.stack([projected.real,-projected.imag],axis=-1)


def power(t, values, weights):
    taper = np.hanning(len(t))
    centered = values-values.mean(axis=0)
    fft = np.fft.rfft(centered*taper[:,None,None],axis=0)
    omega = 2*np.pi*np.fft.rfftfreq(len(t),t[1]-t[0])
    slow = (omega>=.05)&(omega<=.60)
    spectrum = 2*np.sum(abs(fft[slow])**2,axis=2)/(len(t)*(taper@taper)*omega[slow,None]**2)
    band_energy = spectrum.sum(axis=0)@weights
    x = t-t.mean()
    design = np.column_stack([np.ones(len(t)),x/np.ptp(t)]+
                             [f(w*x) for w in (.220,1.282) for f in (np.cos,np.sin)])
    coeff = np.linalg.lstsq(design*np.sqrt(taper[:,None]),
                            values.reshape(len(t),-1)*np.sqrt(taper[:,None]),rcond=None)[0]
    plus, cross = (coeff[2]-1j*coeff[3]).reshape(-1,2).T
    intensity = (abs(plus)**2+abs(cross)**2)@weights
    stokes_v = (2*(plus.conj()*cross).imag)@weights
    return band_energy,intensity/.220**2,stokes_v/intensity if intensity else 0.


def score(name, data, writer, control=None):
    times, radii, order, weights = (data[k] for k in ('t','r','order','weights'))
    cfg = data['launch']
    mass = cfg['initial']['ADM_mass_length']
    edge = cfg['n']//2*cfg['dx']
    if control is not None:
        for k in ('t','r','order','weights'):
            np.testing.assert_array_equal(data[k],control[k])
    for j,r in enumerate(radii):
        outgoing,incoming = components(data['fields'][:,j],r)
        if control is not None:
            zero_out,zero_in = components(control['fields'][:,j],r)
            outgoing-=zero_out;incoming-=zero_in
        delay=2*mass*np.log((r-2*mass)/(24-2*mass))
        def retime(signal,t):
            coordinate=(t+r+delay-times[0])/(times[1]-times[0])
            i=np.floor(coordinate).astype(int)
            assert i.min()>=0 and i.max()+1<len(times)
            mix=(coordinate-i)[:,None,None]
            return (1-mix)*signal[i]+mix*signal[i+1]
        early={}
        for start in (0,28):
            t=np.arange(start,start+28,.25)
            up,down=retime(outgoing,t),retime(incoming,t)
            causal=int(start+28<2*(edge-r))
            for quad in (0,4,8):
                use=order==quad
                w=weights[use] if quad else np.ones(1)
                pairs=[('sphere' if quad else 'axis',up[:,use],down[:,use],w)]
                if quad:
                    pairs.append(('l2_m2',quadrupole(up[:,use],w,quad),quadrupole(down[:,use],w,quad),np.ones(2)))
                    mu=np.repeat(np.polynomial.legendre.leggauss(quad)[0],2*quad)
                    for hemisphere,subset in [('north',mu>0),('south',mu<0)]:
                        pairs.append((hemisphere,up[:,use][:,subset],down[:,use][:,subset],w[subset]))
                for kind,o,i,measure in pairs:
                    slow,line,vi=power(t,o,measure)
                    inside,_,_=power(t,i,measure)
                    key=quad,kind
                    if start==0:early[key]=slow,line
                    begin_slow,begin_line=early[key]
                    writer.writerow([name,r,start,start+28,quad,kind,causal,slow,line,vi if kind!='l2_m2' else None,
                                     inside/slow if slow else None,slow/begin_slow if begin_slow else None,
                                     line/begin_line if begin_line else None])


def main():
    root=Path(sys.argv[1])
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('run r u0 u1 gauss_order screen within_flat_roundtrip slow_outgoing line0220_outgoing line0220_VI incoming_over_outgoing late_over_early_slow late_over_early_line'.split())
    cases={p.parent.name:read(p.parent) for p in sorted(root.glob('sky-*/sky.npz'))}
    for name,data in cases.items():
        score(name,data,writer)
    if 'sky-strong' in cases and 'sky-null' in cases:
        score('strong_minus_spherical',cases['sky-strong'],writer,cases['sky-null'])


if __name__=='__main__':
    main()
