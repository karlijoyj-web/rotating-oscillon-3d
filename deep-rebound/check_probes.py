"""Manufactured angular-momentum and outgoing-mode signals for the independent diagnostics."""
import ctypes as ct
from pathlib import Path
import tempfile

import numpy as np
from diagnostics import Probes, RADII
from run import compile_library


def main():
    with tempfile.TemporaryDirectory() as td:
        binary = Path(td)/'probe.dylib'; compile_library(binary)
        probe = Probes(ct.CDLL(str(binary)),128,64)
        x1=(np.arange(128)+.5-64)*.5
        z,y,x=np.meshgrid(x1,x1,x1,indexing='ij',sparse=True)
        r=np.sqrt(x*x+y*y+z*z)
        phi=(x*x-y*y)+np.zeros_like(r)
        vel=2*x*y+np.zeros_like(r)
        dt=.1
        snap=probe.measure(phi+dt/2*vel,phi-dt/2*vel,dt)
        for j,R in enumerate(RADII):
            exact=8*4*np.pi*R**7/105
            er=abs(snap[f'L{R}']/exact-1)
            wx,wy=probe.cell[:,0],probe.cell[:,1]
            discrete=np.dot(probe.cell[:,2+j],8*wx**2*wy**2)
            assert abs(snap[f'L{R}']/discrete-1)<1e-12
            print(f'Polynomial angular momentum at R={R}: continuum error {er:.3%}, '
                  f'0.10% accuracy target {"PASS" if er<.001 else "MISS"}; discrete integral matched')
        omega=1.56;k=np.sqrt(omega**2-1)
        az=np.arctan2(y,x);sin2=(x*x+y*y)/r**2
        for m in (-2,2):
            field=sin2*np.cos(k*r+m*az)/r
            out=probe.measure(field,field,dt)
            for R in RADII:
                exact=np.pi*m*k*16/15
                flux,modal=out[f'F{R}'],out[f'F{R}_2']
                assert abs(flux/exact-1)<.02 and abs(modal/exact-1)<.02
                print(f'Outgoing m={m:+d} at R={R}: flux {flux:.6f}, exact {exact:.6f}')
            amp=lambda R: complex(out[f'P{R}_2r'],out[f'P{R}_2i'])
            ratio=amp(22)/amp(15)
            residual=np.angle(ratio*np.exp(-1j*np.sign(m)*k*7))
            assert abs(abs(ratio)/(15/22)-1)<.01 and abs(residual)<.015
            print(f'Far/near amplitude {abs(ratio):.6f}, phase residual {residual:.6f} rad')
    print('Both flux signs, both wave phases, the modal normalization and the discrete spin sums passed.')


if __name__=='__main__': main()

