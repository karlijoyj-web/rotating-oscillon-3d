"""Independent sphere integrals and azimuthal Fourier fluxes."""
import ctypes as ct
from itertools import product

import numpy as np

DOUBLE = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
INT = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
RADII = (15, 22)
ORDERS = (2, 4, 6)


def cubic(u):
    weights, slopes = [], []
    for j in range(4):
        other = [i for i in range(4) if i != j]
        denom = np.prod([j-i for i in other])
        weights.append(np.prod([u-i for i in other], axis=0)/denom)
        slopes.append(sum((u-other[(k+1)%3])*(u-other[(k+2)%3]) for k in range(3))/denom)
    return np.array(weights), np.array(slopes)


class Probes:
    def __init__(self, lib, n, width, nt=40, np_=96):
        self.lib, self.n, self.dx = lib, n, width/n
        self.nt, self.np = nt, np_
        lib.interior.argtypes = [DOUBLE, DOUBLE, INT, DOUBLE, ct.c_int, ct.c_int,
                                 ct.c_double, ct.c_double, DOUBLE]
        lib.surfaces.argtypes = [DOUBLE, DOUBLE, INT, INT, DOUBLE, ct.c_int, DOUBLE]
        lib.interior.restype = lib.surfaces.restype = None
        dx = self.dx
        mu, self.gauss = np.polynomial.legendre.leggauss(nt)
        az = np.arange(np_) * (2*np.pi/np_)
        x, y, z = np.broadcast_arrays(np.sqrt(1-mu[:,None]**2)*np.cos(az),
                                       np.sqrt(1-mu[:,None]**2)*np.sin(az), mu[:,None])
        xyz = np.stack([x,y,z],axis=-1).reshape(-1,3)
        normals = np.tile(xyz,(2,1))
        pos = np.concatenate([r*xyz for r in RADII])
        lattice = pos/dx + n/2 - 0.5
        lo = np.floor(lattice).astype(int)-1
        assert lo.min() >= 0 and lo.max()+3 < n
        self.base = (lo[:,0]+n*lo[:,1]+n*n*lo[:,2]).astype(np.int32)
        basis = [cubic(lattice[:,i]-lo[:,i]) for i in range(3)]
        weights, offsets = [], []
        for k,j,i in product(range(4),repeat=3):
            (wx, sx),(wy, sy),(wz, sz) = basis
            fx,fy,fz = sx[i]*wy[j]*wz[k]/dx, wx[i]*sy[j]*wz[k]/dx, wx[i]*wy[j]*sz[k]/dx
            dr = normals[:,0]*fx+normals[:,1]*fy+normals[:,2]*fz
            dphi = pos[:,0]*fy-pos[:,1]*fx
            weights.append(np.stack((wx[i]*wy[j]*wz[k], dr, dphi),axis=-1))
            offsets.append(i+n*j+n*n*k)
        self.weights = np.ascontiguousarray(np.stack(weights,axis=1))
        self.offsets = np.array(offsets,dtype=np.int32)
        self.surface_values = np.empty((2,nt,np_,3))
        coord = (np.arange(n)+.5-n/2)*dx
        z,y,x = np.meshgrid(coord,coord,coord,indexing='ij',sparse=True)
        r2 = x*x+y*y+z*z
        self.index = np.flatnonzero(r2.ravel() < (22+dx)**2).astype(np.int32)
        iz,iy,ix = np.unravel_index(self.index,(n,n,n))
        px,py,pz = coord[ix],coord[iy],coord[iz]
        radius = np.sqrt(px*px+py*py+pz*pz)
        fractions = []
        for R in RADII:
            vol = np.where(radius <= R,1.,0.)
            boundary = abs(radius-R) <= np.sqrt(3)*dx/2
            bx,by,bz = px[boundary],py[boundary],pz[boundary]
            sub = (np.arange(4)+.5)/4-.5
            inside = np.zeros(len(bx))
            for u,v,w in product(sub*dx,repeat=3):
                inside += ((bx+u)**2+(by+v)**2+(bz+w)**2 <= R**2)
            vol[boundary] = inside/64
            fractions.append(vol*dx**3)
        self.cell = np.ascontiguousarray(np.column_stack([px,py,*fractions]))
        self.bulk = np.empty(7)

    def measure(self, a,b,dt):
        self.lib.interior(a,b,self.index,self.cell,len(self.index),self.n,self.dx,dt,self.bulk)
        self.lib.surfaces(a,b,self.base,self.offsets,self.weights,len(self.base),self.surface_values)
        ans = dict(zip(('L15','L22','E15','E22','Qcos','Qsin','Qtrace'),self.bulk))
        for i,R in enumerate(RADII):
            field, dr, daz = np.moveaxis(self.surface_values[i],-1,0)
            area = 2*np.pi*R**2*self.gauss
            harm = np.fft.rfft(field,axis=1)/self.np
            slopes = np.fft.rfft(dr,axis=1)/self.np
            ans[f'F{R}'] = area @ (dr*daz).mean(axis=1)
            for m in ORDERS:
                ans[f'F{R}_{m}'] = area @ (2*m*(slopes[:,m]*harm[:,m].conj()).imag)
                psi = .5*self.gauss @ harm[:,m]
                ans[f'P{R}_{m}r'],ans[f'P{R}_{m}i'] = psi.real,psi.imag
        return ans

