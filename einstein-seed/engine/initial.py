"""Initial data for the original two boosted, in-phase mono_a8 oscillons.
Cartesian coordinates use the flat-space launch convention. The momentum is
the conformal momentum density psi^6 Pi. K=0 and the free TT part vanishes.
The Hamiltonian and momentum constraints are solved on the initial slice.
"""
from pathlib import Path
import struct
import hashlib

import numpy as np
from scipy.fft import rfftn, irfftn, next_fast_len

HERE = Path(__file__).resolve().parent
SEED = HERE.parent.parent / 'seeds/mono_a8.bin'
SYM = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]


def grad(f, direction, h):
    axis = 2-direction
    def roll(n):
        return np.roll(f, n, axis=axis)
    return (roll(2)-8*roll(1)+8*roll(-1)-roll(-2))/(12*h)


def seed_fields(x, side):
    assert hashlib.sha256(SEED.read_bytes()).hexdigest() == '72c681f0c1a8cdc226aeb7c9dd40e675e92c4900cf8080ef430217d6a46db405'
    with SEED.open('rb') as f:
        count, dr, model, _, omega, _, _ = struct.unpack('<ididddd', f.read(48))
        profile, velocity = np.fromfile(f, '<f8').reshape(2, count)
    assert model == 1
    nodes = np.arange(count)*dr
    # The original C solver interpolates centered radial slopes for the boost.
    slope=np.gradient(profile,dr)
    xx,yy,zz=x if isinstance(x,tuple) else (x,x,x)
    z,y,x3 = np.meshgrid(zz,yy,xx, indexing='ij', sparse=True)
    field = np.zeros((len(zz),len(yy),len(xx)))
    phat = np.zeros_like(field)
    for sign in ([-1,1] if side=='pair' else [-1] if side=='left' else [1]):
        v = -sign*.22
        gamma = 1/np.sqrt(1-v*v)
        xp = gamma*(x3-sign*11)
        r = np.sqrt(xp*xp+(y-sign*5.5)**2+z*z)
        f, p = [np.interp(r, nodes, a) for a in (profile, velocity)]
        fr = np.interp(r,nodes,slope)
        tp = -v*xp
        c,s = np.cos(omega*tp),np.sin(omega*tp)
        u=np.clip((r-18)/4,0,1)
        taper=1-u*u*(3-2*u)
        field += taper*(f*c+p*s/omega)
        phat += taper*gamma*(p*c-omega*f*s-v*fr*c*xp/np.maximum(r,1e-20))
    return field,phat


class IsolatedPoisson:
    """Isolated convolution, including the finite-cell integral at zero.
    Hockney padding keeps periodic source images out of every requested cell.
    """
    def __init__(self,n,h):
        self.n=n
        self.m=next_fast_len(2*n)
        self.h=h
        self.sl=(slice(n),)*3
        q=np.arange(self.m)
        q=np.where(q<=self.m//2,q,q-self.m)*h
        z,y,x=np.meshgrid(q,q,q,indexing='ij',sparse=True)
        self.coords=(x,y,z)
        rsq=x*x+y*y+z*z
        self.inv=np.zeros_like(rsq)
        np.divide(1,np.sqrt(rsq),where=rsq>0,out=self.inv)
        green=-self.inv*h**3/(4*np.pi)
        green[0,0,0]=-2.38007736*h*h/(4*np.pi)
        self.kernel=rfftn(green,workers=4)
    def transform(self,a):
        return rfftn(a,s=(self.m,)*3,axes=(0,1,2),workers=4)
    def inverse(self,a):
        return irfftn(a,s=(self.m,)*3,axes=(0,1,2),workers=4)[self.sl].copy()
    def solve(self,a):
        return self.inverse(self.transform(a)*self.kernel)
    def longitudinal(self,source):
        spec=[self.transform(a) for a in source]
        modes=[np.zeros_like(spec[0]) for _ in range(3)]
        for i,j in SYM:
            kern=-(7*(i==j)*self.inv+self.coords[i]*self.coords[j]*self.inv**3)*self.h**3/(32*np.pi)
            if i==j:
                kern[0,0,0]=-(7+1/3)*2.38007736*self.h**2/(32*np.pi)
            fk=rfftn(kern,workers=4)
            modes[i]+=fk*spec[j]
            if i!=j:
                modes[j]+=fk*spec[i]
        return [self.inverse(v) for v in modes]


def initial(n,h,G,side):
    x=(np.arange(n)-n//2)*h
    phi,phat=seed_fields(x,side)
    state=np.zeros((23,n,n,n),dtype=np.float32)
    state[18]=phi
    if G==0:
        state[19]=phat
        return state,{'psi_max':1.,'iterations':0}
    deriv=[grad(phi,i,h) for i in range(3)]
    dsq=sum(f*f for f in deriv)
    V=phi*phi/(np.sqrt(1+phi*phi)+1)
    poisson=IsolatedPoisson(n,h)
    W=poisson.longitudinal([-8*np.pi*G*phat*f for f in deriv])
    # Nonperiodic fourth order interior, one-sided at the edge of the box.
    def derivative(f,i):
        a=grad(f,i,h)
        b=np.gradient(f,h,axis=2-i,edge_order=2)
        for k in (0,1,n-2,n-1):
            s=[slice(None)]*3;s[2-i]=k;a[tuple(s)]=b[tuple(s)]
        return a
    dW=[[derivative(w,j) for j in range(3)] for w in W]
    div=sum(dW[i][i] for i in range(3))
    A=[dW[i][j]+dW[j][i]-(2/3)*div*(i==j) for i,j in SYM]
    A2=sum((1 if i==j else 2)*a*a for (i,j),a in zip(SYM,A))
    psi=np.ones_like(phi)
    for it in range(100):
        source=-(A2+8*np.pi*G*phat**2)/(8*psi**7)-np.pi*G*psi*dsq-2*np.pi*G*psi**5*V
        new=1+poisson.solve(source)
        delta=np.max(np.abs(new-psi))
        if not np.isfinite(delta) or new.max()>4:
            raise ArithmeticError('Hamiltonian iteration left weak branch')
        psi=new
        if delta<2e-9:
            break
    else:
        raise ArithmeticError('Hamiltonian solve failed to converge')
    state[6:12]=[a/psi**6 for a in A]
    state[12]=np.log(psi)
    state[19]=phat/psi**6
    return state,{'psi_max':float(psi.max()),'iterations':it+1,'last_change':float(delta),
                  'ADM_mass_length':float(-source.sum()*h**3/(2*np.pi))}
