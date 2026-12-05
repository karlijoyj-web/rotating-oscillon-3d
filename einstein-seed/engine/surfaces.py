"""Surface expansions and local scalar-energy flux in the evolved 3-metric.

Outgoing/ingoing normals n +/- s have expansions +/- D_i s^i + K_ss - K.
We test complete coordinate spheres at many radii. For the weak-field case a
strictly positive outward expansion throughout a concentric foliation is a
stronger diagnostic than failure to locate a spherical zero alone.
"""
import numpy as np
import os
from initial import SYM

def lapse(value):
    if os.environ.get("OSCILLON_LAPSE_FORM")=="direct":
        return 1+value
    return np.exp(value)

def sample(state,xyz,h,indices=None):
    if hasattr(state,'interp'):
        return state.interp(xyz,indices)
    n=state.shape[-1]
    grid=np.asarray(xyz)/h+n//2
    base=np.floor(grid).astype(int)
    frac=grid-base
    if np.min(base)<0 or np.max(base)>=n-1: raise ValueError('surface leaves grid')
    out=None
    for dz in range(2):
        for dy in range(2):
            for dx in range(2):
                x,y,z=(base+(dx,dy,dz)).T
                w=np.prod(np.where([dx,dy,dz],frac,1-frac),axis=1)
                arr=state if indices is None else state[indices]
                val=arr[:,z,y,x].T*w[:,None]
                if out is None: out=val
                else: out+=val
    return out

def sym(values):
    out=np.empty((len(values),3,3))
    for j,(a,b) in enumerate(SYM):
        out[:,a,b]=out[:,b,a]=values[:,j]
    return out

def physical(u):
    g=sym(u[:,:6])+np.eye(3)
    return g*np.exp(4*u[:,12,None,None])

def differential(state,xyz,h,delta=None,order=2):
    u=sample(state,xyz,h)
    g=physical(u)
    gi=np.linalg.inv(g)
    A=sym(u[:,6:12])*np.exp(4*u[:,12,None,None])
    extr=A+g*(u[:,13,None,None]/3)
    dg=[]
    dphi=[]
    step=h if delta is None else delta
    for axis in np.eye(3):
        qp=sample(state,xyz+step*axis,h);qm=sample(state,xyz-step*axis,h)
        Dg=(physical(qp)-physical(qm))/(2*step);Df=(qp[:,18]-qm[:,18])/(2*step)
        if order==4:
            qp=sample(state,xyz+2*step*axis,h);qm=sample(state,xyz-2*step*axis,h)
            Dg=(4*Dg-(physical(qp)-physical(qm))/(4*step))/3
            Df=(4*Df-(qp[:,18]-qm[:,18])/(4*step))/3
        dg.append(Dg);dphi.append(Df)
    dg=np.stack(dg,axis=1) # point, derivative, lower i, lower j
    lo=.5*(dg.transpose(0,2,1,3)+dg.transpose(0,2,3,1)-dg)
    Gamma=np.einsum('pkl,plij->pkij',gi,lo,optimize=True)
    return u,g,gi,extr,Gamma,np.stack(dphi,axis=1)

def directions(nt=12,naz=24):
    # Equal azimuth, Gaussian cos(theta); add axes for extremum checks.
    mu,w=np.polynomial.legendre.leggauss(nt)
    a=2*np.pi*np.arange(naz)/naz
    z,az=np.meshgrid(mu,a,indexing='ij')
    s=np.sqrt(1-z*z)
    dirs=np.stack((s*np.cos(az),s*np.sin(az),z),axis=-1).reshape(-1,3)
    weights=np.repeat(w,naz)*2*np.pi/naz
    # Additional directions at exactly 30 degrees for cap area use separate quadrature.
    return np.concatenate([dirs,np.eye(3),-np.eye(3)]),np.r_[weights,np.zeros(6)]

def spheres(state,h,center,radii,nt=10,naz=20):
    unit,_=directions(nt,naz)
    rad=np.repeat(radii,len(unit))
    n=np.tile(unit,(len(radii),1))
    xyz=np.array(center)+rad[:,None]*n
    u,g,gi,extr,Gamma,_=differential(state,xyz,h)
    up=np.einsum('pab,pb->pa',gi,n)
    norm=np.sqrt(np.sum(n*up,axis=1))
    s=up/norm[:,None]
    projector=gi-np.einsum('pi,pj->pij',s,s)
    hess=(np.eye(3)-np.einsum('pi,pj->pij',n,n))/rad[:,None,None]
    hess-=np.einsum('pkij,pk->pij',Gamma,n)
    div=np.einsum('pij,pij->p',projector,hess)/norm
    bend=np.einsum('pi,pij,pj->p',s,extr,s)-u[:,13]
    outgoing=(div+bend).reshape(len(radii),-1)
    ingoing=(-div+bend).reshape(len(radii),-1)
    return np.column_stack([radii, outgoing.min(1), outgoing.max(1),
                            ingoing.min(1), ingoing.max(1)])

def polar_flux(state,h,r=15):
    # Integrate the outward component of the Eulerian energy current
    # -Pi D^i(phi) with proper area and alpha dt. Also retain signed flux.
    edges=[-1,-np.cos(np.pi/6),np.cos(np.pi/6),1]
    vals=[]
    nodes,weight=np.polynomial.legendre.leggauss(8)
    for lo,hi in zip(edges,edges[1:]):
        mu=(hi-lo)*nodes/2+(hi+lo)/2
        az=2*np.pi*np.arange(32)/32
        z,a=np.meshgrid(mu,az,indexing='ij');s=np.sqrt(1-z*z)
        n=np.stack((s*np.cos(a),s*np.sin(a),z),axis=-1).reshape(-1,3)
        u,g,gi,_,_,df=differential(state,r*n,h)
        up=np.einsum('pij,pj->pi',gi,n)
        norm=np.sqrt(np.sum(up*n,axis=1))
        egrad=np.einsum('pi,pij,pj->p',df,gi,df)
        phi=u[:,18];rho=.5*(u[:,19]**2+egrad)+phi*phi/(np.sqrt(1+phi*phi)+1)
        flux=-lapse(u[:,17])*u[:,19]*np.sum(up*df,axis=1)/norm
        if u.shape[1]>=23:
            flux-=rho*np.sum(u[:,20:23]*n,axis=1)/norm
        area=r*r*np.sqrt(np.linalg.det(g))*norm*np.repeat(weight,32)*(hi-lo)/2*(2*np.pi/32)
        weighted=flux*area
        vals.append([float(weighted.sum()),float(np.maximum(weighted,0).sum())])
    return np.array(vals)

def slice_energy(state,h):
    k=state.shape[-1]//2
    u=state[:,k].astype(float)
    g=np.moveaxis(sym(np.moveaxis(u[:6],0,-1).reshape(-1,6)).reshape(*u.shape[1:],3,3),(-2,-1),(0,1))
    g+=np.eye(3)[:,:,None,None]
    gi=np.linalg.inv(np.moveaxis(g,(0,1),(-2,-1)))
    fy,fx=np.gradient(u[18],h)
    fz=(state[18,k+1]-state[18,k-1])/(2*h)
    grad=np.stack([fx,fy,fz],axis=-1)
    grad2=np.einsum('...i,...ij,...j->...',grad,gi,grad)*np.exp(-4*u[12])
    f=u[18]
    return .5*(u[19]**2+grad2)+f*f/(np.sqrt(1+f*f)+1)
