"""Approximate the z-directed Killing vector from the intrinsic horizon metric.

In angular coordinates (mu=cos(theta), azimuth) use a divergence-free vector
v=(-Z_phi,Z_mu)/sqrt(det q). Minimize the integrated squared Lie derivative
of the two-metric over real odd-degree, even-m spherical modes. The poles
fix Zmax-Zmin = area/(2*pi). The imposed half-turn and equatorial reflection
symmetries select the z axis. No extrinsic curvature enters the fit.
"""
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import lpmv

def angles(mu,phi):
    s=np.sqrt(1-mu*mu)
    return np.column_stack([s*np.cos(phi),s*np.sin(phi),mu])

def potentials(mu,phi,order):
    out=[mu]
    for l in range(3,order+1,2):
        out.append(lpmv(0,l,mu)-mu)
        for m in range(2,l,2):
            f=lpmv(m,l,mu)
            f/=float(np.sqrt(np.prod(np.arange(l-m+1,l+m+1,dtype=float))))
            out.extend([f*np.cos(m*phi),f*np.sin(m*phi)])
    return np.stack(out,axis=1)

def metric_fit(metric,order,nt=26,naz=56):
    nodes,weights=np.polynomial.legendre.leggauss(nt)
    mu=np.repeat(nodes,naz)
    phi=np.tile(2*np.pi*np.arange(naz)/naz,nt)
    w=np.repeat(weights*2*np.pi/naz,naz)
    step=2e-5
    q=metric(mu,phi)
    D=np.sqrt(np.linalg.det(q))
    area=w@D
    inv=np.linalg.inv(q)
    delta=[(step,0),(0,step)]
    dg=np.stack([(metric(mu+a,phi+b)-metric(mu-a,phi-b))/(2*step) for a,b in delta],axis=1)
    dlog=.5*np.einsum('pbc,pabc->pa',inv,dg)
    def f(i,j):
        return potentials(mu+step*i,phi+step*j,order)*(area/(4*np.pi))
    X=f(0,0);xm=f(-1,0);xp=f(1,0);yp=f(0,1);ym=f(0,-1)
    zu=(xp-xm)/(2*step);zv=(yp-ym)/(2*step)
    zuu=(xp+xm-2*X)/step**2;zvv=(yp+ym-2*X)/step**2
    zuv=(f(1,1)+f(-1,-1)-f(1,-1)-f(-1,1))/(4*step**2)
    vector=np.stack([-zv,zu],axis=1)/D[:,None,None]
    dy=np.stack([np.stack([-zuv,zuu],axis=1),np.stack([-zvv,zuv],axis=1)],axis=1)
    dv=dy/D[:,None,None,None]-dlog[:,:,None,None]*vector[:,None,:,:]
    e=np.einsum
    transport=e('pcm,pcab->pabm',vector,dg)
    deform=e('pac,pbcm->pabm',q,dv)
    lie=transport+deform+deform.transpose(0,2,1,3)
    L=np.linalg.cholesky(inv)
    whiten=e('pai,pabm,pbj->pijm',L,lie,L)*np.sqrt(w*D)[:,None,None,None]
    mat=whiten.reshape(-1,X.shape[1])
    coef=np.r_[1,np.linalg.lstsq(mat[:,1:],-mat[:,0],rcond=None)[0]]
    return mu,phi,w*D,vector@coef,coef,np.linalg.norm(mat[:,0])/np.sqrt(area),np.linalg.norm(mat@coef)/np.sqrt(area),float(np.min(zu@coef)/(area/(4*np.pi)))

def round_test():
    # Relabel latitude on an exactly round sphere. The known rotation follows
    # curves of constant true latitude U; it has both coordinate components.
    def metric(mu,phi):
        U=mu+.1*mu*(1-mu**2)*np.cos(2*phi)
        A=1+.1*(1-3*mu**2)*np.cos(2*phi)
        B=-.2*mu*(1-mu**2)*np.sin(2*phi)
        q=np.empty((len(U),2,2))
        q[:,0,0]=A*A/(1-U*U);q[:,0,1]=q[:,1,0]=A*B/(1-U*U)
        q[:,1,1]=1-U*U+B*B/(1-U*U)
        return q
    mu,phi,w,v,_,start,end,mon=metric_fit(metric,3)
    A=1+.1*(1-3*mu**2)*np.cos(2*phi)
    B=-.2*mu*(1-mu**2)*np.sin(2*phi)
    np.testing.assert_allclose(v[:,0],-B/A,atol=5e-5)
    np.testing.assert_allclose(v[:,1],1,atol=5e-5)
    assert end<.001*start and mon>0
    print(f'Reparameterized round sphere: strain {start:.6g} to {end:.6g}, max vector error {max(np.max(abs(v[:,0]+B/A)),np.max(abs(v[:,1]-1))):.4g}')

def measure(engine,snapshot,report,order,nt,naz):
    sys.path.insert(0,str(engine.resolve()))
    from marginal import CubicGeometry,radius
    from surfaces import physical,sym
    with np.load(snapshot) as z:
        geo=CubicGeometry(z['state'],float(z['h']))
    coeff=json.loads(report.read_text())['angular_modes']
    def surface(mu,phi):
        n=angles(mu,phi)
        return n*radius(n,coeff)[:,None]
    def point(mu,phi):
        h=1e-5;xyz=surface(mu,phi);u=geo.interp(xyz);g=physical(u)
        tu=(surface(mu+h,phi)-surface(mu-h,phi))/(2*h)
        tv=(surface(mu,phi+h)-surface(mu,phi-h))/(2*h)
        tang=np.stack([tu,tv],axis=1);q=np.einsum('pai,pij,pbj->pab',tang,g,tang)
        return q,tang,u,g
    mu,phi,dA,v,_,start,end,mon=metric_fit(lambda a,b:point(a,b)[0],order,nt,naz)
    _,T,u,g=point(mu,phi);normal=np.cross(T[:,1],T[:,0])
    sn=np.einsum('pij,pj->pi',np.linalg.inv(g),normal)
    sn/=np.sqrt((normal*sn).sum(1))[:,None]
    tangent=np.einsum('pa,pai->pi',v,T)
    K=np.exp(4*u[:,12,None,None])*sym(u[:,6:12])+g*u[:,13,None,None]/3
    J=float(dA@np.einsum('pi,pij,pj->p',sn,K,tangent)/(8*np.pi))
    irr2=dA.sum()/(16*np.pi)
    return [order,nt,naz,start,end,mon,dA.sum(),J,J/(irr2+J**2/(4*irr2))]
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--test',action='store_true')
    parser.add_argument('paths',nargs='*',type=Path);a=parser.parse_args()
    if a.test:round_test()
    elif len(a.paths)==3:
        writer=csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow('degree polar_nodes azimuth_nodes initial_strain fitted_strain min_normalized_Zmu area J a_star'.split())
        for l,nt,naz in [(3,22,48),(5,26,56),(7,32,72)]:
            writer.writerow(measure(*a.paths,l,nt,naz))
    else:parser.error('Use --test or pass engine, state.npz, fit.json')
