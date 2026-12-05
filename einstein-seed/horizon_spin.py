"""Fit the outer marginal surface and integrate two azimuthal spin estimates."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

def spin_integrals(n,xyz,gr,gi,K,w,dA,nt,naz):
    up=np.einsum('pij,pj->pi',gi,gr)
    s=up/np.sqrt(np.sum(up*gr,axis=1))[:,None]
    angular=np.cross(np.array([0.,0.,1.]),xyz)
    tangent=angular-n*(np.sum(gr*angular,axis=1)/np.sum(gr*n,axis=1))[:,None]
    density=np.einsum('pi,pij,pj->p',s,K,tangent)
    clean=dA[:nt*naz].reshape(nt,naz)
    relative=np.r_[(clean.mean(axis=1,keepdims=True)/clean).ravel(),np.ones(6)]
    return float(w@(density*dA)/(8*np.pi)),float(w@(density*dA*relative)/(8*np.pi))

def audit(engine,snapshot,mode,gravity):
    sys.path.insert(0,str(engine.resolve()))
    from marginal import expand,radius,CubicGeometry
    from surfaces import directions,differential
    from constraints import check
    saved=np.load(snapshot);field=saved['state'];h=float(saved['h']);sc=saved['expansions']
    inner=sc[(sc[:,2]<0)&(sc[:,4]<0),0]
    guess=float(inner.max()+.1)
    rep=CubicGeometry(field,h) if mode=='cubic' else field
    n,w=directions(7,16)
    def objective(b):
        rad=radius(n,b)
        if rad.max()>(field.shape[-1]//2-3)*h:return np.full(len(rad),50.)
        return expand(rep,h,n,b)[0]*rad/2
    b=np.zeros(9);b[0]=np.log(guess)
    fit=least_squares(objective,b,diff_step=2e-4,xtol=1e-9,ftol=1e-9,max_nfev=60)
    # A controlled absolute Jacobian step resolves the tiny azimuthal modes.
    def jac(b):
        d=2e-5*np.eye(9)
        return np.column_stack([(objective(b+x)-objective(b-x))/4e-5 for x in d])
    fit=least_squares(objective,fit.x,jac=jac,xtol=1e-10,ftol=1e-10,max_nfev=60)
    b=fit.x
    nt,naz=24,64
    n,w=directions(nt,naz);r=radius(n,b);xyz=n*r[:,None]
    out,ingoing,dA=expand(rep,h,n,b)
    def level(x):
        d=np.linalg.norm(x,axis=1)
        return d-radius(x/d[:,None],b)
    delta=.0005
    gr=np.column_stack([(level(xyz+delta*a)-level(xyz-delta*a))/(2*delta) for a in np.eye(3)])
    u,g,gi,K,*_=differential(rep,xyz,h)
    area=float(w@dA)
    J,Ja=spin_integrals(n,xyz,gr,gi,K,w,dA,nt,naz)
    irr2=area/(16*np.pi)
    def aspin(j):return j/(irr2+j*j/(4*irr2))
    brackets={}
    for scale in [.90,.95,1.05,1.10]:
        scaled=b.copy();scaled[0]+=np.log(scale);of,ig,_=expand(rep,h,n,scaled)
        brackets[str(scale)]=[float(of.min()),float(of.max()),float(ig.max())]
    # Deterministic samples spanning the actual surface location.
    rng=np.random.default_rng(5);v=rng.normal(size=(800,3));v/=np.linalg.norm(v,axis=1)[:,None]
    xyz=v*radius(v,b)[:,None]*rng.uniform(.9,1.2,len(v))[:,None]
    shell=check(field,h,gravity,xyz)
    return dict(mode=mode,snapshot=snapshot.name,dx=h,rmin=float(r.min()),rmax=float(r.max()),
        area_radius=float(np.sqrt(area/(4*np.pi))),outward_min_max=[float(out.min()),float(out.max())],
        ingoing_max=float(ingoing.max()),cut_spin=J,area_preserving_spin=Ja,a_star=aspin(J),
        area_preserving_a_star=aspin(Ja),brackets=brackets,shell_constraint=shell,angular_modes=b.tolist())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('engine',type=Path);p.add_argument('snapshot',type=Path)
    p.add_argument('--mode',choices=['linear','cubic'],default='cubic')
    p.add_argument('--gravity',type=float,help='Defaults to G in the adjacent launch.json.')
    args=p.parse_args()
    gravity=args.gravity
    if gravity is None:
        gravity=json.loads(args.snapshot.with_name('launch.json').read_text())['G']
    print(json.dumps(audit(args.engine,args.snapshot,args.mode,gravity),indent=2))
