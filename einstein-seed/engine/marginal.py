"""Fit a closed marginal surface using smooth even angular modes.

F(x)=|x|-h(x/|x|). The radii are positive; h admits tilt in the orbital
plane, quadrupolar distortion and l=4 corrections. Fits use one angular
grid, and residuals / ingoing expansion are assessed on a separate denser grid.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates,spline_filter
from surfaces import differential,directions

class CubicGeometry:
    def __init__(self,state,h):
        self.h=h;self.n=state.shape[-1]
        self.coeff={k:spline_filter(state[k],order=3) for k in [*range(14),18]}
    def interp(self,xyz,indices=None):
        # The metric arrays are stored as [z,y,x], while directions are (x,y,z).
        c=xyz[:,::-1].T/self.h+self.n//2
        out=np.zeros((len(xyz),20))
        for k,f in self.coeff.items():
            out[:,k]=map_coordinates(f,c,order=3,prefilter=False,mode='nearest')
        return out

def modes(n):
    x,y,z=n.T;z2=z*z;c2=x*x-y*y;s2=2*x*y
    return np.column_stack([np.ones(len(n)),(3*z2-1)/2,c2,s2,
                            (35*z2*z2-30*z2+3)/8,c2*(7*z2-1),s2*(7*z2-1),
                            c2*c2-s2*s2,2*c2*s2])
def radius(n,b):return np.exp(modes(n)@b)

def expand(state,h,n,b):
    r=radius(n,b)
    xyz=r[:,None]*n
    def F(q):
        rr=np.linalg.norm(q,axis=1)
        return rr-radius(q/rr[:,None],b)
    eps=.0007*r[:,None]
    ax=np.eye(3);gr=np.empty_like(xyz);he=np.zeros((len(n),3,3))
    for a in range(3):
        plus=F(xyz+eps*ax[a]);minus=F(xyz-eps*ax[a])
        gr[:,a]=(plus-minus)/(2*eps[:,0])
        he[:,a,a]=(plus+minus)/eps[:,0]**2
        for j in range(a):
            he[:,a,j]=he[:,j,a]=(F(xyz+eps*(ax[a]+ax[j]))-F(xyz+eps*(ax[a]-ax[j]))
                                   -F(xyz+eps*(-ax[a]+ax[j]))+F(xyz-eps*(ax[a]+ax[j])))/(4*eps[:,0]**2)
    u,g,gi,extr,conn,_=differential(state,xyz,h,delta=.5*h,order=4) if isinstance(state,CubicGeometry) else differential(state,xyz,h)
    up=np.einsum('pij,pj->pi',gi,gr);norm=np.sqrt(np.sum(up*gr,axis=1));s=up/norm[:,None]
    proj=gi-np.einsum('pi,pj->pij',s,s)
    he-=np.einsum('pkij,pk->pij',conn,gr)
    div=np.einsum('pij,pij->p',proj,he)/norm
    bend=np.einsum('pi,pij,pj->p',s,extr,s)-u[:,13]
    # dA per solid angle using F_r=1 on the surface.
    area=r*r*np.sqrt(np.linalg.det(g))*norm
    return bend+div,bend-div,area

def fit(path,outer_guess,cubic=False):
    data=np.load(path);state=data['state'];h=float(data['dx'])
    assert max(abs(data['center']))<1e-8
    n,w=directions(8,20)
    b=np.zeros(9);b[0]=np.log(outer_guess)
    maxr=(state.shape[-1]//2-3)*h
    if cubic:state=CubicGeometry(state,h)
    def objective(q):
        r=radius(n,q)
        if r.max()>=maxr:
            return np.maximum(r/maxr-1,0)*100+1.
        return expand(state,h,n,q)[0]*r/2
    def jacobian(q):
        dq=3e-5*np.eye(len(q))
        return np.column_stack([(objective(q+d)-objective(q-d))/(6e-5) for d in dq])
    sol=least_squares(objective,b,jac=jacobian,bounds=([np.log(.15)]+[-.35]*8,[np.log(maxr-.02)]+[.35]*8),
                      ftol=1e-9,xtol=1e-9,max_nfev=65)
    n,w=directions(24,64);q=sol.x
    f,i,dA=expand(state,h,n,q);r=radius(n,q)
    # Probe closed scaled copies immediately inside and outside the fitted zero.
    bracket={}
    for factor in [.85,.90,.95,1.05,1.10,1.15]:
        qq=q.copy();qq[0]+=np.log(factor)
        if radius(n,qq).max()>=maxr:continue
        fo,fi,_=expand(state,h,n,qq)
        bracket[str(factor)]=[float(fo.min()),float(fo.max()),float(fi.max())]
    return {'snapshot':Path(path).name,'dx':h,'cubic':cubic,'coordinate_minmax':[float(r.min()),float(r.max())],
            'out_minmax':[float(f.min()),float(f.max())],'rms_out':float(np.sqrt(np.mean(f*f))),
            'ingoing_max':float(i.max()),'area':float(w@dA),'area_radius':float(np.sqrt(w@dA/(4*np.pi))),
            'modes':q.tolist(),'radial_brackets':bracket}
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('snapshot');cli.add_argument('guess',type=float)
    cli.add_argument('--cubic',action='store_true')
    a=cli.parse_args();print(json.dumps(fit(a.snapshot,a.guess,a.cubic),indent=2))
