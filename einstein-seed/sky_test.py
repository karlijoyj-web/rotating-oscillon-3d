"""Test outgoing/ingoing Weyl signs and convergence using rotated TT waves."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from initial import SYM
from sky_curvature import curvature, sky_grid
from sky_score import power,quadrupole


def test(axis,direction,h):
    axis=np.asarray(axis,dtype=float);axis/=np.linalg.norm(axis)
    theta=np.array([1.,0.,0.]);theta-=axis*(theta@axis);theta/=np.linalg.norm(theta)
    phi=np.cross(axis,theta)
    plus=np.outer(theta,theta)-np.outer(phi,phi)
    cross=np.outer(theta,phi)+np.outer(phi,theta)
    xyz=np.arange(28)[:,None]*axis[None,:]*.45
    amp=1e-6;k=.4
    def get(delta):
        angle=k*((xyz+h*delta)@axis)
        c,s=np.cos(angle)[:,None,None],np.sin(angle)[:,None,None]
        perturb=amp*(c*plus+s*cross)
        K=-.5*direction*amp*k*(s*plus-c*cross)
        state=np.zeros((len(xyz),23))
        for i,(j,l) in enumerate(SYM):
            state[:,i]=perturb[:,j,l]
            state[:,6+i]=K[:,j,l]
        return state
    _,electric,magnetic=curvature(get,h,0)
    def screen(tensor):
        return np.column_stack([.5*(theta@tensor@theta-phi@tensor@phi),theta@tensor@phi])
    E,B=screen(electric),screen(magnetic)
    expected=.5*amp*k*k*np.column_stack([np.cos(k*(xyz@axis)),np.sin(k*(xyz@axis))])
    magnetic_reference=direction*np.column_stack([expected[:,1],-expected[:,0]])
    reference=np.linalg.norm(expected)
    return np.linalg.norm(E-expected)/reference,np.linalg.norm(B-magnetic_reference)/reference


directions,theta,phi,w,order=sky_grid()
np.testing.assert_allclose(np.cross(theta,phi),directions,atol=1e-14)
for group in [4,8]:
    use=order==group
    np.testing.assert_allclose(w[use].sum(),4*np.pi)
    np.testing.assert_allclose(w[use]@(directions[use]**2),np.full(3,4*np.pi/3))
    mu=directions[use,2]
    phi=np.arctan2(directions[use,1],directions[use,0])
    harmon=np.sqrt(5/(64*np.pi))*(1+mu)**2*np.exp(2j*phi)
    t=np.arange(0,28,.25)
    signal=np.exp(-.220j*t)[:,None]*harmon
    pol=np.stack([signal.real,-signal.imag],axis=-1)
    mode=quadrupole(pol,w[use],group)
    np.testing.assert_allclose(mode[:,0,0]-1j*mode[:,0,1],np.exp(-.220j*t),atol=1e-12)
    np.testing.assert_allclose(mode[:,1,:],0,atol=1e-12)
    np.testing.assert_allclose(power(t,pol,w[use])[:2],power(t,mode,np.ones(2))[:2],rtol=1e-12)
for axis in [[0,0,1],[1,2,3],[-3,1,2]]:
    for direction in [1,-1]:
        errs=np.array([test(axis,direction,h) for h in (1,.5,.25)])
        assert np.min(errs[:-1]/errs[1:])>3.5 and errs[-1].max()<.005
        print(axis,direction,'finest relative E and B errors',*errs[-1])
