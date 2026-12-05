"""Known spinning Bowen-York data on round conformally flat spheres."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from surfaces import directions
from horizon_spin import spin_integrals
n,w=directions(24,64)
for r in [.7,1.5,3.]:
    psi=1+.4/r; gi=np.broadcast_to(np.eye(3)/psi**4,(len(w),3,3))
    dA=np.full(len(w),psi**4*r*r)
    for j in [-.002,0.,.004]:
        t=np.cross([0,0,j],n)
        K=3/(r**3*psi**2)*(t[:,:,None]*n[:,None,:]+n[:,:,None]*t[:,None,:])
        ans=spin_integrals(n,r*n,n,gi,K,w,dA,24,64)
        np.testing.assert_allclose(ans,[j,j],atol=1e-14,rtol=0)
print('Both azimuthal spin integrals matched the prescribed angular momentum on nine analytic spheres.')
