"""Flat and small plane-wave controls for the electric-Weyl screen."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from wave_curvature import polar_curvature
class Wave:
    def __init__(self,h,A):
        self.h=h;self.A=A;self.n=2*int(30/h)+1;self.spec=[(self.n,h,np.zeros(3))]
    def state(self,j):return self
    def __getitem__(self,key):
        _,z,y,x=key;v=np.zeros(23)
        amp=self.A*np.cos(.4*(z-self.n//2)*self.h)
        v[0]=amp;v[3]=-amp;v[1]=amp/2
        return v
assert np.max(abs(np.array(polar_curvature(Wave(.5,0),0))[:,1:]))==0
errors=[]
for h in [1.,.5,.25]:
    o=np.array(polar_curvature(Wave(h,1e-6),0))
    truth=.5e-6*.4**2*np.cos(.4*o[:,0])
    error=max(np.linalg.norm(o[:,1]-truth)/np.linalg.norm(truth),
              np.linalg.norm(o[:,2]-truth/2)/np.linalg.norm(truth/2))
    errors.append(error)
    print(f'spacing {h:g}, relative plane-wave error {error:.7g}')
assert errors[0]/errors[1]>3.7 and errors[1]/errors[2]>3.7
