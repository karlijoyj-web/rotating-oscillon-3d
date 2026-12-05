"""Compare finite-radius curvature on the same outgoing-time interval.

The Stokes ratio is integrated over positive angular frequencies 0.5-2.5.
It concerns the sampled, projected electric Weyl tensor along one pole.
"""
import csv,json,sys
from pathlib import Path
import numpy as np

def read(path):
    a=np.genfromtxt(path/'waves.csv',names=True,delimiter=',')
    return {r:a[a['r']==r] for r in np.unique(a['r'])}
def curves(data,radii,u):
    out=[]
    for r in radii:
        a=data[r]
        if min(u)+r<a['t'][0] or max(u)+r>a['t'][-1]:return []
        v=np.column_stack([r*np.interp(u+r,a['t'],a[key]) for key in ('electric_plus','electric_cross')])
        if not np.isfinite(v).all():return []
        out.append(v)
    return out
def norm(z):return np.sqrt(np.mean(z*z))
def polarization(v,step):
    x=v-v.mean(axis=0);spec=np.fft.rfft(x*np.hanning(len(x))[:,None],axis=0)
    w=2*np.pi*np.fft.rfftfreq(len(v),step);use=(w>=.5)&(w<=2.5);p,c=spec[use].T
    I=np.sum(abs(p)**2+abs(c)**2)
    return float(2*np.sum((p.conj()*c).imag)/I) if I>0 else 0
def main():
    step=.25
    rows=[]
    for path in sorted(Path('.').iterdir()):
        if not (path/'waves.csv').is_file():continue
        a=read(path)
        for start,end in [(0,10),(4,14),(10,20),(15,25),(8,28),(28,48)]:
            u=np.arange(start,end+1e-6,step)
            near=sorted(a)[:3]
            c=curves(a,near,u)
            if len(c)!=3:continue
            x,y=c[-2:];xn=x-x.mean(0);yn=y-y.mean(0)
            if norm(xn)*norm(yn)==0:continue
            rows.append([path.name,start,end,*near,norm(xn),norm(yn),
                np.mean(xn*yn)/(norm(xn)*norm(yn)),norm(xn-yn)/norm(xn),polarization(y,step)])
    w=csv.writer(sys.stdout,lineterminator='\n');w.writerow(['run','u_start','u_end','r1','r2','r3','r2_rms','r3_rms','correlation','relative_difference','band_VI_at_r3'])
    w.writerows(rows)
if __name__=='__main__':main()
