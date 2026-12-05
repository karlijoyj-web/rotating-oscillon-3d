"""Compare finite-radius polar curvature with two outgoing-time conventions."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from wave_score import read,norm
from wave_spectra import band,line_fit

def sample(a,r,u,shift):
    t=u+r+shift
    if t[0]<a['t'][0] or t[-1]>a['t'][-1]:return None
    x=np.column_stack([r*np.interp(t,a['t'],a[k]) for k in ('electric_plus','electric_cross')])
    return x if np.isfinite(x).all() else None

def main():
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('run delay u_start u_end inner_r outer_r correlation relative_difference rms_ratio line0220_outer_VI line0220_fraction within_flat_roundtrip relative_line_energy relative_slow_band_energy'.split())
    for folder in sorted(Path(sys.argv[1]).iterdir()):
        if not (folder/'waves.csv').is_file():continue
        a=read(folder)
        if len(a)<5:continue
        launch=json.loads((folder/'launch.json').read_text())
        M=launch['initial']['ADM_mass_length'];edge=launch['n']//2*launch['dx']
        for method in ['flat','monopole']:
            reference={}
            for u0,u1 in [(0,16),(0,28),(16,32),(28,56),(32,48),(48,64)]:
                u=np.arange(u0,u1,.25)
                y={}
                for r,trace in a.items():
                    # Anchor retarded time at r=24 for both comparisons.
                    shift=0 if method=='flat' else 2*M*np.log((r-2*M)/(24-2*M))
                    y[r]=sample(trace,r,u,shift)
                for r1,r2 in zip(sorted(y)[:-1],sorted(y)[1:]):
                    if r1<23 or y[r1] is None or y[r2] is None:continue
                    v=y[r1]-y[r1].mean(0);w=y[r2]-y[r2].mean(0)
                    if norm(v)*norm(w)==0:continue
                    _,line,vi,fraction=next(line_fit(u,y[r2]))
                    _,_,slow=band(u,y[r2])
                    key=(r2,u1-u0)
                    if u0==0:
                        reference[key]=(line,slow)
                    base_line,base_slow=reference[key]
                    writer.writerow([folder.name,method,u0,u1,r1,r2,np.mean(v*w)/(norm(v)*norm(w)),
                                     norm(v-w)/norm(v),norm(w)/norm(v),vi,fraction,int(u1<2*(edge-r2)),
                                     line/base_line if base_line else None,slow/base_slow if base_slow else None])
if __name__=='__main__':main()
