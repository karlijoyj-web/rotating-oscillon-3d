"""Measure original scalar stress power on the report's unequal Hann windows."""
import csv
from pathlib import Path
import sys
import numpy as np

def band(t,plus,cross,start,end):
    use=(t>=start)&(t<=end);tt=t[use];v=np.column_stack([plus[use],cross[use]])
    n=len(tt);dt=np.median(np.diff(tt));taper=np.hanning(n)
    data=np.fft.rfft((v-v.mean(0))*taper[:,None],axis=0)
    w=2*np.pi*np.fft.rfftfreq(n,dt);keep=(w>=.05)&(w<=.60)
    p,c=data[keep].T
    I=abs(p)**2+abs(c)**2
    # The original stress report uses 2 Im[conj(plus) cross].
    V=2*(p.conj()*c).imag
    peak=np.argmax(I)
    # Parseval: two-sided mean square of the unnormalized DFT is sum |X|^2/N^2.
    # Divide by the mean square of the Hann taper; double positive frequencies.
    power=2*I.sum()/(n*(taper@taper))
    return len(tt),I.sum(),power,w[keep][peak],V[peak]/I[peak],V.sum()/I.sum()

def score(a):
    t=a['t'];center=t[np.argmax(a['Lmag'])]
    lo=max(1400,center-1000);hi=min(t[-1],max(lo+1000,center+400))
    early=band(t,a['Sp_z'],a['Sc_z'],400,1200)
    late=band(t,a['Sp_z'],a['Sc_z'],lo,hi)
    return [lo,hi,early[0],late[0],late[1]/early[1],late[2]/early[2],*late[3:]]

if __name__=='__main__':
    t=np.arange(0,5002,2.);plus=np.cos(.22*t);cross=np.sin(.22*t)
    e=band(t,plus,cross,400,1200);l=band(t,plus,cross,2000,3400)
    assert l[1]/e[1]>3 and abs(l[2]/e[2]-1)<1e-4
    folder=Path(__file__).parent/'source-traces'
    w=csv.writer(sys.stdout,lineterminator='\n')
    if sys.argv[1:]==['--figure']:
        w.writerow('run axis early_start early_end late_start late_end early_samples late_samples unnormalized_ratio mean_square_ratio peak_omega peak_VI band_VI early_mean_square late_mean_square'.split())
        for tag,axis,lo,hi in [('extended-G100','z',5030,6430),('wide-G100','z',3800,5200),('wide-noise2026-G100','x',2970,4370)]:
            a=np.genfromtxt(folder/(tag+'.csv'),names=True,delimiter=',');t=a['t']
            p,c=a['Sp_'+axis],a['Sc_'+axis];late=band(t,p,c,lo,hi)
            for early_end in ([1200] if axis=='x' else [1200,1400]):
                early=band(t,p,c,400,early_end)
                w.writerow([tag,axis,400,early_end,lo,hi,early[0],late[0],late[1]/early[1],late[2]/early[2],*late[3:],early[2],late[2]])
    else:
        w.writerow('run late_start late_end early_samples late_samples original_fft_sum_ratio mean_square_ratio peak_omega peak_VI band_VI'.split())
        for path in sorted(folder.glob('*.csv')):
            if path.stem=='inputs':continue
            w.writerow([path.stem,*score(np.genfromtxt(path,names=True,delimiter=','))])
