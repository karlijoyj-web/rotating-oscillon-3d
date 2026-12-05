"""Measure spin ratios at a common age and check the two angular flux budgets."""
from pathlib import Path
import csv,sys
import numpy as np
here=Path(__file__).parent
def score(path):
    a=np.genfromtxt(path,names=True,delimiter=',')
    t=a['t']
    assert t[0]==0 and np.all(np.diff(t)>0) and t[-1]>1190
    name='L15' if 'L15' in a.dtype.names else 'Lz15'
    v=a[name];assert np.isfinite(v).all() and v[0]>0
    take=np.flatnonzero(t<=1200);peak=take[np.argmax(v[take])]
    end=int(np.argmax(v));s=np.argmin(abs(t-600))
    budget=[]
    for r in [15,22]:
        if 'long' in path.name and 'F15' in a.dtype.names:
            change=a[f'L{r}'][peak]-a[f'L{r}'][0]
            flux=np.trapezoid(a[f'F{r}'][:peak+1],t[:peak+1])
            budget.append((change+flux)/abs(change))
        else:budget.append(None)
    return [path.name,t[-1],v[0],t[s],v[s]/v[0],t[peak],v[peak]/v[0],t[end],v[end]/v[0],*budget]
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['trace','end','initial','t600','ratio600','tpeak1200','ratio1200','global_tpeak','global_ratio','error15','error22'])
    paths=[here.parent/'reference/d3_3d_phi6_half.csv',here.parent/'runs/phi6-half.csv']
    paths+=sorted(here.glob('reference*.csv'))+sorted(here.glob('independent*.csv'))
    for p in paths:w.writerow(score(p))
