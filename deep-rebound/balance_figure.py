"""The refined width-72 spin rebound and its two independent surface integrals."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from score import HERE,read_trace,averaged,merger_score

TEAL='#006d69'; PLUM='#80476e'; GRAY='#65717b'; LIGHT='#dce2e4'; INK='#23313a'


def render(dest,root):
    p=plt.rcParams
    p.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
              'axes.spines.right':False,'axes.edgecolor':'#a8b3b6','axes.labelcolor':GRAY,
              'xtick.color':GRAY,'ytick.color':GRAY,'text.color':INK,'axes.titleweight':'bold'})
    fig,ax=plt.subplots(1,2,figsize=(11.3,4.45),gridspec_kw={'width_ratios':(1.12,1)})
    fig.subplots_adjust(left=.082,right=.974,bottom=.169,top=.745,wspace=.27)
    fig.text(.082,.921,'Following the angular momentum through two spheres',fontsize=18.5,weight='bold')
    fig.text(.083,.849,'Independent 19-point solver  •  width 72  •  reference damping profile  •  100-unit averages',color=GRAY)
    for name,label,col in [('iso_ref72','144³ grid',GRAY),('iso_ref72_fine','180³ grid',PLUM)]:
        d=read_trace(root/(name+'.csv'));s=merger_score(d);v=averaged(d)
        mask=v['t']>=1200
        ax[0].plot(v['t'][mask],v['L15'][mask],c=col,lw=2.3,label=label)
        ax[0].scatter([s['when_low'],s['when_high']],[s['trough'],s['peak']],s=20,c=col)
    lo,hi=s['time']
    ax[0].axvspan(lo,hi,color='#e6efec',zorder=0,label='Fine-grid balance interval')
    ax[0].set(xlabel='Simulation time',ylabel='Angular momentum inside radius 15',xlim=(1200,3470),ylim=(0,275))
    ax[0].set_title('The merged core regains spin',loc='left',fontsize=12)
    ax[0].legend(loc='lower right',fontsize=8.2,frameon=False)
    ts=v['t'];mid=(ts>lo)&(ts<hi);t=np.r_[lo,ts[mid],hi]
    for R,c in [(15,TEAL),(22,PLUM)]:
        l=np.interp(t,ts,v[f'L{R}']);flux=np.interp(t,ts,v[f'F{R}'])
        carried=-np.r_[0,np.cumsum(.5*(flux[1:]+flux[:-1])*np.diff(t))]
        ax[1].plot(t,l-l[0],c=c,lw=2.4,label=f'R = {R}, measured')
        ax[1].plot(t,carried,c=c,lw=1.6,ls='--',label=f'R = {R}, from waves')
    ax[1].set_title('A closer look at the fine-grid climb',loc='left',fontsize=12)
    ax[1].set(xlabel='Simulation time',ylabel='Angular momentum gained',xlim=(lo,hi))
    ax[1].legend(loc='upper left',fontsize=8,frameon=False)
    for a in ax:a.grid(axis='y',lw=.65,color=LIGHT)
    fig.savefig(dest,dpi=160,metadata={'Software':'Matplotlib'});plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);p.add_argument('--runs',type=Path,default=HERE/'runs')
    a=p.parse_args();render(a.output,a.runs)

