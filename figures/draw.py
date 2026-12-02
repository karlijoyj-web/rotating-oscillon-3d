"""Render the two study figures directly from the packaged samples and energy slices."""
import argparse
from pathlib import Path
import struct
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from measure import ROOT, BASE, FINE, GRAZE, HEAD, read, centered, shape

INK='#172b32'
TEAL='#007d79'
PLUM='#973f64'
GRAY='#4d6470'
PALE='#dbe5e6'
GOLD='#ffd062'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':INK,
                     'text.color':INK,'axes.edgecolor':PALE,'xtick.color':GRAY,'ytick.color':GRAY,
                     'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,
                     'savefig.dpi':180,'savefig.facecolor':'white'})

def frame(time):
    images=[]
    for t in range(time-5,time+6):
        with (ROOT/'slices'/f'sl_t{t:05d}.bin').open('rb') as stream:
            n,side,stored=struct.unpack('<idd',stream.read(20))
            if abs(stored-t)>1.e-6: raise ValueError(f'mislabelled slice at {t}')
            images.append(np.fromfile(stream,'<f4',2*n*n).reshape(2,n,n))
    return side/n,np.mean(images,axis=0,dtype=np.float64)

def turn_figure(out):
    fig=plt.figure(figsize=(10.2,5.0),layout='constrained')
    gs=fig.add_gridspec(2,4,height_ratios=[1.25,1.0],hspace=.14,wspace=.06)
    times=[1978,1985,1993,2001]
    frames=[frame(t) for t in times]
    cmap=LinearSegmentedColormap.from_list('energy',['#100f23','#361e47','#963d5e','#f69055','#ffe9a9'])
    d=read(GRAZE)
    angle=shape(d)[0]/2
    vmax=max(a[0].max() for dx,a in frames)
    for i,(t,(dx,images)) in enumerate(zip(times,frames)):
        ax=fig.add_subplot(gs[0,i])
        n=images.shape[-1]
        size=n*dx/2
        ax.imshow(images[0],origin='lower',extent=[-size,size,-size,size],cmap=cmap,vmin=0,vmax=vmax,interpolation='bilinear')
        ax.contour((np.arange(n)+.5)*dx-size,(np.arange(n)+.5)*dx-size,images[0],
                   levels=[.22*vmax,.60*vmax],colors='#fff4ce',alpha=.65,linewidths=.65)
        phi=np.interp(t,d['t'],angle)
        ends=np.array([-1,1])*4.3
        ax.plot(ends*np.cos(phi),ends*np.sin(phi),color='#8be8df',lw=1.4)
        ax.scatter(ends*np.cos(phi),ends*np.sin(phi),s=8,color='#8be8df',zorder=5)
        ax.set(xlim=(-7,7),ylim=(-7,7),xticks=[],yticks=[],title=f't = {t:,}')
    ax=fig.add_subplot(gs[1,:])
    for name,color,label in [(GRAZE,TEAL,'Grazing collision'),(HEAD,PLUM,'Head-on collision')]:
        d=read(name); t=d['t']
        x=d['Qxx']-d['Qyy'] if name==GRAZE else d['Qxx']-(d['Qyy']+d['Qzz'])/2
        use=(t>=680)&(t<=800)
        y=centered(x,10)[use]
        y=(y-y.mean())/np.max(abs(y-y.mean()))
        ax.plot(t[use],y,label=label,color=color,lw=2)
    ax.set(xlim=(680,800),ylim=(-1.15,1.15),yticks=[-1,0,1],xlabel='Simulation time',ylabel='Shape signal\n(scaled)')
    ax.grid(axis='y',color=PALE,lw=.7)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,1.29),ncol=2,fontsize=9)
    fig.savefig(out,metadata={'Software':'Matplotlib'})
    plt.close(fig)

def endurance_figure(out):
    fig,axes=plt.subplots(1,2,figsize=(10.2,3.2),layout='constrained')
    for n,color,ls,label in [(BASE,TEAL,'-','112³ reference'),(FINE,PLUM,'--','168³ fine'),('ver_a8_L72_144','#9b6d15',':','144³ wider box')]:
        d=read(n); t=d['t']; sel=t>=300; t=t[sel]
        phase=shape(d)[0][sel]
        angles=(phase-phase[0])/(4*np.pi)
        axes[0].plot(t,angles,ls=ls,lw=2.1,color=color,label=label)
        axes[0].scatter(t[-1],angles[-1],s=20,color=color,zorder=4)
        axes[1].plot(t,centered(d['Lz_core'],8)[sel],ls=ls,lw=2,color=color)
    for ax in axes:
        ax.set_xlabel('Simulation time')
        ax.grid(axis='y',color=PALE,lw=.75)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1000:g}k' if x else '0'))
    axes[0].set(ylabel='Full rotations since t = 300',ylim=(0,180))
    axes[0].legend(loc='upper left',fontsize=9)
    axes[1].axvspan(5000,6000,color='#e8bb63',alpha=.26,zorder=-2)
    axes[1].set(ylabel='Angular momentum inside r = 16',xlim=(0,10100),ylim=(50,420))
    axes[1].text(.61,.86,'Slow loss at\n5,000–6,000',transform=axes[1].transAxes,fontsize=9,color='#735210')
    fig.savefig(out,metadata={'Software':'Matplotlib'})
    plt.close(fig)

def outgoing_figure(out):
    fig,axes=plt.subplots(1,2,figsize=(10.2,3.15),layout='constrained')
    d=read('probe_a8_T10k')
    t=d['t']
    bins=np.arange(1500,9500,500)
    ax=axes[0]
    for col,name,color in [('PhiF_m2','Order 2',PLUM),('PhiF_m4','Order 4','#ac7212'),
                           ('PhiF_m6','Order 6',TEAL),('PhiF_tot','All orders',INK)]:
        vals=[d[col][(t>=b)&(t<=b+500)].mean() for b in bins]
        ax.plot(bins+250,vals,'o-',label=name,ms=3.0,lw=1.7,color=color)
    ax.axhline(0,color=GRAY,alpha=.6,lw=.8)
    ax.set(xlabel='Simulation time',ylabel='Outward angular momentum flux',
           title='What crosses the outer sphere')
    ax.legend(ncol=2,loc='upper right',fontsize=8)
    ax=axes[1]
    for run,label,color in [('probe_a10_T3500','Deeper launch',TEAL),
                            ('blind_b70_v15_T8k','Forecast launch',PLUM)]:
        d=read(run)
        t=d['t']
        vals=centered(d['Lz_near'],16)
        use=(t>=800)&(t<=3500)
        ax.plot(t[use],vals[use],color=color,lw=1.3,label=label)
    ax.axhline(120,ls=':',color=GRAY,lw=1.0,label='Forecast target')
    ax.set(xlabel='Simulation time',ylabel='Angular momentum inside r = 15',
           title='Two launches with different outcomes',ylim=(0,220))
    ax.set_title('Two launches with different outcomes',pad=19)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.005),ncol=3,fontsize=8,
              borderaxespad=0,handlelength=1.6,columnspacing=1.0)
    for ax in axes:
        ax.grid(axis='y',color=PALE,lw=.7)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1000:g}k'))
    fig.savefig(out,metadata={'Software':'Matplotlib'})
    plt.close(fig)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output_dir',type=Path)
    target=cli.parse_args().output_dir
    target.mkdir(exist_ok=True,parents=True)
    turn_figure(target/'the-turn-and-the-swing.png')
    endurance_figure(target/'endurance.png')
    outgoing_figure(target/'outgoing-spin.png')
