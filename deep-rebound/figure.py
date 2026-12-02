"""Make the figure from raw traces and the common 100-unit scoring rule."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from score import HERE, averaged, read_trace, merger_score

INK='#202831'; MUTED='#4e5d68'; TEAL='#04766e'; BLUE='#4b7096'
PLUM='#854372'; GOLD='#ab621b'; PALE='#dce2e4'
STYLE=[('Reference solver',INK,'--',2),('7-point · quadratic',TEAL,'-',2.35),
       ('7-point · reference sponge',BLUE,':',2.25),('19-point · quadratic',GOLD,'-',2.15),
       ('19-point · reference sponge',PLUM,'-.',2.1)]
PANELS=[('64',['standard','seven_ref64','iso64','iso_ref64'],'standard'),
        ('72',['wide','seven_ref72','iso72','iso_ref72'],'wide')]


def draw(out,root,reference):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.edgecolor':'#aab4b7','axes.labelcolor':MUTED,
                         'ytick.color':MUTED,'xtick.color':MUTED,'axes.titlecolor':INK,
                         'text.color':INK,'axes.titleweight':'bold','legend.frameon':False})
    fig=plt.figure(figsize=(12.2,8.0),facecolor='white')
    grid=fig.add_gridspec(2,2,left=.088,right=.976,top=.805,bottom=.087,hspace=.57,wspace=.23,
                          height_ratios=[1.22,1])
    fig.text(.088,.955,'Can a rotating oscillon regain angular momentum?',fontsize=21,weight='bold')
    fig.text(.089,.917,'Deep grazing collision and lone-core controls  •  field evolution through time 3,500',
             color=MUTED,fontsize=12)
    handles=[Line2D([],[],c=c,ls=ls,lw=lw,label=lab) for lab,c,ls,lw in STYLE]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.082,.891),ncol=5,
               borderaxespad=0,columnspacing=1.25,handlelength=2.45,fontsize=9.2)
    for j,(width,names,refid) in enumerate(PANELS):
        ax=fig.add_subplot(grid[0,j])
        paths=[reference/(refid+'.csv'),*[root/(name+'.csv') for name in names]]
        for path,(_,col,ls,lw) in zip(paths,STYLE):
            a=averaged(read_trace(path));mask=(a['t']>=1200)&(a['t']<=3450)
            ax.plot(a['t'][mask],a['L15'][mask],color=col,lw=lw,ls=ls)
        ax.axhline(0,c='#7d898b',lw=.9,zorder=0);ax.grid(axis='y',lw=.6,color=PALE)
        ax.set(title=f'Box width {width}   ·   grid spacing 0.5',xlim=(1200,3450),ylim=(-140,243),
               xlabel='Simulation time',xticks=[1200,1700,2200,2700,3200])
        ax.title.set_ha('left');ax.title.set_position((0,1))
        if j==0:ax.set_ylabel('Angular momentum inside radius 15')
    ax=fig.add_subplot(grid[1,0])
    ax.set_title('How closely do the waves account for the gain?',loc='left',pad=13,fontsize=12)
    ax.set_xlim(-.74,4);ax.set_ylim(-.52,2.55);ax.axis('off')
    labels=('7-point\nquadratic','7-point\nref. sponge','19-point\nquadratic','19-point\nref. sponge')
    for j,label in enumerate(labels):ax.text(j+.5,2.49,label,ha='center',va='top',fontsize=8.8,color=MUTED)
    for i,(width,names,_) in enumerate(PANELS):
        y=1.04-i*.71
        ax.text(-.09,y+.32,f'Width {width}',ha='right',va='center',fontsize=9.1)
        for j,name in enumerate(names):
            s=merger_score(read_trace(root/(name+'.csv')))['ledger']
            near,far=s['15'],s['22'];valid=min(near['gain'],far['gain'])>10
            shade=('#e3f2e9' if max(near['error_pct'],far['error_pct'])<5 else '#f7e9d9') if valid else '#edf0f2'
            ax.add_patch(Rectangle((j+.017,y),.966,.64,fc=shade,ec='white'))
            lab=(f"{near['error_pct']:.1f} / {far['error_pct']:.1f}" if valid else 'small gain')
            ax.text(j+.5,y+.32,lab,ha='center',va='center',fontsize=9.4,color=INK)
    ax.text(-.67,-.15,'Percentage error at radius 15 / radius 22. Green meets the 5% cut.\nGray marks a window with a gain below 10.',va='top',color=MUTED,fontsize=9)
    ax=fig.add_subplot(grid[1,1]);ax.set_title('One round core, released with a tiny twist',loc='left',fontsize=12,pad=13)
    for name,label,col,ls in [('single','Original seed',GOLD,'-'),('matched','Pulse-matched seed',TEAL,'-'),
                              ('matched_wide','Matched, wider box',PLUM,'--'),('round','Zero twist',MUTED,':')]:
        a=averaged(read_trace(root/(name+'.csv')));ax.plot(a['t'],a['L15'],label=label,c=col,ls=ls,lw=1.9)
    ax.axhline(80,c='#7b8186',lw=1.15,ls='--');ax.text(3430,82,'Preset target  +80',ha='right',va='bottom',fontsize=9,color=MUTED)
    ax.scatter([0],[20],s=23,c=INK,zorder=5,clip_on=False)
    ax.legend(loc='center left',bbox_to_anchor=(.02,.56),ncol=2,fontsize=8.3,handlelength=1.8,columnspacing=.9)
    ax.grid(axis='y',color=PALE,lw=.6);ax.set(xlim=(0,3500),ylim=(-8,93),yticks=[0,20,40,60,80],
                xlabel='Simulation time',ylabel='Angular momentum inside radius 15')
    fig.savefig(out,dpi=160,metadata={'Software':'Matplotlib'});plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path)
    p.add_argument('--runs',type=Path,default=HERE/'runs');p.add_argument('--reference',type=Path,default=HERE/'reference')
    a=p.parse_args();draw(a.output,a.runs,a.reference)

