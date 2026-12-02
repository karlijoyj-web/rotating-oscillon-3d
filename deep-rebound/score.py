"""Score the two-sphere and isolated-core tests from the recorded samples."""
import argparse
import json
from pathlib import Path
import numpy as np

from suite import CASES, HERE


def read_trace(path):
    raw=np.genfromtxt(path,delimiter=',',names=True)
    if not np.isfinite(raw.view('<f8')).all():
        raise ValueError(f'Nonfinite data in {path}')
    if 'L15' in raw.dtype.names:
        data={k:raw[k][1:] for k in raw.dtype.names}
    else:
        data={'t':raw['t'][1:]}
        for r,word,letter in [(15,'near','N'),(22,'far','F')]:
            for col,src in [(f'L{r}',f'Lz_{word}'),(f'E{r}',f'E_{word}'),(f'F{r}',f'Phi{letter}_tot')]:
                data[col]=raw[src][1:]
            for m in (2,4,6):
                data[f'F{r}_{m}']=raw[f'Phi{letter}_m{m}'][1:]
                for suffix,label in [('r','re'),('i','im')]:
                    data[f'P{r}_{m}{suffix}']=raw[f'Psi{letter}{m}_{label}'][1:]
    # Drop only the incomplete centered averages at either endpoint.
    return data


def averaged(d, halfspan=50):
    dt=np.median(np.diff(d['t']))
    assert np.max(abs(np.diff(d['t'])-dt))<1e-6
    h=round(halfspan/dt)
    kernel=np.ones(2*h+1)/(2*h+1)
    out={'t':d['t'][h:-h]}
    for k,v in d.items():
        if k[0] in 'LFE':
            out[k]=np.convolve(v,kernel,mode='valid')
    return out


def mean_over(t,y,a,b):
    within=(t>a)&(t<b)
    times=np.r_[a,t[within],b]
    values=np.r_[np.interp(a,t,y),y[within],np.interp(b,t,y)]
    return np.trapezoid(values,times)/(b-a)


def ledger(avg,a,b):
    t=avg['t'];result={}
    for r in (15,22):
        l=avg[f'L{r}']
        gain=np.interp(b,t,l)-np.interp(a,t,l)
        flux=mean_over(t,avg[f'F{r}'],a,b)
        influx=-(b-a)*flux
        err=100*abs(gain-influx)/abs(gain) if abs(gain)>1e-8 else None
        modes={str(m):mean_over(t,avg[f'F{r}_{m}'],a,b) for m in (2,4,6)}
        result[str(r)]=dict(gain=gain,incoming=influx,mean_outward=flux,error_pct=err,
                            modes=modes,remainder=flux-sum(modes.values()))
    return result


def crossing(t,y,start,value):
    rows=np.flatnonzero((np.arange(len(t)-1)>=start)&(y[:-1]<value)&(y[1:]>=value))
    if len(rows)==0: return None
    i=rows[0];return float(t[i]+(t[i+1]-t[i])*(value-y[i])/(y[i+1]-y[i]))


def wave(d,a,b):
    take=(d['t']>=a)&(d['t']<=b); t=d['t'][take]
    dt=np.median(np.diff(t)); tap=np.hanning(len(t))
    ndft=1<<max(16,(len(t)-1).bit_length())
    freq=2*np.pi*np.fft.fftfreq(ndft,dt)
    # The +2 azimuthal coefficient has positive temporal frequency for a physical
    # counter-rotating m=-2 wave. Its complex conjugate has outward phase +k ΔR.
    def spectrum(r):
        z=d[f'P{r}_2r'][take]+1j*d[f'P{r}_2i'][take]
        return np.fft.fft((z-z.mean())*tap,ndft)
    spec=spectrum(15); other=spectrum(22)
    band=(freq>=1.49)&(freq<=1.63)
    idx=np.flatnonzero(band)[np.argmax(abs(spec[band]))]
    w=freq[idx]
    ratio=np.conj(other[idx]/spec[idx]); k=np.sqrt(w*w-1)
    residual=np.angle(ratio*np.exp(-1j*k*7))
    coturn=max(abs(spec[(freq<=-1.49)&(freq>=-1.63)]))
    return dict(omega=w,ratio=abs(ratio),phase_residual=residual,
                counter_to_co=abs(spec[idx])/max(coturn,1e-100),
                phase_pass=bool(abs(residual)<=.1),amplitude_pass=bool(abs(abs(ratio)/(15/22)-1)<=.10))


def merger_score(d):
    av=averaged(d);t=av['t'];l=av['L15']
    rows=np.flatnonzero(t>=1200);i=rows[np.argmin(l[rows])];j=i+np.argmax(l[i:])
    possible=np.maximum.accumulate(l[rows][::-1])[::-1]-l[rows]
    u=rows[np.argmax(possible)];v=u+np.argmax(l[u:])
    factor=float(l[j]/l[i]) if l[i]>0 else None
    a=crossing(t,l,i,50);b=crossing(t,l,i,100);matched=a is not None and b is not None and b>a
    if not matched:
        length=round(250/np.median(np.diff(t)))
        cand=rows[rows+length<len(t)]
        ix=cand[np.argmax(l[cand+length]-l[cand])];a,b=t[ix],t[ix+length]
    led=ledger(av,a,b);fixed=ledger(av,1750,2000)
    waves=wave(d,a,b)
    for shell in led.values():
        modes=shell['modes']
        shell['largest_negative']=min(modes,key=modes.get) if min(modes.values())<0 else None
    return dict(trough=l[i],peak=l[j],when_low=t[i],when_high=t[j],gain=l[j]-l[i],factor=factor,
                largest_rise=dict(low=l[u],high=l[v],time=[t[u],t[v]],gain=l[v]-l[u]),
                passes_fourfold=bool(factor is not None and factor>=4),
                comparison='50 to 100' if matched else 'strongest 250-unit rise',
                time=[a,b],ledger=led,fixed_1750_2000=fixed,wave=waves,
                two_shell_pass=all(s['gain']>10 and s['mean_outward']<0 and s['error_pct']<5 for s in led.values()))


def isolated_score(d):
    av=averaged(d);t=av['t'];l=av['L15']; sel=t>=200
    j=np.flatnonzero(sel)[np.argmax(l[sel])]
    # Show net late behavior from t=200 even for preparations without a climb.
    end=t[-1];late=ledger(av,200,end)
    passed=False;rise=None
    if l[j]>=80:
        i=np.argmin(l[:j+1]);rise=ledger(av,t[i],t[j])
        passed=all(s['mean_outward']<0 for s in rise.values())
    early=(d['t']>=200)&(d['t']<=600)
    z=d['center'][early];s=np.abs(np.fft.rfft((z-z.mean())*np.hanning(len(z)),65536))
    omega=2*np.pi*np.fft.rfftfreq(65536,np.median(np.diff(d['t'])))
    band=(omega>.48)&(omega<.7)
    return dict(minimum=l[sel].min(),maximum=l[j],time_max=t[j],final=l[-1],max_abs_raw=max(abs(d['L15'])),
                E_initial_sample=d['E15'][0],E_last100=av['E15'][-1],omega_200_600=omega[np.flatnonzero(band)[np.argmax(s[band])]],
                last_centered_time=end,late_ledger=late,rise_ledger=rise,passes_lone_gain=bool(passed))


def compute(root, refs):
    out={'collisions':{},'isolated':{},'reference':{}}
    for cases in CASES.values():
        for name,kind,*_ in cases:
            d=read_trace(root/(name+'.csv'))
            if kind=='merger':out['collisions'][name]=merger_score(d)
            else:out['isolated'][name]=isolated_score(d)
    for p in sorted(refs.glob('*.csv')):
        out['reference'][p.stem]=merger_score(read_trace(p))
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--runs',type=Path,default=HERE/'runs')
    cli.add_argument('--reference',type=Path,default=HERE/'reference')
    cli.add_argument('--out',type=Path)
    opt=cli.parse_args()
    msg=json.dumps(compute(opt.runs,opt.reference),indent=2,allow_nan=False)+'\n'
    if opt.out: opt.out.write_text(msg)
    else: print(msg,end='')

