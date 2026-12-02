"""Recompute the measurements in the 3D oscillon study from the recorded samples.

Run from any directory. With --out FILE the same JSON is written there.
Angular frequencies are radians per simulation time unit; turns are 360 degrees.
"""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import uniform_filter1d

ROOT = Path(__file__).resolve().parents[1]
BASE = 'end_a8_112_T10k'
FINE = 'end_a8_fine168_T6k'
GRAZE = 'ext_a8_b110_v22_T4k'
HEAD = 'ctrl_a8_b0_v08_merge'
CASES = {
    'Monodromy 1/2': 'gap_a8_b110_v22',
    'Monodromy 1/3': 'univ_mono13_b110_v22',
    'Arctangent': 'univ_atan9_b105_v22',
    'Logarithmic': 'univ_log60_b100_v22',
    'T-model': 'univ_tanh30_b90_v22',
    'Polynomial': 'univ_phi6g30_b95_v20',
}

@lru_cache(maxsize=18)
def read(name):
    return np.genfromtxt(ROOT / 'data' / (name + '.csv'), delimiter=',', names=True)

def window(t, start, stop):
    return (t >= start) & (t <= stop)

def centered(x, half):
    """Symmetric mean, truncated at either end of the recording."""
    n = len(x)
    i = np.arange(n)
    lo, hi = np.maximum(0, i-half), np.minimum(n, i+half+1)
    sums = np.concatenate(([0.], np.cumsum(x, dtype=np.float64)))
    return (sums[hi]-sums[lo]) / (hi-lo)

def shape(d):
    t = d['t']
    half = round(8 / (t[1]-t[0])) // 2
    moment = centered(d['Qxx']-d['Qyy'], half) + 2j*centered(d['Qxy'], half)
    phase = np.unwrap(np.angle(moment))
    q = abs(moment) / centered(d['Qxx'] + d['Qyy'], half)
    fill = centered(d['e_center'], half) / centered(d['e_max'], half)
    return phase, q, fill

def spectrum(t, y, limits, detrend=False):
    """Hann-windowed amplitude on a zero-padded angular-frequency axis."""
    trend = np.polyval(np.polyfit(t, y, 2), t) if detrend else np.mean(y)
    step = np.median(np.diff(t))
    nfft = 1 << 20 if detrend else max(65536, 2 ** (len(t)-1).bit_length())
    f = np.fft.rfft(np.hanning(len(t)) * (y-trend), n=nfft)
    w = 2*np.pi*np.fft.rfftfreq(nfft, step)
    use = (w >= limits[0]) & (w <= limits[1])
    return w[use], f[use]

def peak(t, y, limits, detrend=False):
    w, f = spectrum(t, y, limits, detrend)
    return w[np.argmax(abs(f))]

def stress(d, start, stop, band=(.16, .26)):
    t = d['t']
    use = window(t, start, stop)
    t = t[use]
    # Unpadded physical bins for both the peak and the band-integrated fraction.
    w = 2*np.pi*np.fft.rfftfreq(len(t), np.median(np.diff(t)))
    plus, cross = [np.fft.rfft((d[k][use]-d[k][use].mean())*np.hanning(len(t)))
                   for k in ('h_plus', 'h_cross')]
    I = abs(plus)**2 + abs(cross)**2
    V = 2*np.imag(plus*cross.conj())
    within = (w >= band[0]) & (w <= band[1])
    j = np.flatnonzero(within)[np.argmax(I[within])]
    return dict(omega=w[j], line=V[j]/I[j], band=V[within].sum()/I[within].sum())

def at(t, x, target, halfspan=4):
    return np.mean(x[abs(t-target) <= halfspan+1.e-9])

def shape_stats(d, start=300, stop=None):
    t = d['t']
    stop = t[-1] if stop is None else min(stop, t[-1])
    phase, q, fill = shape(d)
    use = window(t, start, stop)
    late = window(t, stop-300, stop)
    phase_change = np.diff(phase[use])
    resolved = q[use][1:] > .03
    coherence = (phase_change[resolved] >= 0).mean() if resolved.any() else None
    return dict(end=stop, turns=(phase[use][-1]-phase[use][0])/(4*np.pi),
                q_late=q[late].mean(), fill_late=fill[late].mean(),
                min_fill=fill[use].min(), positive_resolved=coherence,
                resolved_fraction=resolved.mean(), spin_late=d['Lz_core'][late].mean(),
                spin_initial=d['Lz_core'][0], q_mid=q[window(t,start,(stop+start)/2)].mean())

def endurance(name):
    d = read(name)
    t = d['t']
    stats = shape_stats(d)
    stats['points'] = {}
    prior = None
    for target in (1000,2000,3000,4000,5000,6000,8000,10000):
        if target > t[-1]+1: continue
        # Original endpoint convention: eight samples on either side of the nearest
        # sample. On the fine grid those eight samples span 4.16 time units.
        i = min(round(target / (t[1]-t[0])), len(t)-1)
        sl = slice(max(0,i-8), min(len(t),i+9))
        spin = d['Lz_core'][sl].mean()
        entry = {'L':spin, 'energy':d['E_core'][sl].mean()}
        if prior:
            entry['tau'] = (target-prior[0])/np.log(prior[1]/spin)
        stats['points'][target] = entry
        prior = target, spin
    return stats

def pendulum():
    g, h = read(GRAZE), read(HEAD)
    def interval(d):
        return window(d['t'],400,2000)
    sg, sh = interval(g),interval(h)
    tg, th = g['t'][sg], h['t'][sh]
    moment = centered(g['Qxx']-g['Qyy'],10)[sg] + 2j*centered(g['Qxy'],10)[sg]
    ph = np.unwrap(np.angle(moment))
    rate = np.polyfit(tg,ph,1)[0]
    D = centered(h['Qxx']-(h['Qyy']+h['Qzz'])/2,10)[sh]
    freq = peak(th,D,(.05,.6),detrend=True)
    return dict(turn_beat=rate, swing=freq, relative_pct=100*(freq/rate-1),
                half_turns=(ph[-1]-ph[0])/(2*np.pi),
                period=2*np.pi/freq, max_abs_cross_Q=abs(h['Qxy']).max(),
                max_abs_L=abs(h['Lz_core']).max(),
                E_g=g['E_tot'][0],E_h=h['E_tot'][0])

def same_seed():
    a = np.genfromtxt(ROOT/'independent'/'comparison.csv',delimiter=',',names=True)
    d = read(BASE)
    t = a['t']
    use = t >= 299.94
    late = t >= 899.94
    re = np.interp(t,d['t'],d['Qxx']-d['Qyy'])
    im = np.interp(t,d['t'],2*d['Qxy'])
    def count(re,im):
        ph = np.unwrap(np.angle(uniform_filter1d(re,5,mode='nearest')
                                 + 1j*uniform_filter1d(im,5,mode='nearest')))
        return (ph[use][-1]-ph[use][0])/(4*np.pi)
    ref_L = np.interp(t[-1],d['t'],d['Lz_core'])
    return dict(start=t[use][0], stop=t[-1], primary=count(re,im),
                second=count(a['moment_real'],a['moment_imag']),ref_L=ref_L,
                second_L=a['Lz_core'][-1],L_diff_pct=100*(a['Lz_core'][-1]/ref_L-1),
                ref_fill=np.interp(t[late],d['t'],d['e_center']/d['e_max']).mean(),
                second_fill=a['center_over_peak'][late].mean())

def recipe(name):
    d = read(name)
    t = d['t']
    use = window(t,600,1400)
    phase = shape(d)[0][use]
    beat = np.polyfit(t[use],phase,1)[0]
    carrier = peak(t[use],d['e_center'][use],(.90,1.85))/2
    l0,l1 = (at(t,d['Lz_core'],a,15) for a in (600,1400))
    stats = shape_stats(d,stop=1600)
    return dict(**stats,carrier=carrier,beat=beat,upper=carrier+beat,
                tau=800/np.log(l0/l1),L600=l0,L1400=l1,
                polarization=stress(d,600,1400,(max(.08,beat-.045),beat+.045)))

def nulls():
    ans = {}
    for path in sorted((ROOT/'data').glob('ctrl_*.csv')):
        d = read(path.stem)
        t = d['t']
        late = t >= t[-1]-100
        ans[path.stem] = dict(Lmax=abs(d['Lz_core']).max(),cross_max=abs(d['h_cross']).max(),
                              plus_rms=np.sqrt(np.mean(d['h_plus'][late]**2)),
                              energy_late_frac=d['E_core'][late].mean()/d['E_tot'][0],
                              late_q=shape(d)[1][late].mean(),end=t[-1])
    return ans

def shell_window(d,a,b):
    t = d['t']
    use = window(t,a,b)
    result={k:d[k][use].mean() for k in ('PhiN_tot','PhiF_tot','PhiF_m2','PhiF_m4','PhiF_m6')}
    for name in ('near','far'):
        x=d['Lz_'+name]
        result['loss_'+name]=(at(t,x,a,8)-at(t,x,b,8))/(b-a)
    result['energy_near_mid']=at(t,d['E_near'],(a+b)/2,8)
    return result

def probes():
    def gain(name):
        d=read(name)
        t=d['t']
        lz=centered(d['Lz_near'],16)
        ids=np.flatnonzero(t>=800)
        low=ids[np.argmin(lz[ids])]
        high=low+np.argmax(lz[low:])
        return dict(low=lz[low],high=lz[high],t_low=t[low],t_high=t[high],factor=lz[high]/lz[low],
                    endpoint=lz[-1],balance=shell_window(d,1750,2000))
    a8=read('probe_a8_T10k')
    blind=read('blind_b70_v15_T8k')
    blind_windows={a:shell_window(blind,a,a+500) for a in range(1000,7500,500)}
    least=min(blind_windows,key=lambda a:blind_windows[a]['PhiF_m4'])
    return dict(reference={a:shell_window(a8,a,a+500) for a in (2000,4500,8500)},
                spin_up={name:gain(name) for name in ('probe_a10_T3500','ver_a10_fine168','ver_a10_L72_144')},
                forecast=dict(spin_peak_after_800=centered(blind['Lz_near'],16)[blind['t']>=800].max(),
                              last_L=at(blind['t'],blind['Lz_near'],8000,8),min_bin_start=least,
                              minimum=blind_windows[least], bins=blind_windows))

def measure():
    base, fine = endurance(BASE), endurance(FINE)
    d = read(FINE)
    return dict(main=base,fine=fine,wide=shape_stats(read('ver_a8_L72_144')),pendulum=pendulum(),
                replay=same_seed(),recipes={key:recipe(name) for key,name in CASES.items()},
                other_grids={n:recipe(n) for n in ('ver_mono13_fine168','ver_mono13_L72_144','ver_atan9_fine168','ver_atan9_L72_144')},
                control=nulls(), late_source=stress(d,4000,6000),shells=probes())

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    result = json.dumps(measure(),indent=2,allow_nan=False) + '\n'
    if args.out: args.out.write_text(result)
    else: print(result,end='')
