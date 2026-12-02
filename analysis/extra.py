"""Additional checks on predictions, weak-field source lines and open-channel tests."""
import numpy as np
from measure import BASE, FINE, GRAZE, CASES, ROOT, read, shape, shape_stats, centered, window, at, peak, stress

def frequencies(name,a,b):
    d=read(name)
    t=d['t']
    sel=window(t,a,b)
    carrier=peak(t[sel],d['e_center'][sel],(.90,1.85))/2
    beat=np.polyfit(t[sel],shape(d)[0][sel],1)[0]
    return dict(carrier=carrier,beat=beat,upper=carrier+beat)

def shell_line(d,order,freq_band):
    t=d['t']
    sel=window(t,4000,6000)
    win=np.hanning(np.count_nonzero(sel))
    w=2*np.pi*np.fft.fftfreq(65536,t[1]-t[0])
    def transform(side):
        z=d[f'Psi{side}{order}_re'][sel]+1j*d[f'Psi{side}{order}_im'][sel]
        return np.fft.fft((z-z.mean())*win,65536)
    near,far=transform('N'),transform('F')
    band=(abs(w)>freq_band[0]) & (abs(w)<freq_band[1])
    i=np.flatnonzero(band)[np.argmax(abs(near[band]))]
    ratio=far[i]/near[i]
    phase_error=np.angle(ratio*np.exp(1j*np.sign(w[i])*7*np.sqrt(w[i]**2-1)))
    return dict(fft_signed_frequency=w[i],amplitude_ratio=abs(ratio),phase_error_rad=phase_error)

def extra():
    base, fine=read(BASE),read(FINE)
    base_t,fine_t=base['t'],fine['t']
    common=np.arange(1000,6001,1000)
    L0=np.array([at(base_t,base['Lz_core'],v) for v in common])
    L1=np.array([at(fine_t,fine['Lz_core'],v) for v in common])
    first=read(GRAZE)
    stats=shape_stats(first)
    late=(first['t']>=first['t'][-1]-300)
    # Eigenvalues of the mean energy second-moment tensor in its co-rotating frame.
    # Compute instantaneous eigenvalues before averaging so rotation does not erase the long axis.
    mats=np.zeros((len(first),3,3))
    for i,k in enumerate('xyz'):
        for j,h in enumerate('xyz'[i:],i):
            col='Q'+k+h
            mats[:,i,j]=mats[:,j,i]=centered(first[col],8)
    eig=np.linalg.eigvalsh(mats[late])/centered(first['E_core'],8)[late,None]
    p=frequencies(GRAZE,400,2000)
    targets=(p['beat'], 2*p['carrier']-p['beat'],2*p['carrier']+p['beat'])
    orig=['log','tanh','phi6']
    candidates={}
    for group in orig:
        cases={}
        for f in sorted((ROOT/'data').glob('univ_'+group+'*.csv')):
            d=read(f.stem)
            cases[f.stem]=shape_stats(d)['q_late']
        candidates[group]=cases
    more_grids=('ver_mono13_fine168','ver_mono13_L72_144','ver_atan9_fine168','ver_atan9_L72_144')
    return dict(common_L_at_thousands_pct=100*(L1/L0-1),
                grid_turns={n:shape_stats(read(n))['turns'] for n in more_grids},
                comparison_2400={n:shape_stats(read(n),stop=2400)['turns'] for n in (BASE,FINE,'ver_a8_L72_144')},
                full_turns_shared={key:shape_stats(d,stop=5999.76)['turns'] for key,d in [('primary',base),('fine',fine)]},
                q_cut=candidates, grid_min_resolved=[shape(base)[1][base_t>=300].min(),shape(fine)[1][fine_t>=300].min()],
                first_plan=dict(late_q=stats['q_late'],L_late_initial=stats['spin_late']/stats['spin_initial'],
                                ordered_axes_squared=eig.mean(axis=0)[::-1],
                                single_core_fraction=at(read('ctrl_a8_single')['t'],read('ctrl_a8_single')['E_core'],2000)/read('ctrl_a8_single')['E_core'][0]),
                model_window={f'{a}-{b}':frequencies(CASES['T-model'],a,b) for a,b in [(400,800),(600,1400),(1000,1500)]},
                stress_lines=[stress(first,400,2000,(k-.04,k+.04)) for k in targets],
                blind_lines={m:shell_line(read('blind_b70_v15_T8k'),m,fr) for m,fr in [(2,(1.60,1.66)),(4,(1.04,1.07)),(6,(1.22,1.34))]})
