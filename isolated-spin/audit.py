"""Recompute spin, shape, radiation balance and seed comparisons from the raw traces."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from launch import HERE, recordings, trace_path

sys.path.insert(0, str(HERE.parent / 'deep-rebound'))
from score import averaged, ledger


def load_trace(row):
    path = trace_path(row)
    raw = np.genfromtxt(path, delimiter=',', names=True)
    end = int(row['end'])
    primary = row['solver'] == 'primary'
    expected = np.arange(end + 1, dtype=float)
    if not primary:
        expected[1:] -= float(row['dt']) / 2
    np.testing.assert_allclose(raw['t'], expected, atol=1e-8, rtol=0, err_msg=str(path))
    if not np.isfinite(raw.view(np.float64)).all():
        raise ValueError(f'Nonfinite value in {path}')
    if primary:
        d = {'t': raw['t']}
        for radius, label, letter in ((15, 'near', 'N'), (22, 'far', 'F')):
            d[f'L{radius}'] = raw[f'Lz_{label}']
            d[f'F{radius}'] = raw[f'Phi{letter}_tot']
            for m in (2, 4, 6):
                d[f'F{radius}_{m}'] = raw[f'Phi{letter}_m{m}']
            d[f'P{radius}'] = raw[f'Psi{letter}2_re'] + 1j*raw[f'Psi{letter}2_im']
        d['Q'] = (raw['Qxx']-raw['Qyy'] + 2j*raw['Qxy']) / (raw['Qxx']+raw['Qyy'])
    else:
        d = {k: raw[k] for k in raw.dtype.names if k == 't' or k.startswith(('L', 'F'))}
        for radius in (15, 22):
            d[f'P{radius}'] = raw[f'P{radius}_2r'] + 1j*raw[f'P{radius}_2i']
        d['Q'] = (raw['Qcos'] + 1j*raw['Qsin']) / raw['Qtrace']
    return d


def outgoing_wave(d):
    mask = (d['t'] >= 500) & (d['t'] <= 1500)
    taper = np.hanning(mask.sum())
    freq = 2*np.pi*np.fft.fftfreq(65536, np.median(np.diff(d['t'])))
    band = np.flatnonzero((abs(freq) > 1.05) & (abs(freq) < 1.8))
    def spectrum(radius):
        series = d[f'P{radius}'][mask]
        return np.fft.fft(taper * (series-series.mean()), len(freq))
    inner, outer = spectrum(15), spectrum(22)
    index = band[np.argmax(abs(inner[band]))]
    omega = freq[index]
    ratio = outer[index] / inner[index]
    return dict(omega=float(abs(omega)), physical_m=int(-2*np.sign(omega)),
                outer_inner_amplitude=float(abs(ratio)),
                outgoing_phase_residual_rad=float(np.angle(
                    ratio * np.exp(1j*np.sign(omega)*7*np.sqrt(omega**2 - 1)))))


def summarize(d):
    t, spin, shape = d['t'], d['L15'], d['Q']
    stop = int(np.argmin(abs(t-2500)))
    q = abs(shape)
    result = dict(samples=len(t), last_time=t[-1], initial_L15=spin[0], L15_near_2500=spin[stop],
                  final_L15=spin[-1], minimum_L15=spin.min(), maximum_L15=spin.max(),
                  max_abs_L15=np.max(abs(spin)), q_initial=q[0], q_final=q[-1], q_max=q.max())
    if abs(spin[0]) < 1e-8:
        return result
    result['gain_factor_at_end'] = spin[-1]/spin[0]
    for r in (15, 22):
        gain = d[f'L{r}'][stop] - d[f'L{r}'][0]
        outward = np.trapezoid(d[f'F{r}'][:stop+1], t[:stop+1])
        result[f'raw_to_2500_R{r}'] = dict(gain=gain, outward=outward,
                                            residual=gain+outward,
                                            relative_residual_pct=100*abs((gain+outward)/gain))
    av = averaged({k: v[1:] for k, v in d.items() if k=='t' or k.startswith(('L','F'))})
    result['balance_500_1500'] = ledger(av, 500, 1500)
    window = (av['t'] >= 500) & (av['t'] <= 1500)
    aligned = np.sign(spin[0]) * av['L15'][window]
    result['log_L15_slope_500_1500'] = (np.polyfit(av['t'][window], np.log(aligned), 1)[0]
                                         if np.all(aligned > 0) else None)
    result['wave_500_1500'] = outgoing_wave(d)
    late = t >= t[-1] - 1000
    phase = np.unwrap(np.angle(shape[late]))
    result['axis_last_1000'] = dict(full_turns=(phase[-1]-phase[0])/(4*np.pi),
                                    min_elongation=q[late].min(),
                                    max_abs_phase_step=float(max(abs(np.diff(phase)))))
    return result


def compare_mirrors(a, b):
    count = min(len(a['t']), len(b['t']))
    np.testing.assert_array_equal(a['t'][:count], b['t'][:count])
    return {f'max_abs_sum_{k}': np.max(abs(a[k][:count] + b[k][:count]))
            for k in ('L15', 'L22', 'F15', 'F22')}


def measure():
    traces = {key: load_trace(row) for key, row in recordings().items()}
    results = {key: summarize(d) for key, d in traces.items()}
    mirrors = {a: compare_mirrors(traces[a], traces[b]) for a, b in (
        ('lone3d_m13_m012', 'lone3d_m13_p012'), ('m13_full', 'm13_mirror'),
        ('m13_small', 'm13_small_mirror'))}
    slopes = {}
    for full, half in (('lone3d_m13_m012', 'lone3d_m13_p006'), ('m13_n192', 'm13_small_n192'),
                       ('m12_n192', 'm12_small_n192')):
        large, small = results[full], results[half]
        key = 'log_L15_slope_500_1500'
        slopes[full] = dict(abs_initial_ratio=abs(large['initial_L15']/small['initial_L15']),
                            full_rate=large[key], half_rate=small[key],
                            relative_difference_pct=100*abs(small[key]/large[key]-1))
    return dict(recordings=results, opposite_kicks=mirrors, half_amplitude=slopes)


def compare(actual, expected, name='metrics'):
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f'Metric keys changed at {name}')
        for key in expected:
            compare(actual[key], expected[key], f'{name}/{key}')
    elif expected is None:
        if actual is not None:
            raise ValueError(name)
    else:
        np.testing.assert_allclose(actual, expected, rtol=2e-8, atol=2e-9, err_msg=name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument('--check', action='store_true')
    opts.add_argument('--out', type=Path)
    args = parser.parse_args()
    values = measure()
    if args.check:
        compare(values, json.loads((HERE/'measurements.json').read_text()))
        print(f"Reproduced all measurements from {len(values['recordings'])} traces.")
    elif args.out:
        with args.out.open('x') as out:
            out.write(json.dumps(values, indent=2, allow_nan=False)+'\n')
    else:
        print(json.dumps(values, indent=2, allow_nan=False))
