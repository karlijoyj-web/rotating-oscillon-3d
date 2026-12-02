import glob
import os
import numpy as np

def hann_peak(t, y, fmin, fmax, detrend_quad=False):
    y = np.asarray(y, dtype=float)
    if detrend_quad:
        c = np.polyfit(t - t[0], y, 2)
        y = y - np.polyval(c, t - t[0])
    else:
        y = y - np.mean(y)
    dt = t[1] - t[0]
    w = np.hanning(len(y))
    nfft = 1 << int(np.ceil(np.log2(len(y) * 16)))
    spec = np.abs(np.fft.rfft(y * w, n=nfft))
    freqs = 2.0 * np.pi * np.fft.rfftfreq(nfft, d=dt)
    idxs = np.where((freqs >= fmin) & (freqs <= fmax))[0]
    k = idxs[np.argmax(spec[idxs])]
    if 0 < k < len(spec) - 1:
        y0, y1, y2 = np.log(spec[k-1] + 1e-30), np.log(spec[k] + 1e-30), np.log(spec[k+1] + 1e-30)
        delta = 0.5 * (y0 - y2) / (y0 - 2*y1 + y2)
        f_peak = freqs[k] + delta * (freqs[1] - freqs[0])
    else:
        f_peak = freqs[k]
    return f_peak, spec[k]

def smooth_box(y, k=11):
    kern = np.ones(k) / k
    return np.convolve(y, kern, mode="same")

def analyze_file(path, tmin=400.0, tmax=1600.0):
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    t = d[:, 0]
    if tmax > t[-1]:
        tmax = t[-1]
    m = (t >= tmin) & (t <= tmax)
    ts = t[m]
    E16 = d[m, 1]
    Qxx, Qyy, Qzz, Qxy = d[m, 2], d[m, 3], d[m, 4], d[m, 5]
    q2 = d[m, 6]
    theta = d[m, 7]
    Lz = d[m, 8]
    cp = d[m, 9]
    phic = d[m, 10]
    Sp, Sc = d[m, 11], d[m, 12]

    dQ = Qxx - Qyy
    # Smooth over ~8 time units (17 samples at dt_diag=0.5) to kill fast 2*w0 carrier ripple
    dQ_s = smooth_box(dQ, 17)[8:-8]
    Qxy_s = smooth_box(Qxy, 17)[8:-8]
    ts_s = ts[8:-8]

    w0, _ = hann_peak(ts, phic, 0.30, 0.99)
    dw_raw, _ = hann_peak(ts, dQ, 0.08, 0.40, detrend_quad=True)
    dw_sm, _  = hann_peak(ts_s, dQ_s, 0.08, 0.40, detrend_quad=True)

    # Unwrapped phase of (Qxx - Qyy) + 2i Qxy for rotating runs
    ang2 = np.unwrap(np.arctan2(2.0 * Qxy_s, dQ_s))
    slope_2Om = np.polyfit(ts_s, ang2, 1)[0]
    turns = (ang2[-1] - ang2[0]) / (4.0 * np.pi)
    mono = np.mean(np.diff(ang2) > 0)

    # Stokes V/I for slow line
    Sp_s = smooth_box(Sp, 17)[8:-8]
    Sc_s = smooth_box(Sc, 17)[8:-8]
    Sp_s -= np.mean(Sp_s); Sc_s -= np.mean(Sc_s)
    dt_s = ts_s[1] - ts_s[0]
    w_h = np.hanning(len(ts_s))
    nfft = 1 << int(np.ceil(np.log2(len(ts_s) * 8)))
    Fp = np.fft.rfft(Sp_s * w_h, n=nfft)
    Fc = np.fft.rfft(Sc_s * w_h, n=nfft)
    freqs = 2.0 * np.pi * np.fft.rfftfreq(nfft, d=dt_s)
    band = (freqs >= 0.14) & (freqs <= 0.30)
    Ip = np.abs(Fp[band])**2 + np.abs(Fc[band])**2
    kmax = np.argmax(Ip)
    # Circular polarization V/I = -2 Im(Fp^* Fc) / (|Fp|^2 + |Fc|^2) for e^{-iwt} FFT (+ for CCW)
    V_bin = -2.0 * np.imag(np.conj(Fp[band][kmax]) * Fc[band][kmax]) / (Ip[kmax] + 1e-30)

    x2_mean = np.mean((Qxx + Qyy + Qzz) / (3.0 * E16))
    return {
        "name": os.path.basename(path).replace(".csv", ""),
        "t_end": t[-1],
        "E16": np.mean(E16),
        "x2": x2_mean,
        "w0": w0,
        "dw_raw": dw_raw,
        "dw_sm": dw_sm,
        "slope_2Om": slope_2Om,
        "turns": turns,
        "mono": mono,
        "q2_mean": np.mean(q2),
        "q2_late": np.mean(q2[ts >= tmax - 300.0]),
        "Lz_mean": np.mean(Lz),
        "Lz_maxabs": np.max(np.abs(Lz)),
        "cp_late": np.mean(cp[ts >= tmax - 300.0]),
        "V_over_I": V_bin,
    }

if __name__ == "__main__":
    files = sorted(glob.glob("runs3d/*.csv"))
    print(f"{'Run':<20} {'E16':>7} {'<x2>':>6} {'w0':>7} {'dw_sm':>8} {'2Om_ph':>8} {'turns':>6} {'mono':>6} {'q2_lt':>7} {'Lz':>8} {'c/pk':>6} {'V/I':>7}")
    print("-" * 108)
    for f in files:
        r = analyze_file(f)
        print(f"{r['name']:<20} {r['E16']:7.1f} {r['x2']:6.3f} {r['w0']:7.4f} {r['dw_sm']:8.5f} {r['slope_2Om']:8.5f} {r['turns']:6.2f} {r['mono']:6.3f} {r['q2_late']:7.4f} {r['Lz_mean']:8.3f} {r['cp_late']:6.3f} {r['V_over_I']:+7.4f}")
