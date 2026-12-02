import glob
import os
import numpy as np

def peak_freq(t, y, fmin, fmax):
    y = np.asarray(y, dtype=float)
    y = y - np.mean(y)
    dt = t[1] - t[0]
    w = np.hanning(len(y))
    yw = y * w
    # Zero-pad 8x for crisp frequency estimate
    nfft = 1 << int(np.ceil(np.log2(len(y) * 8)))
    spec = np.abs(np.fft.rfft(yw, n=nfft))
    freqs = 2.0 * np.pi * np.fft.rfftfreq(nfft, d=dt)
    mask = (freqs >= fmin) & (freqs <= fmax)
    idxs = np.where(mask)[0]
    k_rel = np.argmax(spec[idxs])
    k = idxs[k_rel]
    # Parabolic refinement
    if 0 < k < len(spec) - 1:
        y0, y1, y2 = np.log(spec[k-1] + 1e-30), np.log(spec[k] + 1e-30), np.log(spec[k+1] + 1e-30)
        delta = 0.5 * (y0 - y2) / (y0 - 2*y1 + y2)
        f_peak = freqs[k] + delta * (freqs[1] - freqs[0])
    else:
        f_peak = freqs[k]
    return f_peak, spec[k]

if __name__ == "__main__":
    files = sorted(glob.glob("radial_scan/*_trace.csv"))
    print(f"{'Name':<14} {'E16':>8} {'<x2>':>6} {'w0':>7} {'dw_Qlin':>8} {'w2_hi':>7} {'w2-w0':>7} {'w2_lo':>7} {'w0-w2lo':>7} {'env_r':>7}")
    print("-" * 92)

    rows = []
    for f in files:
        name = os.path.basename(f).replace("_trace.csv", "")
        data = np.loadtxt(f, delimiter=",", skiprows=1)
        t = data[:, 0]
        m = (t >= 400.0) & (t <= 2000.0)
        ts = t[m]
        phi0 = data[m, 1]
        E16 = np.mean(data[m, 2])
        x2 = np.mean(data[m, 3])
        psi2 = data[m, 4] + data[m, 5]
        Qlin = data[m, 6]

        w0, _ = peak_freq(ts, phi0, 0.30, 0.99)
        dw_Q, _ = peak_freq(ts, Qlin, 0.05, 0.45)
        w2_hi, _ = peak_freq(ts, psi2, w0 + 0.04, min(1.30, w0 + 0.45))
        w2_lo, _ = peak_freq(ts, psi2, max(0.05, w0 - 0.45), w0 - 0.04)

        q_early = np.sqrt(np.mean(Qlin[(ts >= 400) & (ts <= 800)]**2))
        q_late  = np.sqrt(np.mean(Qlin[(ts >= 1600) & (ts <= 2000)]**2))
        env_r = q_late / (q_early + 1e-30)

        rows.append((name, E16, x2, w0, dw_Q, w2_hi, w2_hi - w0, w2_lo, w0 - w2_lo, env_r))

    for r in sorted(rows, key=lambda x: (x[0][:3], x[1])):
        print(f"{r[0]:<14} {r[1]:8.1f} {r[2]:6.3f} {r[3]:7.4f} {r[4]:8.5f} {r[5]:7.4f} {r[6]:7.4f} {r[7]:7.4f} {r[8]:7.4f} {r[9]:7.3f}")
