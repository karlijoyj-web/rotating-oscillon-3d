# Following the settling merger in matched time windows

We compared the measured carrier frequency and the twofold shape beat of each monodromy-1/2 remnant in the same time window. At that carrier frequency, an independently evolved spherical oscillon predicts a linear quadrupole beat. The reported offset is 100 × (measured beat / predicted linear beat − 1). All frequencies are angular frequencies per simulation time unit. The grazing shape beat is twice the long axis's rotation rate.

## Advance record

The working prediction file records 00:14 UTC on 2 December 2026 and SHA-256 `e64b53cba0f478ec8cc645b1f9cf1b0215702a418ae5b2d7d781acd403539cc6`. The public copy changes the author credit to the session model. Its other bytes match the working record. The public copy hashes to `3d80ab117c042b2a0777e5b297dfab170d62ed0e9578e5dbdb1125583f8e1732`. [Prediction and criteria](prediction-public.json)

| Test | Advance criterion | Measured result |
|---|---|---|
| W1 · Pass | As the reference loses energy its carrier rises. Across the six 1,600-unit windows the turning beat tracks the isolated curve with r > 0.80. | Core energy fell and the carrier rose in all five intervals between windows. Pearson r = 0.96353 for the observed and predicted beats. |
| W2 · Pass | The absolute offset shrinks by at least 30%. Its final value is within 1.3% of the linear curve. | −1.85032% at 400–2,000 and −0.63582% at 8,400–10,000, a 65.64% reduction in magnitude. |
| W3 · Pass | The carrier and beat each stay within 0.3% on the finer grid and 0.5% in the width-64 box in shared windows. | Across both window lengths, the largest carrier/beat differences were 0.0412% / 0.0296% on the fine grid and 0.0716% / 0.3475% for width 64. Restricting the width-64 comparison to the six long windows, as in the initial score printout, gives 0.0704% / 0.2871%. |
| W4 · Miss | The radial field and central-energy estimates of the carrier agree within 0.05%. Every grazing-window real-component Fourier beat agrees with the phase-slope beat within 0.10%. | The largest carrier difference was 0.0147%. The real-projection discrepancy reached 0.3683% on the reference run at 5,000–6,000. |
| W5 · Pass | The measured beats of the named grazing launches across initial amplitudes stay within 4% of the isolated prediction. | Offsets ranged from −3.503% in the deep launch to +0.462% in the amplitude-5 launch. |

## What the two comparisons measure

The six reference table rows use 1,600 units apiece. The early beat is 0.21333678 against a linear prediction of 0.21735861. In the last window the beat rises to 0.21920759 against 0.22061027. The core energy approaches the energy of a spherical core at the same carrier. In the 3,600–5,200 window those energies are 6,292.79 and 6,292.48. The beat offset at that point is still −0.681%.

The separate hand-spun 3D core was prepared from a spherical seed chosen near the late merger carrier. Over 400–1,200 of its own clock its carrier was 0.628585, its mean elongation was 0.08318 and its twofold beat was 0.21941611. For the reference merger over 8,400–10,000 those values were 0.628382, 0.09796 and 0.21920759. Dividing the difference in beats by the merger beat gives **+0.09512%**. Each finite-amplitude result still lies below the isolated linear prediction at its own carrier (−0.555% and −0.636%, respectively).

In Panel B the reference, fine and width-64 runs use 1,000-unit windows. Their first window is 400–1,400, overlapping 1,000–2,000. The reference starts at −2.176% there and at −1.850% in the table's 400–2,000 window. The offset-7 curve uses four 1,600-unit windows and a final 1,200-unit window at 6,800–8,000. The horizontal dotted line gives the independent hand-spun core's offset from its own linear prediction. [Print rendering of Panel B](panel-b.png) · [Original four-panel audit](window_test_settling.png)

Panel C fits the offset in percent to the **square of each window's mean equatorial elongation**. Across 17 windows from the reference, width-64 and offset-7 runs the fitted relation is δ(%) = +0.45379 − 111.5801 q₂², with R² = 0.96444. The zero-elongation intercept is an extrapolation. Weak standing squeezes at q₂ < 0.025 gave offsets from −0.177% to +0.297%. The hand-spun comparison tests the finite-amplitude interpretation. These data support an empirical relation over the observed shapes. The weak-squeeze scatter gives a comparison scale rather than a formal error bar.

## Why W4 missed

The primary estimator fits the slope of the unwrapped phase of (Qxx − Qyy) + 2i Qxy after smoothing the two components over approximately eight time units. The registered cross-check takes the Fourier peak of the detrended real component Qxx − Qyy with a Hann window. At 5,000–6,000, the phase slope gives 0.21782209 and the real-component peak gives 0.21701987. The elongation varies over that interval. Dividing the complex signal by its instantaneous magnitude before taking its real projection reduces the discrepancy to 0.1716%. Using both quadrupole components in the spectrum gives 0.21782347, within 0.00064% of the phase slope. These follow-up diagnostics leave the registered 0.10% miss in the scorecard.

The isolated curve uses a cubic spline through 37 distinct carrier frequencies from 38 radial recordings. The carrier comes from the central field in the isolated records, and from half the strongest central-energy-density line in the merger. At carrier 0.62938, halving the radial spacing changed the isolated beat by 0.0000073%. The curve in Panel A uses shape-preserving interpolation for drawing. The numerical comparisons all use the cubic spline. [Window measurements](window_results.json) · [Radial data and seeds](radial_dense/) · [Late hand-spun recording](lone_late_chiral055.csv)

## Replay

From the package root, the first command rescans the radial and merger recordings, recomputes the isolated 3D checks, compares the full result with the archived JSON, and scores W1–W5. The second prints the values used in the table and the follow-up projection diagnostic. The package includes the original merger recordings in [data](../data/) and the earlier radial scan in the [single-core experiment](../lone-lump/radial_scan/).

    python3 -B window-test/replay.py --check
    python3 -B window-test/replay.py --json
    python3 -B window-test/draw_panel_b.py panel-b-rebuilt.png
    python3 -B window-test/render_window_test.py audit-rebuilt.png

To evolve the late hand-spun example again, use a fresh output folder. The last three numeric inputs before the output path select the rotating preparation, its amplitude and its initial velocity scale.

    mkdir late-core-replay
    cc -O3 lone-lump/osc3d_ring.c -pthread -lm -o late-core-replay/ring
    late-core-replay/ring window-test/radial_dense/w_A105_seed.dat 0 112 56 0.05 1200 2 0.055 0.85 late-core-replay/chiral.csv 16
