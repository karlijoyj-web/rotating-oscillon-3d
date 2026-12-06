# Spin growth across a drifting oscillon frequency

In the monodromy model with exponent ⅓, the rotating quadrupole on a repeating core still grows throughout the proposed upper-edge interval, 0.547–0.557. The freely radiating 3D core levels off there. In the polynomial φ⁶ model, a periodic core with a specified standing-wave tail changes from growth to decay near 0.7873. Two fine 3D boxes reach that frequency close to their spin maxima. A coarser box turns down earlier and later recovers. [Prediction recorded before the scan](PROTOCOL.md)

![Periodic spin rates versus core frequency, followed by the accumulated monodromy prediction and the spin histories of three polynomial cores.](band-and-drift.png)

## Monodromy

We measured the logarithmic rate of enclosed spin. Its value for a periodic mode with exponent $s$ is $2\operatorname{Re}(s)$ per unit simulation time. Here $\omega_0$ is the spherical core's angular frequency. The perturbation has a separate mode frequency. All three periodic cavities recover positive growth at the upper end of the proposed interval.

| Core frequency | Radius 32 | Radius 40 | Radius 48 |
| ---: | ---: | ---: | ---: |
| 0.53319631 | +1.378 | +1.358 | +1.338 |
| 0.547 | +1.299 | +1.227 | +1.222 |
| 0.557 | +1.115 | +1.103 | +1.154 |
| 0.580 | +0.928 | +0.899 | +0.866 |

Rates in the table are in $10^{-3}$ per time unit. Each radius was sampled at 12 frequencies from 0.50 to 0.58. The radius-48 background solve failed at 0.553. The other two cavities give positive growth there. A separate scan with a standing-wave tail resolves the proposed interval in steps of 0.001 and stays positive at every point. Direct time evolution at 0.557 gives $+1.095\times10^{-3}$. [Radius 32](results/mono-R32.jsonl) · [Radius 40](results/mono-R40.jsonl) · [Radius 48](results/mono-R48.jsonl) · [Refined grid](results/mono-fine.jsonl) · [Dense frequency scan](results/mono-fine-window.jsonl)

At core frequency 0.5600 the two experiments give opposite signs in the **same ⅓ potential**. In the broad radial scan, the freely radiating core prepared with $A=9.00$ had a measured carrier of 0.5600 and its perturbation lost spin at $-1.3364\times10^{-3}$ per unit time. Holding the background periodic at 0.5600 gives spin growth of $+1.036$ to $+1.123\times10^{-3}$ across the three cavity sizes. The radial carrier was measured before the growth window and could drift during it. [Radiating run](../../isolated-spin/radial-scan.txt#L17) · [Potential definitions](../../isolated-spin/reference/floquet_l2_scan.c#L17-L18)

For each archived 3D grid, we measured rising zero crossings of the central field in 200-unit windows. We interpolated the radius-40 periodic rate along that measured clock and integrated it over time. The comparison uses the ratio of the 200-unit mean spin inside radius 15 at the endpoints. The 144³ record ends at 2,500.

| Grid | Predicted, 500–1,500 | Measured | Predicted, 3,500–4,350 | Measured |
| --- | ---: | ---: | ---: | ---: |
| 112³ | 3.93× | 5.81× | 2.56× | 0.915× |
| 144³ | 3.93× | 4.78× | | |
| 192³ | 3.92× | 3.75× | 2.61× | 0.952× |
| 256³ | 3.94× | 2.95× | 2.61× | 1.050× |

The measured clock gives almost the same early prediction on all four grids. Fitting the raw 3D log spin from 500 to 1,500 gives rates of 1.763, 1.572, 1.331 and 1.087 in units of $10^{-3}$ per time as spacing decreases. Late in the 256³ run, the spin slope passes through zero around frequency 0.556. The periodic prediction misses that turnover. The continuum 3D rate remains open. The calculation tracks one localized quadrupole branch over the sampled range. [Integrals on each background](results/integrals.csv) · [Archived 3D inputs](../../isolated-spin/runs/)

A later one-tenth kick gives a late spin slope of 0.395 × 10⁻³ on 192³ and 0.751 × 10⁻³ on 256³. On the extended 192³ run, the core crossed 0.557 after its enclosed spin had reversed direction. [Weak-kick traces, predictions and signed fluxes](tiny-kick/README.md)

## Polynomial φ⁶

We used $V=\phi^2/2-\phi^4/4+\phi^6/24$. For a periodic spherical field, the phase and amplitude of the radiation standing outside the core affect the reference solution. Fixing the open exterior harmonics of $r\phi$ to be proportional to $\cos(kr)$ gives a reproducible family. The rotating perturbation itself has an outgoing exterior in every pole calculation.

| Periodic spherical background | First measured change from growth to decay |
| --- | ---: |
| Fixed standing tail, radii 32, 40, 48 | 0.78728–0.78730 |
| Fixed standing tail, radius 40, fine frequency scan | Between 0.78725 and 0.78730 |
| Wall at radius 40, refined mesh | 0.78731 |
| Wall at radius 40, outgoing match moved from 22 to 28 | 0.78736 |
| Wall at radius 32 | Between 0.792 and 0.796 |
| Wall at radius 48 | Between 0.788 and 0.789, followed by a return to growth |

At 0.787, independent time stepping of the radius-40 reference gives $+0.143\times10^{-3}$ in spin per unit time. At 0.788 it gives $-0.368\times10^{-3}$. At each point the integrator starts with the outgoing eigenvector, follows it for 24 full beats and fits the spin over beats 12–24. The initial exterior taper is outside the causal reach of both measurement spheres for the whole test. These signs survive halving the evolution spacing. [Fine bracket](results/phi-fine-window.jsonl) · [Standing-tail radius scan](results/phi-standingfine.jsonl) · [Wall at 32](results/phi-R32.jsonl) · [Wall at 48](results/phi-R48.jsonl) · [Time evolution on the fine grid](results/phi-propagation-fine.csv)

Which waves change the sign? At 0.775, the $n=+1$ outgoing frequency channel contributes $+12.03\times10^{-3}$ to core spin growth. The $n=-2$ and $n=-1$ channels contribute $-7.01$ and $-0.21$ in the same units. At 0.790 their contributions are $+10.03$, $-7.77$ and $-3.72$. The outward waves change from carrying away net opposite spin to carrying away net spin of the same sign as the core. Summing **all** channels reproduces the pole rate to within $10^{-12}$ per unit time on the recorded stencil. The frequencies are $\operatorname{Im}(s)+2n\omega_0$ in vacuum mass units. [Signed polynomial currents](results/phi-channels.csv) · [Monodromy currents](results/mono-channels.csv)

### When do the 3D cores cross?

The polynomial half-kick records saved energy and shape moments. We estimated the field frequency at half the main oscillation frequency in each of three diagnostics, the energy inside radius 15, the energy inside radius 22 and the trace of the energy-weighted second moment. We used 100- and 200-unit windows, stepping by 25 units. As a calibration, the moment-based estimate differs from the directly measured central-field frequency by at most 0.00072 on the four monodromy grids with 200-unit windows. Polynomial frequencies remain indirect. The intervals below give the spread across diagnostics and windows. [Clock calibration](results/clock-calibration.csv) · [Window measurements](results/windows.csv)

| Independent 3D box | Estimated crossing of 0.78729 | Quadratic fit to the broad spin peak | Largest raw spin sample |
| --- | ---: | ---: | ---: |
| 192³, width 64 | 1,174–1,194 | 1,215 | 1,232 |
| 240³, width 80 | 1,203–1,219 | 1,223 | 1,232 |
| 180³, width 80 | 1,300–1,336 | First downturn near 1,227 | 1,650, last sample |

The 192³ and 240³ boxes share spacing ⅓ and the same time step. The width-80 absorber is thicker. A one-beat running mean peaks at 1,218 and 1,230 respectively. The quadratic estimates use times 1,150–1,300. That choice was made after inspecting the fine peaks. The raw maximum includes a small oscillation within the beat. On the coarser grid the first downturn precedes the estimated crossing and the spin eventually rises again. Only the two fine boxes support the proposed timing. [Peak and crossing definitions](compare.py) · [Every crossing and peak estimate](results/turnover.csv) · [Original 3D traces](../../flat-space-potentials/half-seed/)

The periodic model also underestimates how much spin the fine runs gain on the way up. Over 500–1,100 it predicts 5.71–5.91× on 192³ and 5.89–6.06× on 240³, compared with measured gains of 14.19× and 12.50×. Over 1,200–1,250 it predicts a decline on both, as observed in the window-mean spins. The sign and timing support the edge as a possible contributor to spin-down. The background choice, the coarse-box outcome and the earlier growth leave its causal role open. [Integrated predictions](results/phi-integrals.csv)

## Releasing the spherical background

We also evolved each archived spherical seed while evolving a linear rotating perturbation on it. The spherical background radiates and changes its shape. This control omits backreaction from the perturbation. The monodromy quadrupole reaches 20.94× its initial spin near time 4,056 on the finer radial grid, then falls to 18.43× by time 4,500. Over 3,500–4,500 its fitted rate is only $0.033\times10^{-3}$ at mean core frequency 0.54728. Thus a time-dependent spherical field can already slow the linear growth substantially.

The polynomial spherical seed remains near 0.777 over 1,200–1,800 and the perturbation keeps growing on average. The value 0.8150554 in the launch sets the initial quadrature velocity. Substituting that value for the measured evolving frequency would select a different part of the band. The two Cartesian polynomial runs sweep through 0.787 appreciably faster than this spherical control. [Spherical evolution](drift.py) · [Fine and coarse radial traces](results/radial/) · [Periodic test at the launch parameter](results/phi-seed-frequency.jsonl)

## Reproduce

The pole calculation matches outward or exponentially decreasing vacuum channels at radius 22 after tapering the perturbing potential to vacuum across four radial units. Continuation through zero growth preserves the outgoing branch on each open channel. Fixed-wall backgrounds use a fourth-order radial stencil. The fixed standing-tail background uses a second-order stencil. One residual measure evaluates both on the same fourth-order interior stencil. Each scan row stores the discretization, localized-mode diagnostics, numerical residuals or solver failure. [Harmonic balance and mode tracking](scan.py) · [Standing-wave condition](standing.py) · [Outgoing exterior](../outgoing.py)

From this directory, with the [Python requirements](../../requirements.txt) and a C99 compiler, check the archived measurements or rebuild them in a fresh directory. The replay reads frequencies and grid settings from the scan records and recomputes the fields, poles, currents, independent time evolutions, windowed comparisons and figure.

```sh
python3 -B audit.py
python3 -B replay.py /tmp/oscillon-frequency-replay --jobs 2
python3 -B audit.py /tmp/oscillon-frequency-replay
```

These two short runs check the measured signs from the archived seeds.

```sh
python3 -B propagate.py monodromy /tmp/mono-0557.csv 0.557 --radius 350
python3 -B propagate.py phi6 /tmp/phi6-crossing.csv 0.787 0.788 --radius 250 --spacing 0.0625
```
