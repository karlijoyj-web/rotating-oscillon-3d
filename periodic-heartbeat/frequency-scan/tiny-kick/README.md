# A one-tenth rotating perturbation on a radiating 3D core

The monodromy ⅓ core was given one tenth of the usual quadrupole kick. Its initial spin at radius 15 fell from 7.8535 to 0.07853 on the 192³ grid. Over times 3,500–4,500 its spin grew at **0.395 × 10⁻³ per unit time on 192³** and **0.751 × 10⁻³ on 256³**. The grid choice changes which side of the proposed slowdown threshold the result lands on. In the extended 192³ run the core reached angular frequency 0.557 after its enclosed spin had reversed. [Scoring choices](METHOD.md)

![Enclosed spin, measured frequency, growth on two grids, and the signed flux measured in the weak-kick runs.](one-tenth-kick.png)

## The fixed-time forecast

One forecast placed the weak run's log spin slope below 0.5 × 10⁻³ per unit time during 3,500–4,500. The original 192³ run meets that forecast at both measurement radii. The 256³ follow-up is above the threshold at both. Both use width 64 and time step 0.125. Data are sampled at the integrator's half step, so the fit covers 1,000 samples from 3,500.9375 to 4,499.9375.

| Kick | Grid | Measured core frequency | Log spin slope at radius 15 | Log spin slope at radius 22 |
| --- | ---: | ---: | ---: | ---: |
| Full | 192³ | 0.55606 | −0.074 | −0.073 |
| One tenth | 192³ | 0.54046 | +0.395 | +0.439 |
| Full | 256³ | 0.55616 | +0.029 | +0.030 |
| One tenth | 256³ | 0.54291 | +0.751 | +0.762 |

The slopes in this table are in units of $10^{-3}$ per unit simulation time. The higher harmonics offset 83.1% of the integrated quadrupole contribution at radius 15 in the weak 192³ run and 46.6% in the weak 256³ run. The same figures at radius 22 are 79.8% and 46.5%. These measurements show how the transport budget changes across the two grids. The late-time continuum rate and the origin of the spacing dependence remain unresolved. [Weak 192³ trace](results/tenth-n192.csv.gz) · [Weak 256³ trace](results/tenth-n256.csv.gz)

## What the waves carried

On 192³ over times 3,500–4,500, the weak core gained 2.09 units of spin inside radius 15. The integrated quadrupole flux supplied +13.20 units. The $m=4$ and $m=6$ contributions were −6.81 and −4.63, and the remaining flux contributed +0.47. The flux sum exceeded the measured bulk change by 0.14. At radius 22 the corresponding terms were +13.17, −6.49, −4.46 and +0.43, with a bulk gain of 2.52 and a 0.14 closure difference.

On 256³ the weak core gained 4.12 units inside radius 15, with contributions of +7.72, −1.95, −1.76 and +0.11. The bulk and integrated flux differed by less than 0.001 at radius 15 and 0.007 at radius 22. The larger relative loss on the coarser grid survives both measurement radii.

For comparison, the archived **full-kick 256³** run from 3,500 to 4,350 had a gain of 12.10 inside radius 15. Its $m=2$ flux contributed +231.59, $m=4$ contributed −24.48, $m=6$ contributed −141.31, and the residual contributed −53.58. The higher harmonics cancelled 94.7% of the quadrupole contribution in that recording. The weak-kick comparison has a different duration and a different balance among the harmonics. [All signed budgets](results/scores.json)

In the first 6,000 time units of the weak 192³ run, the raw spin peaked at 8.35 near time 4,247. The enclosed spin then crossed zero several times between 5,692 and 5,751 at radius 15, and between 5,718 and 5,775 at radius 22. From 5,500 to 6,000 the measured bulk changes were −15.66 and −15.38. The outward flux accounted for those changes to within 0.08 and 0.13 units respectively. Spin reversal is a statement about the signed angular momentum inside a measurement sphere.

## What happened at 0.557?

The weak 192³ core reached the target frequency in the extended evolution. With the specified 200-unit clock sampled every 25 time units, the first upward crossing falls near time **6,387**. The two neighboring windows centered on 6,375 and 6,400 both have negative spin throughout. In those windows the sum of the magnitudes of the integrated $m=4$, $m=6$ and residual fluxes is 8.0–8.7 times the magnitude of the quadrupole flux at radius 15, and 8.6–9.4 times at radius 22. Several large terms cancel one another.

The 100-unit clock sampled every 25 units crosses at about 6,428. Evaluating the clock at every time unit places its first upward crossing between 6,358 and 6,377, depending on window width and zero-crossing estimator. At each estimate the spin had already reversed and the higher harmonics were carrying substantial spin. The 256³ run ended at 4,500 before its clock reached 0.557. The forecast of near-periodic growth at 0.557 **with weak higher-harmonic flux** remains open. The initial 6,000-unit replay and the corresponding prefix of the extension match byte for byte. [Window estimates](results/windows.csv) · [Prefix checksum](results/prefix.json)

## Reproduce

Use the [repository requirements](../../../requirements.txt) and a C compiler. From this directory, the following commands replay the two weak kicks with the archived field, absorber, 19-point update and shell diagnostics. The full-kick traces are already included in the [isolated-spin archive](../../../isolated-spin/runs/). Each replay needs a fresh output filename.

```sh
python3 -B ../../../isolated-spin/replay.py m13 -0.0012 /tmp/tenth-192.csv --n 192 --width 64 --steps 8 --end 12000 --threads 7
python3 -B ../../../isolated-spin/replay.py m13 -0.0012 /tmp/tenth-256.csv --n 256 --width 64 --steps 8 --end 4500 --threads 6
python3 -B score.py /tmp/tenth-scores --tiny192 /tmp/tenth-192.csv --tiny256 /tmp/tenth-256.csv
```

To verify the deposited measurements and regenerate the figure from the deposited raw files, run the following.

```sh
python3 -B check.py
python3 -B figure.py /tmp/one-tenth-kick.png
```
