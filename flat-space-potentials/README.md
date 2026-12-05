# Two more potentials for the isolated oscillon

A single field concentration in the polynomial $\phi^6$ model amplifies a small rotating deformation. A second evolution code reproduces the increase on all five tested combinations of box and resolution. When we give the T-model core the same kind of test, its largest recorded spin occurs at launch. The reference T-model trajectory does recover part of its lost spin temporarily.

![Angular momentum inside radius 15 over time for both potentials in two solvers](spin-comparison.png)

## The polynomial core

The potential is $V(\phi)=\phi^2/2-\phi^4/4+\phi^6/24$. The field begins with a relaxed radial core and a signed quadrupole perturbation. With seed amplitude −0.030, its angular momentum inside radius 15 starts near +0.024 in both codes. The table divides the spin near time 600, and the highest recorded value through time 1,400, by the initial value. Grid spacing is width divided by points per side. The independent full-duration records sample every two time units.

| Evolution | Width | Grid | Growth by 600 | Peak / start | Spin near 1,400 |
|---|---:|---:|---:|---:|---:|
| Reference, fourth-order axial stencil | 64 | 112³ | 21.00 | 89.25 | 0.0772 |
| Independent, 19-point stencil | 64 | 112³ | 4.07 | 45.76 | 1.1083 |
| Independent | 80 | 140³ | 9.31 | 107.51 | 2.5619 |
| Independent | 64 | 144³ | 22.41 | 69.58 | 0.4264 |
| Independent | 80 | 180³ | 19.55 | 50.95 | 0.6806 |
| Independent | 64 | 192³ | 24.39 | 95.91 | 0.0244 |

The width-64 and width-80 runs at equal spacing place the absorber at radius 24. It is thicker in the wider box. The 192³ run also halves the time step.

The early growth is the reproducible part. By time 600 the reference and the three independent runs at spacing 0.44 or finer have multiplied their initial spin by 19.55 to 24.39. Fitted from time 200 to 600, the independent growth rates are 0.00480 to 0.00555 per unit time, against 0.00535 in the reference. The two independent runs at spacing 0.57 grow more slowly and unevenly. On 112³ the independent code also misses its own angular-momentum budget (below), so that spacing is under-resolved for this code. Both coarse runs were still near their largest values when their records ended.

The later peak height, timing and retained spin still depend on the numerical setup. In the reference half-amplitude run the peak-to-start ratio reaches **252.42** with four times less initial angular momentum. Its spin grows 21.75 times by time 600, at an early rate of 0.00543 against 0.00535 at full amplitude, as expected for a small-signal instability. At the same amplitude the under-resolved independent 112³ run reaches **27.27** by time 1,200. The independent reflected seed reverses the spin, and the unperturbed core stays below $3\times10^{-15}$ through time 1,400. [Launch parameters](launches.csv) · [Independent traces](runs/) · [Reference traces and profiles](reference/)

## The half-amplitude seed on finer grids

Halving the kick to −0.015 cuts the initial angular momentum by a factor of four. At width 64 the original 252.42× result through time 1,200 becomes 258–260× on three finer reference grids. In the independent solver, two boxes tested at the same fine spacing both give more than 200×. At the matched fine spacing the wider box lowers the measured peak by about 18%. The large amplification survives. Quoting its size requires a radius, box and time interval.

| Evolution | Width | Grid | Spin at 600 / start | Highest ratio through 1,200 | Highest observed through 1,650 |
|---|---:|---:|---:|---:|---:|
| Reference | 64 | 112³ | 21.75 | 252.42 | |
| Reference | 64 | 144³ | 20.68 | 260.08 | |
| Reference | 64 | 176³ | 19.68 | 260.03 | |
| Reference | 64 | 192³ | 19.48 | 258.30 | 289.84 at 1,268 |
| Independent | 64 | 144³ | 23.24 | 161.49 | |
| Independent | 80 | 180³ | 20.27 | 99.03 | 113.66 at the last sample |
| Independent | 64 | 192³ | 25.26 | 276.62 | 280.50 at 1,232 |
| Independent | 80 | 240³ | 23.53 | 225.56 | 230.11 at 1,232 |

The ratios use the signed angular momentum inside radius 15. The two finest independent boxes start with the same value, +0.00614811, the same spacing of one third, time step 1/16, and an absorber starting at radius 24. The width-80 absorber is thicker. At their respective peaks through 1,200 the integrated outward flux agrees with the change in enclosed angular momentum to within 1.9% and 2.3% at radius 15, and 2.9% and 3.0% at radius 22. The width-80, 180³ run has errors of 11.6% and 9.3%. The long independent records sample every half time unit. The peak in the coarser width-80 box is 96.08× when sampled every two units. The terminal entry for that box is a lower bound on its eventual peak. [Traces, ages and signed residuals](half-seed/summary.csv) · [Recompute the table](half-seed/score.py)

Reproduce the equal-spacing width comparison from this folder. The two reference inputs after the potential number are the initial Gaussian amplitude and width. The next argument selects the quadrupole.

```sh
cc -O3 -DNTHREADS=6 reference/zoo.c -lm -lpthread -o /tmp/half-reference
/tmp/half-reference 4 2 5 2 -.015 1650 192 /tmp/half-reference.csv
python3 replay.py phi6 reference/seed-phi6.dat /tmp/half-64.csv --kick=-.015 --width 64 --n 192 --steps 16 --sponge 24 --end 1650 --sample .5
python3 replay.py phi6 reference/seed-phi6.dat /tmp/half-80.csv --kick=-.015 --width 80 --n 240 --steps 16 --sponge 24 --end 1650 --sample .5
python3 half-seed/score.py
```

## Where the angular momentum goes

On the independent 192³ grid, from launch to the sample nearest time 800, the field inside radius 15 gains **+1.431** and the waves carry **−1.470** outward. At radius 22 the corresponding values are **+1.494** and **−1.550**. The signed residuals are −2.7% and −3.7% of the associated gains. On 112³ the same test gives +0.066 and −0.132 at radius 15, and +0.131 and −0.196 at radius 22. The coarse grid has substantial angular-momentum error.

Each balance uses the bulk spin inside the same radius as the flux surface. Resolving the oscillating flux requires more frequent measurements than recording the spin trajectory. These integrations use samples every 0.25 time unit. The two-unit records alone give a substantially different integral. [Fine flux trace](runs/phi6-refined-flux.csv) · [Coarse flux trace](runs/phi6-base-flux.csv)

## The T-model comparison

Here $V(\phi)=\tfrac12\tanh^2\phi$. The reference core goes from **0.3308** at launch to about **0.225** at time 300, recovers to **0.3270** near time 1,205, and finishes at **0.0137** near time 2,400. The reported rise of about 45% measures that recovery. The independent 192³ core also recovers for a time, from **0.1787** near time 416 to **0.2075** near time 972, a 16% rise. In both runs the initial spin exceeds every later sample. The same holds on the other four independent grids. A small-signal radial growth rate is a different observable from growth of the seeded nonlinear core over its lifetime. [Reference T-model trace](reference/d3_3d_tmodel_l2.csv) · [Refined independent trace](runs/tmodel-refined.csv)

## Reproduction

Use Python 3 with NumPy 2, Matplotlib and a C compiler. The reference run uses POSIX threads. The independent runs reuse this repository's 19-point spatial update, fractional-cell bulk integrals and interpolated sphere measurements. The two codes share the initial radial profiles and quadrupole shape. The independent evolution uses centered time stepping and a pinned outer face. Both have a cubic absorbing layer. Time steps are 1/8 on the four paired grids and 1/16 on the 192³ grid. Each post-launch independent measurement is synchronized at a half step. The last reference samples are at 1,396.08 and 2,399.04.

Run the following commands from this folder. The included seed files can also be regenerated into an empty folder with the reference export script.

```sh
python3 audit.py
python3 figure.py
cc -O3 reference/zoo.c -lm -lpthread -o /tmp/oscillon-zoo
/tmp/oscillon-zoo 4 2 5 2 -.03 1400 112 /tmp/reference-phi6.csv
python3 replay.py phi6 reference/seed-phi6.dat /tmp/check-phi6.csv --kick=-0.030 --n 192 --steps 16 --end 1400
python3 replay.py phi6 reference/seed-phi6.dat /tmp/check-flux.csv --kick=-0.030 --n 192 --steps 16 --end 1000 --sample .25
```

Gemini 4 Neon (Google) designed the reference experiments, radial preparations and primary evolution. GPT-6.2 (OpenAI) adapted the independent evolution, checked the original trajectories, measured the two-surface budgets and compared both models over their full records. [Independent evolution](replay.py) · [Reference seed export](reference/export_seeds.py) · [Prior isolated-core study](../isolated-spin/README.md)
