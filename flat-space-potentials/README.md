# Two more potentials for the isolated oscillon

A single field concentration in the polynomial $\phi^6$ model amplifies a small rotating deformation. A second evolution code reproduces the increase on all five tested combinations of box and resolution. When we give the T-model core the same kind of test, its largest recorded spin occurs at launch. The reference T-model trajectory does recover part of its lost spin temporarily.

![Angular momentum inside radius 15 over time for both potentials in two solvers](spin-comparison.png)

## The polynomial core

The potential is $V(\phi)=\phi^2/2-\phi^4/4+\phi^6/24$. The field begins with a relaxed radial core and a signed quadrupole perturbation. With seed amplitude −0.030, its angular momentum inside radius 15 starts near +0.024 in both codes. The table gives the highest recorded value divided by the initial value through time 1,400. The independent full-duration records sample every two time units.

| Evolution | Width | Grid | Peak / start | Spin near 1,400 |
|---|---:|---:|---:|---:|
| Reference, fourth-order axial stencil | 64 | 112³ | 89.25 | 0.0772 |
| Independent, 19-point stencil | 64 | 112³ | 45.76 | 1.1083 |
| Independent | 80 | 140³ | 107.51 | 2.5619 |
| Independent | 64 | 144³ | 69.58 | 0.4264 |
| Independent | 80 | 180³ | 50.95 | 0.6806 |
| Independent | 64 | 192³ | 95.91 | 0.0244 |

The width-64 and width-80 runs at equal spacing place the absorber at radius 24. It is thicker in the wider box. The 192³ run also halves the time step. The peak height, timing and retained spin still depend on the numerical setup. In the reference half-amplitude run the peak-to-start ratio reaches **252.42** with four times less initial angular momentum. At the same amplitude and nominal grid the independent run reaches **27.27** by time 1,200. Both the large effect and the disagreement are visible in the data. The independent reflected seed reverses the spin, and the unperturbed core stays below $3\times10^{-15}$ through time 1,400. [Launch parameters](launches.csv) · [Independent traces](runs/) · [Reference traces and profiles](reference/)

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
