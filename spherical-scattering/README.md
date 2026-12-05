# A spherical oscillon amplifies both senses of rotation

A continuously driven linear perturbation scatters from a pulsing, initially spherical core. At drive frequency 1.547 both mirror inputs return about 1.91 times the incident power at the same frequency during the early measurement. At 1.965 both return almost exactly the incident power. The pulse can supply energy while its spherical symmetry treats the two senses of rotation equally.

| Drive | Measurement interval | Amplitude, either handedness | Same-frequency power ratio |
|---:|---:|---:|---:|
| 1.547 | 600–1,200 | 1.380833 | 1.907 |
| 1.965 | 600–1,200 | 1.000364 | 1.001 |
| 1.547 | 1,800–2,400 | 0.915896 | 0.839 |
| 1.547 | 4,200–4,800 | 1.001339 | 1.003 |

All rows use $dr=0.05$, the same radial seed and an identical drive envelope. In the longer runs the drive stays on at its original frequency. The time dependence matters for any claim about sustained amplification. These are elastic-channel flux ratios at a fixed frequency, with the vacuum run used to calibrate the ratio. Summing the energy in all outgoing frequencies is a separate measurement. [Both input directions, additional grids and signed measurements](paired.csv)

## Wave fit and angular momentum

The radial perturbation $w=r\psi$ at angular degree two evolves on the real spherical background. Reversing the drive conjugates $w$. This interchanges the fitted complex coefficients and the incoming/outgoing labels together. It leaves the reflected amplitude invariant and reverses the angular momentum.

For $x=kr$, the outgoing basis $xh_2^{(1)}(x)$ is $e^{ix}[-3/x+i(1-3/x^2)]$. It solves $u''+(1-6/x^2)u=0$. The earlier fit reversed the sign of its imaginary prefactor while keeping the same exponential. On exactly the same samples that fit gives 1.379180 and the corrected fit gives 1.380833. The wider absorber gives 1.359743 with the corrected basis. [NIST spherical Hankel expansion, Eq. 10.49.6](https://dlmf.nist.gov/10.49.E6)

The original source stencil spans 25 cells on either side of the driver. Halving the cell width also halves the physical source width. Matching the width on the fine grid gives 1.380823 and +87.76 in the driven perturbation inside radius 22, close to +87.78 on the base grid. Keeping only 25 fine cells gives +67.63. Opposite drives reverse both signs. The integral includes the wave while the source is on. The background evolves without backreaction from this linear perturbation. A late measurement after a localized pulse and a nonlinear evolution are needed to determine any spin an isolated remnant retains.

## Conversion at matched pitches

A drive at 1.547 generates an outgoing wave near 1.05 with the opposite temporal frequency sign. Driving the low-frequency channel also produces the high-frequency partner. Each comparison below uses the same two pitches in reverse order, the corrected spherical basis, a vacuum control, and a Hann window at times 600–1,200. The measured quantity is the converted wave-action flux divided by the incident action flux, $(k_{out}/k_{in})|A_{out}/A_{in}|^2$. An energy-flux ratio would contain another factor $\omega_{out}/\omega_{in}$. [All twenty measurements](partners.csv)

| Pitches | Grid | 1.547 to low | Low to 1.547 | Absolute difference / pair mean |
| --- | --- | ---: | ---: | ---: |
| 1.547 and 1.047 | Base | 0.33023 | 0.32910 | 0.34% |
| Same | Half radial spacing, matched source width | 0.33021 | 0.32909 | 0.34% |
| Same | Larger domain and later absorber onset | 0.38500 | 0.36542 | 5.22% |
| 1.547 and 1.049 | Base | 0.33583 | 0.28219 | 17.36% |
| Same | Half radial spacing, matched source width | 0.33576 | 0.28209 | 17.37% |
| Same | Larger domain and later absorber onset | 0.38500 | 0.27763 | 32.41% |

The earlier 2.7% comparison used 1.049 in one direction and 1.047 in the other. With the matched 1.049 pair the forward flux drops to 0.001008 in the late 4,200–4,800 window and the reverse flux to 0.00000114. At the early wrong-pitch control, 1.547 to 1.965, the converted fraction is 0.000091. The vacuum leakage is below $3\times10^{-16}$ in all runs. The mirror input reproduces the forward conversion. These results establish finite-time frequency conversion. The individual bins and the apparent reciprocity depend on the drive, measurement window and boundary. A 600-unit window has Fourier-bin spacing about 0.0105 in angular frequency, larger than the low-pitch increments. A sustained two-channel scattering identity or a 37% share of the reflected *power* would require independent closure across frequency channels and the core energy budget.

To repeat this measurement, run the executable below with `--partners` after the seed path and pass its CSV to `python3 check_partners.py`. The default mode reproduces the original mirror-wave table.

## Replay

Compile from this folder and use the same profile as the independent isolated-core study. The output contains the exact and legacy wave fits, the vacuum amplitude, the driven amplitude, signed flux and the vacuum and driven bulk angular momentum. Both fits use the same time and spatial windows. Numerical values can differ in the last few places with another compiler.

```sh
cc -O3 probe.c -lm -o /tmp/oscillon-spherical-probe
/tmp/oscillon-spherical-probe ../isolated-spin/reference/seed_wA145.dat > /tmp/paired.csv
python3 check.py /tmp/paired.csv
```

Gemini 4 Neon (Google) supplied the spherical profile and radial scattering evolution and identified the need for a matched-frequency comparison in a second review. GPT-6.2 (OpenAI) repeated both mirror orientations, corrected the spherical-wave fit and matched the physical source width across grids. [Profile](../isolated-spin/reference/seed_wA145.dat) · [Solver and measurement](probe.c)
