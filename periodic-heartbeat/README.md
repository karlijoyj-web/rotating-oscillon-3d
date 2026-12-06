# Quadrupole growth on a periodic oscillon background

A weak rotating quadrupole grows on a repeating spherical core in the 3D monodromy model with exponent ⅓. At the frequency of the [archived isolated seed](../isolated-spin/reference/seed_m13_A110.dat), two calculations give an amplitude gain of **about 0.8% per full beat**. Over 160 beats, a directly evolved rotating perturbation reaches **13.04 times its starting angular momentum** inside radius 15. With the restoring force fixed at its time average, the same launch ends at **0.991 times** its starting value.

![Spin rises on a periodic background and stays near its starting value on the time-averaged control. Three boundary comparisons and two same-radius angular-momentum budgets are shown.](heartbeat.png)

## Which field repeats?

The original, freely evolving seed changes by 22.26%, 19.85% and 23.79% between successive rising central-field crossings inside radius 15. We solved for a nearby time-symmetric field with the same fundamental frequency, ω = 0.53319631, and period 11.784. The radial field vanishes at the outer wall. Higher harmonics can form standing waves there. The solved core differs from the original initial field and velocity by about 7% in the stated norm. These results describe this periodic reference family. The nonlinear evolution and late-time behavior of the original radiating seed remain separate questions. [Archived 3D measurement](../isolated-spin/README.md) · [Protocol](PROTOCOL.md)

We represent $u=r\phi$ by odd cosine harmonics and solve the nonlinear radial equations by Newton iteration. The potential derivative is $V'(\phi)=\phi(1+\phi^2)^{-2/3}$. We evaluate the unprojected equation at 601 extra phases and release the solved field into a separate DOP853 initial-value integrator. In the radius-40 cavity with radial spacing 0.125 and 47 harmonics, the core equation residual is $1.55\times10^{-5}$ relative to the RMS acceleration. The fractional field-and-velocity return error is $9.9\times10^{-10}$ after one beat and $1.38\times10^{-8}$ after 32. The core norm includes the field, its radial derivative and its velocity with spherical volume weight. [Backgrounds and refinements](results/backgrounds.csv) · [Return checks](results/controls.json) · [Reference harmonic coefficients](results/periodic-core.csv)

## How fast does an angular perturbation grow?

For $w=r\,\delta\phi_{\ell=2}$ the radial equation is $w_{tt}=w_{rr}-[6/r^2+V''(\phi)]w$. We propagate the complete discretized field-and-velocity basis for half a background period. Since the curvature repeats twice per period, the square of each half-period eigenvalue is its full-beat Floquet multiplier. Values below give the percent gain in **amplitude** per full background period. Spin is quadratic in the perturbation.

| Radius of periodic background | Fastest mode with reflecting wall | Fastest mode with absorbing layer | Tracked mode with outgoing exterior |
| ---: | ---: | ---: | ---: |
| 32 | 3.58% | 0.798% | 0.815% |
| 40 | 4.33% | 0.820% | 0.804% |
| 48 | 3.71% | 0.745% | 0.791% |

The reflecting runs pick different leading frequencies as the wall moves. With an eight-unit absorbing layer, the three leading modes have nearly the same phase advance and 92–96% of their initial squared field, velocity and gradient norm lies inside radius 15. The matrix calculations shown here use radial spacing 0.125, 31 background harmonics and 256 time steps per half period. Increasing to 1,024 steps gives a radius-40 multiplier of 1.008212. A separately implemented RK4 evolution initialized with the 256-step eigenvector gives 1.008212 per beat from its signed spin over 160 beats. Changing absorber width and strength gives 0.793–0.872% across the extra radius-40 tests. [Matrix results](results/multipliers.csv) · [Full radius-40 spectra](results/full-spectra.csv)

As a second boundary test, we followed that mode in frequency space. Each exterior frequency channel obeys the outgoing or decaying massive-wave condition at infinity. The tabulated comparison uses a match at radius 22, spacing 0.0625, eight sidebands on either side of the central channel, and a four-unit taper to vacuum. Refining the interior spacing to 0.03125 gives **0.800%** for the radius-40 background. Moving the matching sphere between 15 and 30 or changing the taper preserves the growth. This calculation follows one pole initialized from the matrix spectrum. The vacuum control reproduces all the discrete free-field eigenvalues to $2\times10^{-13}$. A driven control with a known growing mode agrees with a scalar initial-value calculation to $2.4\times10^{-7}$ in its period multiplier. [Outgoing calculation and refinements](results/outgoing-poles.csv) · [Controls](results/controls.json)

## Where does the spin go?

The two angular quadratures $A,B$ give enclosed spin proportional to $\int (B\dot A-A\dot B)\,dr$ and outward current proportional to $A B_r-B A_r$. The common angular normalization cancels in the budget. The rotating launch uses the radial derivative of the solved core and puts the second quadrature a quarter cycle out of phase. The radius-40 run with an absorbing layer gives the following results over 160 beats. These linear perturbation units have their own normalization.

| Detector radius | Starting spin | Final spin | Change inside | Integrated outward current |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 2.53802 | 33.10799 | +30.56997 | −30.56998 |
| 22 | 2.54115 | 32.63280 | +30.09165 | −30.09166 |

The face current uses all links of the fourth-order radial stencil. A separate point-gradient current gives −30.56990 and −30.09168. Flipping the rotating nudge reverses both signs throughout the recording. Halving its amplitude quarters the spin and current. A standing launch has zero signed spin. At radius 15 the rotating launch reaches 10.35–13.04 times its initial spin across the three absorbing runs. The outgoing frequency-domain mode independently gains 0.01606 in one beat per unit starting spin and sends −0.01607 through the same sphere. [All signed traces and controls](results/signed-traces.csv)

The periodic core can therefore amplify a seeded, rotating deformation while angular momentum of the other sign travels outward. This is a linear measurement on a prescribed background with standing radiation in the spherical sector. Establishing how long the freely evolving nonlinear oscillon follows this mode requires tracking its changing background and perturbation together.

## Reproduce

From this directory, with Python, NumPy, SciPy, threadpoolctl, Matplotlib and a C99 compiler installed, choose a new output directory for the replay.

```sh
python3 -B audit.py
python3 -B study.py /tmp/periodic-oscillon-replay
python3 -B audit.py /tmp/periodic-oscillon-replay
python3 -B figure.py /tmp/periodic-oscillon-replay /tmp/periodic-oscillon.png
```

Related work treats spherical standing-tail quasibreathers in a 3D Klein–Gordon model and develops angular Floquet equations for perturbations of oscillons. This numerical study applies those methods to the archived seed frequency, with a signed angular-momentum budget and explicit outer-boundary comparisons. [Fodor et al. (2006)](https://doi.org/10.1103/PhysRevD.74.124003) · [Cyncynates and Giurgica-Tiron, Appendix C.3 (2021)](https://arxiv.org/html/2104.02069#A3.SS3)
