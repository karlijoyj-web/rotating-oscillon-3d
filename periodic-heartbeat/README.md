# Quadrupole growth on a periodic oscillon background

A weak rotating quadrupole grows on a repeating spherical core in the 3D monodromy model with exponent ⅓. At the frequency of the [archived isolated seed](../isolated-spin/reference/seed_m13_A110.dat), two calculations give an amplitude gain of **about 0.8% per full beat**. In a radius-40 cavity with an eight-unit absorbing layer for the perturbation, the spin inside radius 15 reaches **13.04 times its starting value** after 160 beats. Fixing the linear restoring coefficient at its time average gives **0.991 times** the starting spin for the same launch.

![Spin rises on a periodic background and stays near its starting value on the time-averaged control. Three boundary comparisons and two same-radius angular-momentum budgets are shown.](heartbeat.png)

## Which field repeats?

A [frequency scan and comparison with the drifting 3D cores](frequency-scan/README.md) follows this quadrupole across the measured beats in both the monodromy and polynomial models.

We evolved the archived spherical initial data in one radial dimension out to radius 128. After time 15, the center crossed zero in the rising direction four times. Between those crossings the field and velocity inside radius 15 changed by 22.26%, 19.85% and 23.79% in the norm defined below. Replaying any of those cycles would introduce a jump. [Cycle times and differences](results/controls.json) · [Original 3D study](../isolated-spin/README.md)

We solved for a nearby time-symmetric field at the seed's fundamental frequency, ω = 0.53319631 (period 11.784). The field vanishes at the outer wall. Every odd harmonic from $3\omega$ up exceeds the unit vacuum mass, so the cavity admits standing radiation at these frequencies. The solved core differs from the original initial data by about 7% in a norm that includes the field, its radial derivative and its velocity, weighted by spherical volume. [Protocol](PROTOCOL.md)

We represent $u=r\phi$ by odd cosine harmonics and solve the nonlinear radial equations by Newton iteration, with $V'(\phi)=\phi(1+\phi^2)^{-2/3}$. We evaluate the unprojected equation at 601 extra phases and release the solution into a separate DOP853 initial-value integrator. Most perturbation runs use 31 harmonics. In the radius-40 cavity at radial spacing 0.125, that background's core equation residual is $1.90\times10^{-4}$ relative to the RMS acceleration, and its one-beat return error is $2.83\times10^{-8}$. With 47 harmonics the residual falls to $1.55\times10^{-5}$. Its return error is $9.9\times10^{-10}$ after one beat and $1.38\times10^{-8}$ after 32. [Saved 31-harmonic coefficients](results/periodic-core.csv) · [Background refinements](results/backgrounds.csv) · [Return checks](results/controls.json)

## How fast does an angular perturbation grow?

For $w=r\,\delta\phi_{\ell=2}$ the radial equation is $w_{tt}=w_{rr}-[6/r^2+V''(\phi)]w$. We propagate the complete discretized field-and-velocity basis for half a background period. Since the curvature repeats twice per period, the square of each half-period eigenvalue is its full-beat Floquet multiplier. Values below give the percent gain in **amplitude** per full background period. Spin is quadratic in the perturbation.

| Radius of periodic background | Fastest mode with reflecting wall | Fastest mode with absorbing layer | Tracked mode with outgoing exterior |
| ---: | ---: | ---: | ---: |
| 32 | 3.58% | 0.798% | 0.815% |
| 40 | 4.33% | 0.820% | 0.804% |
| 48 | 3.71% | 0.745% | 0.791% |

With an eight-unit absorbing layer, the three fastest modes advance by −2.608 radians per full beat to within 0.001 radians (phase wrapped to $[-\pi,\pi]$). The corresponding positive half-period frequency is about 0.312. Between 92% and 96% of each mode's initial $\sum(|w|^2+|w_t|^2+|\partial_r w|^2)$ lies inside radius 15.

Reflecting walls change which mode grows fastest. At radii 32, 40 and 48 the leading full-beat phases are +0.354, −2.610 and 0.000 radians, respectively. At radius 48 the leading multiplier is real and positive, with just 36% of the mode norm inside radius 15. The wall can change the sign of the rotating launch's spin as well. At radius 32, the spin inside radius 15 starts at +2.554 and ends at −6.861 after 160 beats with a reflecting wall. It ends positive with absorption. [Matrix results](results/multipliers.csv) · [Full radius-40 spectra](results/full-spectra.csv) · [Signed traces](results/signed-traces.csv)

The matrix runs use fourth-order radial differences with spacing 0.125, 31 background harmonics and 256 time steps per half period. Increasing to 1,024 steps gives a radius-40 amplitude multiplier of 1.008212. A separate RK4 evolution of the 256-step eigenvector uses the same radial stencil and gives 1.008212 per beat from the square root of its spin gain over 160 beats. Varying the absorber width and strength gives 0.793–0.872% growth in the extra radius-40 tests. In the vacuum control the time-domain matrix reproduces the discrete free-field eigenvalues to $2\times10^{-13}$. Under a periodic drive its growing multiplier agrees with a separate scalar initial-value calculation to $2.4\times10^{-7}$. [Time-domain controls](results/controls.json)

As a second boundary test, we followed one mode from the matrix spectrum in frequency space. Each exterior frequency channel obeys the outgoing or decaying massive-wave condition at infinity. The tabulated values use second-order radial differences on an interpolated background, a match at radius 22, spacing 0.0625, eight sidebands on either side of the central channel and a four-unit taper to vacuum. Refining the radial spacing to 0.03125 gives **0.800%** for the radius-40 background. Extrapolating those two spacings with the expected second-order error gives 0.798%. Moving the matching sphere between 15 and 30 or changing the taper preserves the growth. [Outgoing calculation and refinements](results/outgoing-poles.csv)

For an amplitude multiplier $M$ over one period $T$, the logarithmic spin growth rate is $2\ln(M)/T$. At radius 40 this gives **1.35 × 10⁻³ per unit time** with the outgoing boundary and **1.39 × 10⁻³** with the absorbing layer. At the same seed frequency, the 3D fits span 0.67–1.76 × 10⁻³ over times 500–1,500, and the radial estimate is 1.13 × 10⁻³ over 500–1,250. [3D fits and grid dependence](../isolated-spin/README.md#resolution-and-duration) · [Radial estimates](../isolated-spin/radial-checks.txt)

## Where does the spin go?

The two angular quadratures $A,B$ give enclosed spin proportional to $\int (B\dot A-A\dot B)\,dr$ and outward current proportional to $A B_r-B A_r$. The common angular normalization cancels in the budget. We initialize $A$ proportional to $r^2\partial_r\phi(r,0)\exp[-\max(r-18,0)^2/4]$, normalized to unit peak magnitude. Initially $B=\dot A=0$ and $\dot B=-0.7532\,A$ for positive handedness. The radius-40 run with an absorbing layer gives the following results over 160 beats. These linear perturbation units have their own normalization.

| Detector radius | Starting spin | Final spin | Change inside | Integrated outward current |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 2.53802 | 33.10799 | +30.56997 | −30.56998 |
| 22 | 2.54115 | 32.63280 | +30.09165 | −30.09166 |

The face current uses all links of the fourth-order radial stencil. A separate point-gradient current gives −30.56990 and −30.09168. Inside radius 15, the radius-40 rotating launch has spin 2.54 initially, 4.65 after 40 beats, 8.95 after 80 and 33.11 after 160. Flipping the nudge reverses both signs throughout the recording. Halving its amplitude quarters the spin and current. A standing launch has zero signed spin. Across the three absorbing runs the rotating launch reaches 10.35–13.04 times its initial spin inside radius 15. [All signed traces](results/signed-traces.csv)

For the outgoing frequency-domain mode, one full beat adds 0.01606 units inside radius 15 and carries −0.01607 across it, per unit starting spin. The centered-derivative current at radial spacing 0.03125 closes this budget to 0.076% of the gain. [Outgoing-mode current](results/controls.json)

The periodic core can amplify a seeded, rotating deformation while angular momentum of the other sign travels outward. To test how long that background repeats, we also let the spherical field itself evolve for the same 160 beats. In the radius-40 run with 31 harmonics and a reflecting wall, the relative core mismatch at beat 160 was 0.00015%. Giving the spherical field the same outer absorber as the perturbation produced a 5.63% mismatch after 32 beats and 28.37% after 64. At beat 160 its core norm was 82.66% of the initial value. The mismatch measures both phase and shape. The 13.04-fold spin gain was measured on the prescribed periodic core. How much of that growth persists on the evolving radiating core remains open. [Nonlinear boundary comparison](results/controls.json)

## Reproduce

From this directory, with Python, NumPy, SciPy, threadpoolctl, Matplotlib and a C99 compiler installed, choose a new output directory for the replay.

```sh
python3 -B audit.py
python3 -B study.py /tmp/periodic-oscillon-replay
python3 -B audit.py /tmp/periodic-oscillon-replay
python3 -B figure.py /tmp/periodic-oscillon-replay /tmp/periodic-oscillon.png
```

Fodor et al. studied spherical standing-tail quasibreathers in the 3D $\phi^4$ Klein–Gordon model. Cyncynates and Giurgica-Tiron developed Floquet equations for oscillon perturbations, including the angular centrifugal term and an outgoing radiation condition. Here we measure growth at the archived monodromy seed frequency and account for the sign of the angular momentum that crosses each sphere. [Fodor et al. (2006)](https://doi.org/10.1103/PhysRevD.74.124003) · [Linear stability, Appendix C.1 (2021)](https://arxiv.org/html/2104.02069#A3.SS1) · [Angular modes, C.3](https://arxiv.org/html/2104.02069#A3.SS3) · [Equations and boundary conditions, D.3](https://arxiv.org/html/2104.02069#A4.SS3)
