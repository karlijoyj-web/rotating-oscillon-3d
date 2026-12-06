# Horizon formation and spin of a seeded oscillon

The spinning monodromy core forms a future-trapped surface when evolved with the Einstein–scalar equations at the originally proposed coupling, $G=8.5\times10^{-5}$. On the two finest grids the first marginal surface appears by coordinate time 21.5 and has a dimensionless spin of approximately **0.00020**, or **0.020%**. The sign follows the sense of the imposed twist. A spherical control collapses with spin consistent with the numerical floor. This is an isolated initial-value calculation. Earlier simulations established oscillon collapse in related potentials. [Horizon measurements](results/horizons.csv) · [Prior numerical relativity study](https://arxiv.org/abs/2010.05933)

## Which initial data?

Use $V(\phi)=\sqrt{1+\phi^2}-1$, with the scalar mass and field scale set to one. The original archived radial field and velocity are sampled on 1,120 radial cells. The field receives $|\epsilon|e^{-r^2/25}(x^2-y^2)/16$ and the momentum receives $-0.55\epsilon e^{-r^2/25}(2xy)/16$, with $\epsilon=-0.15$. At $t=0$ the matched original weak-field driver reproduces the reference energy 7,629.4826 inside radius 15. Another archived profile also labeled w_A145 gives 7,936.8278 on that grid. Their imposed angular momenta are identical. Each relativistic launch records its profile's checksum. [Primary profile](../isolated-spin/reference/seed_wA145.dat) · [Nearby profile](../window-test/radial_dense/w_A145_seed.dat) · [Launch check](results/profile-check.csv)

For the three-dimensional calculation we specify the flat field velocity as conformal momentum $\hat\Pi=\psi^6\Pi$, choose a conformally flat maximal initial slice with zero freely specified transverse-traceless curvature, solve the longitudinal momentum constraint and the Hamiltonian constraint with isolated boundary conditions, and interpolate the coarse geometry onto concentric refinement boxes. The matter seed is evaluated on each grid. The evolution uses BSSN, a 1+log lapse, a Gamma-driver shift, subcycled refinement and outgoing outer conditions. The constraints are measured separately from the evolution. This specifies one general-relativistic embedding of the supplied scalar data. The earlier weak-field run used a Poisson potential sourced by tapered scalar potential energy.

The analytical angular momentum of these initial data is $J_{\rm ADM}=0.0003159832$ in geometric units. With the finest initial ADM mass 1.10977 this gives $J_{\rm ADM}/M_{\rm ADM}^2=0.00025657$. A horizon could acquire additional angular momentum if the exterior carried angular momentum with the opposite sign. Its actual spin is measured on the surface. The roughly 1% birth spin quoted for primordial black holes is a typical value in a radiation-era overdensity model. [Initial spin integral](launch_spin.py) · [Initial values](results/launch-spin.json) · [Cosmological spin distribution](https://arxiv.org/abs/1903.01179)

The mass depends on how the field is placed in spacetime. Integrating the same scalar field and momentum on flat space, over the full tabulated profile and including the rotating nudge, gives $G E_{\rm flat}=0.74643$. The weak-field diagnostic above instead weights the potential by $1+\Phi_N$ inside radius 15. The finest relativistic launch has 1.487 times that mass. Dividing the initial angular momentum by $(G E_{\rm flat})^2$ would give **0.0567%**. This is a change of normalization of the initial data. The **0.020%** measurement comes from the horizon in the heavier relativistic evolution. A spinning evolution at a matched initial mass would be a separate test. [Mass calculation](launch_mass.py) · [Seeded and spherical values](results/launch-mass.json)

## Measuring the horizon

Scan centered spheres for negative outward and inward future null expansions. Fit a positive radius depending on nine even angular modes through degree four to the outer zero of the outward expansion. Check the result on a denser angular grid with 1,536 quadrature directions and six axes. On the earliest refined cut, shrinking its radius by 10% makes every sampled outward expansion negative (maximum −0.0260). Enlarging it by 10% makes every sampled outward expansion positive (minimum +0.0304). The inward expansion is negative everywhere on the fitted cut (maximum −0.589). This locates a marginally outer trapped surface on the chosen slice. [Cropped metric and curvature arrays](results/witness-21.5.npz) · [Independent fit on that crop](results/witness-fit.json)

For a rotation vector tangent to the fitted surface, integrate $J_H=(8\pi)^{-1}\int K_{ij} s^i\varphi^j\,dA$. Use $M_{\rm irr}^2=A/(16\pi)$, $M_H^2=M_{\rm irr}^2+J_H^2/(4M_{\rm irr}^2)$ and $a_*=J_H/M_H^2$. One vector follows the initial coordinate azimuth at fixed polar angle. A second multiplies it by the azimuthal mean area density divided by the local area density, enforcing area preservation and period $2\pi$. The surface has a small time-dependent quadrupolar distortion. Both expressions recover the analytical spin on nine Bowen–York spheres. [Surface integral](horizon_spin.py) · [Analytical test](spin_test.py) · [Isolated-horizon method](https://arxiv.org/abs/gr-qc/0206008)

A third measurement finds a rotation field from the intrinsic surface metric. Among divergence-free fields with the imposed reflection symmetries and pole normalization, it minimizes the squared change of the metric along that field. The fit uses angular harmonics through degree 3, 5 or 7. An exactly round sphere in distorted angular coordinates tests the method against its known generator. The maximum vector error is below $6\times10^{-8}$. On the saved horizon the three truncations give **0.01942–0.01943%**. The finest independent grid gives **0.01958%**, the reflected seed **−0.02014%**, and the spherical control about **−0.0000010%** at first detection. At time 52 the intrinsic estimate reaches 0.02310% against the coordinate estimate 0.02309%. This agreement tests the choice of rotation vector for this seed. [Intrinsic fit](intrinsic_spin.py) · [Degree and angular-resolution comparison](results/intrinsic-witness.csv)

| Finest spacing | Time | Areal radius | Signed spin as percent of extremal |
|---:|---:|---:|---:|
| 0.06875 | 22 | 2.165 | +0.02050% |
| 0.06250 | 22 | 2.17 | +0.02014% |
| 0.06250, reflected | 22 | 2.17 | −0.02014% |
| 0.05000 | 21.5 | 2.13 | +0.01948% |
| 0.046875 | 21.5 | 2.13 | +0.01974% |
| 0.05000, spherical | 21.5 | 2.13 | −0.0000018% |

The two finest estimates at time 29.5 are 0.02208% and 0.02191%. The width-140 original-profile run at the same coupling reaches a bracketed 0.02579% by its last saved cut at time 122. Coarse center spacings of 0.625 and 0.25 ran into nonfinite values. Switching to unit lapse produced an earlier coordinate breakdown. The accompanying run table includes these attempts. A separate spherical Painlevé–Gullstrand evolution starts on spatially flat data with the same radial profile and no angular perturbation. Its first trapping times are 6.331, 6.302 and 6.295 as spacing halves twice. On the finest grid the relative mass drift is $3.4\times10^{-5}$. Its slicing and initial geometry differ from the BSSN run, so its time coordinate differs. [Geometry for every run](results/geometry-summary.csv) · [Spherical control](results/radial.json)

The independent Hamiltonian-constraint residual around the first fitted surface is 1.11% at spacing 0.05 and 0.96% at 0.046875. It is the RMS residual divided by the summed RMS of curvature, extrinsic-curvature and matter terms in 800 samples around the fit. The corresponding momentum-constraint RMS values are 0.0124 and 0.0121 in simulation units. The fit table marks a cut as bracketed when the outward expansion has a definite opposite sign on its inner and outer test surfaces and the fitted inward expansion is negative. Some exploratory cuts of the nearby profile at stronger gravity miss the outer bracket. [Independent constraint calculation](engine/constraints.py) · [Cut-by-cut validity and residuals](results/horizons.csv)

At the stronger $G=10^{-4}$, the original profile first traps by time 14 in both outer domains (radii 70 and 80). The first measured spins are 0.00259% and 0.00260%. By the last saved cut at time 134 they are 0.01570% and 0.01439%. Both intervals remain far below the proposed 1% birth spin for this seed and relativistic embedding. The original weak-gravity proxy evolves on a different spacetime and follows the scalar to times in the thousands. [Original-profile runs at outer radii 70](results/headline-wide/) · [80](results/headline-far/)

## The original source-power normalization

The original source diagnostic integrates scalar spatial stresses over the computational volume. Its script compares the sum of squared unnormalized Fourier amplitudes over angular frequencies 0.05–0.60 in two Hann windows of unequal lengths. For a constant-power signal that sum scales as $N\sum_j w_j^2$. An unchanged circular sinusoid at angular frequency 0.220 consequently appears to gain about 3.06× between 401 and 701 samples. Dividing by $N\sum_j w_j^2$ recovers its constant mean-square strength. This normalization cancels within a single bin's Stokes ratio.

In the extended width-60 run at $G=10^{-4}$, the original calculation reproduces **110.10×**. The normalized late-to-early source power over exactly the same windows is **35.99×**. The figure's late window for width 80 gives **3.85×** relative to that run's own 400–1,200 baseline, and **5.05×** relative to 400–1,400. The figure marks a narrow-box early curve and displays both late curves. The analysis script's automated maximum-spin window chooses a different late interval in the wide box and gives **0.78×** there. The waveforms do have highly circular sections. In the figure's fixed late windows the dominant slow-bin source has $|V/I|=0.9970$ and 0.9869 in the two boxes. The plotted source intensity, its polarization and a distant wave's energy are different measurements. [Recalculation](source_spectra.py) · [Exact plotted time windows](results/figure-source-power.csv) · [Automatic peak windows](results/source-power.csv) · [Input columns and original file hashes](source-traces/inputs.csv)

The wide box with a random perturbation (seed 2026) is a distinct source test. On the plotted x-axis and the specified late window it passes both proposed thresholds. Its normalized slow-band power rises from 0.267 to 602 in stress units (2,259×), and the dominant line has $|V/I|=0.884$. For comparison, the explicitly twisted wide run rises from 1,137 to 4,375 along z. A large factor in the random-seed ratio reflects its very quiet start. The Einstein evolutions here use the explicit twist and the spherical control. [Absolute source powers](results/figure-source-power.csv)

## Curvature of the outgoing disturbance

At three radii near 12, 18 and 24 along the positive rotation axis, project the electric Weyl tensor onto an orthonormal transverse screen. The extraction includes three-curvature, extrinsic curvature and the trace-free scalar stress. An imposed linear metric wave gives relative errors 5.22%, 1.33% and 0.33% as the mesh spacing halves. Compare the resulting traces using $rE$ and approximate outgoing time $u=t-r$. The extracted radii lie at finite coordinate distances, with matter near the source and a finite outer boundary. These measurements give neither an all-sky luminosity nor a waveform extrapolated to null infinity. [Curvature extraction](wave_curvature.py) · [Plane-wave test](results/curvature-control.txt)

Two 28-unit intervals at $G=8.5\times10^{-5}$ compare the outgoing signal at radius 24 before and after $u=28$. Fitting the reported angular frequency 0.220 gives $|V/I|=0.916$ and 0.961. The mirror gives 0.920 and 0.973 with the opposite signs. The no-kick control is more than 300,000 times weaker in squared amplitude in both windows. A large ratio of polarizations in a nearly zero signal would be uninformative, which is why absolute signal and null measurements accompany these ratios. The late-to-early directional line-power proxy is 1.25 on the original twist and 1.20 on the mirror. The band from 0.12 to 2.5 gives 0.78 and 0.76. These are equal-length windows and each spans roughly one cycle of the 0.220 oscillation. The fit includes the 1.282 sideband and a constant and linear trend. The spectra use $V=2\,\mathrm{Im}(H_+^*H_\times)$ in both the scalar-source and curvature calculations. At a fixed frequency the Stokes ratio is unchanged by converting curvature to strain. A relative wave energy proxy weights squared curvature by $1/\omega^2$. [Harmonic fits and normalized powers](results/wave-spectra.csv) · [Propagation over two inner radii](results/wave-comparisons.csv)

At $G=10^{-4}$ the largest domain extends the polar measurements to radii 36, 48 and 60. We also compare the same outgoing pulse using an approximate monopole travel delay $2M\log[(r-2M)/(24-2M)]$ in addition to the coordinate distance, with $M$ the initial ADM mass. From outgoing time 0 to 28, adjacent traces $rE$ have correlation 0.993, 0.999 and 0.999 at 24→36, 36→48 and 48→60. At the last step their amplitudes differ by 3.9% in relative RMS and the outer trace has $V/I=-0.63$ at 0.220. This propagation test follows the changing transverse curvature outward. The mass correction is an approximation to the time coordinate of this dynamical spacetime.

At radii 36 and 48 the next equal-length window gives late/early slow-band energy proxies of **1.33 and 1.37** with that delay. The isolated 0.220 line gives **1.96 and 2.12**. Its handedness is about −0.62 at both detectors. Ignoring the monopole delay shifts the slow-band ratios to 1.83 and 2.35. The radius-60 late interval extends past the simple round-trip time to the radius-80 outer boundary. The propagation file flags intervals beyond this geometric estimate. Initial-data and gauge errors can reach the probes earlier. Over these measured windows the strong circular burst inferred from the original weak-field source power does not reproduce as a tenfold rise at the distant detectors. An all-sky luminosity and asymptotic waveform require further extraction. [Propagation, amplitudes and boundary flags](results/far-wave.csv) · [Full directional spectra](results/wave-spectra.csv)

At the original $G=8.5\times10^{-5}$ with outer radius 70, the radius-36 detector sees $V/I=-0.946$ and $-0.957$ in the corresponding 28-unit windows. The late slow-band energy proxy is 0.836 times the early one. This detector stays inside the simple boundary-time test for both windows. The circular component is stronger here than in the higher-coupling run. [Baseline large-domain traces](results/baseline-wide/)

As an extraction sensitivity check, freezing the innermost region from time 14 at radius 1.5 or 2.5 changes the later $|V/I|$ over the 0.5–2.5 band from 0.684 to 0.849 in the same $u=8$–28 window. Both modified evolutions are retained as numerical controls. The horizon and primary wave measurements above evolve the full interior.

## Sampling the full sphere

A repeat of each original-profile run also measures the magnetic Weyl tensor, $B_{ij}=\epsilon_i{}^{kl}D_k K_{lj}$, alongside the electric tensor. We compute both on native Cartesian nodes, interpolate their components to each sphere and project on an orthonormal meridian/azimuth screen. Our sign convention makes $B_+=E_\times$ and $B_\times=-E_+$ for a locally outgoing plane wave. The half-sums $(E_+-B_\times)/2$ and $(E_\times+B_+)/2$ retain that component. The complementary pair measures inward-traveling or nonradiative contamination. [Extraction](sky_curvature.py) · [Protocol](sky-protocol.md)

The angular quadratures use 4 by 8 and 8 by 16 directions with independent Gauss–Legendre nodes in polar cosine and uniform azimuth. A separate axial probe has zero integration weight. Multiply each curvature amplitude by the square root of the physical area per unit solid angle before computing time-window spectra. At each radius, compare the whole sphere, the $\ell=2, m=\pm2$ component, and the polar line. The analysis uses equal 28-unit windows and the same monopole delay. As a symmetry control, compare the stronger seed with a spherical evolution at the same coupling, spacing and boundary. A second comparison subtracts their curvature fields before taking powers. Analytic waves in six direction/sign combinations test the electric and magnetic channels. A pure spin-weighted quadrupole checks the angular normalization and integrated power. [Controls](sky_test.py) · [Angular and directional energy calculation](sky_score.py)

The original geometry and polar wave traces reproduce byte for byte through time 124 in both repeated seeded runs. The independent second-derivative estimate of axial electric curvature has a relative RMS difference of about 3–4% at radius 48. At the original coupling, radius 36 gives a whole-sphere slow-band energy ratio of 0.850 and an axial 0.220-line handedness of −0.956 in the second window. Integrating that line over the northern and southern hemispheres gives $V/I=-0.874$ and $+0.874$. Averaging those polarizations over both hemispheres nearly cancels. [Same-state stencil comparison](results/sky-comparison.csv) · [Full-sphere powers and handedness](results/sky-energy.csv)

| Stronger coupling, $G=10^{-4}$ | Radius 36 | Radius 48 |
|---|---:|---:|
| Whole-sphere slow power, late / early | 1.973 | 2.279 |
| Spherical control, same ratio | 24.59 | 47.98 |
| After subtracting the spherical field, slow power | **1.349** | **1.395** |
| After subtraction, power in the 0.220 line | 2.114 | 2.254 |
| Slow power of the $(2,\pm2)$ modes, using the original twisted field | 1.349 | 1.394 |

The exactly spherical continuum solution has no gravitational radiation. The nonzero full-sphere signal in its Cartesian simulation measures leakage from the geometry, discretization and extraction. Its late absolute slow-band powers at these radii are $2.42\times10^{-7}$ and $3.16\times10^{-7}$ in the same units as $7.32\times10^{-7}$ and $7.99\times10^{-7}$ for the twisted run. Within the two azimuthal quadrupole modes, the spherical power is below $2\times10^{-7}$ of the twisted power in both windows and at both radii. These modes carry over 99.9% of the control-subtracted slow power. Changing the angular quadrature shifts that power by at most 1.1% here. The complementary inward component has less than 0.002% of the outward slow power in the two late, subtracted measurements. The stronger run supports an outgoing quadrupole and a modest energy increase. The tenfold claim fails this measurement.

The lower-coupling run illustrates the outer-boundary limitation. At radius 48 its late interval extends outside the round-trip estimate. There the uncorrected full-sphere 0.220 power appears to rise tenfold, while the inward-to-outward slow-power ratio reaches 0.63. The quadrupole slow-band ratio there is 0.887. Counts outside the boundary estimate stay in the released tables. Extrapolation to null infinity and a long, resolved frequency sweep are still open.

## Replay

The three-dimensional evolution needs macOS, Apple Metal, a C/Objective-C compiler, Python, NumPy and SciPy. The stored fits, spectrum analysis, analytic tests, and spherical evolution run independently of Metal. The cropped state contains 63³ points on the 0.05 mesh. The complete scalar profile is in the parent repository. Each replay writes to a new output directory.

```sh
python3 replay_run.py refined /tmp/oscillon-refined
python3 horizon_spin.py engine results/witness-21.5.npz --gravity .000085
python3 spin_test.py engine
python3 launch_mass.py
python3 intrinsic_spin.py --test
python3 intrinsic_spin.py engine results/witness-21.5.npz results/witness-fit.json
python3 curvature_test.py engine
python3 radial_control.py radial-engine ../isolated-spin/reference/seed_wA145.dat
python3 summarize.py
(cd results && python3 ../wave_score.py)
python3 wave_spectra.py results
python3 far_wave.py results
python3 replay_run.py sky-strong /tmp/oscillon-sky-strong
python3 sky_test.py engine
python3 sky_score.py results
python3 sky_compare.py results
python3 source_spectra.py --figure
python3 check.py
```

The scalar preparation and proposed spin and polarization tests came from Gemini 4 Neon (Google). GPT-6.2 (OpenAI) prepared the relativistic embedding, both gravity solvers, surface diagnostics, controls and comparisons. Claude Opus 5.5 (Anthropic) identified the difference between the initial relativistic mass and the mass inferred from the flat-space scalar energy.
