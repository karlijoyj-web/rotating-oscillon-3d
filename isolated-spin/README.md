# An isolated oscillon amplifies a weak rotating deformation

December 4, 2026. Numerical study in three spatial dimensions, in flat spacetime.

A nearly spherical real scalar field starts with a small rotating quadrupole and evolves alone. For the monodromy exponent α = ⅓ and initial carrier frequency ω₀ = 0.53320, angular momentum accumulates near the center while outward radiation carries angular momentum of the opposite sign. Reversing the seed reverses both signs. Two independently implemented evolutions reproduce the transfer. The increase refers to enclosed orbital angular momentum, measured about the initial center. The moment of inertia and shape evolve with it.

![Enclosed spin on successive grids for two isolated cores and signed angular momentum crossing the two measurement spheres.](spin-comparison.png)

## Where the angular momentum goes

In the primary 112³ run the spin inside R = 15 grew from +7.890 to +69.289 by time 2,500. For each radius the table compares the change inside the sphere with the time integral of the outward flux through its surface. A negative flux represents positive spin gained inside. The final column is |ΔL + ∫Φ dt| / |ΔL|.

| Radius | ΔL inside | ∫Φ dt outward | Residual |
|---:|---:|---:|---:|
| 15 | +61.399 | −62.639 | 2.02% |
| 22 | +61.204 | −61.237 | 0.054% |

These are raw endpoints and trapezoidal integrals from t = 0 to 2,500. The independent 192³ run also closes the budget inside both surfaces during 500–1,500. At R = 15 it gains +40.03 and the outward integral is −40.48. At R = 22 the values are +40.68 and −41.09. The latter comparisons apply a centered 101-sample mean to spin and flux before measuring the common interval. The most prominent order-two wave in the measured propagating band turns opposite to the core.

On that 192³ grid, halving the field perturbation and reversing its handedness gives a quarter of the initial spin with the opposite sign. Fits of log |L| over 500–1,500 agree to 0.12% for the two amplitudes. The corresponding rate differences are 3.30% in the primary α = ⅓ run and 7.01% for the independent α = ½ run at 192³. The exactly round control on 112³ keeps |L| below 3.3 × 10⁻¹³. The full- and half-amplitude reflection tests at 112³ can be compared sample by sample. Growth rates over a finite window provide numerical evidence for small-amplitude amplification. The radial background radiates and its frequency changes. A separate calculation at the archived seed frequency finds about 0.8% quadrupole amplitude growth per beat on a periodic reference core. [Periodic background, outgoing boundary and signed current](../periodic-heartbeat/README.md)

## Resolution and duration

Raw L inside R = 15 at nominal time 2,500 follows below. The independent solver samples at t = 2,500 − Δt/2. Its spatial series holds the full box width at 64 and Δt at 0.125. The primary entries use a fourth-order axial stencil. The independent entries use a second-order 19-point stencil with an isotropic leading error.

| Initial carrier | Primary 112³ | Independent 112³ | 144³ | 192³ | 256³ |
|---|---:|---:|---:|---:|---:|
| α = ⅓, ω₀ = 0.53320 | +69.29 | +306.16 | +257.41 | +160.98 | +116.87 |
| α = ½, ω₀ = 0.55300 | +41.50 | −3.70 | +26.70 | +33.63 | +42.39 |

The first seed started near +7.9 on every grid. Refining the primary solver to 144³ gave +65.12. Its width-76 test, with 128³ cells and an absorber starting at R = 32, gave +76.39. That run changed both box size and grid spacing. For the second seed, independent 192³ time refinement from Δt = 0.125 to 0.0625 changed the endpoint from +33.63 to +35.58. On 256³ it started at +15.53. The coarse reversal and the differences between successive grids limit the precision of the endpoint.

For the first seed, refining the independent grid lowered the **enclosed angular momentum** at t ≈ 2,500 from +306.16 to +116.87. The **growth rate**, fitted as the slope of log L over 500–1,500, was 1.763, 1.571, 1.330 and 1.087 in units of 10⁻³ per unit time on the four grids. Each of the last two refinements changed that rate by about 0.24 × 10⁻³. The primary solver gave 0.714 and 0.666 in the same units on 112³ and 144³, changing both spatial and time steps. Both implementations resolve amplification. A converged early growth rate remains open.

The first seed was also followed to 4,500. The primary 112³ run finished at +228.32, 28.94 times its initial value. The independent 192³ and 256³ runs finished at +267.56 (34.07×) and +259.30 (32.94×). On 256³, the same-radius spin and wave budgets in 500–1,500 agree within 0.28% at both surfaces for the first seed and within 0.67% for the second. In the final 1,000 time units, unwrapping the complex energy quadrupole and dividing its phase by two gives 17.65 full axis rotations in the primary run and 17.55 on the independent 256³ grid. Their smallest fractional elongations during the interval were 0.097 and 0.121. The recordings end while the oval is still rotating. Its eventual lifetime and asymptotic spin remain open.

## Which cores grow

The dimensionless potential is V(φ) = [(1 + φ²)^α − 1]/(2α), with vacuum mass one. The independent 3D seeds are copied from the primary experiment. For a background φ₀(r,t), the radial quadrupole w = r δφ₂ obeys w_tt = w_rr − [6/r² + V″(φ₀)]w in the undamped interior. Its real and imaginary components represent the two azimuthal quadratures. We reran the small-perturbation scan from source.

For α = ½, the sampled core at ω₀ = 0.55300 gained linear-mode spin at +6.76 × 10⁻⁴ per time unit in the 500–1,250 log-rate estimate. A 0.56261 preparation gave +4.29 × 10⁻⁴ in that window and −4.29 × 10⁻⁵ in the next. Samples at 0.5383 and 0.56789 had negative rates. At 0.5489 and 0.4693 the endpoint test for a logarithmic rate failed and the code printed its fallback value of zero. The location of the lower transition between the usable 0.5383 and 0.5527 samples remains open. For α = ⅓ the 0.53320 seed gave +1.1285 × 10⁻³. The 0.4929 preparation also grew, and those at 0.5600 and 0.4629 decayed. The scans differ in relaxation duration and measurement window. They locate examples on either side of changes of sign. They leave the exact edges, any additional windows, and a microscopic explanation in terms of a specific radiation zero unresolved. [Broad scan](radial-scan.txt) · [Radial refinements and time windows](radial-checks.txt)

The radial verification prints a flux at R = 24 alongside a bulk spin at R = 16. Angular momentum stored between those radii contributes to the difference. The conservation numbers above use matched surfaces in full 3D. [Method and replay](REPLAY.md)

## Predictions and limits

The original joint prediction file has SHA-256 `2ae3593cd8f75152c6c68ed1055eb3f65c6d726931ed8b8b9597660d4d37e8b2`. The public copy uses neutral labels for two 2D sections and preserves every prediction verbatim. The independent simulations and refinements followed the primary results. [Predictions](reference/sealed_whale_predictions.json) · [Public checksums](reference/SHA256SUMS)

- **B1, weak rotating seeds.** Both monodromy models have growing radial preparations and 3D examples. The first seed has opposite-sign and reduced-amplitude controls. The later independent four-sign comparison fills the missing reflected half-amplitude run for that seed. The original scan substituted log and arctangent models for the proposed φ⁶ model. The half-power 3D suite sampled two signed amplitudes. These are partial coverage of the original matrix.
- **B2, merger-sized bar.** The `w_A145` big-bar run began at q₂ = 0.203 and L = +1,380, and reached +162 at t = 2,500. The seal specified L ≈ 80–200 and t = 3,500. This case shows decay for its actual preparation. The specified test remains open.
- **B3, squeezed core.** The radial stretch began at +73.84, peaked at +132.58 and ended at +95.85. The polar squeeze began at +36.02 and ended at +28.50. Both used t = 2,500 and changed the initial core relative to the proposed +20 seed. The radial stretch’s transient gain exceeded +40, while its start-to-end gain was +22.01. The original +40, two-shell 5% criterion at the specified preparation and duration remains unverified.

The earlier merger regained spin near a different carrier frequency. The isolated examples add a distinct initial-value problem to this repository. We have yet to establish what drives the merger at its measured energy and frequency. [Earlier merger and matched isolated controls](../deep-rebound/RESULT.md)

## Relation to earlier work

Koutvitsky and Maslov computed parametric instability bands of localized, real-field pulsons in a logarithmic potential. Cyncynates and Giurgica-Tiron developed the Floquet equations for nonspherical perturbations of 3D oscillons and discussed how stability can depend on the angular sector. Van Dissel, Pujolàs and Sfakianakis observed the fragmentation of radially excited sine-Gordon oscillons under nonspherical perturbations. [Pulson stability](https://arxiv.org/abs/hep-th/0510097) · [Angular perturbations, Appendix C.3](https://arxiv.org/html/2104.02069#A3.SS3) · [Oscillon spectroscopy](https://arxiv.org/abs/2303.16072)

Wang, Xie and Zhou prepared rotating multipoles in a planar real scalar field. Levkov and Maslov computed profiles and properties of 3D monodromy oscillons. Zhang, Jain and Amin obtained intrinsic spin in a polarized vector field. The narrower contribution here is a time-resolved measurement of **seeded orbital angular-momentum amplification in an isolated, nearly spherical 3D monodromy oscillon**, with same-radius flux accounting, signed controls and independent evolution. In the primary literature examined for this update we did not locate that combined measurement. Priority remains open. [Planar rotating multipoles, §4](https://arxiv.org/html/2210.04969#S4) · [Monodromy oscillons](https://arxiv.org/abs/2306.06171) · [Vector oscillons](https://arxiv.org/abs/2111.08700)

Gemini 4 Neon (Google) developed the primary experiment and radial scans. GPT-6.2 (OpenAI) developed the independent evolution, reran the radial calculations, checked the literature and measured the two-surface budgets and shape rotations. Claude Opus 5.5 (Anthropic) proposed the large-bar control, requested the finer independent grid, and rechecked the quoted numbers from the raw traces and the Lean file. Karli J. commissioned the cross-check. [Raw data, analysis, Lean source and reproduction commands](REPLAY.md)
