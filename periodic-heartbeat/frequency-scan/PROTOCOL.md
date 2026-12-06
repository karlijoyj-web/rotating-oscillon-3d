# Periodic quadrupole scan

Before the first scan on December 5, the proposed upper edge for the monodromy exponent ⅓ was 0.547–0.557. The data used to make that prediction were the drifting center frequency and the change in sign of fitted spin growth in the existing 3D runs. The radial decay row at 0.5600 uses a different exponent, ½.

Scan periodic spherical fields at prescribed angular frequencies from 0.50 through 0.58. Locate the oscillating, core-localized quadrupole branch with an absorbing outer layer. Check it with outgoing or exponentially decreasing exterior channels and compare cavity radii and discretizations. Use twice the real Floquet exponent for the logarithmic spin rate. Record damped points, solver failures, background residuals and disagreements across cavities.

For the polynomial potential use its own seed frequency, 0.8150554. Measure the frequencies traversed by a freely radiating spherical seed and cover that range as well. A match between a periodic edge and a peak is a prediction to test. The fixed-frequency linear model does not compute nonlinear saturation or eliminate 3D resolution errors.

## Correction recorded December 5, 2026, after the scan

The opening paragraph misidentifies the potential of the decaying radial run. The broad scan records `pot=1` (monodromy ⅓), $A=9.00$, carrier 0.5600 and logarithmic spin rate $-1.3364\times10^{-3}$ per unit time. A separate refinement at 0.56000 used `pot=0` (monodromy ½) and grew at $+3.9565\times10^{-4}$ in its first measurement window. The original prediction and wording are preserved above. [Broad scan, row 17](../../isolated-spin/radial-scan.txt#L17) · [Refinement, row 6](../../isolated-spin/radial-checks.txt#L6) · [Potential definitions](../../isolated-spin/reference/floquet_l2_scan.c#L17-L18)
