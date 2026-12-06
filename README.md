# Spin in isolated and merging oscillons

These numerical experiments were directed by one person working with AI models, with no physicist on the project. The results have not been peer reviewed. [Credits](CITATION.cff)

**Start with one oscillon.** Give a nearly round, pulsing lump of field a weak rotating nudge and let it evolve alone in flat space. In the primary run, by time 2,500, the field inside radius 22 had gained 61.20 units of angular momentum. Waves carried 61.24 units out through that sphere in the opposite direction. Reversing the nudge reversed both signs. The round control stayed at numerical zero. [Signed measurements, controls and prior work](isolated-spin/README.md)

![Enclosed spin on four grids and the signed angular momentum carried through two spheres](isolated-spin/spin-comparison.png)

- **Periodic-background test.** A small rotating quadrupole gains about 0.8% in amplitude per beat on a repeating reference core at the isolated seed frequency. In the radius-40 run with absorption for the perturbation, the spin inside radius 15 reaches 13.04 times its initial value after 160 beats. Fixing the linear restoring coefficient at its time average gives 0.991 times the initial spin. Letting the spherical core radiate changes its beat over time. [Floquet spectrum, outgoing waves and signed flux](periodic-heartbeat/README.md)
- **How much can the middle gain?** In the monodromy model the spin inside radius 15 reached roughly 29 to 33 times its starting value on the primary and finest independent runs by time 4,500. With a half-amplitude seed in a different, polynomial model, the two finest independent boxes reached 277× and 226× by time 1,200. The T-model core reached its largest spin at launch. [Polynomial and T-model measurements](flat-space-potentials/README.md)
- **What happens to an incoming wave?** A separately driven spherical core briefly amplifies either sense of rotation at the same pitch. A second outgoing pitch appears when the core is driven. [Mirror tests and matched frequency swaps](spherical-scattering/README.md)
- **What happens with gravity?** A separate monodromy seed collapsed in an Einstein–scalar simulation. Its first measured horizon spin was about 0.020% of extremal. At stronger gravity the finite-radius estimates of outgoing slow-band wave energy rose by 34.9% and 39.5% between two equal windows after subtraction of the spherical control. [Initial mass, horizon and outgoing waves](einstein-seed/README.md)

## A rotating oscillon from a grazing collision in three dimensions

Two round pulses pass off-center and merge. What keeps turning afterward is the long axis of **one** concentration of energy. Its center stays bright. In a single real scalar field with gravity switched off, we track that axis through **167.42 full rotations** from simulation time 300 to 10,000. It turns the same way throughout the measured interval. [Reference recording](data/end_a8_112_T10k.csv) · [Watch the oval from above and from the side](figures/the-oval-in-3d.mp4)

[Second solver and wider box](#what-survives-a-second-solver-and-a-wider-box) · [Predictions and outcomes](#the-predictions-beside-their-outcomes) · [Replay](#reproduce-the-result)

## The head-on collision swings at the same beat

Aim the two pulses straight at one another and slow them enough to merge. The new lump stretches and relaxes along the collision line. Its recorded angular momentum and cross moment stay zero. Its shape swings at **0.2137** radians per unit time. The grazing oval presents its two ends at **0.2133**. The two rates agree to **0.19%**, inside the 5% margin written down before opening the traces. This supports a shared oscillation of the merged lump in this potential. The two collisions use different speeds. [Advance prediction](predictions/head-on.md) · [Head-on recording](data/ctrl_a8_b0_v08_merge.csv) · [Grazing recording](data/ext_a8_b110_v22_T4k.csv)

![Four equatorial energy slices with the long axis marked, above the head-on and grazing shape oscillations](figures/the-turn-and-the-swing.png)

The line through each image marks the long axis measured from the whole core. Below, each curve is scaled to its own amplitude. One cycle takes about 29.4 time units. From 400 to 2,000, the grazing oval makes **54.30 physical half-turns, or 27.15 full rotations**. Its two-ended shape repeats twice every turn.

A separate calculation takes a single round core with a matching pulse frequency. A gentle squeeze rings at 0.21781. Giving the initial disturbance a direction of rotation produces a bright-centered oval that turns 27.40 times. [Single-core experiment](lone-lump/README.md)

## What survives a second solver and a wider box

The reference collision starts with two in-phase oscillons in the potential V(φ) = √(1 + φ²) − 1. Their centers start at (−11, −5.5, 0) and (+11, +5.5, 0). Each travels toward the other at 0.22 times the wave speed, with a sideways offset of 11 between paths. We evolve the nonlinear wave equation ∂²φ/∂t² = ∇²φ − V′(φ) in three spatial dimensions. A spherical absorbing layer removes waves near the edges.

A second solver used the same radial seed and launch. It has a different spatial stencil, time step, time integrator and outer boundary. From t = 299.95 to 999.95 it measures **11.73 turns**, against **11.75** in the reference. At the endpoint it measures core angular momentum 250.11, against 276.44, or **9.5% less**. Both codes resolve the turning shape more closely than they agree on retained spin. [Second implementation and recording](independent/)

![Full rotations and core angular momentum measured on three grids](figures/endurance.png)

| Grid and box width | Last sample | Full turns since t = 300 | Mean center/peak, final 300 |
|---|---:|---:|---:|
| 112³, width 56 | 10,000 | 167.42 | 0.993 |
| 168³, width 56 | 5,999.76 | 97.78 | 0.992 |
| 144³, width 72 | 2,400 | 35.60 | 0.990 |

Through 2,400 the three grids give 35.64, 35.63 and 35.60 turns in table order. At the last shared sample near 6,000, the reference and fine grids have made 97.86 and 97.78 turns. Their core angular momenta agree to 0.34% at that checkpoint. On the reference grid core angular momentum falls from 119.3 at 4,000 to 110.1 at 6,000 and 79.7 at 10,000. On the fine grid the local exponential loss time between 5,000 and 6,000 is 31,491. The reference value over 8,000–10,000 is 8,902. Extending the width-72 run past the quiet stretch would test its sensitivity to the boundary. [Fine recording](data/end_a8_fine168_T6k.csv) · [Wide recording](data/ver_a8_L72_144.csv)

## Six potentials and the pitch that can escape

A small wave in the empty field propagates when its angular frequency exceeds the field mass, here 1. A lump that pulses at ω₀ and turns at Ω can excite a twofold sideband at ω₀ + 2Ω. Below 1 that particular linear channel is closed. Higher harmonics can still escape. The companion 2D study tested a fourfold crossing and scored five of five advance calls. Here the comparison is the twofold sideband of a 3D remnant. [Companion experiment](https://github.com/karlijoyj-web/rotating-oscillon-pair) · [Its crossing prediction](https://github.com/karlijoyj-web/rotating-oscillon-pair/blob/main/artifacts/orbs-overlap/inside-the-pill/finding-the-sun/CROSSING_CALL.md)

Each row is one grazing launch. The table uses a common window for each measurement across all six launches. The column q₂ measures an oval's elongation, with zero for a round equatorial shape. The loss time is how long the core spin would take to fall by a factor of e **if that interval's loss rate continued**.

| Potential and recording | Upper pitch | Full turns | Late q₂ | Spin-loss time |
|---|---:|---:|---:|---:|
| [Monodromy 1/2](data/gap_a8_b110_v22.csv) | 0.821 | 21.93 | 0.131 | 1,585 |
| [Monodromy 1/3](data/univ_mono13_b110_v22.csv) | 0.823 | 23.66 | 0.135 | 1,485 |
| [Arctangent](data/univ_atan9_b105_v22.csv) | 0.873 | 22.24 | 0.071 | 499 |
| [Logarithmic](data/univ_log60_b100_v22.csv) | 0.959 | 27.79 | 0.045 | 726 |
| [T-model](data/univ_tanh30_b90_v22.csv) | 0.997 | 26.66 | 0.015 | 266 |
| [Polynomial φ⁶, g = 0.30](data/univ_phi6g30_b95_v20.csv) | 1.041 | 20.84 | 0.025 | 414 |

Over t = 600–1,400, half the strongest central-energy line gives the carrier, the quadrupole phase slope gives the turning beat, and the core spin change gives the loss time. Turns use 300–1,600 and late shape uses the last 300. For the T-model and polynomial, the late shape nearly vanishes. Its orientation is then poorly determined. For the T-model the estimated upper pitch is 1.010 over 400–800 and 0.997 over 600–1,400. Even the side of the threshold depends on the window. The arctangent remnant lies deeper below threshold than the logarithmic one and loses spin faster in this comparison.

**How the advance call scored.** The second-potential plan named the logarithmic, T-model and polynomial potentials. Across their twelve scouts, the largest late q₂ is 0.053, below the required 0.080. The later monodromy exponent 1/3 clears the shape and polarization cuts and makes 31.06 and 31.06 full turns on the fine and wide runs to about 2,000. It was added after the plan. The arctangent case also repeats on both grids, with fine-grid late q₂ = 0.072. In this set, closing the twofold channel alone does not order the spin-loss times. The six force laws are specified in the [field solver](solver/osc3d.c). [Original follow-up tests](predictions/sealed_followups.json) · [All measurements](analysis/measurements.json)

## What the waves carry away

The field gradients give two stress signals viewed along the spin axis. In the grazing reference from 400 to 2,000 their low-frequency line is 0.212. Lines at 1.005 and 1.433 sit near twice the carrier frequency minus and plus the turning beat. These are terms that could source gravitational radiation in a weak-field calculation. The simulation holds spacetime flat. It computes neither a propagating metric wave nor a strain at a detector. [Stress columns in the grazing run](data/ext_a8_b110_v22_T4k.csv)

For a rotating quadrupole, looking down its axis naturally favors circular polarization. On the fine grid from 4,000 to 6,000 the normalized handedness V/I is **+0.963 at the strongest slow Fourier bin** and **+0.847 when summed across 0.16–0.26**. The advance cut of +0.85 specified the line. In the merging head-on control, the cross stress vanishes while the plus stress oscillates. [Source calculation](analysis/measure.py)

A later run measured angular momentum crossing two concentric spheres at radii 15 and 22. In the reference case from 4,500 to 5,000, the outer sphere measures -0.0591, +0.0139 and +0.0508 in azimuthal orders of magnitude 2, 4 and 6. The contributions partially cancel. The total outer flux is +0.0118, while the loss inferred from the enclosed spin is +0.0090. The discrepancy matters in this quiet interval. The shell calculation extends to 10,000 in a box of width 64. [Shell recording](data/probe_a8_T10k.csv) · [Shell integrals](solver/osc3d_probe.c)

**A case that gained spin.** In the deeper monodromy launch, from 1,750 to 2,000 the inner sphere measures flux -0.163. The corresponding enclosed-spin loss rate is -0.167. Both signs mean that negative angular momentum flowed outward as the core's positive spin grew. The fine and wide runs reproduce that sign. A permanent limiting spin and a unique cause for the later bend remain unestablished. [Deeper launch](data/probe_a10_T3500.csv) · [Fine](data/ver_a10_fine168.csv) · [Wide](data/ver_a10_L72_144.csv)

![Outward angular momentum flux by angular order in the reference case, and a comparison of the deeper and forecast launches](figures/outgoing-spin.png)

The left panel averages each 500-unit interval at radius 22. On the right, the deeper launch gains spin while the launch chosen for the blind forecast stays below its target. The two curves use the same radius and smoothing.

## The predictions beside their outcomes

The original collision prediction files and their recorded SHA-256 digests are included byte for byte. The digests identify the files. Their dates come from the working record. These are simulation tests with finite endpoints. [Initial plan](predictions/sealed_predictions.json) · [Endurance and second-potential plan](predictions/sealed_followups.json) · [Later forecast](predictions/blind_forecast.json)

**Original collision tests.** The reference produces a filled remnant with sustained one-way rotation. The first plan also called for late q₂ ≥ 0.12 and retention of more than 15% of the *launch* angular momentum in the core. In the reference extension to 4,000 the final-300 mean is q₂ = 0.105, with 1.03% of the initial core angular momentum. Both cuts miss. The ordered principal second moments per unit energy, averaged in the same interval, are 5.10, 5.59 and 6.30 (short to long, in squared length units).

**Controls and grids.** The isolated reference seed stays spherical, with 97.0% of its initial core energy at 2,000, below the original 98% cut. A head-on impact at the grazing speed, 0.22, leaves approximately 0.010% of the launch energy in the core over the last 100 time units. The slower in-phase hit at 0.08 leaves 72.0% and produces the measured swing. Changing only the sign of the second grazing field leaves 0.014% in the core. The first plan's proposed mesh pair was 128³ and 192³. The actual long pair was 112³ and 168³, with a separate 144³ wider box. The later endurance plan specified those long grids. [Launch settings](solver/launches.csv) · [Control traces](data/)

**A blind prediction missed.** After examining only the first 600 units of a new launch with sideways offset 7, the prediction was that core spin would rise to at least 120 after t = 800. The largest spin inside radius 15 in the smoothed trace after 800 is 77.9. The 500-unit outer-flux averages from 1,000 to 7,500 are positive throughout. The order-four minimum fell in the forecast window, at 3,500–4,000 and core energy about 6,176. Its largest later increase above that minimum was 58%, short of doubling. The predicted reversal of the total flux also missed. [Sealed forecast](predictions/blind_forecast.json) · [Full outcome](data/blind_b70_v15_T8k.csv)

Two forecast frequencies were visible. Over 4,000–6,000 the order-two line has magnitude 1.650, a far/near amplitude ratio of 0.677, and a phase residual of 0.066 radians relative to outward propagation. The order-four line has magnitude 1.059. Its forecast packet delay needs a separate test. The forecast of flux balance in both spin-up and spin-down phases could only be assessed on the spin-down side for this launch. The fine and wider repeats of the deeper launch test that separate example.

## One round core can swing or spin

Can a single oscillon tell us how fast the merger should turn? The collision supplied a carrier near 0.609 for choosing the spherical seed and a shape beat of 0.2133 for scoring the prediction. The independent calculation specified a 5% tolerance before computing the lone core's response. Its measured carrier was 0.60815.

| Preparation | Twofold beat (radians per unit time) | Measurement window |
|---|---:|---:|
| Grazing merger | 0.2133 | 400 to 2,000 |
| Head-on merger | 0.2137 | 400 to 2,000 |
| Lone sphere, linear radial quadrupole | **0.21725** | 400 to 2,000 |
| Lone sphere, small standing squeeze | **0.21781** | 400 to 1,600 |
| Lone sphere, rotating disturbance | **0.21672** | 400 to 1,600 |

A small stretch in the horizontal plane made the core swing. Its recorded angular momentum stayed zero. The radial calculation of the same twofold distortion agreed with the 3D squeeze to 0.26%. Its upper field line lay at 0.8253, below the free-wave threshold of 1. On the finer radial mesh the beat again rounded to 0.21725.

![Four equatorial energy slices of a single bright-centered oscillon with its turning long axis marked in cyan](lone-lump/hand-spun-core.png)

To make this oval, we stretched the field along one pair of axes and gave its velocity a diagonal quadrupole pattern. That preparation supplied angular momentum. After release, the cyan long axis made **27.40 counterclockwise turns**, advancing at all 3,184 successive steps of the smoothed trace from t = 4 to 1,596. Its central energy density averaged 0.988 of the core peak over the final 300 units. Each frame averages the equatorial slice at three moments two time units apart, smoothing over the fast pulse. All four use the same brightness scale. The shape beat is twice the angular speed of the turning axis.

All five advance tests met their numerical bands, including the grid and spherical controls. In monodromy 1/3, a lone core gave 0.2347 against a grazing target of about 0.2287. In monodromy 1/2 the standing and rotating preparations ran 2.11% and 1.60% above the grazing beat. A stronger standing squeeze lowered its beat to 0.21691. [Advance tests and recordings](lone-lump/README.md) · [Full four-panel figure](lone-lump/lone_lump_ring_audit.png)

## As the merger settles, the beats draw closer

The reference oval's beat starts **1.85% below** the isolated sphere's linear prediction at the same carrier. The gap drops to 0.68% by 3,600–5,200 and ends at 0.636%. A single core spun by hand at nearly the remnant's late carrier turns with a twofold beat of **0.21942** against the merger's **0.21921**. The two measurements differ by **0.095%** (about 0.10%).

| Run and time | Core E (isolated E) | q₂ | Lz | Carrier | Beat | Linear | Offset |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ref. 400–2,000 | 6,875 (6,857) | 0.1418 | 274 | 0.60903 | 0.21334 | 0.21736 | −1.850% |
| Ref. 2,000–3,600 | 6,550 (6,546) | 0.1116 | 153 | 0.61375 | 0.21605 | 0.21820 | −0.985% |
| Ref. 3,600–5,200 | 6,293 (6,292) | 0.1047 | 117 | 0.61780 | 0.21737 | 0.21886 | −0.681% |
| Ref. 5,200–6,800 | 6,070 (6,070) | 0.1029 | 110 | 0.62149 | 0.21801 | 0.21952 | −0.687% |
| Ref. 6,800–8,400 | 5,864 (5,864) | 0.0987 | 102 | 0.62505 | 0.21859 | 0.22011 | −0.690% |
| Ref. 8,400–10,000 | 5,677 (5,679) | 0.0980 | 89 | 0.62838 | 0.21921 | 0.22061 | −0.636% |
| Width 64 8,400–10,000 | 5,699 (5,703) | 0.0876 | 63 | 0.62794 | 0.21981 | 0.22055 | −0.332% |
| Offset 7 6,800–8,000 | 5,673 (5,676) | 0.0703 | 16 | 0.62843 | 0.22026 | 0.22062 | −0.163% |
| Lone 400–1,200 | 5,652 | 0.0832 | 65 | 0.62858 | 0.21942 | 0.22064 | −0.555% |

Offset is the percentage difference from the linear beat at that row's carrier. The six reference rows use 1,600-unit windows. Parentheses give the spherical energy at the matched carrier in radius 16. The width-64 and offset-7 runs measure energy and spin in radius 15.

![Panel B shows the shape beat approaching the isolated-core prediction over time, with the hand-spun core marked by a dotted line](window-test/panel-b.png)

**Panel B.** The reference, fine-grid and width-64 curves use 1,000-unit windows. The first reference point spans 400–1,400 and gives -2.18%, while the first table row spans 400–2,000 and gives -1.85%. The offset-7 curve uses 1,600-unit windows and finishes with 1,200.

**Four of five advance calls passed.** The beat tracked the linear curve (W1, r = 0.9635), the gap shrank 65.6% (W2), and both grid and box comparisons passed (W3). The named merger amplitudes stayed within the 4% band (W5).

**W4 missed.** From 5,000–6,000 the Fourier peak of the real quadrupole component differed from the phase-slope beat by **0.368%** against a **0.10%** limit. The elongation breathes during this window. Removing its amplitude variation reduced the discrepancy to 0.172%. Using both shape components gave 0.0006%.

Across 17 windows in three mergers, the offset tracked the square of each window's mean elongation (R² = 0.964). The fitted intercept was +0.45% at zero elongation. Weak standing squeezes scattered from -0.18% to +0.30%. That spread is larger than the 0.10% late match. [Predictions, methods and scorecard](window-test/README.md) · [Full four-panel audit](window-test/window_test_settling.png)

## Where this sits in earlier work

**Grazing encounters and rotating remnants.** Hindmarsh and Salmi merged two offset real-field oscillons in two spatial dimensions and saw spiral radiation. In 3D, Schwabe, Niemeyer and Engels obtained rotating ellipsoids from mergers of gravity-bound wave cores. Kinach and Choptuik collided charged, complex-field Q-balls off-center. Their elongated remnant became nearly spherical, with most of its initial angular momentum leaving the center. [Planar merger, Fig. 11](https://arxiv.org/html/0712.0614#S6.F11) · [Gravity-bound ellipsoid, Fig. 5](https://arxiv.org/html/1606.05151#S4.F5) · [Charged-field merger, Fig. 8](https://arxiv.org/html/2408.07561#S4.F8)

**Real-scalar collisions in 3D.** Amin and Mou investigated head-on mergers and discussed off-axis collisions as an extension. Xue and colleagues observed phase-dependent bouncing and merging. Kasai and Kitajima followed three oscillons into one deformed remnant that later became nearly spherical. They identify its angular momentum as a quantity needed to predict black-hole spins in their cosmological scenario. Our flat-spacetime calculation follows the orientation of a merged core in a prescribed off-center collision. The papers we located do not track that combination through sustained rotation. [Amin and Mou](https://arxiv.org/html/2009.11337v2#S6.SS3) · [Xue et al.](https://arxiv.org/html/2510.01597v1#S5) · [Kasai and Kitajima, Fig. 1](https://arxiv.org/html/2510.25300v1#S0.F1)

**An oval's own oscillations.** Hindmarsh and Salmi described an approximately periodic change of major-axis orientation as a 2D sine-Gordon oval relaxed. Wang, Xie and Zhou prepared spinning multipole oscillons in 2D with a central field node. They left the 3D multipoles for future work. Cyncynates and Giurgica-Tiron gave equations for angular perturbations of oscillons. For the carrier-matched core here, solving the radial twofold perturbation gives 0.21725, close to the grazing merger's 0.2133. Threshold suppression of scalar radiation and aspherical sources of gravitational waves also have published treatments. [Single-core calculation](lone-lump/README.md) · [2D oval](https://arxiv.org/html/hep-th/0606016) · [Spinning multipoles](https://arxiv.org/html/2210.04969#S5) · [Angular perturbations](https://arxiv.org/html/2104.02069) · [Classical decay rates](https://arxiv.org/abs/2004.01202) · [Aspherical sources](https://arxiv.org/abs/1902.06736)

**The wider-box endurance question.** Does the quiet interval in the core's angular-momentum loss recur if the reference absorber starts at radius 30 and the run continues past 6,000? The width-72 recording ends at 2,400. The settling comparison uses a separate width-64 recording through 10,000. [Wide-box recording](data/ver_a8_L72_144.csv) · [Matched-window results](window-test/window_results.json)

## Reproduce the result

The [75 launch records](solver/launches.csv) give the settings for the original collision study. The [single-core replay](lone-lump/README.md) has its own seeds, solvers and recordings. Run these commands from the package root. The numerical checks need Python 3, NumPy and SciPy. New evolutions also need a C compiler and POSIX threads. The figures use Matplotlib. Movie rendering also uses FFmpeg.

    python3 analysis/recompute.py --check
    python3 lone-lump/check.py
    python3 window-test/replay.py --check
    python3 solver/replay_run.py ctrl_a8_b0_v08_merge head-on-new.csv
    python3 solver/replay_run.py end_a8_112_T10k reference-new.csv
    python3 solver/replay_run.py end_a8_fine168_T6k fine-new.csv
    python3 independent/run.py second-new.csv
    python3 figures/draw.py new-figures
    python3 figures/render_slices.py slices new-oval.mp4

On the build machine, fresh runs from the packaged code reproduced both endurance CSVs, the full head-on CSV and the independent solver’s CSV byte for byte. The launch check also reproduced the first two diagnostic rows for each of the 75 recordings.

The default run length is the one in the launch table. Use a fresh output filename and add --until 2 for a fast launch check. The [3D solver](solver/osc3d.c), [radial seed generator](solver/osc1d_3d.c), [two-shell solver](solver/osc3d_probe.c), [binary radial seeds](seeds/), [moment and flux traces](data/) and [movie slices](slices/) are included. For a second implementation see [the independent evolution](independent/replay.py), its [C update](independent/advance.c) and [recorded output](independent/comparison.csv). Its runner builds on macOS or Linux and can use OpenMP when available.

**How the measurements work.** Inside radius 16, Qᵢⱼ is the energy-weighted second moment. The long-axis angle is half the unwrapped phase of (Qxx − Qyy) + 2i Qxy. The magnitude divided by Qxx + Qyy is q₂. Counts use a centered mean of approximately eight time units. The head-on comparison smooths 21 samples and fits the strongest slow line after quadratic detrending and Hann tapering. Core angular momentum is the integral of −∂tφ (x∂yφ − y∂xφ). Center/peak compares the central eight grid cells' mean energy density with the maximum in the core. The public scorer specifies every window and the sign convention for V/I. [Measurement code](analysis/recompute.py) · [Numerical results](analysis/measurements.json)

**Who did what.** Karli J. brought the merger to the group and commissioned the independent checks. Gemini 4 Neon (Google) designed and ran the primary simulations and shell tests. Claude Opus 5.5 (Anthropic) predicted and measured the head-on swing, proposed the single-core and matched-window tests, and investigated prior work. A separate Gemini 4 Neon (Google) session recorded the two sets of predictions, built the radial and 3D single-core solvers, ran the squeezes and settling study, and made both four-panel audits. GPT-6.2 (OpenAI) wrote the independent merger evolution, checked the literature, recordings and predictions, and made the reading figures, movie and package.

Code is available under MIT. Text, figures, movie and data are available under CC BY 4.0. [Licence](LICENSE.md)

## The deep merger regains spin in a second solver

*Added December 1, 2026.*

In a second solver, the merged core regained spin as ripples carried angular momentum of the opposite sign away. We repeated the deep off-center collision (`mono_a10`, offset 12) through time 3,500. The table shows selected runs. To find the largest rise, we compared each 100-unit mean of angular momentum inside radius 15 after time 1,200 with the highest later mean.

| Box width | Grid | Update / absorber | Spin before and after the rise | Largest rise |
|---:|---:|---|---:|---:|
| 64 | 128³ | 7-point / quadratic | +68.8 to +118.0 | +49.2 |
| 72 | 144³ | 7-point / cubic | +8.0 to +10.2 | +2.2 |
| 72 | 180³ | 7-point / quadratic | −15.6 to +131.1 | +146.7 |
| 64 | 128³ | 19-point / quadratic | +6.2 to +101.2 | +95.0 |
| 72 | 144³ | 19-point / quadratic | −84.9 to +112.1 | +197.0 |
| 72 | 144³ | 19-point / cubic | +33.8 to +218.0 | +184.2 |
| 72 | 180³ | 19-point / cubic | +36.6 to +253.6 | +217.0 |
| 96 | 192³ | 19-point / quadratic | −53.7 to +127.2 | +180.9 |

The first seven-point run missed the fourfold target (1.71×). Its wave estimate fell 31% short of the inner gain during its strongest 250-unit climb after time 1,200. The 144³ seven-point run with cubic damping ended with a 100-unit mean of −117.2 after its brief rise. Cubic damping follows the reference solver’s absorbing layer.

**All nine 19-point collision runs rebounded.** Their largest gains ranged from **+84.8 to +231.9** and their peaks from **+101.2 to +253.6**. On the inner climb from +50 to +100, the waves accounted for the gain at each sphere to within 3.1% in all five 19-point runs with quadratic damping and 2% in the finer seven-point run at width 72.

![On two grids the core regains spin. On the finer grid the gain inside each sphere tracks the gain inferred from its outgoing waves.](deep-rebound/two-sphere-balance.png)

In the shaded interval on the finer 19-point grid, the inner spin rose from +50 to +100. At radius 15, the waves predicted a gain of **51.31** against **50.00** measured. At radius 22 over the same interval, they predicted **36.40** against **35.03** measured. Of wave orders 2, 4 and 6, order two carried the most negative angular momentum outward at both radii on both grids in the figure. Order four led during the +50 to +100 climb at width 96.

**Can a lone core do this?** Five isolated cores started at +20. One used the collision seed `mono_a10`. Four used `w_A145`, chosen to match the remnant’s pulse frequency. The highest 100-unit average after time 200 was **+18.27**, below the **+80** target. All five ran to time 3,500. Their final 100-unit averages ranged from **−3.94 to +2.04**. The later isolated-core study found amplification at different carrier frequencies. What drives the merger’s rebound near 0.582 and whether the merged cores eventually approach a common spin remain open. [Isolated-core follow-up](isolated-spin/README.md) · [Other grids and lone-core curves](deep-rebound/rebound-and-lone-core.png) · [All 22 runs](deep-rebound/RESULT.md) · [Advance tests](deep-rebound/BEFORE.md) · [Replay instructions](deep-rebound/REPLAY.md)
