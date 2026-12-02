# Ringing one oscillon

The target came from a grazing merger. The test used a separate spherical oscillon, selected for its carrier frequency, and calculated its response to a quadrupole perturbation. The response was measured after a single initial disturbance. The evolution had no subsequent driving force.

## Five advance tests

The working prediction file recorded its five calls at 23:25 UTC on 1 December 2026. Its SHA-256 is `e40753fb0a91626bcbd8b9ef59f875d82babece81eed73196f1cc9fd75aa74c9`. The public JSON substitutes a model credit in the author field. All other bytes, including the targets and criteria, match the working file. The public file's SHA-256 is `9542de9884142ab6aae72d335eb5cae0c068238f3c65a53b86ff42b4bc4ab120`. [Advance calls](prediction-public.json)

| Call | Test | Recorded outcome |
|---|---|---|
| P1 | Standing squeeze of a core at carrier 0.609 ± 0.003. Beat within 5% of 0.2133 and negligible spin. | The relaxed radial seed had carrier 0.60815. The 3D standing squeeze gave 0.21781 and recorded zero angular momentum. |
| P2 | Radial linear quadrupole below the free-wave threshold. Beat within 2% of the standing squeeze and 5% of the grazing target. | At radial spacings 0.05 and 0.025 the linear beat rounded to 0.21725. The upper line in the perturbation field was 0.82533. The radial and 3D standing beats differed by 0.26%. |
| P3 | Give the lone core a rotating perturbation. Obtain a filled center and one-way rotation, within 2% of P1 and 5% of the grazing beat. | The phase slope was 0.21672. The long axis made 27.40081 full turns on the full smoothed recording. Its late mean central-to-peak energy density was 0.98826. |
| P4 | Halve the squeeze, refine the mesh, widen the box. Each beat shifts by less than 1%. The spherical control keeps q₂ below 0.0001. | Halving the squeeze shifted the beat by 0.0047% in the shared 400 to 1,200 window. On the 112³, 168³ and width-72 grids the beats were 0.217445, 0.217452 and 0.217264 over 100 to 550. The control recorded zero q₂ and zero spin through 800. |
| P5 | Use monodromy 1/3 with a carrier near 0.594. Predict its grazing beat of about 0.2287 to within 5%. | The radial seed had carrier 0.59398 and a beat of 0.23472, 2.63% above the target. |

The radial calculation evolves the spherical background and its linear angular perturbation with degree 2. The radial wave equation includes the angular term 6/r² and the potential curvature evaluated on the time-dependent background. The strongest slow line in the linear energy quadrupole sets the reported beat. We also measure the upper line directly from the perturbation field at radii 2 and 4. These are finite-duration measurements. [Radial solver](radial_l2.c) · [Full diagnostic figure](lone_lump_ring_audit.png)

## Counting physical turns

The rotating preparation adds an x² − y² pattern to the field and a 2xy pattern to its initial velocity. It begins with positive angular momentum. For each recorded energy tensor in radius 16, form Z = (Qxx − Qyy) + 2i Qxy. Average 17 successive samples, unwrap the phase of Z, then divide its accumulated change by 4π for full physical rotations. One turn of the long axis gives two cycles of Z.

| Quantity | Samples or window | Result |
|---|---|---:|
| Full count | Smoothed sample centers 4 to 1,596 | 27.40081 full turns |
| Direction on full trace | 3,184 successive smoothed steps | 3,184 counterclockwise |
| Count in the frequency-fit window | Input 400 to 1,600, smoothed centers 404 to 1,596 | 20.58568 full turns |
| Twice the rotation rate | Phase slope on the fit window | 0.21672 rad/time |
| Mean core angular momentum | 400 to 1,600 | +75.67 |
| Mean central-to-peak energy density | 1,300 to 1,600 | 0.98826 |

The stronger standing squeeze (ε = 0.10) reached late q₂ = 0.1058 and a beat of 0.21691. The comparison with the grazing target depends on the core's state at the time of measurement. [3D recordings](runs3d/) · [Radial recordings and seeds](radial_scan/) · [Energy slices](slices/) · [Original measurements](results_summary.json)

## Replay

From the package root, the following command rescans the radial and Cartesian recordings, checks the five numerical predictions, and prints the full-trace turn count. Add `--json` for the values before rounding. The center-to-peak energy ratio supplies the separate filled-core diagnostic for P3. The original fit-window scorer and figure script run from this subdirectory. [Fit-window scorer](score_predictions.py) · [Four-panel figure script](render_lone_ring.py)

    python3 -B lone-lump/check.py

To repeat the nonlinear spinner from its saved radial seed, run these commands **from this subdirectory**. The example uses a new output folder. The 3D solver uses C, the math library and POSIX threads.

    mkdir single-core-replay
    cc -O3 osc3d_ring.c -pthread -lm -o single-core-replay/ring
    single-core-replay/ring radial_scan/m12_A1140_seed.dat 0 112 56 0.05 1600 2 0.05 0.8253 single-core-replay/chiral.csv 16

The positional arguments after the seed specify potential, grid size, box width, time step, duration, preparation, squeeze amplitude, initial velocity scale, output CSV and thread count. Preparation 0 leaves the core spherical, 1 gives a standing squeeze and 2 gives a rotating disturbance. The velocity scale sets the initial kick. A fine standing run uses grid 168, width 56 and time step 0.04. The wider standing run uses grid 144, width 72 and time step 0.05. The 3D solver writes the requested output path.

To repeat the linear calculation from the released peak profile, build the radial solver in the same new folder. Its replay option reads the radius, field and field velocity from the seed and then starts the original perturbation evolution. The Gaussian relaxation path is also included. The two fine-grid arguments that change are the filename `m12_A1140_fine_seed.dat` and time step 0.005. For monodromy 1/3 use `m13_A1000_seed.dat` and time step 0.01.

    cc -O3 radial_l2.c -lm -o single-core-replay/radial
    single-core-replay/radial --seed radial_scan/m12_A1140_seed.dat 2000 single-core-replay/linear 0.01
    python3 -B draw_spin.py single-core-replay/hand-spun-core.png
