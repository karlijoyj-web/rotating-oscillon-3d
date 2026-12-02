# Reproduce the independent spin-rebound checks

Run the commands from this directory. The replay uses Python 3, NumPy 2, a C compiler, Matplotlib and Pillow. On macOS the build uses an existing Homebrew OpenMP runtime if available. The update also runs serially. The saved runs used an Apple M4 Max, Python 3.14, NumPy 2.4.2 and Matplotlib 3.10.8.

## Read the saved evolutions

```sh
python3 -B verify.py
python3 -B score.py --out /tmp/recomputed-spin-scores.json
```

The verifier checks every payload against the manifest, scores all 22 independent traces and three reference traces, tests the probes on exact fields and renders both figures. Add `--pixels` to compare exact pixels on a matching font and Matplotlib installation. Add `--full` to evolve the primary seven-point merger, the width-72 nineteen-point merger with reference damping, and the pulse-matched lone core all the way to 3,500 in a temporary directory. It compares all recorded columns with the included traces.

## Run a single case

```sh
mkdir my-rebound
python3 -B run.py merger my-rebound/width72.csv --n 144 --width 72 --steps 10 --operator isotropic --absorber reference
python3 -B run.py matched my-rebound/lone.csv --n 128 --width 64 --steps 10
```

`--steps` sets the even number of field updates per simulation time unit. `isotropic` selects the nineteen-point spatial stencil. `seven` selects the original independent seven-point code. The one-cell-thick outer cube boundary is fixed at zero in both cases. Outputs record native midpoint times. The first row records the initial field and velocity at time zero. A file is made available at the requested path once the run has finished.

## Rebuild every trace

```sh
mkdir my-full-replay
for lane in collisions isolated refine_collision refine_single methods64 methods72 method_single iso_refinement
do
    python3 -B suite.py "$lane" my-full-replay
done
python3 -B score.py --runs my-full-replay --out my-full-replay/scores.json
python3 -B figure.py my-full-replay/overview.png --runs my-full-replay
python3 -B balance_figure.py my-full-replay/balance.png --runs my-full-replay
```

## Files and conventions

- [Advance rules](BEFORE.md), [first refinement](REFINEMENT.md) and [later numerical comparisons](SENSITIVITY.md) record when the design changed. The scores include each numerical choice.
- [run.py](run.py) constructs the two boosted profiles or the single quadrupole kick, synchronizes the two field levels for measurements, and advances the solution. [advance.c](advance.c) is the byte-identical field update from repo four. [isotropic.c](isotropic.c) uses twelve additional edge neighbors with the same centered time update. Its leading spatial truncation error is proportional to the rotationally symmetric operator Δ².
- [diagnostics.py](diagnostics.py) and [observe.c](observe.c) implement bulk and surface measurements independently of the reference code. Each sphere has 40 Gauss–Legendre latitudes and 96 evenly spaced azimuths. Tensor-product cubic interpolation gives the field, radial derivative and azimuthal derivative. The total flux uses their direct angular integral. Each reported order uses a separate azimuthal Fourier transform of the field and radial derivative.
- The volume measure integrates −π(x∂yφ − y∂xφ). Centered Cartesian gradients and 4³ subcell boundary fractions give the spin and energy inside each sphere. The field and velocity share the same midpoint. Negative outward flux increases the positive angular momentum inside that sphere.
- Trace fields `L15`, `L22`, `E15` and `E22` are enclosed angular momenta and energies. `F15` and `F22` are instantaneous total outward fluxes. The suffixes `_2`, `_4` and `_6` give the signed contribution from both azimuthal directions at that order. `P22_2r` and `P22_2i`, for example, contain the latitude-averaged complex order-two field on the outer sphere. `Qcos`, `Qsin` and `Qtrace` store the inner energy quadrupole moments. `center` samples the field at one of the central cells.
- In the two-oscillon launch the centers are (−11,−6,0) and (11,6,0), with opposite velocities of magnitude 0.22. All single-core launches contain one profile at the origin. The chirally phased perturbation uses the radial profile derivative, a cosine quadrupole in the field and a sine quadrupole in its velocity. The velocity scale is 0.80. Its amplitude is calculated on the initial grid to give inner spin +20. The round control uses zero amplitude. The isolated profiles taper only between radii 18 and 22.
- The published input and reference data come from [repo four at its release commit](https://github.com/karlijoyj-web/rotating-oscillon-3d/tree/8ed6a53032a69b6c5d757128ab8e260cb98b4df6). The profile `mono_a10.bin` is the original deeper collision seed. `w_A145_seed.dat` comes from the published radial scan. The three original CSVs from the public data directory are `probe_a10_T3500.csv`, `ver_a10_L72_144.csv` and `ver_a10_fine168.csv`, here copied byte for byte as `reference/standard.csv`, `reference/wide.csv` and `reference/fine.csv`. The original fine trace ends at 3,200. The original project licenses code under MIT and data under CC BY 4.0.
