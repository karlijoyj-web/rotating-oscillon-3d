# Reproducing the isolated-core study

The 12 primary 3D recordings, three radial seeds and three radial C sources match the primary handoff byte for byte. The public 3D solver uses model credits in two comment lines. Its source before that edit had SHA-256 `ef316e407640a4bf262cae25f92b299a88c09b599cc8622dad65f23e014fc0e7`. The public joint prediction file uses neutral labels for two sections. Its original SHA-256 is `2ae3593cd8f75152c6c68ed1055eb3f65c6d726931ed8b8b9597660d4d37e8b2`. The [reference manifest](reference/SHA256SUMS) gives the checksums of the distributed files.

The 16 independent evolutions include the original 12 replays, two 256³ spatial refinements, one 192³ time-step refinement, and the reflected half-amplitude run for the first seed at 112³. The [launch table](launches.csv) records each numerical setup.

## Run from a fresh checkout

From the repository root, use Python 3 with NumPy 2 or newer and Matplotlib. Building the 3D evolutions also requires a C compiler. The primary code uses POSIX threads. The independent code uses OpenMP if available and can compile serially. The Lean check uses the standard library in Lean 4.36.0.

```sh
shasum -a 256 -c MANIFEST.sha256
python3 -B isolated-spin/audit.py --check
python3 -B isolated-spin/check_launches.py
python3 -B isolated-spin/figure.py /tmp/isolated-spin-figure.png
lean isolated-spin/RadialCurrent.lean
```

The first command checks the repository-wide manifest. On Linux use `sha256sum -c MANIFEST.sha256`. The second recalculates the [numerical results](measurements.json) from the raw traces. The third compiles and runs every launch for two time units and compares all recorded columns with the archive. To reproduce an entire recording, provide its name and a fresh output filename. These examples cover the two implementations.

```sh
python3 -B isolated-spin/launch.py lone3d_m13_m012 /tmp/primary-m13.csv
python3 -B isolated-spin/launch.py m12_n256 /tmp/independent-m12.csv
```

For the radial programs, run in a fresh directory because they produce fixed seed filenames. From the repository root:

```sh
src="$PWD/isolated-spin/reference"
out=$(mktemp -d)
cc -O3 -fno-math-errno "$src/floquet_l2_scan.c" -lm -o "$out/scan"
cc -O3 -fno-math-errno "$src/verify_floquet_instab.c" -lm -o "$out/check"
cc -O3 -fno-math-errno "$src/make_3d_seeds.c" -lm -o "$out/seeds"
(cd "$out" && ./scan > radial-scan.txt && ./check > radial-checks.txt && ./seeds)
```

We reran both complete radial sweeps and regenerated all three seeds. The [broad scan](radial-scan.txt) uses the origin’s oscillations during the radial relaxation to estimate the carrier and measures log growth between averages near either end of its analysis window. The [refinement scan](radial-checks.txt) uses longer relaxation, and its g1 and g2 are consecutive 750-unit log-rate estimates from 101-sample endpoint means. The background and the linear quadrupole both evolve with time. Some growth rates change sign across the two windows.

## Evolution and diagnostics

The primary solver resolves the Laplacian with a fourth-order axial difference, velocity Verlet steps and cubic damping in the outer six length units of its periodic cube. It measures bulk integrals over cells with centers inside the sphere. Its surface integrals use tricubic field interpolation and a 24 × 48 angular grid. The independent solver reuses the [19-point update](../deep-rebound/isotropic.c) and [40 × 96 shell probes](../deep-rebound/diagnostics.py) of the earlier merger replay. It uses a pinned outer boundary, the corresponding cubic damping profile and fractional volumes for cells cut by each sphere. The [adapter](replay.py) specializes V and V′ for α = ⅓ at compile time. It evolves the supplied radial field, velocity and handed quadrupole perturbation. A negative kick in the launch table produces positive initial L under the sign defined below. The shared seed and field equation are deliberate.

The bulk integral inside R is L = −∫ φ_t ∂ϕφ d³x, with azimuthal derivative ∂ϕ = x∂y − y∂x. The signed outward flux is Φ = R²∫ (∂rφ)(∂ϕφ) dΩ. Both detectors lie inside the undamped region. Antipodal signs of ΔL and ∫Φdt test conservation over the same sphere and interval. For independent evolutions, observations after initialization use the midpoint of successive positions and the aligned half-step velocity. Unit-spaced samples are consequently half a step earlier than the nominal integer checkpoint.

The complex shape is [(Qxx − Qyy) + 2iQxy]/(Qxx + Qyy), using energy-weighted moments inside R = 15. Its magnitude is the fractional elongation and half its unwrapped phase gives the principal-axis orientation modulo π. We report net axis turns only for nonzero elongated configurations. For the wave test, the same time window is Hann-tapered at each sphere. The maximum of the signed complex m = 2 spectrum within 1.05 < |ω| < 1.8 specifies the line. For a wave written as exp[i(mϕ − ωt)] with positive physical ω, positive temporal FFT frequency of the +2 spatial coefficient corresponds to physical m = −2. Both radius measurements contribute to the amplitude ratio and the outgoing phase residual relative to k = √(ω² − 1).

The [Lean proof](RadialCurrent.lean) checks the algebra of the fourth-order radial stencil in the undamped linear equation. Its face current includes the links reaching across two cells. The common real potential cancels and summing the cell balances leaves the two bounding face currents. It also checks quadratic scaling of a perturbation’s angular momentum under a common amplitude change. Continuum quadrature, time stepping, radiation, and the existence or lifetime of a growing solution are assessed numerically. The C code prints a point-gradient approximation to the flux, so finite-spacing differences from the exact stencil current are expected.
