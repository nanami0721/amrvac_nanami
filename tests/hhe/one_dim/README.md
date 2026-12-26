# One-dimensional H–He validation

These examples exercise the fully ionized, common prescribed-temperature H–He module in a fixed Cartesian column. The Python verifier writes the parameter files, runs MPI-AMRVAC and reads independent cell and actual finite-volume face diagnostics. It exits with a nonzero status when a run or acceptance check fails.

## Build and run outside the worktree

Set `source` to this AMRVAC source tree. Set `build` to a fresh directory outside the source tree. The copy includes local source changes.

```sh
source=/path/to/amrvac-hhe
build=/path/to/external/hhe-build
mkdir -p "$build"/example
rsync -a "$source"/arch "$source"/src "$source"/lib "$source"/setup.pl "$build"/
cp "$source"/tests/hhe/one_dim/mod_usr.t "$build"/example/
cd "$build"/example
export AMRVAC_DIR="$build"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
"$AMRVAC_DIR/setup.pl" -d=1 -v=1
make -j1
python3 "$source"/tests/hhe/one_dim/verify.py --binary "$build"/example/amrvac \
  --output "$build"/validation
```

On macOS, if the MPI Fortran toolchain uses the standalone Command Line Tools, set `DEVELOPER_DIR=/Library/Developer/CommandLineTools` and prepend `$DEVELOPER_DIR/usr/bin` to `PATH` before the build. The default suite uses at most two MPI ranks and requires only Python's standard library. For a custom grid, step and abundance in both fully coupled settling runs, use

```sh
python3 "$source"/tests/hhe/one_dim/verify.py --binary "$build"/example/amrvac \
  --output "$build"/settle48 --case settling --model both \
  --nx 48 --dt 0.0007 --y 0.18 --ranks 2
```

Each subdirectory holds its `amrvac.par` and `run.log`. To repeat a single simulation, run `mpirun -n 1 /path/to/amrvac` from a fresh directory with a copy of its parameter file. Use `-n 2` to repeat a two-rank run.

## Run a column example directly

`settling.par` selects terminal diffusion in an isothermal column. `thermal.par` selects two-ion evolution with K04 and an upward 0.03 K/m temperature gradient. From an external build, run either example in its own directory.

```sh
mkdir "$build"/thermal
cd "$build"/thermal
cp "$source"/tests/hhe/one_dim/thermal.par amrvac.par
mpirun -n 1 "$build"/example/amrvac
```

To switch models, change `hhe_model` and both boundary arrays. Diffusion uses `'symm','asymm','symm'` for total density, bulk momentum, and He density. Two-ion uses `'symm','asymm','symm','asymm'` for H density and momentum followed by He density and momentum. The hydrostatic initial conditions remain valid for either mode.

## What the verifier measures

Each run checks the registered state layout and calls the primitive conversion, pressure, ion and electron density, and wave-speed routines on pure H, trace He, finite He, and pure He states.

| Example | Reference and measured quantity |
| --- | --- |
| `compression` | A moving, compressible smooth wave preserves uniform He abundance in diffusion mode with separation disabled. The two-ion run checks the same observable under strong collisions, including the numerical He flux against the product of the initial abundance and total mass flux. |
| `sine` | A prescribed constant-density and constant-velocity background uses the diffusion-mode fixed-composition EOS. Stationary and moving sinusoids check `D=0`, prescribed `D>0`, amplitude, phase, spatial convergence, fixed step refinement and the adaptive diffusion timestep. |
| `freefall` | A periodic homogeneous column with a common acceleration checks `u=gt` and zero relative motion or relative He flux. |
| `equilibrium` | The sealed isothermal column starts from the finite-abundance Boltzmann equilibrium, computed independently by solving charge neutrality. The verifier checks both velocity scales, the state, and nuclear and wall-flux balances. |
| `settling` | The sealed hydrostatic column starts with uniform abundance. Pure Coulomb drag, including the electron terms, supplies the independent local rate and terminal drift. The initial two-ion face flux is compared to the analytic step-mean relaxation. |
| `thermal` | K04 uses prescribed gradients 0 and ±0.03 K/m and `r=0.08`. The midpoint initially has 1 MK and a proton density of 10¹⁵ m⁻³. Checks cover local and cumulative flux reversal, zero-gradient drag feedback, thermal separation at constant pressure, three spatial resolutions, a halved step, and a change of MPI size. |
| `drag` | Homogeneous equal and opposite forces check the end-step drift and actual transported mass over `νΔt` from 10⁻³ through 10⁶. A hydrostatic column checks strong-collision convergence toward nonzero diffusion-mode transport with a spatially varying total density. |
| `restart` | Each mode is split at a checkpoint and resumed with a changed MPI size. The verifier compares state and summed face integrals to uninterrupted evolution, and verifies rejection in the other physics mode. |

The output `test_state.csv` contains cell-integrated total mass, He mass, left-half He mass, total momentum, and the sine and cosine amplitudes. Each row also records the global minimum H and He densities in code units and the global cumulative donor cap count for the current run segment. The verifier requires both densities to remain positive and the count to remain zero. The per-rank `test_profile_*.csv` files contain initial and final cell states. The per-rank `test_hheflux_*.csv` files record the applied numerical flux for each selected face and accepted step. All state and flux reports use code units. Multiply velocities by 10⁵ m/s, instantaneous mass fluxes by `hhe_density_unit` times 10⁵ m/s, and their time integrals by `hhe_density_unit` times 10⁶ m. For a sealed column, the verifier integrates the He flux at the lower boundary minus the He flux at the midpoint and compares the integral with the independently summed left-half He mass change. It also integrates the relative He flux.

For the governing relations and independent numeric references see HHe_AMRVAC.md §§5–6 and 11 and HHe_physics.md §§3–5 in the development workspace.

## Common energy and thermal transport

Use the same 1D build procedure above with the current source and `mod_usr.t`. Set `hhe_model='two_ion'` and `hhe_energy=.true.` in `&hhe_list`. Use five boundary entries, with an additional symmetric energy entry for reflecting walls. The heat options live in `&hhe_heat_list`. The included `phase2_column.par` evolves a sealed 64-cell column with fixed end temperatures and explicit conduction for 0.4 s.

```sh
source=/path/to/amrvac-hhe
binary=/path/to/external/hhe-build/example/amrvac
run=$(mktemp -d)
cp "$source"/tests/hhe/one_dim/phase2_column.par "$run"/amrvac.par
(cd "$run" && OMP_NUM_THREADS=1 mpirun -n 1 "$binary" -i amrvac.par >run.log 2>&1)
```

The Phase 2 driver uses Python 3.9 or newer. Choose `--ranks 2` for a two-rank run or use `--case` repeatedly to select cases from `--list`.

```sh
verify="$source/tests/hhe/one_dim/verify_phase2.py"
python3 -B "$verify" --list
python3 -B "$verify" --binary "$binary" --output "$run/smoke" --suite smoke
python3 -B "$verify" --binary "$binary" --output "$run/main" --suite main --plots
python3 -B "$verify" --binary "$binary" --output "$run/long" --suite long
python3 -B "$verify" --binary "$binary" --output "$run/regress" --suite regress
```

| Suite | What it measures |
| --- | --- |
| `smoke` | Periodic drag relaxation and imposed relative work, isentropic sound propagation, static stratification, and an advected composition contact. The controls include pure-H adiabatic first-mode decay, fixed-wall `T^(7/2)` equilibrium, positive net heating by both walls, and uniform Dere cooling at He/H 0.08 and 0.12 with a fixed heating balance. |
| `main` | Both boundaries evolved to 40 s with explicit and RKL2 conduction, halved timesteps, 32/64/128 cell comparison, and weaker and stronger Coulomb coupling controls. The reference STS cases cap the adaptive physical step at 0.006 s and the fine time run at 0.003 s. The unrestricted 40 s case records sensitivity to the material CFL. The explicit fine cases halve the automatic local limit. |
| `long` | Both boundaries evolved to 200 s with STS, with and without Dere losses and fixed background heating equal to the initial loss profile. The summary includes changes in temperature, He/H and transfer over the final 20 s. |
| `regress` | Serial versus two-rank energy runs, a checkpoint resumed with changed MPI size, rejection of restarts across energy and prescribed-temperature layouts in both directions, and the original `verify.py` suite. |

Use `--prepare` with a simulation suite or selected cases to write launch scripts for external scheduling. Point `--read-runs` at the resulting directory to audit the completed cases into a fresh output directory. Both modes accept the same case names.

```sh
python3 -B "$verify" --binary "$binary" --output "$run/prepared" \
  --case fixed_explicit_short --case fixed_sts_short --prepare
"$run/prepared/fixed_explicit_short/command.sh"
"$run/prepared/fixed_sts_short/command.sh"
python3 -B "$verify" --read-runs "$run/prepared" --output "$run/audit" \
  --case fixed_explicit_short --case fixed_sts_short
```

Each case contains its input, launch command, run log, and final AMRVAC checkpoint. The ordinary budget output is a buffered CSV sampled every 0.1 s or at the interval in `phase2_sample_dt`. It uses each accepted timestep when accumulating the fluxes and source terms. Early profiles and the selected times through 200 s are synchronized by clipping the adaptive timestep to the output time. CSV histories use the first accepted state at or after each ordinary sample interval. The verifier compares synchronized temperature profiles and linearly interpolates cumulative budgets onto the union of saved times. `--plots` requires Matplotlib.

The warm-wall controls compare cumulative wall heat and independently integrate saved instantaneous wall powers. Explicit conduction uses an accepted-step left sum. STS wall accounting uses the RKL2 stage weights, and the independent check uses a trapezoidal sum of the saved powers. Both warm-wall STS runs require an average of at least three stages per application. The refined case caps the physical step at 0.000125 s and sets `sts_dtpar=0.125`. It exercises three stages per half-step in the reference run and applies the 1% tolerances to the wall heat curves and the independent wall-power integral.

The coarse warm-wall and unrestricted 40 s STS accuracy comparisons are exploratory. The coarse warm-wall run exceeded 1% in both the wall heat curves (2.31%) and the independent power integral (1.82%). The unrestricted adiabatic run exceeded 1% in the total and relative He transfer curves (2.91% and 1.33%). The summary retains those exceedances. The ordinary per-run energy, mass and positivity checks still apply to these cases.

- `test_energy_state.csv` keeps separate H and He masses, He left-half mass, conserved energy, kinetic and gravitational potential energy, and cumulative numerical mass and relative fluxes through the middle face. It records each end's mass and heat budgets, body work, volume heating and cooling, any radiative limiting, species-density and temperature extrema, physical timestep extrema, and STS applications, stage counts and minimum stage temperature.
- `test_energy_profile_*.csv` gives per-rank cell profiles at the sampled iterations, including raw conserved fields, velocities, pressure, temperature, and the local K04 response to the sampled gradient. Varying terminal values in the 32/64/128 comparisons are reported separately from the cumulative He transport error.
- `summary.json` records per-case errors and independent control metrics, time and mesh comparisons, and execution costs. Audit-only timings come from the AMRVAC integration log. Runs executed by the driver use total elapsed launch-to-exit time. The He half-column flux residual is reported for sealed columns and has a JSON null value for periodic cases, where the physical boundary probe is inactive.
- Use `--raw-face-fluxes` for a short case if individual accepted face records are needed. Without that option, the built-in midpoint probe retains cumulative values and skips per-step CSV file operations. The wall heat columns are positive into the column. The material mass fluxes use the positive coordinate direction at both boundaries.

Positions and cell volumes in the CSVs are in code units. Multiply integrated mass or mass flux by `hhe_density_unit * 1e6` to obtain kg/m², or multiply energy and its cumulative flux by `hhe_density_unit * 1e5**2 * 1e6` to obtain J/m². Columns suffixed `_s` and `_K` already use seconds and kelvin. The radiative limiting diagnostic tracks prevented losses. The cooling column contains the energy actually removed.
