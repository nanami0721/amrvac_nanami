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
