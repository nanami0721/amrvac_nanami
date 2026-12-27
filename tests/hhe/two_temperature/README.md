# Two-temperature H–He checks

Use a fresh external copy of AMRVAC including the files in this directory.
A normal MPI-AMRVAC 1D1V build, GNU Fortran, Python 3.10+ and NumPy suffice
for the smoke checks. Keep outputs outside the source tree.
The full validation also uses independent kinetic, ODE and linear references.

```sh
export AMRVAC_DIR=/path/to/external/tree
export OMP_NUM_THREADS=1
cd "$AMRVAC_DIR/tests/hhe/two_temperature"
"$AMRVAC_DIR/setup.pl" -d=1 -v=1 -arch=default
make -j1
output=$(mktemp -d)
python3 run.py --binary "$PWD/amrvac" --dest "$output" small early p128 p256 p1 mpi2 before resume mismatch ad fixed
python3 verify.py "$output"
```

Omitting case names runs the main suite. For a separate fixed-mesh
strong-exchange and thermal source refinement set, add `--supplement` and
a fresh destination. `-j` sets concurrent MPI launches and defaults to one.
Explicit heat conduction and the 128-cell columns are the slowest tests.
`before` must precede `resume` and `mismatch`. The latter must fail with the
model mismatch message. `run.py` checks exit codes and writes complete
inputs. `verify.py` reads raw states and checks conservation, positivity,
the 4 s sign test and MPI/restart agreement where applicable. Run without
Python optimization so assertions remain enabled.

`probe.f90` reads SI rows (Ti, Te, mass density, He mass fraction, two
temperature gradients, mean drift and drift variance). Its output is
designed for independent moment checks, with arrays in Fortran order.
The comparisons use a Coulomb logarithm of 20.

## Dynamic closure checks

The `run.py` and `verify.py` suite above uses the original one-temperature
and two-temperature C layouts. The same `mod_usr.t` also accepts the
[dynamic I and D layouts](../../../src/hhe/README.md#dynamic-heat-fluxes)
with separate input files. For `problem='pulse'` set `hhe_heating='user'`,
`tau_s` in seconds and `pulse_energy` in J/m³ averaged over the domain.
The driver starts the pulse with zero evolved heat fluxes. Keep each
run in a fresh directory, including restarts.

## Stream layout

Each `fields_NNNN.bin` record consists of native double precision values.
The first 30 numbers are listed below with 1-based indices. The next
`7*N` numbers in the original layouts are cells in block order. Each stores x, proton
density and momentum, alpha density and momentum, total energy, and
electron internal energy. In 1T the last stream slot is padding. Merge
ranks, sort by x, and convert from code units using the run's `amrvac.par`.
N is the number of local cells, fixed in these tests.
For I, append `qp, qa` to **each cell** (9 numbers per cell).
For D, append `qp, qa, qe` (10 numbers per cell). The header still has
30 numbers. For I and D use slots 1–9 for run diagnostics and compute
energy budgets from the fields and heating profile. Slots 10–30 below
describe the original budget diagnostics.

| Slots | Contents |
|---|---|
| 1–9 | time in s, step number, min/max step in s, local cap count, RKL2 applications and stages, minimum stage T in K, N |
| 10–17 | local integrated He and relative He at the probe, total mass at both ends, He at both ends, proton and relative proton at the probe |
| 18–22 | global wall heat at each end, added energy, radiated energy and limited loss |
| 23–25 | global electron wall heat at each end and signed exchange into electrons |
| 26–29 | global compression, electron work, total collision work, kinetic difference from the no-collision endpoint |
| 30 | local work of imposed differential acceleration |

Slots 10–30 use code units integrated over time and, for volume
sources, space. Only local counters and integrals are summed across
ranks. Restarted jobs start new budget counters. Slots 23–29 have
no separate 1T measurement. The RKL2 minimum is zero without STS.
See [model options](../../../src/hhe/README.md).
