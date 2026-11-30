# Hollweg heat flux on Yin–Yang

Build the fixture against an external copy of the source. Run it with Python 3,
NumPy and an even number of MPI ranks. For example, with the fixture copied to
an external directory alongside the source copy:

```sh
export AMRVAC_DIR=/tmp/hollweg/source
mkdir /tmp/hollweg/build
cd /tmp/hollweg/build
cp /tmp/hollweg/fixture/mod_usr.t .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3
make -j4
python3 /tmp/hollweg/fixture/run.py ./amrvac "$AMRVAC_DIR" /tmp/hollweg/results
```

Use `-arch=debug` in a separate build directory to check array bounds,
floating-point exceptions and runtime stderr. The runner requires clean stderr.
Use `--baseline-exe` with the same fixture compiled from the unmodified source
to check bitwise equality of all paired DAT snapshots for default-off and
explicitly disabled Hollweg. Use `--probe-only` to limit execution to the
analytic face and seam tests.

- The face probe compares the production energy flux to an independent analytic
  blend for oblique flow and field, both signs of the parallel heat flux,
  simultaneous field and heat-flux reversal, zero field, a field whose
  squared magnitude underflows in double precision, and zero parallel heat flux. The radial face radii
  come from the prescribed geometric grid rather than the solver coordinates.
- The seam probe centrally interpolates one active cell and its exchanged
  donor ghost to the patch face. It measures the error against analytic
  projections in each chart before taking an evolution step, then repeats with
  twice the angular resolution.
- The localized test starts with constant temperature and zero parallel heat
  flux. The radial velocity tapers smoothly to zero away from its compact
  support. The first finite-volume stage checks the internal-energy change
  against the area-weighted face flux divergence cell by cell. A one-step
  on/off comparison measures the energy redistribution and its volume-weighted
  residual separately on each patch. The radial profile compares these
  differences against the analytic cell-averaged divergence on 32 and 64
  radial cells over the same shell. The geometric face spacing is recomputed
  at each resolution so every coarse face coincides with a fine face. The
  64-cell run also halves the time step to check temporal sensitivity.
- The runner also evolves four enabled steps with a prescribed global time
  step and four enabled steps with adaptive CFL and local TRAC.
