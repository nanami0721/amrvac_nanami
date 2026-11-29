# Yin–Yang UCT-HLL with STS conduction

This 3D shell test starts with a nonzero oblique magnetic field from a
discrete curl of a vector potential. A smooth temperature enhancement crosses
the seam and has a nonzero gradient along the field. The fluid uses the
experimental Yin–Yang SSPRK3/UCT-HLL path and ordinary field-aligned conduction.

Build and run in separate directories outside the checkout. With the tested
source copied to `/private/tmp/amrvac-tests/yy-ct-sts/source`:

```sh
export AMRVAC_DIR=/private/tmp/amrvac-tests/yy-ct-sts/source
mkdir -p /private/tmp/amrvac-tests/yy-ct-sts/build
cd /private/tmp/amrvac-tests/yy-ct-sts/build
cp "$AMRVAC_DIR/tests/yinyang/sts/ct/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3 -arch=debug
make -j2

python3 "$AMRVAC_DIR/tests/yinyang/sts/ct/run_ct.py" ./amrvac "$AMRVAC_DIR" \
  /private/tmp/amrvac-tests/yy-ct-sts/results --ranks 4
```

The runner uses Python 3 and NumPy. Add `--group fixed`, `--group mixed` or
`--group restart` to select a subset. On macOS add
`--memory-guard "$AMRVAC_DIR/tests/yinyang/interface_transport/convergence/memory_guard.py"`
to enable the process-tree watchdog. Each run has its own parameter file, paired
checkpoints, MPI logs and a bounded timeout.

- **Fixed.** Both STS methods and both energy forms run against a one-stage
  explicit reference on the same mesh. A no-conduction control must have a
  measurable temperature difference at the seam. The explicit reference must
  also evolve the active face field, and candidate face errors are compared
  with that measured evolution.
- **Mixed.** The Yin side alone is refined. The runner requires coarse/fine
  face probes across the seam in both directions. It checks the accepted
  timestep against the global cap from the two different patch limits and
  compares the measured energy exchange counts with the selected stages.
- **Restart.** The mesh evolves through refinement and coarsening. Restart
  at iteration 3 from the intermediate AMR checkpoint and compare the
  complete active fluid and staggered face fields with continued evolution.

The runtime diagnostics require three CT stages per full timestep on every
rank and a nonzero edge EMF. The runner independently recomputes active-cell
finite-volume divergence from the staggered faces stored in the initial and
final DAT snapshots, using analytic spherical face areas. It checks
density and thermal energy on every leaf. Both the explicit comparison
and the restart check report a staggered-field error. The shell budget
uses half weights in the overlap.
