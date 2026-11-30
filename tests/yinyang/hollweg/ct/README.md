# Hollweg heat flux with Yin–Yang constrained transport

Use an external source copy, fixture, build and output directory. For example:

```sh
export AMRVAC_DIR=/tmp/ct-hollweg/source
mkdir /tmp/ct-hollweg/build
cd /tmp/ct-hollweg/build
cp /tmp/ct-hollweg/fixture/mod_usr.t .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3
make -j4
python3 /tmp/ct-hollweg/fixture/run.py ./amrvac "$AMRVAC_DIR" /tmp/ct-hollweg/results
```

Use `-arch=debug` with a separate build and output directory to exercise
the runtime checks. The runner requires NumPy and an even number of MPI
ranks. Its default is two. Every run checks both patch shutdown messages
and empty stderr, and preserves the logs and checkpoints.

The fixed-grid fixture uses a stretched radial mesh, UCT-HLL, and split CT
stages. It initializes the face field with the curl of a vector potential for
an oblique Cartesian magnetic field. The flow also projects onto all three
directions of the two local charts.

- With parallel hyperbolic thermal conduction in both runs, switch Hollweg
  off and on. Check the energy flux for exact oblique face states against the
  analytic expressions, including the radial face position. In the time
  integration, check that reconstructed left and right normal fields come
  from the same staggered face and that the first finite-volume
  energy increment agrees with the stored face-flux divergence.
- At each angular seam, combine the active cell and the exchanged donor
  ghost, with the staggered normal field. Check the flux from that state
  against the analytic expression and measure its error against the
  continuous oblique state. Repeat with doubled angular resolution and
  compare RMS errors on each patch in both angular directions.
- Check thermal and magnetic evolution on both patches. Recompute magnetic
  divergence from the DAT face fields and spherical face areas. Restart
  from the completed iteration-2 patch pair and compare the final active
  fluid and staggered fields with the uninterrupted run.
- Run the Hollweg case with an adaptive global CFL timestep and run a
  parallel-HTC control with total energy and Hollweg disabled.
