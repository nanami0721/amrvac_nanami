# Yin–Yang CT invariants during STS conduction

This case initializes CT with a vector potential for a uniform Cartesian
magnetic field. A nonuniform temperature drives heat flux over the seam. The
test calls the production STS source routine by itself, with AMR refluxing
enabled and without a concurrent MHD update. A special inner-wall condition
lets the test verify that STS skips physical boundary callbacks.

The case compares the complete face and cell magnetic fields bitwise. It also
computes the active-cell finite-volume divergence before and after the step
from the face-normal fields, face areas, and cell volumes. It checks that
radial ghost energies, including their angular seam corners, stay fixed
within roundoff of the total/internal energy conversion. The active and
seam ghost energies must change.

The test matrix covers fixed meshes and mixed level-one/level-two meshes,
both RKL2 and Chebyshev STS, and both total and internal MHD energy.
The mixed layouts are generated at startup or by refining one patch after
the first MHD step. The check for the dynamic mesh surrounds a subsequent
standalone STS step.

Copy `mod_usr.t` into an external case build directory and set `AMRVAC_DIR`
to an independent AMRVAC source copy.

```sh
"$AMRVAC_DIR/setup.pl" -d=3 -arch=debug
make -j1
python3 "$AMRVAC_DIR/tests/yinyang/sts/ct_invariants/run.py" ./amrvac ./ct-sts-runs
```

The runner requires clean runtime stderr and equal world-rank counts for
the scalar seam exchanges. Results and per-case logs are written under the
supplied output directory. Use `--mpiexec` for launcher options.
