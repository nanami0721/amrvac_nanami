# Yin–Yang GLM STS energy ghost regression

The test uses the production energy-only getbc entry on 3D GLM with
both a fixed grid and a mixed, three-level grid. First it converts the
conserved MHD state to internal energy using the STS conversion. Then
it runs two successive ghost updates with fresh interior energies and a
sentinel in every seam ghost. The manufactured flow has nonzero
velocity and magnetic field and the mechanical contribution to the
conserved energy exceeds 0.1 in the active cells.

A separate global leaf map and analytic affine energy profile provide
the reference for same-level and reconstructed coarse donors. For fine
donors the reference integrates the volume of each of the eight
spherical children. The test also checks same-level intra-patch
ghosts, the active energy, all frozen radial ghosts including the
corners, and bitwise preservation of every non-energy slot.

Copy the three test files to an external case directory and build with
`AMRVAC_DIR` pointing to an independently writable AMRVAC source copy.

```sh
"$AMRVAC_DIR/setup.pl" -d=3 -arch=debug
make -j1
mkdir fixed mixed
(cd fixed && OMP_NUM_THREADS=1 mpirun -np 2 ../amrvac -i ../fixed.par > run.log 2> run.err)
(cd mixed && OMP_NUM_THREADS=1 mpirun -np 4 ../amrvac -i ../mixed.par > run.log 2> run.err)
```

Check for a successful exit, two `STS ENERGY` rows in the rank-zero log,
and empty runtime stderr. The row fields are stage, highest active
AMR level, same-level intra-patch cells, seam cells, coarse seam
donors, same-level seam donors, fine seam donors, frozen radial cells,
frozen radial seam corners, and maximum absolute energy error. The
expected highest levels are 1 and 3 respectively. Both stages
require errors no larger than `2e-12`. The mixed case must cover each
donor class.
