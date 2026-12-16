# Yin–Yang magnetic topology

This example generates a radial magnetic field with `Br = 1/r²` on a
spherical shell from 1.25 to 3 in code units. It needs no input data or
Python. Use an even number of ranks on one MPI-3 shared-memory node.
Set `AMRVAC_DIR` to an external source copy. Run in an empty directory
separate from the radiation example.

```sh
fixture="$AMRVAC_DIR/tests/yinyang/topology"
cp "$fixture/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3 -arch=debug
make -j1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpirun -np 2 ./amrvac -i "$fixture/amrvac.par"
mpirun -np 4 ./amrvac -i "$fixture/amrvac.par" "$fixture/topology.par"
```

The first command with MPI writes a pair of snapshots at time zero.
[The conversion overlay](topology.par) seeds 12 × 24 field lines on the
inner sphere. Each line reaches the outer sphere with length 1.75, zero
twist and `q = qperp = 2`. Inspect `radial_spherical_rmin_products.vtu` in
ParaView or read the matching CSV. The `logQ` and `logQperp` columns use
base 10. Check each product's validity flag before interpreting its values.

For your own snapshots, use the original case's user module, mesh, units
and boundary conditions. See [Yin–Yang conversion options](../../../doc/magnetic_topology_qsl.md#yin-yang-snapshots).

## Regression tests

In another empty directory with the compiled `./amrvac`, run
`python3 "$fixture/check.py"` with NumPy installed. The driver uses Open MPI
syntax and launches one, two or four local ranks. Check for `PASS` and
inspect `metrics.json`. The zero blend width test must fail with the
expected parameter error.

- Radial field on a stretched mesh gives L = 1.75, Tw = 0 and both Q = 2.
  The same seeds inside a non-periodic spherical patch check the original
  one-rank path.
- Uniform inclined field, constant-pitch helix and inclined dipole at three
  resolutions test endpoints, length, twist and squashing where analytic
  references apply. The comparison excludes grazing and separatrix seeds.
- Additional probes cover both poles, wrapped longitudes, all five surface
  choices, point and cloud sampling, and independent product requests.
  XML arrays are compared with their CSV counterparts. A null field and a
  toroidal field test the weak-field and step-limit statuses.
- Fixed CT with a nonzero frozen field and three-level GLM and CT+B1 snapshots
  compare the 2- and 4-rank results. Interior probes must reach level 3.
- The finite-pitch helix also runs without specifying the integrator,
  step control or tolerances. The test checks that adaptive RK45 is selected
  and compares the four default products with the explicit strict setting.
  Two seeds in an inclined field check that a grazing high-Q line is
  recomputed at strict accuracy while a well-conditioned line keeps the
  initial trace.
  A closed dipole line checks the intermediate same-boundary repeat and
  compares all four results with the explicit strict calculation.
