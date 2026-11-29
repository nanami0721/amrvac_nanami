# Yin–Yang GLM thermal-conduction regression

For experimental CT, see the [thermal evolution and restart tests](ct/README.md)
and the [isolated conduction-step checks](ct_invariants/README.md).

The fixture initializes a spherical shell with a weak, spatially constant
Cartesian magnetic field. Both patches encode that field in their own local
basis. A smooth temperature enhancement intersects the patch seam and has a
nonzero gradient along the magnetic field. The radial and transition-layer
variants use the same shell, units, and equation of state.

Build and run from separate directories outside the checkout. For example, with
an external copy of the source in `/private/tmp/amrvac-tests/yy-sts/source` and
a 3D MPI Fortran debug toolchain:

```sh
export AMRVAC_DIR=/private/tmp/amrvac-tests/yy-sts/source
mkdir -p /private/tmp/amrvac-tests/yy-sts/build
cd /private/tmp/amrvac-tests/yy-sts/build
cp "$AMRVAC_DIR/tests/yinyang/sts/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3 -arch=debug
make -j1

python3 "$AMRVAC_DIR/tests/yinyang/sts/run.py" ./amrvac "$AMRVAC_DIR" \
  /private/tmp/amrvac-tests/yy-sts/results --ranks 4
```

The runner needs Python 3 and NumPy. Use `--group core`, `--group amr`,
`--group thermal`, `--group radial` or `--group resolution` to select one or more groups.
`--mpiexec 'mpirun …'` overrides the launcher. On macOS, use
`--memory-guard "$AMRVAC_DIR/tests/yinyang/interface_transport/convergence/memory_guard.py"`
to enable the existing process-tree watchdog. The default limit is 2048 MiB
per launched MPI job and can be set with `--memory-mib`. The runner bounds each
job's wall time with `--timeout`. It retains stdout, stderr, parameter files,
snapshots and `results.json` in a newly created result directory. A nonzero
exit, incomplete MPI shutdown, or any runtime stderr fails the case.

| Group | Checks |
| --- | --- |
| `core` | Isothermal with and without conduction. Oblique field with both STS methods and both energy forms against the same-mesh, single-cycle reference. A no-conduction run verifies that the reference has a measurable conduction signal at the seam. |
| `amr` | A refined leaf region on the Yin side reaches the seam. The script verifies both directions of coarse/fine sampling and compares capped STS runs against a single-cycle reference on that leaf layout. It checks a dynamic refine/coarsen sequence and a restart while the refined leaves are present. |
| `thermal` | An oblique cold-to-hot transition with Spitzer conduction, radiative cooling, and LTRAC at two resolutions. Cutoff diagnostics count cells with `Tcoff > T` in each patch. Control runs isolate the change from removing cooling or LTRAC. |
| `resolution` | Two uniform resolutions for the smooth oblique field. The two patch reconstructions are compared at identical physical seam probes with all-interior stencils. The shell energy drift and seam RMS error must decrease at higher resolution. |
| `radial` | A radial, divergence-free magnetic field and a smooth radial temperature profile. The temperature change is compared against the native spherical calculation in the same radial bins. |

For STS, the user diagnostics recompute each patch's explicit stability limit
independently. The runner checks the time-step cap against the minimum of the
two limits and checks the implied stage count against the recorded min/max
number of energy-only patch exchanges over all ranks. The evolution tests use two STS applications per time step. The single-step
isothermal test applies conduction before MHD evolution can generate a small
nonuniformity in the discretized thermal state. Each application exchanges
energy before the first stencil and after each stage. The AMR case specifically
requires the refined patch to have the smaller explicit limit.

Snapshot diagnostics check finite state, positive density and positive thermal
energy on every leaf. In this fixed-composition test, `p/rho` is proportional
to temperature. Comparisons report the volume-weighted RMS difference and the
maximum over two angular cell layers next to each patch edge. The shell energy
budget uses half weights in overlap cells and angular subcell quadrature.
The budget measures global drift of the interpolated two-patch representation.
