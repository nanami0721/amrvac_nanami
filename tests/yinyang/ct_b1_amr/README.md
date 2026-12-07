# Zero-potential B1 with Yin–Yang CT and AMR

The opt-in is `mhd_b1_split=T` with `yy_ct_experimental=T`,
`ct_stage_split=T`, HLL at every level, UCT-HLL, and global SSPRK3.
The local fixture uses continuous radial boundaries, an ideal gas,
and both total- and internal-energy formulations.

Build outside the development checkout. On the project Mac, the example
uses Command Line Tools and the same process-tree memory guard as the
existing Yin–Yang tests.

```sh
export AMRVAC_DIR=/absolute/path/to/external/source
export DEVELOPER_DIR=/Library/Developer/CommandLineTools
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
fixture="$AMRVAC_DIR/tests/yinyang/ct_b1_amr"
guard="$AMRVAC_DIR/tests/yinyang/interface_transport/convergence/memory_guard.py"
cd /absolute/path/to/new/external/build
cp "$fixture/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -arch=debug
python3 "$guard" --out build-memory --limit-mib 4096 --timeout-seconds 1200 -- make -j1
python3 "$fixture/run.py" "$PWD/amrvac" /absolute/path/to/new/external/results
```

The dynamic cases seed the same analytic curl field with no split, all
field evolved, 35% frozen, or all frozen. The first regrid promotes an
angular seam block and a Morton-cutoff block on Yin. The latter is selected just before the first rank's Morton cutoff to
test MPI ownership changes on the four-rank layout. At iteration 4 the test
requests coarsening back to the original roots. Both patches have a
geometrically stretched radial mesh.

The runner records the logical leaf keys and world ranks just before and
after each regrid. It keeps active face fields and areas, native and
physical cell energies, thermal pressure, magnetic components, current
indicator and finite-volume divergence at the initial state, promotion
and derefinement. Two additional split cases invoke the production
refresh just before the first regrid and check that the evolved face
field is exactly zero at promotion. `seam-rank-*.txt` reports the actual donor level range
of mismatched CT ghost requests. It compares the sum of the four
child-face fluxes with each parent face and records the largest error
separately for the frozen and total fields.

The estimator tests exercise Löhner criteria 2 and 3, plus the fixture's
opt-in direct current criterion. `get_total_bfield` in
`mod_functions_bfield` reads the matching state's physical field for
`curlvector`; the fixture returns zero for the current criterion where
the squared field magnitude is no larger than the smallest positive
normal floating-point number. The user callbacks
still receive the native conserved variables. The flag files record
decisions before and after a call to the production global B1 refresh
while retaining the same leaves and physical state. The runner checks
the flags and resulting tree against the unsplit control for each
representation and both energy formulations.

The two CT face transfers operate on physical total B and frozen B
separately. The transfer forms physical total energy before the native
restriction or interpolation and applies the existing pressure-preserving
magnetic centering correction. It then converts the result back to the
solver's evolved energy. Internal energy needs no magnetic conversion.
Morton migration transmits the independent native evolved and frozen
fields directly; it rebuilds derived background traces after receipt.

The case depends only on the Python standard library.
`--dynamic-only` skips the refinement-estimator sweep.
`--indicators-only` runs that sweep by itself.
`--execute-only` leaves raw outputs for separate analysis.
