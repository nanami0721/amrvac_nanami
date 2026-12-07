# Conservative 0415 OFF initialization and physical AMR walls

The original 0415 fixed-grid face tables are the root magnetic flux
reference. A smaller smoke grid uses sums of exactly coincident original
faces on each patch. The root radial interfaces retain the 0415 stretch
and use the original first and last radii. Each refined level integrates
the raw OFF field on its physical faces using tensor Gauss quadrature
and Cartesian interpolation, including radial interpolation on the
stretched source mesh.

On each parent face, the four subfaces retain their relative OFF
structure after a uniform flux-density correction. Their flux sum
matches the parent. An eight-cell incidence solve adjusts the twelve
interior faces of each parent, retaining the coarse boundary sums
and the parent net flux per child. The layout file records global patch
indices of each rectangular field region. Adjacent prepared regions
produce the same value on a common physical face.

## Prepare inputs

The first argument is the original raw OFF table. The second contains
its verified fixed native face and wall tables. The example prepares
all three levels for the aligned smoke geometry and saves a correction
report with the raw input checksum.

```sh
python3 prepare.py "$reference/field.bin" "$reference" "$PWD/off-input" \
  --root 24 24 56 --levels 3
```

Without `--levels`, preparation writes only level one. At full original
resolution, level one links the authoritative native tables. Use
`--yin-box` and `--yang-box` for selected regions at deeper levels.
Each argument accepts six integers in zero-based, upper-exclusive
level-one cells, ordered `rlo rhi thetalo thetahi philo phihi`.
A box must cover all blocks expected to read refined tables and should
start and end on level-one block boundaries. Keep additional margin for
seam balancing. The full production mesh at level three is roughly
46 GiB of face data across both patches at that level alone. The preparer prints the expected output
and largest input to the correction, checks available disk space, and
projects raw OFF data in bounded batches. The correction holds the
current requested region in memory.

## Build and exercise Y0–Y3

Use an external AMRVAC source copy and build directory. The solver
reads the selected level's native faces from stream files and preloads
only the two-dimensional tangential wall maps for the local patch.
The runtime checks that the prepared root matches the simulation. Keep
the `*-geometry.txt` sidecars with the `*.bin` and `*-layout.txt` files.
Use uniform angular spacing and set the mesh bounds and radial ratio
from `preparation.json`. Set `stretch_dim(1)='uni'` for a ratio above
one. For another OFF dataset, pass the same `--geometry` JSON to all
the preparation scripts. [Geometry conventions](../README.md#prepare-another-compatible-off-input)

```sh
export AMRVAC_DIR=/absolute/path/to/external/source
export DEVELOPER_DIR=/Library/Developer/CommandLineTools
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
case_src="$AMRVAC_DIR/tests/yinyang/wind_characteristic/ct_fixed_flux"
guard="$AMRVAC_DIR/tests/yinyang/interface_transport/convergence/memory_guard.py"
python3 "$case_src/off_amr/build_usr.py" "$PWD"
"$AMRVAC_DIR/setup.pl" -d=3 -arch=debug
python3 "$guard" --out build-memory --limit-mib 4096 --timeout-seconds 1200 -- make -j1
python3 "$case_src/off_amr/run.py" "$PWD/amrvac" "$PWD/off-input" "$PWD/results"
```

The ordinary `mod_usr.t` supports the same AMR face and wall tables.
The test build adds explicit test options to force the reference
refinement geometry and log ghost state and restart ownership. The
runner sets these options. For the 0415 reference velocity check, add
`off_amr/parker_regression.par` after the other parameter files when
running the test build with `-i`.

The runtime uses `off_amr=T` in `&off_init`. Y0/Y1 use fixed tangential
OFF values at the physical staggered ghost faces. The known stretch
ratio at each level sets deeper ghost values. Y2 extends the total
coronal tangential field and then reprojects the fluid velocity from
the synchronized total field. Y3 samples the OFF reference on the true
staggered faces and combines it with outgoing perturbations from the
seven-wave characteristic solve. Its ghost fluids are set again
after the final angular and face-to-center synchronization. All four
variants retain the prescribed zero tangential EMF on the inner radial
wall and preserve its radial magnetic flux.

Frozen-only halo exchange uses the ordinary divergence closure on the
frozen field. The physical wall is applied in the total-field pass.
Dynamic inner-wall refinement inserts the prescribed child normal
faces before CT prolongation solves for interior fine faces. The
current parent flux is used to correct the child distribution. The
frozen face prolongation has its own boundary mask.

The fixed controls evolve three steps and acquire a frozen component
through the production refresh. The mixed and dynamically refined
runs start from the same physical input with a 35% frozen share to
exercise the separate halo paths. The dynamic case covers real L1→L2→L3
inner-wall promotion and subsequent coarsening. The Mac guard budgets
3 GiB for these regrids and 2 GiB for fixed and mixed runs. The dynamic
case also refines cells
intersecting 5 solar radii. With `off_audit=T`, the fixture writes raw
wall and tangential halo faces for each complete time level and checks
velocity projection, characteristic state, ghost divergence, and
physical cell-center field consistency.

## Native mixed-leaf restart and Figure 2 cut

Using the same external executable and OFF input, run the Y0 internal-
and total-energy restart controls:

```sh
python3 "$case_src/off_amr/restart.py" "$PWD/amrvac" "$PWD/off-input" \
  "$PWD/restart" --controls
```

The 2-rank continuous run writes a mixed-leaf checkpoint at step 1.
The continuation reads the checkpoint on 4 ranks and advances through
coarsening. `--controls` adds a 2-rank restart and a cold 4-rank run.
`off-readback_*` contains the paired native state immediately after
reading, before the first boundary exchange. `off-owner-*` records the
world rank for each patch, level, and 1-based leaf key. The normal
`off-amr_*` snapshots retain the production serialization. In
particular, the frozen payload contains its full native halos. Use the
DAT physical time and iteration to match snapshots across branches.
Each split-field pass marks the coarse-face scratch unavailable before
restriction and native exchange. When a corner slope lacks one donor,
prolongation uses a one-sided slope from the available face fluxes. If
both transverse donors are unavailable the slope is zero. The known
coarse face flux remains the sum of its four fine faces.

Figure 2 uses the local normal to the radial-field reversal at 5 solar
radii and simulation longitude 338.5°. The example compares step 2 in
continuous and restarted runs. Add a third `--case` for the original
fixed-grid pair using its original radial stretch.

```sh
c="$PWD/restart/internal/continuous-2"
r="$PWD/restart/internal/restart-4"
q=1.1008704821154967
python3 "$case_src/off_amr/cut.py" "$PWD/figure2" \
  --case 'Continuous (2 ranks)' "$c/off-amr_yin0002.dat" "$c/off-amr_yang0002.dat" "$q" \
  --case 'Restart (4 ranks)' "$r/off-amr_yin0002.dat" "$r/off-amr_yang0002.dat" "$q"
python3 "$case_src/off_amr/manufactured_cut.py" \
  "$c/off-amr_yin0002.dat" "$c/off-amr_yang0002.dat" "$q" "$PWD/manufactured"
```

The cut selects the patch with the larger angular distance to its
boundary, with Yin winning ties. It finds the leaf containing each
physical point, brackets on that level's cell centers, and resolves
each stencil center to its actual donor leaf. Along the cut the spacing
uses the local angular metric with both native angular widths and the
direction of the great-circle tangent. The CSVs give the containing
leaf, native face coordinates, and all donor cells and weights. The
0.1° sampling interval is finer than the native resolution. A density
half-height interval must contain the Br reversal and span at least the
local angular resolution to enter the current-sheet width comparison.
The manufactured check maps a known-width density enhancement into a
copy of the mixed DAT tree and exercises the same extraction, geometry,
and width code.
