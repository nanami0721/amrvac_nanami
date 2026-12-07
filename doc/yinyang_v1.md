# Experimental Yin–Yang grid v1

> For the fixed-grid scope and a fresh-machine setup, see the
> [Mac Studio handoff](../YINYANG_MAC_STUDIO_HANDOFF.md). The
> [GLM MHD AMR](#glm-mhd-amr) and [experimental CT AMR](#experimental-ct-amr)
> sections describe the adaptive paths.

> Recovery note (2026-11-16): the historical temporary artifacts cited below were lost during a reboot. The implementation was reconstructed from session edit records. Fresh accuracy evidence and its validation scope are in `yinyang_accuracy_diagnosis.md`; the historical six-configuration and timing statements below were not all rerun during recovery.

> Development status (2026-11-17): central-gravity support and the hydrostatic
> benchmark passed six-configuration builds, debug/regression/restart checks,
> and 10-crossing spherical/Yin–Yang equilibrium comparisons.
> See `yinyang_gravity_validation.md` for measured scope; open-corona physics remains unvalidated.

Select `call set_coordinate_system('yinyang')` in `usr_init`, before physics
activation. This is a distinct coordinate identifier; each patch reuses the
spherical metric and geometric-source implementation. The Yang frame is the
proper rotation `(x,y,z) -> (-x,z,y)` of the Yin frame.

> Yin–Yang automatically selects staged CT when `typedivbfix='ct'`. See
> `yinyang_ct_stage_api.md` and `tests/yinyang/ct_static` for the integration
> and static-field tests.

## Supported scope

- 3D3V, positive-radius shell, with matching level-one meshes on the two patches.
- Even MPI world size >= 2; contiguous equal groups own Yin and Yang. `mype`,
  `npe`, `icomm`, forest and block identifiers are **patch local** after startup.
  `yy_world_rank`, `yy_world_size`, `yy_patch` identify the global arrangement.
- Ideal GLM MHD with the FI ideal-gas EOS supports total energy and internal
  energy (`mhd_internal_e=T`). Angular interpolation uses primitive pressure in both formulations.
  Each patch evaluates the internal-energy pressure work using the local
  spherical metric and the exchanged velocity ghosts. Experimental CT supports both energy formulations. The outer radial boundary
  uses `cont`. The inner boundary supports either `cont` for all variables or
  `special` for all fluid variables with `cont` for the magnetic components.
  In the latter mode `usr_special_bc` supplies conserved fluid ghost data and
  `usr_set_electric_field` must prescribe **both** inner tangential edge integrals
  (including the substep time factor) in each local patch basis. Shared edges
  within a patch retain their single-owner synchronization. At the inner surface
  the user integrals take precedence over cross-patch interpolation. CT evolves
  the normal face flux and closes radial magnetic ghosts from the active faces. For internal energy, face-to-center synchronization updates the
  magnetic components directly. The stored thermal energy needs no correction. Ideal HD and scalar transport are available for infrastructure tests.
- Uniform angular spacing and matching radial discretization. The supplied
  tests use TVDLF, minmod and three-step integration.
- Angular overset exchange supplies exterior angular ghost cells. The
  receiving block applies its radial boundary at mixed-level physical
  corners and at all adaptive CT physical corners. GLM same-level corner
  stencils use the opposite patch's radial ghost data.

Cost-weighted automatic load balancing, local timesteps, CT solvers other than UCT-HLL,
particles, multigrid, angular periodicity, arbitrary partial-state exchange,
extra/auxiliary primary state and most additional HD/MHD sources are rejected.
MHD allows user gravity and local optically thin radiative cooling
(`mhd_radiative_cooling=T`). For the Iijima LTRAC cutoff and radiative-loss
correction add `mhd_trac=T, mhd_trac_type=2` in `&mhd_list`.
The two patches compute the cutoff from the filled MHD state and share the
peak temperature used to limit it. Both GLM and experimental CT support
field-aligned hyperbolic conduction (`mhd_hyperbolic_tc=T`,
`mhd_hyperbolic_tc_use_perp=F`) and parabolic STS conduction
(`mhd_thermal_conduction=T`). The signed parallel heat flux `q` is
interpolated as a scalar across the patch overlap. Its direction follows the
local magnetic unit vector, which transforms with the patch basis. At radial
boundaries `q` inherits the density boundary type. For a special CT inner
boundary, supply the parallel heat flux in `usr_special_bc`. The optional
[Hollweg blend](thermal_conduction.md#tc-hollweg) requires internal energy and
HLL. Radiative transfer remains disabled.
Central gravity has passed the equilibrium validation described below.
User source and boundary callbacks
must use the appropriate patch frame; no automatic transformation of arbitrary
user callbacks is possible. Scalar prescribed velocities are likewise local
components, not automatically a common Cartesian velocity on both patches.

## Yin–Yang CT switches

With `typedivbfix='ct'`, Yin–Yang defaults to UCT-HLL and unsplit SSPRK3.
On a fixed grid it also defaults to HLL fluid fluxes, B1 splitting and
beta-weighted UCT dissipation. For the standard ideal-MHD setup the only
required magnetic-method setting is shown below.

```fortran
&mhd_list
 typedivbfix='ct'
/
```

CT exchanges magnetic face halos and edge electric fields across the
patches. In each SSPRK3 stage it prepares
the fluxes and electric fields for all blocks, synchronizes them, then
updates the state. The two staging flags in older parameter files are
still accepted. Geometry and the induction method determine their
effective values on Yin–Yang.

The `yy_ct_covariant_seam_emf` setting selects how CT transfers the
electric-field line integrals between patches. It defaults to true for
fixed-grid Yin–Yang CT. Yin–Yang CT with AMR uses its ordinary edge transfer
by default and accepts an explicit `T` for the covariant path. An explicit
covariant setting on AMR requires Yin–Yang CT. GLM disables CT options,
and other CT geometries may opt into `ct_stage_split`.

## Static potential-field splitting with CT

To evolve a residual on top of a static potential alone, set
`B0field=T` and `mhd_b1_split=F` in `&mhd_list`. Supply the same
potential on both patches. The force-free equations, HLL fluid fluxes
and covariant seam EMFs are the defaults for this fixed-grid CT setup.
Classical MHD can evolve either
internal or total energy. The split path requires ideal induction and
supports field-aligned parabolic heat conduction. Hyperbolic conduction,
including the built-in Hollweg option, is incompatible with this split.

Register `usr_set_ct_potential_B0` and a `usr_set_J0` callback that sets
`J0=0`. Build the magnetic field from the same potential on both patches
and return its components in local spherical bases and code units. Slots
`1:3` of the last index of `state%B0` hold all three vector components on the
upper face of the corresponding axis. Divide each native normal flux by
`surfaceC` and fill slot `0` at cell centers using the lower plus upper flux
of each component divided by `2*surface`. Include the ghost cells. Analytic
setups may use `usr_set_B0` to seed the tangential face components used by
HLL. The potential callback supplies the conservative normal and center
fields. Initialization checks their flux closure and consistency in each
active cell.

Initialize the evolved face field by subtracting the background face flux
from the original total flux and dividing by the native face area. The
cell-centered field and, in total-energy mode, the evolved magnetic energy
use the same residual field. Checkpoints store the residual and paired
restart regenerates the background from the callbacks, so supply the same
potential data and normalization when restarting. Reconstruct the physical
magnetic field in diagnostics by adding the background in the matching
face or cell representation.

## B1 splitting with CT or GLM

B1 splitting stores a static potential field B00, a frozen field B01
and an evolved field B1. At a complete time level, the code transfers B1
into B01 if the domain minimum of `2*p/|B1|^2` is below 10. The transfer
keeps the total magnetic field and thermal pressure continuous.

On a fixed Yin–Yang CT grid with HLL, the default uses B00+B01+B1.
Register background callbacks in `usr_init`. The effective split settings
are available in `usr_set_parameters` and during grid initialization.
If the user module supplies the face-integrated potential and zero-current
callbacks described above, initialize the magnetic field as the total
field minus B00. With no background callbacks, B00 is zero: initialize
the full magnetic field normally. In both cases B01 starts at zero.
A point-field callback alone cannot define a CT potential. Supply the
face and current callbacks to use the automatic split in that case.
Set `B0field=.false.` to retain a total-field setup, including for an
older checkpoint written with an unused potential callback. The .yy
background flag identifies whether a static B00 was prescribed.

UCT uses the local plasma beta computed from the total field. Each edge
uses the ratio of the summed thermal and magnetic pressures of its four
adjacent cells. At beta <= 0.005 only B1 enters the dissipative jump.
At beta >= 0.02 the jump uses B01+B1, with a smooth transition in log
beta between the two. The physical electric field uses the total field
throughout. To keep the B1-only jump, set `mhd_uct_beta_blend=.false.`.
An explicit `yy_ct_covariant_seam_emf=.false.` also disables automatic
beta weighting. The startup log prints the three effective choices.

B1 splitting requires a three-dimensional grid, global time steps,
ideal MHD, HLL, and either internal energy or split total energy. Yin–Yang
CT with AMR supports zero prescribed B00 through explicit
`mhd_b1_split=T`. It uses continuous radial walls by default. Special
inner walls can supply physical total-field callbacks, as exercised by
the [0415 OFF case](../tests/yinyang/wind_characteristic/ct_fixed_flux/off_amr/README.md).
For beta weighting in this AMR mode,
set both `yy_ct_covariant_seam_emf=T` and `mhd_uct_beta_blend=T`.
GLM and ordinary spherical CT keep their own defaults. To request B1 splitting
on these other supported fixed-grid geometries/methods, set
`mhd_b1_split=.true.` and `B0field=.true.` with a current-free B00.
Use UCT-HLL for CT or `typedivbfix='glm'` and `usr_set_B0` for GLM.
Beta-weighted UCT is specific to Yin–Yang CT with covariant seam EMFs.

For enabled B1 splitting, `block%B0` holds B00+B01, and the evolved
magnetic slots hold B1. Add the two when a user callback requires the
physical field. A paired native restart saves B01 and B1 and regenerates
B00 from the same user background. See the
[checkpoint format](fileformat.md#b1-magnetic-splitting).

## GLM momentum source

Unsplit, total-field Yin–Yang MHD with `typedivbfix='glm'` and extended GLM
uses the normal field from the face Riemann solve in the momentum source
`-B div(B)`. Each finite-volume stage sums the outward magnetic flux over
the cell faces and divides by the cell volume. This applies on each active
mesh level. The startup log reports the effective setting. Existing user
modules and parameter files select it automatically. To reproduce the
cell-centered source, set `mhd_glm_face_divb=.false.` in `&mhd_list`.

Steps without a face Riemann solve (including a Hancock predictor) use
the cell-centered source. Directional splitting, separately advanced GLM
sources and background-field splitting also use the cell-centered source.
The option applies specifically to Yin–Yang extended GLM.

## GLM MHD AMR

Set `refine_max_level>1` to enable adaptive Yin–Yang GLM MHD, up to the native
limit `nlevelshi=20`. Refinement can reach the overset interface. The block
width on each axis must be at least twice the ghost width. This path uses
cell-centered ideal GLM MHD and global time stepping. HD and scalar
transport use fixed level-one grids. The GLM AMR path excludes internal
boundaries and forced output-level refinement via `level_io`, `level_io_min`
or `level_io_max`.

Before editing either tree, each rank checks the actual angular ghost stencil
on its proposed leaves. Native nesting and cross-patch checks repeat until
the proposal satisfies a one-level bound between every receiver and the
leaves its stencil uses. The check cancels conflicting sibling coarsening
and requests coarse-side refinement as needed. A split can be deferred to
a subsequent regrid when the proposal would require two generations at once.
Each patch retains its own tree and Morton ownership. Both patches take
the same startup and regrid collective paths, including cases where only
one patch changes. Ownership and exchange tables rebuild after topology
changes, migration and a paired checkpoint restart. The sparse leaf lookup
uses native block tuples and 64-bit cell addresses.

The receiving level defines a virtual donor grid. Four angular samples
supply the bilinear interpolation. An equal-level sample takes the native
primitive state. A coarser leaf reconstructs the sample with minmod slopes
and physical coordinate distances. A finer leaf supplies the volume mean
of its eight conserved child cells, which is converted to primitives before
angular interpolation. Vector samples and slopes use a common Cartesian
basis. The reconstructed density and pressure retain the positive donor
center value if reconstruction would make either nonpositive. Both native
radial stretch modes use their physical radial geometry.

For mixed-level physical radial corners, the receiving block supplies its
radial boundary condition after angular exchange has filled the radial
interior. The normal GLM boundary adjustment then uses those current angular
ghosts. Same-level corner stencils exchange the donor's radial ghost values.
When all leaves are level one, the original exchange plan supplies faces
and corners. The run summary reports level-one and mixed-layout exchange
costs separately. The two-level interior regression in `tests/yinyang/glm_amr`
checks migration, paired restart and fixed-grid and native spherical controls.
`tests/yinyang/glm_amr_cross` exercises refinement at the interface, mixed-level
donor transfer and radial corner closure.

### Parabolic thermal conduction with STS

Set `mhd_thermal_conduction=T` in `&mhd_list` and choose `sts_method=1`
(RKL2) or `sts_method=2` (Chebyshev) in `&sts_list`. This works with
GLM and experimental CT on level-one and adaptive meshes, using either
total energy or `mhd_internal_e=T`. Both patches share the minimum explicit conduction
timestep, the STS timestep limit and the stage count. A budget of
`sts_ncycles=1` uses one explicit conduction stage and limits the step
accordingly. RKL2 uses odd stage counts within the configured budget, so
an even budget permits at most the preceding odd count.
For LTRAC with Spitzer conductivity the stage selector uses the current
clipped cutoff temperature in the conductivity bound, including when the
face flux is saturated.

The ghost update before the first stage and after each stage exchanges
the internal-energy component alone. Angular
ghosts use the existing four-site stencil, limited coarse-donor
reconstruction and volume-weighted fine-donor restriction. The solver
keeps physical radial ghosts, including radial-angular corners, fixed
during STS and resumes the ordinary MHD ghost fill for the fluid update.
In-patch coarse–fine flux correction still applies. The overset
interface uses interpolation and does not enforce a common heat flux.
With CT, the STS ghost update holds both cell-centered and face-centered
magnetic fields fixed and skips CT radial boundary callbacks. The next
ordinary fluid ghost update resumes CT synchronization and boundary closure.
The [STS regression](../tests/yinyang/sts/README.md) compares both methods
with single-stage evolution, measures the overlap error, and checks AMR restart.
The [ghost-cell test](../tests/yinyang/sts/energy_exchange/README.md)
checks the interpolated energy and frozen components directly.
The [CT evolution test](../tests/yinyang/sts/ct/README.md) compares temperature
with small explicit steps across the seam and checks restart from a refined mesh.
The [isolated CT conduction test](../tests/yinyang/sts/ct_invariants/README.md)
checks the face and centered magnetic fields before and after a conduction step.

## Experimental CT AMR

Select `typedivbfix='ct'` to use the staged CT defaults.
Allow refinement by setting `refine_max_level>1` with the ordinary mesh and
refinement controls. TVDLF and HLL are supported at every level. Classical
total and internal energy, uniform angular spacing, global unsplit SSPRK3,
and the radial boundary choices above apply. Blocks need at least twice the
ghost width on every axis.

Split CT can reuse the cell-centered primitive state from flux preparation when
applying the update in the same RK substep. The cache holds one block-sized
array per active block, including ghost cells. A custom `usr_ct_stage` keeps
the original recomputation path. If a case supplies `usr_set_electric_field`
or `usr_set_wLR`, set `usr_ct_preserves_cell_state=.true.` in `usr_init`
only when both hooks leave the input cell state unchanged. Otherwise the
solver recomputes the primitives before applying the update.

Each patch uses native CT prolongation, restriction and edge reflux. The
opposite-patch plan checks the proposed ghost face and RK edge donor
stencils before each regrid and allows at most a one-level jump. It
constructs virtual donor-lattice face fluxes and edge integrals from the
true leaf data. Fine subface fluxes and fine collinear edge integrals add
with their native measures. The tensor prolongation acts on oriented
fluxes and line integrals before reconstructing and projecting vectors
onto the receiving patch. Native shared edges use the geometric owner at
their level. Fine segments take precedence when supplying an aligned
coarse edge donor on a coarse/fine junction.

The exchange packs donor edge values at all levels before any overset
updates. Each active face advances by the CT curl and the native reflux
correction. Magnetic overset interpolation and divergence closure operate
on ghost faces. The process preserves user-prescribed tangential edges
at the physical inner wall. This is a discretely solenoidal patch
update with approximate, rotated overset coupling. It supplies neither
a single global overset flux nor an exact curl commutator across the seam.

See [the stage API](yinyang_ct_stage_api.md#adaptive-ct-stage-and-ghosts) for
the exchange sequence and [the CT AMR tests](../tests/yinyang/ct_amr/README.md)
for the validation inputs.

## Level-one exchange and costs

The level-one schedule handles fixed-grid runs and phases of an adaptive
run when both patches have only level-one leaves. `mod_yinyang` gathers
ownership at startup and after changes in the AMR layout. It caches donor
indices, bilinear weights, basis matrices and peer schedules. Level-one
runtime messages carry primitive states;
velocity and magnetic field are interpolated in the global Cartesian frame and
rotated into the receiver basis. Scalar primitives, including GLM psi, use the
same convex weights. Existing physics conversions restore conserved variables.

`getbc` operates on its actual Runge–Kutta state argument. Radial physical BCs
precede overset exchange. Donors must be interior in both angular coordinates;
missing stencils abort with an overlap diagnostic. Radial donors can include
already-filled physical ghosts. There is no recursive ghost-to-ghost angular
interpolation. Both overlapping interiors evolve; this is interpolation coupling,
**not flux-conservative overset coupling**. No global mass/energy repair is applied.

There are no runtime donor searches or per-cell allocations. Messages are batched
by peer using nonblocking point-to-point MPI; block request lists avoid scanning
all requests per block. Bilinear receptors use four samples; donor requests are deduplicated per peer
at schedule construction, and the deduplicated schedule is reused at runtime. Timers report the maximum rank's accumulated primitive
packing time and communication/wait time separately; these maxima may come from
different ranks, and waiting includes load imbalance. Receiver interpolation and
conversion are included in the existing ghost-cell timer, not those two subtimers.

## Output and restart

Output basenames gain `_yin` or `_yang`. Native snapshots retain local spherical
coordinates/components; the Cartesian conversion path rotates Yang positions and
vectors. Existing generic readers must not interpret Yang coordinates as Yin.
The supplied diagnostic reader reconstructs both frames explicitly. Slices,
collapsed output and arbitrary downstream analysis are not validated for a
combined global sphere.

New snapshots have a version-2 `.dat.yy` sidecar (patch, MPI size, mesh,
staggered/background-field flags, step, time and data-file size), plus a
`.dat.yy.complete` record. Before overwriting a snapshot, both patches invalidate
their old completion records. Completion records are published only after both
patch data files and metadata have closed. Restart requires both snapshots,
sidecars and completion records and the literal filename placeholder.
Version-2 CT AMR snapshots can be read with a different valid even MPI world
size. The stored size and version must agree across the two patch sidecars.
Other modes retain the original MPI-size check.

```sh
mpirun -np 4 ./amrvac -if 'yy_{patch}0001.dat'
```

The standard snapshot reader checks geometry, extents and block shape; additional
checks reject inconsistent patch times, missing sidecars, incorrect patch/rank
metadata and stale timestamps. Version-2 reads reject missing/stale completion records, wrong field modes and
file-size mismatches. Legacy version-1 sidecars remain readable with a single
world-root notice; they retain their weaker historical guarantees. These checks
are not content checksums or crash-durable atomic filesystem transactions;
same-size corruption is not detected. Timestep, GLM wave speed, wall-time stop,
crash and `savenow` coordination use the world communicator.

## Running validation

All builds and runs must be outside the source repository. The runner copies
source (including untracked files and current edits), stores commit/diff evidence,
and points `AMRVAC_DIR` at the copied source. It requires NumPy, MPI and the
project compiler toolchain. Choose a new work directory:

```sh
python tests/yinyang/run_validation.py \
  --workdir /private/tmp/amrvac-tests/yy-UNIQUE \
  --extended --compile-matrix
```

The MHD `yy_test` namelist selects `initial_case=0` (Cartesian uniform flow/field),
`1` (advected density pulse in the overlap), or `2` (overlap pressure blast).
Separate `tests/yinyang/hd` and `rho` definitions exercise HD uniform flow and a
stationary scalar. Copy these cases to an external directory before using setup
and make. The scalar case checks exchange preservation, not advection accuracy.

`check_mhd.py SOURCE RUN_DIR SNAPSHOT` reports finite-state/pressure checks,
uniform-flow errors, near-edge error, a central-difference divergence estimate,
and weighted volume/mass/energy. The overlap partition is 1 outside the common
region and 1/2 within it, integrated with 16x16 angular subcells. Reported volume
bias makes quadrature error visible. Mass/energy changes also include radial
boundary fluxes; they are not a measured interface-only conservation defect.
The divergence estimate is not the solver's exact discrete divergence operator.
For the entropy case, the Python `diagnose(..., initial_case=1)` API uses the
translated analytic density pulse. Blast cases require positivity/stability
checks, not uniform-flow error assertions.

## Validation recorded on 2026-11-16

Source base: `6f5e6f10e5da5719dfc160da4591ae369450b603` plus this uncommitted
implementation, branch `codex/yinyang-grid-prep`. GNU Fortran 14.2 / local OpenMPI.
Detailed results/build copies are outside the repository at
`/private/tmp/amrvac-tests/yinyang-prep-20261115/`.

- Full modules and dependencies compile for 1D1V, **1D2V**, 1D3V, 2D2V, 2D3V,
  3D3V with debug bounds/FPE/temporary-array checks.
- 2/4/8-rank uniform-flow snapshots agree exactly; restart from step 5 to step 10
  agrees exactly with uninterrupted integration.
- Debug uniform flow runs 200 steps; scalar and HD smoke tests pass. Runtime stderr
  is empty for successful debug tests, including repeated exchange calls.
- Entropy pulse and pressure blast each run 50 steps on four ranks. Both retain
  positive density/pressure. These are smoke/stability tests, not shock accuracy
  or long-term coronal validation.
- At common time 0.026, grids per patch `(16,16,48)`, `(32,32,96)`, `(64,64,192)`
  give uniform-state combined L1 errors approximately `7.6e-5`, `2.2e-5`, `6.1e-6`.
  Maximum near-edge errors are `4.58e-4`, `1.90e-4`, `8.42e-5` respectively.
- The November 16 fixed-grid build rejected odd MPI size, AMR and CT. Changed restart MPI size, missing sidecars
  and inconsistent sidecar timestamps are tested failures.
- An optimized four-rank `(32,32,96)`-per-patch, 100-step run completes. This is a
  local timing observation, not a scaling result or a speedup versus spherical.

The v1 evidence supports a working fixed-grid experimental MHD implementation.
Production use still needs application-specific boundaries, resolution studies
for advected magnetic structure/waves and shocks, long-time divergence and
conservation budgets including radial fluxes, and dedicated scaling/memory
measurements. Strict conservative overset reconstruction is intentionally deferred.

## Guarded validation additions

`run_validation.py` uses serial GNU compilation under a 4 GiB process-tree cap;
MPI simulations and separate Python analysis jobs use 1 GiB. System accounting
uses anonymous+wired+physical-compressor pages with 65% start/68% stop thresholds.
Use a Python environment containing NumPy. Compilation and tests are sequential.
The extended runner refuses a refinement whose measured memory estimate exceeds
75% of the simulation cap; this is a resource failure, not a successful skip.
The guard also has a finite `--timeout-seconds` (default 3600); timeout and memory
termination preserve logs and return nonzero.

`checkpoint_faults.py VALIDATED_RUN EXTERNAL_WORKDIR` checks six metadata failure
paths after positive restart validation. Its MPI jobs have a 30-second timeout.
`overlap_diagnostics.py` reconstructs Cartesian magnetic fields from both patches
at identical sphere quadrature points. It reports the common interior sample
count and area, relative field differences, signed flux differences and absolute
normal-flux differences. These are overlap-consistency diagnostics, not a closed
sphere net flux or proof of globally conservative overset coupling.

`ct_preflight` is an ordinary spherical-grid prerequisite test using native CT
and a discrete-curl initialization. Passing it does not enable Yin-Yang CT.
