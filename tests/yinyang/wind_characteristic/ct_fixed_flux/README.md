# Fixed-flux CT solar-wind tests

These 3D Yin–Yang cases share a wind user module, Parker atmosphere, outer boundary and CT discretization. The inner wall holds its normal magnetic flux fixed through zero tangential edge EMFs. The files in `cases/` select the initial velocity and the inner boundary. Pass one of them **after** the shared mesh and physics parameters.

| Case | Initial velocity | Inner boundary during evolution |
|---|---|---|
| Y0 | Radial Parker flow | Prescribe radial Parker flow and anchor the tangential field in the nearest ghost layer to the input wall. |
| Y1 | Parker flow projected onto the field | Use the same magnetic prescription as Y0. Project ghost velocities onto the local field after the magnetic update. |
| Y2 | Same as Y1 | Extrapolate the tangential field from the coronal side and project the ghost velocity onto the updated field. |
| Y3 | Same as Y1 | Use the seven ideal-MHD characteristics at the inner boundary. Incoming waves use the field-aligned Parker reference and outgoing deviations come from the corona. Use the native CT normal face field. |
| Y4 | Same as Y3 | Same characteristic wall as Y3, with current-based AMR and conservative OFF face tables. |

For a nonzero field, the projection of a radial Parker speed `u(r)` is `v = u(r) Br B / |B|²`. Y0 to Y1 changes both the initial and ghost velocities. Y2 and Y3 share an initial state so their comparison measures the change in the evolving boundary prescription.

For the Y4 build, refinement rules and multilevel table preparation, see [Y4 with AMR](y4/README.md).

## Build Y0–Y3

Use this branch with an MPI Fortran compiler. Set `AMRVAC_DIR` to an absolute path to a separate source checkout and `WORK` to an absolute path to a new working directory. Choose a compiler configuration from `arch/` for your machine.

```sh
CASE="$AMRVAC_DIR/tests/yinyang/wind_characteristic/ct_fixed_flux"
mkdir -p "$WORK/build"
cd "$WORK/build"
cp "$CASE/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -arch=default
make -j1
BINARY="$WORK/build/amrvac"
```

## Three-step test with a synthetic field

The generator needs Python 3 and NumPy. The inclined field samples both magnetic polarities and makes the velocity projection measurable. Omitting `--inclined` gives the original radial-field test.

```sh
mkdir "$WORK/inputs"
(cd "$WORK/inputs" && python3 "$CASE/make_radial_input.py" --inclined)
for c in Y0 Y1 Y2 Y3; do
    mkdir "$WORK/$c"
    (
        cd "$WORK/$c" || exit 1
        ln -s "$WORK/inputs/"*.bin .
        OMP_NUM_THREADS=1 mpirun -np 2 "$BINARY" -i "$CASE/char_reference.par" "$CASE/cases/$c.par"
    ) || exit 1
done
```

Each directory should contain initial and step-3 snapshots for both patches, with a matching `.dat.yy.complete` marker. Step 3 is at code time 0.00075. On the inclined input the Y1, Y2 and Y3 initial active cells agree. After three steps the three solutions differ, while each case retains its initial wall normal field.

## Parker and CT configuration

Use `&eos_list gamma=` to change the adiabatic index in both the
polytropic reference and the MHD characteristics. The Parker solver is
for the accelerating, transonic branch. Parameters outside that branch
are rejected when they fail to bracket the subsonic normalization.

The optional `&off_init` fields default to the 0415 atmosphere and input
location.

| Parameter | Default | Meaning |
|---|---:|---|
| `parker_reference_radius` | 1.8 | Radius in solar radii at which the reference density and pressure are normalized |
| `parker_reference_temperature` | 2.01e6 | Temperature normalization in K, used in the original Bernoulli and pressure prescriptions |
| `parker_reference_density` | 6.9289614722927535e-3 | Density at the reference radius, in code units |
| `face_table_dir` | `'.'` | Directory containing the native tables for both patches |
| `off_amr` | `F` | Read per-level tables and prescribe child inner radial faces during refinement |
| `frozen_fraction` | 0 | Initial frozen share of total magnetic field when using per-level tables |

The Y3 reference at the Riemann face uses the physical inner boundary
radius. The ghost reference uses each ghost cell's own radius. The
characteristic projection uses the total normal field and the correct
frozen field on each side when it writes the face state. The ordinary
build retains startup and ongoing sanity checks for plasma and CT
divergence. See the [AMR tests](off_amr/README.md) for forced regrids,
ghost-field audits, restart tracing and the historical 72.091 km/s
reference-velocity regression.

## Full-resolution OFF run

The shared `solarwind.par` uses 600 × 96 × 280 cells per patch, 1.8–20 solar radii and gamma = 1.05. It starts from the OFF field and saves snapshots at code times 0, 8, 18 and 20. Place your own matching 0415-format `field.bin` in a separate input directory named by the absolute path `OFF`. It must contain a four-int32 little-endian header (3, 600, 180, 360) and a Fortran-order array of float64 values. Generate the native CT face tables and tangential reference walls once.

```sh
(cd "$OFF" && python3 "$CASE/off_input/prepare.py" && python3 "$CASE/off_input/wall.py")
```

Within an MPI allocation, set `RANKS` to the allocated rank count (960 for the reference production layout). Select a case and use a fresh output directory.

```sh
c=Y3
mkdir -p "$WORK/full-$c/data"
cd "$WORK/full-$c"
for f in yin.bin yang.bin yin-wall.bin yang-wall.bin yin-geometry.txt yang-geometry.txt; do ln -s "$OFF/$f" .; done
OMP_NUM_THREADS=1 mpirun -np "$RANKS" "$BINARY" -i "$CASE/solarwind.par" "$CASE/cases/$c.par"
```

One full-resolution snapshot pair occupies about 5.54 GiB. Input arrays, executables and snapshots stay in the working directories.


## Prepare another compatible OFF input

Use one geometry JSON file for the fixed face tables, tangential wall
maps and any subsequent AMR preparation. Omitted fields use the defaults
for the reference dataset. The following example specifies an alternate
raw table and aligned fixed grid.

```json
{
  "raw_shape": [12, 48, 96],
  "patch_shape": [12, 24, 32],
  "radius": [1.9, 3.0],
  "radial_ratio": 1.04,
  "theta_degrees": [40, 140],
  "phi_degrees": [-144, 144],
  "polar_cells": 5,
  "polar_ratio": 1.05,
  "magnetic_unit": 1.997578467786909
}
```

The fixed and raw grids share radial faces. The source covers a full
sphere with uniformly spaced periodic longitude cells. The colatitude
mesh uses the chosen number of stretched cells at each pole and a
uniform band between them. Native patches use uniform angles, a common
angular extent and the standard Yin–Yang rotation. Give the raw
magnetic field and `magnetic_unit` in the same units. The binary layout
is four little-endian int32 values `(3, nr, ntheta, nphi)` followed by
Fortran-order float64 fields in the local spherical basis.

```sh
mkdir "$WORK/anchor"
python3 "$CASE/off_input/prepare.py" --raw "$OFF/field.bin" --geometry "$OFF/geometry.json" --out "$WORK/anchor"
python3 "$CASE/off_input/wall.py" --raw "$OFF/field.bin" --geometry "$OFF/geometry.json" --out "$WORK/anchor"
python3 "$CASE/off_amr/prepare.py" "$OFF/field.bin" "$WORK/anchor" "$WORK/hierarchy" \
  --geometry "$OFF/geometry.json" --root 6 12 16 --levels 2
```

Set the run's domain size, bounds and stretch to match its prepared
tables. AMRVAC reads angles in turns in the parameter file. The CT table
headers and per-patch `*-geometry.txt` sidecars contain bounds in
radians. The sidecar stores a version, root shape, root radial stretch
and the six domain bounds. It works alongside the unchanged binary face,
wall and multilevel layout formats. Legacy fixed-grid tables can still
be read using their shape and bounds headers. Legacy 0415 AMR bundles
without geometry sidecars use their historical source stretch and
source-grid alignments for validation.
