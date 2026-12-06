# Four fixed-flux CT solar-wind tests

These 3D Yin–Yang cases share one user module, Parker atmosphere, outer boundary and CT discretization. The inner wall holds its normal magnetic flux fixed through zero tangential edge EMFs. The files in `cases/` select the initial velocity and the inner boundary. Pass one of them **after** the shared mesh and physics parameters.

| Case | Initial velocity | Inner boundary during evolution |
|---|---|---|
| Y0 | Radial Parker flow | Prescribe radial Parker flow and anchor the tangential field in the nearest ghost layer to the input wall. |
| Y1 | Parker flow projected onto the field | Use the same magnetic prescription as Y0. Project ghost velocities onto the local field after the magnetic update. |
| Y2 | Same as Y1 | Extrapolate the tangential field from the coronal side and project the ghost velocity onto the updated field. |
| Y3 | Same as Y1 | Use the seven ideal-MHD characteristics at the inner boundary. Incoming waves use the field-aligned Parker reference and outgoing deviations come from the corona. Use the native CT normal face field. |

For a nonzero field, the projection of a radial Parker speed `u(r)` is `v = u(r) Br B / |B|²`. Y0 to Y1 changes both the initial and ghost velocities. Y2 and Y3 share an initial state so their comparison measures the change in the evolving boundary prescription.

## Build once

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
for f in yin.bin yang.bin yin-wall.bin yang-wall.bin; do ln -s "$OFF/$f" .; done
OMP_NUM_THREADS=1 mpirun -np "$RANKS" "$BINARY" -i "$CASE/solarwind.par" "$CASE/cases/$c.par"
```

One full-resolution snapshot pair occupies about 5.54 GiB. Input arrays, executables and snapshots stay in the working directories.
