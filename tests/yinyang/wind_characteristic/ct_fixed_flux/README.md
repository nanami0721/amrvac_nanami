# Fixed-flux CT characteristic inner boundary

This 3D Yin–Yang test uses the seven ideal MHD waves to couple the inner-boundary state to an aligned Parker reference. The normal magnetic field is the single staggered field on the native CT face. Tangential CT edge electromotive forces at the inner wall are zero. This version uses the fixed-grid Yin–Yang wall hooks after angular exchange, and the existing MHD face hook after reconstruction. The executable expects inner energy, B1 splitting with a zero potential background, HLL and CT.

Build a 3D AMRVAC executable using this directory's mod_usr.t and the repository's setup.pl in a separate build directory. Start in a new empty run directory. Run the following commands using absolute paths to the case and the binary.

```sh
python3 "$CASE/make_radial_input.py"
OMP_NUM_THREADS=1 mpirun -np 2 "$BINARY" -i "$CASE/char_reference.par"
```

The radial synthetic input carries both magnetic polarities, with identical physical coordinates on both patches and constant radial flux along each ray. The test advances three steps and writes a pair of CT checkpoints. Applications can provide their own native face fields and reference walls using the same binary layout. The characteristic projection operates on total primitive fields and removes the frozen background when returning the solar-side reconstructed magnetic field. The physical outer boundary keeps its original prescription.
