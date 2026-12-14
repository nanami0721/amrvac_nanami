# Yin–Yang radiation synthesis

Generate an isothermal, uniform-density MHD shell between 1.25 and 3 R☉,
then synthesize AIA and white-light images from the paired snapshots.
This example requires MPI and generates its own input. Set `AMRVAC_DIR` to
an external source copy. Run in an empty directory separate from the
magnetic topology example.

```sh
example="$AMRVAC_DIR/tests/yinyang/radiation"
cp "$example/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -v=3 -arch=debug
make -j1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpirun -np 2 ./amrvac -i "$example/amrvac.par"
mpirun -np 4 ./amrvac -i "$example/amrvac.par" "$example/euv.par"
mpirun -np 4 ./amrvac -i "$example/amrvac.par" "$example/white.par"
```

Open `euv_0000.vti` (AIA 171 Å) and `white_0000.vti` (LASCO/C2 total
brightness B and polarized brightness pB) in ParaView. Each image combines
both patches. All ranks compute rays and only world rank zero writes files.

## Synoptic maps

Use the same executable and snapshots to generate shell and white-light
maps at 1.75 and 2.50 R☉. The four VTI files include field units, radius
and time. Longitude runs from 0° to 360° and latitude from south to north.

```sh
mpirun -np 4 ./amrvac -i "$example/amrvac.par" "$example/synoptic.par"
```

Optionally plot a map with Python, NumPy and Matplotlib. Missing white-light
pixels appear gray. The second command draws the neutral line when the
shell contains both magnetic polarities. The default uniform shell has zero
magnetic field everywhere.

```sh
python3 "$example/plot_synoptic.py" synoptic_0000_whitelight_r001.vti pB -o pB.png
python3 "$example/plot_synoptic.py" synoptic_0000_shell_r001.vti ne --br-zero -o density.png
```

[fig7.par](fig7.par) is a separate template for a solar-wind snapshot
extending beyond 4.93 R☉. Set the checkpoint path and observer latitude for
your case. Rotating a single snapshot combines both limbs at different
viewing angles and assumes a stationary corona. See the
[synoptic map guide](../../../doc/synoptic.md) for fields, NRGF and sampling.

## Convert your own snapshots

Use the original case's user module, mesh, physics, energy equation, units,
background field and boundary callbacks. Keep required auxiliary files,
both DAT files, their `.yy` metadata and the v2 `.yy.complete` markers
together. The reader substitutes `yin` and `yang` for `{patch}`. For offline
conversion of a complete v2 pair you can change the even MPI rank count.
Each patch uses half the ranks. Allow enough `max_blocks` per rank for the
new partition. Evolution restarts retain their existing checks.

For example, append the following overlay to your case parameters with
`-i amrvac.par image.par`. Replace the checkpoint name before running.

```fortran
&filelist
  convert=T
  autoconvert=F
  firstprocess=F
  restart_from_file='data/polytropic_{patch}0010.dat'
  convert_type='EIvtiCCmpi'
/
&emissionlist
  filename_euv='aia193_'
  wavelength=193
  LOS_theta=90.d0
  LOS_phi=0.d0
  image_rotate=0.d0
  radsyn_fov_rsun=-3.d0,3.d0,-3.d0,3.d0
  radsyn_npix=1024,1024
  activate_unit_arcsec=F
  radiation_transfer='thick'
  radsyn_thick_scheme='foreground'
  output_tau=T
  output_absorption_fraction=T
/
```

### View and sampling

- `LOS_theta` and `LOS_phi` are the observer's global colatitude and
  azimuth in degrees. `image_rotate` is also in degrees. The example looks
  from +x toward the origin, with +y to the right and +z up.
- `radsyn_fov_rsun` gives xmin, xmax, ymin, ymax at the pixel edges in
  solar radii. The default square spans the outer sphere. Rays pass through
  pixel centers. Output coordinates default to arcseconds. Set
  `activate_unit_arcsec=F` for code units. One solar radius is 6.957 × 10¹⁰ cm
  and one arcsecond corresponds to about 725 km.
- Set both `radsyn_npix` counts to fit the requested field exactly. Without
  them the converter rounds the field outward about its center to whole
  instrument pixels or, with `dat_resolution=T`, mesh spacings.
  `dat_resolution_mode='nominal'` uses the finest permitted level and
  `'minimum'` uses the smallest physical leaf spacing across both patches.
  For large domains specify counts explicitly and prefer VTI to save
  memory on the root rank.
- `R_opt_thick` defaults to the inner face `xprobmin1` in code units
  (1.25 here). Rays through the projected disk retain the near-side corona.
  Omit the parameter or use `-1.d0` for this default. Positive values are
  in physical solar radii. Use `1.d0` for the previous cutoff or `0.d0`
  to see through the empty cavity. Other negative values are invalid.
  This setting leaves the solar radius in the Thomson kernel unchanged.
- The LASCO occulting disk separately blocks the entire ray, including
  foreground emission. C1, C2 and C3 default to 1.1, 2 and 3.7 R☉.
  Override with `R_occultor` greater than 1. Neither disk setting affects
  `synoptic_mpi` maps.

### Radiation and transfer

- AIA uses `EIvtiCCmpi` or `EIvtuCCmpi` at 94, 131, 171, 193, 211, 304 or
  335 Å. Optically thin transfer is the default. The response uses the
  EOS densities n_e n_H. Output is DN per second per reference pixel of
  width 0.6 arcsec divided by `instrument_resolution_factor`. Changing
  the field or pixel counts leaves this calibration unchanged.
- Thick EUV accumulates H I, He I and He II absorption from near to far.
  For foreground depth τ and segment depth Δτ the default contribution
  is j Δs exp(−τ). The `constant_source` scheme multiplies it by
  (1−exp(−Δτ))/Δτ, with limit 1 at zero. `tau` is the optical depth along
  the visible ray. `absorption_fraction` is 1−I/Ithin, or zero when
  Ithin vanishes.
- White light uses `WIvtiCCmpi` or `WIvtuCCmpi` with
  `filename_whitelight`, `whitelight_instrument` and thin transfer.
  Disable both optical-depth diagnostics. Two-point Gaussian quadrature
  integrates Thomson scattering per segment. Both B and pB are relative
  to the mean solar disk brightness.
- Native instrument sampling applies the Gaussian PSF by default. With
  explicit pixel counts or mesh spacing, enable `instrument_postprocess=T`
  for convolution on the output grid. The image is zero-padded and the
  white-light mask is reapplied. Absorption uses the two convolved
  intensities. Optical depth retains its original ray value.

### Mesh traversal and memory

`ray_method='auto'` or `'sph_dda'` walks the active leaf cells using
their actual faces, including radial stretching. Degenerate crossings fall
back to full face intersections for the block. Use `'sph_intersection'`
to force that method. Both patches must cover colatitudes 45°–135° and
azimuths −135°–135° in their own frame. Rays split at the seam. In global
coordinates Yin owns x|x| + y² − z² ≥ 0, including rays along the seam.
Yang owns the remainder. The integrator does not smooth patch differences.

`radsyn_pixel_batch` sets the batch size. For thick EUV,
`radsyn_segment_batch_factor` limits the per-rank segment buffer. Set it
to zero to use `radsyn_segment_memory_mb` instead. The communication limit
is controlled by `radsyn_segment_comm_factor`. Batches shrink automatically.
Increase the budget if a single ray exceeds the limit. The fluid state,
leaf cache and root image require additional memory.

## Regression tests

Run both checks in another empty directory with the compiled `./amrvac`
and a Python environment containing NumPy.

```sh
python3 "$example/check.py"
python3 "$example/check_synoptic.py"
```

The first driver writes `metrics.json`. It checks analytic chord lengths,
absolute AIA 171 intensity, viewing geometry, both ray methods, tangent
rays, stretched grids, local AMR, CT, split fields, both energy equations,
cold shells and screens, and white-light convergence. The second creates
`synoptic-regression/` and checks the shell fields, a uniform-density
Thomson integral, NRGF, missing pixels, 2- and 4-rank agreement, field
selection and invalid parameters. Its fixed CT test compares the total
magnetic field against a uniform global z-directed field at 1.52 R☉.
