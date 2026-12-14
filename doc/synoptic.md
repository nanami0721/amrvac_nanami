# Global synoptic maps

`convert_type='synoptic_mpi'` creates global longitude–latitude maps from a single 3D MHD checkpoint. It accepts full spherical meshes with periodic longitude and paired Yin–Yang meshes with full sphere coverage, at fixed resolution or with native AMR. Use the checkpoint's user module, physics options, boundary callbacks, mesh parameters and unit system. For Yin–Yang, set `restart_from_file` with `{patch}` and keep both DAT files and their checkpoint sidecars together. A complete version-2 pair may be read with a different even MPI size. Each patch receives half the ranks and `max_blocks` must accommodate the resulting rank-local partition.

Add a parameter overlay to the original case. Set `convert=T`, `autoconvert=F`, `firstprocess=F` and leave the snapshot time and the AMR hierarchy intact. The map uses synchronized ghost cells on the native checkpoint mesh. The conversion processes one snapshot per invocation.

## Shell maps

Set `map_mode='shell'` to sample the fluid state at the center of each output pixel. All shell radii must be within the simulated radial domain, including its bounding faces. The sampler chooses one leaf owner per global position and interpolates on that leaf's native grid, using synchronized neighbors near block interfaces. Velocity and magnetic vectors are expressed in the global spherical basis. Positive `vr` and `Br` are outward, `vtheta` and `Btheta` point toward increasing colatitude, and `vphi` and `Bphi` point toward increasing longitude. Magnetic fields describe the physical total field for split-field MHD. The fixed-grid Yin–Yang CT sampler exchanges a temporary copy of the frozen faces for magnetic stencils spanning block boundaries. It preserves the checkpoint's interior values. The ownership rule uses Yin for global Cartesian directions with x|x| + y² − z² ≥ 0 and Yang elsewhere. Radial components are interpolated as scalars. Tangential vectors are interpolated in Cartesian coordinates and projected onto the global tangent basis. At physical radial boundaries and the poles of a spherical chart, one-sided stencils use the first or last two centers. Values near a sharp boundary can therefore be extrapolations. `ne` and `nH` use the configured EOS.

| Fields | Units |
| --- | --- |
| `rho` | g cm⁻³ |
| `ne`, `nH` | cm⁻³ |
| `vr`, `vtheta`, `vphi` | km s⁻¹ |
| `T` | K |
| `pth` | dyn cm⁻² |
| `eint` | erg cm⁻³ |
| `Br`, `Btheta`, `Bphi`, `Bmag` | G |
| `beta` | 1 |
| `mass_flux` | g cm⁻² s⁻¹ |

`mass_flux` is the signed radial mass flux density and `beta` is the ratio of thermal to magnetic pressure. In the zero-field limit where beta is undefined, the map stores a NaN.

## White-light maps

Set `map_mode='whitelight'` for a single-snapshot synthetic rotational synoptic map. Choose a constant observer latitude and evenly spaced observer longitudes covering a full turn. Each view samples a ring of rays at the requested impact radius. Position angle is measured north through east. The code performs optically thin Thomson integrations through the simulated volume, with adaptive quadrature within each ray segment, for total brightness `B` and polarized brightness `pB`, expressed relative to mean solar disk brightness. The impact radius must exceed 1 R☉ and be below the outer face. An impact radius inside the simulation's inner cavity still samples material along the ray outside the cavity.

Assign each ray the global longitude and latitude of its closest approach to the Sun in that observer's plane of sky. Both limbs contribute. Store the median of the assigned rays in each map cell. A zero `map_median_window` assigns rays to their containing cells. A positive window accepts rays within the specified half-width of a cell center in both longitude and latitude, with periodic longitude. A ray may contribute to multiple windows. `sample_count` is the number of contributing rays. Empty cells have zero count and NaN brightness. A ray tangent at the pole has no defined longitude and is omitted from the map assignment.

With `map_nrgf=T`, the normalized radial graded filter centers and scales the B and pB samples by their separate mean and population standard deviation across each view's position-angle ring before binning. A ring whose standard deviation is at most 10⁻⁸ of its peak absolute brightness has zero normalized brightness. The image includes `B_nrgf` and `pB_nrgf` alongside the original brightness channels. These normalized channels are dimensionless. The [Fig. 7 parameter overlay](../tests/yinyang/radiation/fig7.par) uses the settings below. Use a checkpoint extending beyond 4.93 R☉ and supply its actual name and matching parameters.

```fortran
&filelist
  convert=T
  autoconvert=F
  firstprocess=F
  convert_type='synoptic_mpi'
  restart_from_file='data/wind_{patch}0010.dat'
/
&synopticlist
  map_mode='whitelight'
  map_prefix='fig7_'
  map_radii=4.93d0
  map_radius_unit='Rsun'
  map_nlon=90
  map_nlat=90
  map_observer_lat=-5.56d0
  map_nviews=360
  map_npa=720
  map_nrgf=T
  map_median_window=2.5d0
/
```

Observer longitudes start at zero and advance by 360° / `map_nviews`. Position angles are the centers of `map_npa` equal intervals. The observer latitude is a parameter for this example. No ephemeris or time series is inferred. Longitude is the simulation longitude. Calling it Carrington longitude requires the corresponding alignment in the simulation. The highest accessible tangent latitude is 90° minus the absolute observer latitude. Near the poles some bins may remain empty even after a full turn. No detector occulting mask or PSF is applied.

For a spherical checkpoint, enter the actual DAT path without a patch placeholder. Set `map_mode='both'` to generate both products at each radius. The native shell is evaluated at a physical point. The white-light map describes emission integrated through the plasma along the associated sightline.

## Parameters and VTI layout

| Option | Default and meaning |
| --- | --- |
| `map_mode` | `'shell'`. Also accepts `'whitelight'` and `'both'`. |
| `map_prefix` | `'synoptic_'`. May include an existing output directory. |
| `map_radii` | Required list of one to 128 distinct positive radii. Output numbering follows list order. |
| `map_radius_unit` | `'Rsun'` for 1 R☉ = 6.957 × 10¹⁰ cm. Use `'code'` for simulation length units. |
| `map_variables` | `'ne','vr','T','Br'`. Shell fields in output order. Field selection is case-insensitive and output uses the spelling in the units table. |
| `map_nlon`, `map_nlat` | `360`, `180`. Number of output cells in longitude and latitude. |
| `map_observer_lat` | `0.d0`. White-light observer latitude in degrees. |
| `map_nviews`, `map_npa` | `360`, `720`. White-light observer azimuths and position angles per view. |
| `map_nrgf` | `T`. Include white-light normalized brightness maps. |
| `map_median_window` | `0.d0`. White-light median half-width in degrees. |

Only world rank zero writes files. For snapshot `0000`, the first requested radius produces `synoptic_0000_shell_r001.vti`, `synoptic_0000_whitelight_r001.vti`, or both files, according to `map_mode`. Use distinct prefixes to keep results from multiple conversions of the same snapshot. Each Float64 CellData array is ordered longitude-fast, starting at the south latitude row. Cell edges cover longitude 0–360° and latitude −90–90° with uniform spacing. Every sample is at the angular cell center. ImageData FieldData includes `time_code`, `time_seconds`, `radius_code`, `radius_Rsun`, the source geometry, angular units, and `units_<field>` for each product. White-light files include observer, ring sampling, filter, window and aggregation metadata.

A runnable [paired Yin–Yang example](../tests/yinyang/radiation/README.md#synoptic-maps) uses the existing uniform shell checkpoint and provides an optional Matplotlib plotting command.
