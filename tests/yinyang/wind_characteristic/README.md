# Spherical characteristic boundary for ideal MHD wind

For the four Yin–Yang CT inner-boundary comparisons with synthetic or OFF input, see [Y0–Y3 fixed-flux tests](ct_fixed_flux/README.md).

Use the patch matching the source revision and build in a separate run tree.

| Source revision | Workspace patch | Native Yin–Yang GLM momentum source |
|---|---|---|
| `aab2c96851f2fff27c617ebe5f16203ee54e81ad` | `amrvac-wind-characteristic-aab2c968.patch` | Riemann face divergence by default |
| `8558df7ab113e6671e2ae63d0a9c27c6b95a01e4` | `amrvac-wind-characteristic.patch` | Cell-centered divergence |

The characteristic hook supplies the exterior state before the common GLM solve. On `aab2c968`, the default Yin–Yang momentum source uses that same common face field. The matching ordinary spherical run keeps its native GLM default.

```sh
cd tests/yinyang/wind_characteristic
bash compile_case.sh /tmp/wind-characteristic debug
python3 configure.py /tmp/wind-characteristic/smoke smoke --ranks 2
python3 run_cases.py /tmp/wind-characteristic /tmp/wind-characteristic/smoke --arch debug --ranks 2 --gzip
python3 analyze.py /tmp/wind-characteristic/smoke
```

The synthetic radial shell needs no external field file. Mac builds and runs use the local process-tree guard. On AMAX use the default architecture and eight physical cores for the same profiles. Analysis needs NumPy. The real OFF profile requires a matching source namelist, lookup table, and snapshot pair.

`wind_inner_bc` defaults to `legacy`. The other modes are `projected_ghost`, `char_reference`, and `char_physical`. Physical constraints use a fixed GLM face normal field and exactly four incoming physical waves. The physical-to-reference transition is a bounded smooth blend; the fallback and blend are counted separately.

The optional `source_compat` profile applies to radial, synthetic Parker acoustic tests. It uses a checkpointed primary-state scalar updated by the native SSPRK source stage. Its reconstructed values and actual HLL flux are zero in every direction. The real OFF profiles leave it disabled.

## Real OFF restart

Start with the original matching OFF deck. For the characteristic reference candidate, the relevant entries are

```fortran
&wind_case
 coordinate='yinyang'
 wind_inner_bc='char_reference'
 fix_face_br=.true.
/
&mhd_list
 typedivbfix='glm'
 boundary_divbfix(1)=.false.
/
```

Use `wind_inner_bc='char_physical'` for the four incoming constraints. Keep the original radial and angular grid, outer-boundary configuration and OFF table. The example below creates the four comparison decks from a source restart at physical time 3.0 and advances to 3.02.

```sh
python3 configure.py /tmp/wind-characteristic/real real --source-deck /path/to/original/amrvac.par --start 3.0 --duration 0.02
python3 run_cases.py /tmp/wind-characteristic /tmp/wind-characteristic/real --arch default --ranks 8 --gzip \
  --off /path/to/off --restart '/path/to/data/polytropic_{patch}0030.dat'
```

The `--off` directory contains `hmi_synchronic_0408_v1_40_Rss_2.5_lmax10.bin` for this application. The original Yin and Yang DATs and their `.yy` and `.yy.complete` files must be present. The pinned native Yin–Yang restart checks the same patch and MPI layout as the checkpoint. A changed-rank Yin–Yang check in this suite compares independent runs from identical initial data.

The validation uses HLL, GLM, minmod, classical unsplit ideal-gas MHD and one thread per MPI rank. The optional synthetic Parker memory additionally requires global unsplit stepping without raw-state diffusion and uses one checkpointed scalar. The OFF comparison uses the original nine primary quantities and the original thermodynamic and magnetic inputs.

The checked-in `char_reference.par` runs the synthetic Yin–Yang GLM reference boundary for three SSPRK steps with two MPI ranks. In an empty run directory use the executable built above and pass `-i /path/to/char_reference.par`.
