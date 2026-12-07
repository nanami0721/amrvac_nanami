# Y4 solar wind with adaptive refinement

Y4 uses the Y3 characteristic inner boundary, the same field-aligned Parker initial flow, γ = 1.05 and the original OFF magnetic field. Its root grid has 600 × 96 × 280 cells per patch from 1.8 to 20 solar radii. The highest permitted level is 3. The shared [wind parameters](../solarwind.par) and [Y4 overrides](../cases/Y4.par), in that order, reproduce the cold-start setup with snapshots at code times 0, 8, 18 and 20.

## Mesh refinement

The [refinement callback](current_amr.t) forms the indicator `S = |curl B| Δmin / |B|` using the total field and the smallest physical cell width. The inequalities are evaluated without division. One eligible active cell with `S > 1` requests refinement at L1. At L2 the threshold is `S > 0.25` in the low corona. A block can coarsen if every cell eligible at its level has `S < 0.125` or the block lies entirely outside the allowed region. A cell with both zero field and zero curl can coarsen. AMRVAC applies its sibling and neighbor constraints to these requests.

The 0415 settings use 2.5 solar radii as the outer edge of the low corona. The upper level is L2 above 60° absolute heliographic latitude and L1 above 75°. Both patches use the same physical latitude. The radial cutoff, latitude limits, choice of local cell width, block aggregation and 10-iteration regrid interval are implementation choices for this comparison. Bounds, thresholds and regrid interval are in the Y4 overrides.

## Build and run

Use an external source copy, a separate working directory and a matching MPI compiler. The example below uses Whale's Intel MPI environment, Bash, LSF and Python 3.11+ with NumPy. Set `AMRVAC_DIR`, `WORK` and `OFF` to absolute paths. The [fixed-grid preparation](../README.md#full-resolution-off-run) supplies the two native patch tables and both wall tables alongside `field.bin` in `OFF`.

```sh
CASE="$AMRVAC_DIR/tests/yinyang/wind_characteristic/ct_fixed_flux"
mkdir -p "$WORK"
cd "$WORK"
source /share/apps/intel/oneapi_2023.1.0/setvars.sh
export AMRVAC_DIR BUILD_JOBS=4 PYTHON=/share/apps/anaconda/2024.02/bin/python
bsub -q serial -n 4 -W 1:00 -J y4-build -o build.%J.out bash "$CASE/y4/build.sh" intel
bsub -q mpi -n 256 -R 'span[ptile=64]' -W 8:00 -J y4-tables -o tables.%J.out bash "$CASE/y4/tables.sh" "$OFF"
```

Set `BUILD_ID` and `TABLE_ID` to the two job IDs returned above. Submit the production run from the same working directory.

```sh
bsub -q mpi -n 960 -R 'span[ptile=64]' -W 72:00 -w "done($BUILD_ID) && done($TABLE_ID)" \
    -J Y4-char-amr -o run.%J.out bash "$CASE/y4/run.sh"
```

[prepare_tiles.py](prepare_tiles.py) reuses the production OFF quadrature and conservative face-flux constraints. L1 references the fixed-grid anchor, L2 covers the full domain, and L3 covers the innermost 160 root radial cells (to 3.51105 solar radii, including a buffer for whole blocks). Each parallel worker owns a longitude slab. A separate readback checks summed child-face fluxes and verifies that each child has one eighth of its parent's net flux. A successful preparation writes `tables/verified.json`.

In the 960-rank reference run, the maximum relative flux residual over all 560 slabs was 4.54 × 10⁻¹⁶ or less. The initial leaf counts (L1/L2/L3) were 1909/4888/0 on Yin and 1801/5752/0 on Yang. The innermost L2 block began at 2.5250 solar radii on both patches. This pair of initial checkpoints occupied 15.8 GiB before filesystem replication.
