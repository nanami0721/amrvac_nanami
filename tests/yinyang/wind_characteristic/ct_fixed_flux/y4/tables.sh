#!/usr/bin/env bash
# Prepare and validate the full 0415 hierarchy from a fixed-grid OFF directory.
set -eu
: "${1:?Supply the directory containing field.bin and its two native anchor and wall tables}"
anchor="$(cd "$1" && pwd -P)"
script_dir="$(cd "$(dirname "$0")" && pwd -P)"
python="${PYTHON:-python3}"
ranks="${LSB_DJOB_NUMPROC:-1}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ -n ${LSB_JOBID:-} ]]; then
    export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core I_MPI_HYDRA_BOOTSTRAP=lsf
fi
(cd "$anchor" && echo '99e80fae247f12274ad6ab3e3de77b5f7b0734e6d18644136d6f8f6c72e30e5d  field.bin' | sha256sum -c -)
"$python" "$script_dir/prepare_tiles.py" setup "$anchor" tables
for action in fill check; do
    if [[ $ranks -gt 1 ]]; then
        mpirun -np "$ranks" "$python" "$script_dir/prepare_tiles.py" "$action" "$anchor" tables
    else
        "$python" "$script_dir/prepare_tiles.py" "$action" "$anchor" tables
    fi
done
"$python" "$script_dir/prepare_tiles.py" finish "$anchor" tables
cat tables/verified.json
