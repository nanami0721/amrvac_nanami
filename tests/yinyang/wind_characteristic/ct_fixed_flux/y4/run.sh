#!/usr/bin/env bash
# Launch the cold-start 960-rank Whale reference job from the build and table directory.
set -eu
umask 077
case_dir="$(cd "$(dirname "$0")/.." && pwd -P)"
root="$PWD"
test "${LSB_DJOB_NUMPROC:?Run in an LSF allocation}" = 960
test -s tables/verified.json
mkdir "run-$LSB_JOBID"
cd "run-$LSB_JOBID"
mkdir data
printf '%s\n' "$LSB_MCPU_HOSTS" > allocation
awk '{if(NF!=30)exit 1;for(i=1;i<=NF;i+=2)if($(i+1)!=64 || seen[$i]++)exit 1}' allocation
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core I_MPI_HYDRA_BOOTSTRAP=lsf
ulimit -s unlimited
cp "$root/build/amrvac" "$case_dir/solarwind.par" "$case_dir/cases/Y4.par" .
sha256sum amrvac solarwind.par Y4.par > run.sha256
mpirun -np "$LSB_DJOB_NUMPROC" ./amrvac -i solarwind.par Y4.par > simulation.out 2>simulation.err
