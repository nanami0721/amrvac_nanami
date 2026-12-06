#!/bin/bash
# Run from a case in the patched source checkout; compile in a separate output directory.
set -euo pipefail
case_home=$(cd "$(dirname "$0")" && pwd)
tree=$(cd "$case_home/../../.." && pwd)
work=$(mkdir -p "$1" && cd "$1" && pwd)
arch=${2:-default}
py=${PYTHON:-python3}
mkdir -p "$work/$arch" "$work/source/lib"
# Export the source as actually present, including a newly applied module.
# Compile artifacts always go under the separate work tree.
for folder in arch src tools; do
  rsync -a "$tree/$folder/" "$work/source/$folder/"
done
cp "$tree/setup.pl" "$work/source/"
cp "$tree/lib/makefile" "$work/source/lib/"
guard_relative=tests/yinyang/interface_transport/convergence/memory_guard.py
mkdir -p "$work/source/$(dirname "$guard_relative")"
cp "$tree/$guard_relative" "$work/source/$guard_relative"
export AMRVAC_DIR="$work/source"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [[ $(uname) == Darwin ]]; then
  export PATH="/usr/local/openmpi/bin:/opt/homebrew/bin:$PATH"
  export DEVELOPER_DIR=/Library/Developer/CommandLineTools
  guard="$work/source/$guard_relative"
  limit=4096
else
  export PATH="/opt/openmpi-5.0.8/bin:$PATH"
  export LD_LIBRARY_PATH="/opt/openmpi-5.0.8/lib:${LD_LIBRARY_PATH:-}"
  guard="$case_home/linux_guard.py"
  limit=8192
fi
cd "$work/$arch"
cp "$case_home/mod_usr.t" .
"$AMRVAC_DIR/setup.pl" -d=3 -arch="$arch"
"$py" "$guard" --out "compile-$(date +%Y%m%dT%H%M%S)-$$" --limit-mib "$limit" -- \
    make 'F90=mpif90 --param ggc-min-expand=5 --param ggc-min-heapsize=4096' -j1
