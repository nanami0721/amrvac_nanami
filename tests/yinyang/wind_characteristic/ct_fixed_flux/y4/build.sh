#!/usr/bin/env bash
# Run in the external working directory with an MPI Fortran compiler loaded.
set -eu
: "${AMRVAC_DIR:?Set AMRVAC_DIR to the external source checkout}"
case_dir="$(cd "$(dirname "$0")/.." && pwd -P)"
source_dir="$(cd "$AMRVAC_DIR" && pwd -P)"
export AMRVAC_DIR="$source_dir"
case "$(pwd -P)/" in
    "$source_dir/"*) echo "Choose a build directory outside AMRVAC_DIR" >&2; exit 2 ;;
esac
mkdir -p build
cd build
sed -e 's/^module mod_usr$/module mod_wind_case/' \
    -e 's/^end module mod_usr$/end module mod_wind_case/' "$case_dir/mod_usr.t" > mod_usr.t
cat "$case_dir/y4/current_amr.t" >> mod_usr.t
"$AMRVAC_DIR/setup.pl" -d=3 -arch="${1:-default}"
make -j"${BUILD_JOBS:-1}"
