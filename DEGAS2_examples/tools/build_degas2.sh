#!/usr/bin/env bash
# Build the serial DEGAS2 executables needed by the examples.
#
#   tools/build_degas2.sh <degas2_src_dir> [uedge]
#
#   uedge : copy src/uedgeback.web -> src/usr2dplasma.web first, so that defineback
#           reads a UEDGE plasma ("uedge" build, cases 1 and 2).
#   (none): defineback uses the default def2dplasma ("default" build, case 3);
#           src/usr2dplasma.web must then NOT exist.
#
# Use two separate source checkouts for the two builds (the choice is compiled in).
# The build runs in a clean environment (env -i) so that conda / modules cannot
# inject their own compilers, HDF5 or netCDF. Tested on Ubuntu 24.04, gfortran 13,
# netCDF-C 4.9 / netCDF-Fortran 4.5, cmake 4.x.
set -euo pipefail
SRC=$(realpath "${1:?usage: build_degas2.sh <degas2_src_dir> [uedge]}")
MODE=${2:-default}
CMAKE=$(command -v cmake) || { echo "cmake not found" >&2; exit 1; }
NPROC=$(nproc 2>/dev/null || echo 4)

if [ "$MODE" = uedge ]; then
  cp "$SRC/src/uedgeback.web" "$SRC/src/usr2dplasma.web"
  touch "$SRC/src/usr2dplasma.web"
elif [ -e "$SRC/src/usr2dplasma.web" ]; then
  echo "ERROR: $SRC/src/usr2dplasma.web exists -> this would be a 'uedge' build." >&2
  echo "       Remove it (or use a separate checkout) for the default build." >&2
  exit 1
fi

mkdir -p "$SRC/build"
cd "$SRC/build"
echo "configuring ($MODE build) -> $SRC/build/cmake.log"
env -i HOME="$HOME" TERM="${TERM:-dumb}" PATH="$(dirname "$CMAKE"):/usr/bin:/bin" \
  NETCDF_DIR=/usr CMAKE="$CMAKE" NPROC="$NPROC" \
  bash -c '
    set -e
    "$CMAKE" .. -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
                -DCMAKE_C_COMPILER=/usr/bin/gcc \
                -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran \
                -DCMAKE_IGNORE_PREFIX_PATH="$HOME/anaconda3;$HOME/miniconda3;/usr/local" \
                > cmake.log 2>&1
    echo "compiling -> $PWD/make.log"
    make -j"$NPROC" datasetup problemsetup definegeometry2d defineback tallysetup \
                    flighttest outputbrowser > make.log 2>&1
  ' || { echo "build failed, see $SRC/build/cmake.log and make.log" >&2; exit 1; }
echo "Built into $SRC/build/bin:"
ls "$SRC/build/bin"
