#!/usr/bin/env bash
# Run the DEGAS2 chain for one example case.
#
#   tools/run_degas2.sh <case_dir> [step ...]
#
# Steps (default: all, in this order):
#   datasetup problemsetup geometry background tallysetup flighttest browse
#
# The DEGAS2 executables are taken from $DEGAS2_BIN (a build/bin directory).
# Each case declares which build it needs in <case_dir>/case.conf:
#   BUILD=uedge   -> DEGAS2 compiled with uedgeback.web as usr2dplasma.web
#   BUILD=default -> DEGAS2 compiled with the default def2dplasma
# and the bin dir can be given per build via $DEGAS2_BIN_UEDGE / $DEGAS2_BIN_DEFAULT.
set -euo pipefail

case_dir=$(cd "${1:?usage: run_degas2.sh <case_dir> [step ...]}" && pwd); shift || true
cd "$case_dir"
[ -f case.conf ] || { echo "no case.conf in $case_dir" >&2; exit 1; }
# shellcheck disable=SC1091
. ./case.conf      # BUILD, DG_IN, DB_IN, BROWSER_SCRIPT

case "$BUILD" in
  uedge)   bin=${DEGAS2_BIN_UEDGE:-${DEGAS2_BIN:-}} ;;
  default) bin=${DEGAS2_BIN_DEFAULT:-${DEGAS2_BIN:-}} ;;
  *) echo "unknown BUILD=$BUILD in case.conf" >&2; exit 1 ;;
esac
[ -n "$bin" ] && [ -x "$bin/flighttest" ] || {
  echo "Set DEGAS2_BIN_$( [ "$BUILD" = uedge ] && echo UEDGE || echo DEFAULT ) (or DEGAS2_BIN)" \
       "to the build/bin of a DEGAS2 '$BUILD' build." >&2; exit 1; }

steps=("$@"); [ ${#steps[@]} -gt 0 ] || \
  steps=(datasetup problemsetup geometry background tallysetup flighttest browse)

mkdir -p output
# keep a copy of the inputs this run used (checks/plots read flights etc. from here)
if [[ " ${steps[*]} " == *" background "* ]] || [ ! -d output/inputs_used ]; then
  rm -rf output/inputs_used; mkdir -p output/inputs_used
  cp degas2.in case.conf input/* output/inputs_used/
fi
run() { echo "===== $* ($(date +%T))"; "$bin/$1" "${@:2}" < /dev/null; }
for s in "${steps[@]}"; do
  case $s in
    datasetup)    run datasetup ;;
    problemsetup) run problemsetup ;;
    geometry)     run definegeometry2d "$DG_IN" ;;
    background)   run defineback "$DB_IN" ;;
    tallysetup)   run tallysetup ;;
    flighttest)   run flighttest ;;
    browse)       mkdir -p tallies; run outputbrowser "$BROWSER_SCRIPT" ;;
    *) echo "unknown step $s" >&2; exit 1 ;;
  esac
done
echo "===== done ($(date +%T)) — binaries: $bin"
