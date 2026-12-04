#!/usr/bin/env bash
# Quick start: run the example cases and compare them with the stored references.
#
#   export DEGAS2_BIN_UEDGE=/path/to/degas2_uedge/build/bin      # cases 1, 2, 5a, 5b
#   export DEGAS2_BIN_DEFAULT=/path/to/degas2_default/build/bin  # cases 3, 4
#   ./run_examples.sh            # cases 1, 2, 5a, 5b (~10 s each) + quick tests of 3 (~15 s), 4 (~1 min)
#   ./run_examples.sh 2          # only case 2   (also: 1, 3, 4, 5a, 5b)
#   ./run_examples.sh 3 full     # case 3 with the reference 500k flights (~20 min; case 4 ~23 min)
#   PYTHON=/path/to/python ./run_examples.sh   # python with numpy + h5py (default python3)
#
# Every case can also be run by hand, step by step (see README.md).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
which=${1:-all}; mode=${2:-quick}; PY=${PYTHON:-python3}

run_uedge() {         # cases 1, 2, 5a, 5b (deterministic, bit-identical check)
  local c=$1
  echo "################ $c"
  tools/run_degas2.sh $c > $c/run.log 2>&1 || { tail -20 $c/run.log; exit 1; }
  $PY tools/check_reference.py $c
}

restore=()            # VNM cases whose inputs are put back to 500k flights on exit
trap 'for c in "${restore[@]}"; do $PY $c/scripts/make_vnm_inputs.py > /dev/null; done' EXIT

run_vnm() {           # 3_vnm or 4_vnm_pfr
  local c=$1
  echo "################ $c ($mode)"
  $PY -c 'import numpy, h5py' 2>/dev/null || {
    echo "$PY: needs numpy and h5py (pip install numpy h5py, or set PYTHON=...)" >&2; exit 1; }
  if [ "$mode" = full ]; then
    $PY $c/scripts/make_vnm_inputs.py
  else
    restore+=("$c")
    $PY $c/scripts/make_vnm_inputs.py --nflights 5000
  fi
  tools/run_degas2.sh $c > $c/run.log 2>&1 || { tail -20 $c/run.log; exit 1; }
  (cd $c && $PY scripts/exit_matrix.py)
  $PY tools/check_reference.py $c
}

case $which in
  all) run_uedge 1_uedge_novacuum; run_uedge 2_uedge_vacuum; run_vnm 3_vnm; run_vnm 4_vnm_pfr
       run_uedge 5a_uedge_novacuum_wallrecyc; run_uedge 5b_uedge_vacuum_wallrecyc ;;
  1)   run_uedge 1_uedge_novacuum ;;
  2)   run_uedge 2_uedge_vacuum ;;
  3)   run_vnm 3_vnm ;;
  4)   run_vnm 4_vnm_pfr ;;
  5a)  run_uedge 5a_uedge_novacuum_wallrecyc ;;
  5b)  run_uedge 5b_uedge_vacuum_wallrecyc ;;
  *)   echo "usage: $0 [all|1|2|3|4|5a|5b] [quick|full]" >&2; exit 1 ;;
esac
echo "done. Clean up with: tools/clean.sh <case>"
