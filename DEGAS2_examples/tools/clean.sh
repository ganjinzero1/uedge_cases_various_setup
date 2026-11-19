#!/usr/bin/env bash
# Remove everything a DEGAS2 run creates in a case directory (keeps inputs + reference).
set -euo pipefail
cd "${1:?usage: clean.sh <case_dir>}"
rm -rf output tallies run.log figures
rm -f poly_* fort.* geomtestc.silo uedge_sonnet outputscript sources.out testdata.out \
      density.out density_*.txt temperature_*.txt
echo "cleaned $(pwd)"
