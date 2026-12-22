#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Run from a fresh scratch directory with the matching MPI and PETSc environment.
set -eu
dir=$(cd "$(dirname "$0")" && pwd)
study=$1
exe=$2
dest=$3
mkdir -p "$dest"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for mesh in rizzo robin kermit gonzo animal rmtest; do
  steps=2
  repeats=3
  case $mesh in
    rizzo|robin|kermit) steps=10 ;;
    animal|rmtest) repeats=2 ;;
  esac
  for mode in p1 adaptive; do
    "${PYTHON:-python3}" -B "$dir/../bench.py" "$study" "$exe" "$dest/$mesh-$mode.csv" "$mesh" \
      --mode "$mode" --joint --steps "$steps" --maps "$dir/chosen" --repeats "$repeats"
  done
done
"${PYTHON:-python3}" -B "$dir/analyze.py" --out "$dest/summary" "$dest"/*.csv
