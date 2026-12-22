#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
f=$(cd "$(dirname "$0")/.." && pwd)
study=$1; exe=$2; plan=$3; shift 3
for mesh in "$@"; do
  for t in 1 2; do
    for mode in p1 adaptive; do
      extra=()
      if [[ "$mesh" == rmtest && "$mode" == p1 ]]; then extra=(--tight-p1); fi
      "${PYTHON:-python3}" -B "$f/bench.py" "$study" "$exe" "$mesh-$mode-$t.csv" "$mesh" \
        --steps 4 --mode "$mode" --maps "$plan/$mode" --probe auto.dylib \
        --selection-trial "$t" ${extra[@]+"${extra[@]}"}
    done
  done
done
