#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Run in a fresh directory with the layout-enabled probe and generated maps.
set -eu
f=$(cd "$(dirname "$0")/.." && pwd)
study=$1; exe=$2; maps=$3; shift 3
for m in "$@"; do
  for trial in 1 2 3; do
    for mode in p1 adaptive; do
      extra=()
      if [[ "$m" == rmtest && "$mode" == p1 ]]; then extra=(--tight-p1); fi
      file="$m-$mode-$trial.csv"
      "${PYTHON:-python3}" -B "$f/bench.py" "$study" "$exe" "$file" "$m" --mode "$mode" \
        --probe auto.dylib --steps 2 --maps "$maps" --memory-study "$trial" ${extra[@]+"${extra[@]}"}
    done
  done
done
