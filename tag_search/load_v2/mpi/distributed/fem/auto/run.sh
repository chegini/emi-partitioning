#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
f=$(cd "$(dirname "$0")/.." && pwd)
study=$1; exe=$2; shift 2
for m in "$@"; do
  n=1
  case "$m" in rizzo|robin|kermit) n=3;; esac
  for ((trial=1;trial<=n;trial++)); do
    for mode in p1 adaptive; do
      file="$m-$mode-$trial.csv"
      "${PYTHON:-python3}" -B "$f/bench.py" "$study" "$exe" "$file" "$m" --mode "$mode" \
        --probe auto.dylib --steps 2 --maps maps --auto-study "$trial"
    done
  done
done
