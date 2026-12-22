#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Run in a new scratch directory with frozen maps in maps/profiled.
set -eu
f=$(cd "$(dirname "$0")/.." && pwd)
probe=$1
study=$2; exe=$3; shift 3
for m in "$@"; do
  for c in p1 adaptive; do
    for kind in check pair; do
      extra=(--repeats 1)
      if [ "$kind" = check ]; then
        extra=(--probe "$probe")
      elif [ "$m" = rizzo ] || [ "$m" = robin ] || [ "$m" = kermit ]; then
        extra=(--repeats 2)
      fi
      "${PYTHON:-python3}" -B "$f/bench.py" "$study" "$exe" "$kind-$m-$c.csv" "$m" --mode "$c" --candidate profiled --maps maps --steps 2 "${extra[@]}"
    done
  done
done
