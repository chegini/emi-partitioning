#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
f=$(cd "$(dirname "$0")/.." && pwd)
probe=$1
study=$2; exe=$3; shift 3
for m in "$@"; do
  for c in p1 adaptive; do
    "${PYTHON:-python3}" -B "$f/bench.py" "$study" "$exe" "pilot-$m-$c.csv" "$m" --mode "$c" --candidate ptscotch --maps "$f/joint/chosen" --steps 2 --probe "$probe"
  done
done
