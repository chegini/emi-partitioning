#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
base=$1
out=$2
shift 2
cd "$(dirname "$0")/../../.."
mkdir -p "$out"/{wait,logs}
for m in "$@"; do
  name=$(cat "../../$m/name")
  test ! -e "$out/logs/$m.txt"
  seed="distributed/fem/profile/results/profiled/$name.part"
  "${MPIEXEC:-mpiexec}" -n 10 ./emi-fem --wait "$base/$m/$name" 10 64 "$seed" "$out/wait/$name.part" > "$out/logs/$m.txt"
  test -s "$out/wait/$name.part"
  echo "$m"; grep -E '^pair=|^spread=' "$out/logs/$m.txt"
done
