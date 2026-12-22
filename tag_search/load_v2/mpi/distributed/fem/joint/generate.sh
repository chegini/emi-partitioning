#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
cd "$(dirname "$0")/../../.."
dir=distributed/fem/joint
base=$1
out=$2
mkdir -p "$out"/{joint,hybrid}
for m in rizzo robin kermit gonzo animal rmtest; do
  name=$(cat "../../$m/name")
  test ! -e "$out/$m.txt"
  "${MPIEXEC:-mpiexec}" -n 10 ./emi-fem --joint "$dir/models/$m.txt" "$base/$m/$name" 10 16 \
    - "$out/joint/$name.part" "distributed/paired/ptscotch/$name.part" "$out/hybrid/$name.part" > "$out/$m.txt"
  test -s "$out/joint/$name.part"
  test -s "$out/hybrid/$name.part"
  echo "$m"; grep -E '^cost=|^stage=' "$out/$m.txt"
done
