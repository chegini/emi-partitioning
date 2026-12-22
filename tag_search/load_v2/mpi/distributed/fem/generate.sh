#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
cd "$(dirname "$0")/../.."
base=$1
out=$2
shift 2
if [ "$#" -eq 0 ]; then set -- rizzo robin kermit gonzo animal rmtest; fi
mkdir -p "$out/independent" "$out/hybrid"
for m in "$@"; do
 test ! -e "$out/$m.txt"
 name=$(cat "../../$m/name")
 "${MPIEXEC:-mpiexec}" -n 10 ./emi-fem ${PEERS:+--peers} "$base/$m/$name" 10 16 \
    - "$out/independent/$name.part" \
    "distributed/paired/ptscotch/$name.part" "$out/hybrid/$name.part" > "$out/$m.txt"
 test -s "$out/independent/$name.part" && test -s "$out/hybrid/$name.part" || exit 1
 echo "$m"; grep -E '^parts=|^pair=|^stage=' "$out/$m.txt"
done
