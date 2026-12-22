# SPDX-License-Identifier: Apache-2.0
set -eu
for d in "$@"; do
 ./smooth "../xavier10/$d/$(cat ../xavier10/$d/name)" "$d" >"$d/edges.txt"
 echo "$d"
 cat "$d/edges.txt"
done
