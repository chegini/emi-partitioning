# SPDX-License-Identifier: Apache-2.0
set -eu
for d in "$@"; do
 ./smooth "../pt-scotch/$d/$(cat ../pt-scotch/$d/name)" "$d" >"$d/edges.txt"
 echo "$d"
 cat "$d/edges.txt"
done
