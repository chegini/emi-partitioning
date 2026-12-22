# SPDX-License-Identifier: Apache-2.0
set -eu
for d in "$@"; do
 mkdir -p "$d"
 n="../pt-scotch/$d/$(cat ../pt-scotch/$d/name)"
 ./refine "$n" "$d" >"$d/results.log"
 echo "$d"
 grep RESULT "$d/results.log"
done
