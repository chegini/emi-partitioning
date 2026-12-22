# SPDX-License-Identifier: Apache-2.0
set -eu
for d in "$@"; do
 n="$d/$(cat "$d/name")"
 ./check_maps "$n" "$d" > "$d/verified.log"
 tail -1 "$d/verified.log"
 python3 -c 'from pathlib import Path;import sys;d=Path(sys.argv[1]);assert (d/"verified.log").read_text().split(" loads")[-1].split()==(d/"gen.log").read_text().split(" loads")[-1].split()' "$d"
done
