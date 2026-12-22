# SPDX-License-Identifier: Apache-2.0
set -eu
c++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib opt.cpp -lmetis -o opt
for mesh in "$@"; do
 cap=$(awk -F, -v m="$mesh" '$1==m{print $7}' ../restarts.csv)
 ./opt "$mesh" 96 "$cap" 2>"$mesh.search"
 tail -1 "$mesh.search"
done
