# SPDX-License-Identifier: Apache-2.0
set -eu
c++ -O3 -std=c++17 graph.cpp -o graph
for d in rizzo robin kermit gonzo animal rmtest pepe; do
 mkdir -p "$d"
 time ./graph "../xavier10/$d/$(cat ../xavier10/$d/name)" "$d"
done
