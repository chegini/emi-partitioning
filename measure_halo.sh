# SPDX-License-Identifier: Apache-2.0
set -eu
for m in pepe rizzo robin kermit gonzo animal rmtest;do
  test -s "$m/halo_tag.txt" && test -s "$m/halo_morton.txt" || exit 1
done
mpiexec -n 10 ./halo pepe rizzo robin kermit gonzo animal rmtest > halo_blocks.csv
"$SP" halo_plot.py
