# SPDX-License-Identifier: Apache-2.0
set -eu
c++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib search.cpp -lmetis -o search
for m in rizzo robin kermit gonzo animal rmtest;do
 time ./search "$m" 96 2>"$m/search.log"
 tail -1 "$m/search.log"
done
./search rizzo 128 92237 tight 2>rizzo/tight.log
