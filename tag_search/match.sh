# SPDX-License-Identifier: Apache-2.0
set -eu
python3 matched.py
c++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib match.cpp -lmetis -o match
for m in rizzo robin kermit gonzo animal rmtest;do
 time nice -n 15 ./match "$m" 96 2>"matched/$m.log"
 tail -1 "matched/$m.log"
done
