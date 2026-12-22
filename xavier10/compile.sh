# SPDX-License-Identifier: Apache-2.0
set -eu
mpicxx -O2 -std=c++17 generate.cpp -I mb/src/include -L mb/lib -lptscotch -lscotch -lscotcherr -lz -o generate
