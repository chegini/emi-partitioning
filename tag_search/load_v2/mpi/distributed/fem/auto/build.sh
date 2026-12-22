#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -eu
src=$(cd "$(dirname "$0")/.." && pwd)
"$1/bin/mpicxx" -std=c++17 -O2 -Wall -Wextra -dynamiclib -DEMI_MEASURE_LAYOUT "$src/profile/probe.cpp" -I"$1/include" -L"$1/lib" -lpetsc -o "$2"
