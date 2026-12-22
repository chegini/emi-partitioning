# SPDX-License-Identifier: Apache-2.0
set -eu
cd "$(dirname "$0")"
source ../../../ROBIN.l3qDEz/env.sh
export PYTHONDONTWRITEBYTECODE=1
for arg in "$@"; do
 "$SP" -u bench_v2.py "$arg" || { echo "failed $arg"; exit 1; }
done
