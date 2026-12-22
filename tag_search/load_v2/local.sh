# SPDX-License-Identifier: Apache-2.0
set -eu
source ../../../ROBIN.l3qDEz/env.sh
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/../../.mpl"
"$SP" "$@"
