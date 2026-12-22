# SPDX-License-Identifier: Apache-2.0
set -eu
export PATH="$HOME/petsc/bin:$PATH"
export DYLD_LIBRARY_PATH="$HOME/petsc/lib:$HOME/sundials_mpich/lib"
export OMP_NUM_THREADS=1
for d in "$@"; do
  n="$d/$(cat "$d/name")"
  if test -s "$n.part"; then continue; fi
  echo "$(date +%T) $n"
  mpiexec -n 10 ./generate "$n" "$n.part.tmp" >"$d/gen.log" 2>&1 || { tail -20 "$d/gen.log"; exit 1; }
  tail -c 190 "$d/gen.log"
  python3 validate.py "$d"
done
