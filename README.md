# Standalone EMI partitioning for openCARP

Generate a tag-to-rank map before running EMI or EMIP2. The only generated
input that openCARP needs is a text file named `<mesh>.part`, beside the
mesh inputs. The simulator reads it automatically from the `-meshname`
stem. It needs no partitioning patch, plugin or additional runtime flag.

## Generate a map

Use Python 3, C++17 and compatible MPI, METIS and ParMETIS installations.
The following example uses the local PETSc installation on macOS.

```sh
cd "$HOME/emi-partitioning"
P="$HOME/petsc"
export MPIEXEC="$P/bin/mpiexec"
export DYLD_LIBRARY_PATH="$P/lib:$HOME/sundials_mpich/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
make -j3 MPICXX="$P/bin/mpicxx" PARMETIS_PREFIX="$P"

# Use a private mesh directory to leave the original partition untouched.
work=$(mktemp -d)
src="$HOME/test/simula_EMI_2026/2_rizzo/meshes/rizzo36-sep-domi"
for ext in elem pts extra intra lon; do
    ln -s "$src.$ext" "$work/rizzo.$ext"
done
./generate-part "$work/rizzo" 10 --workers 4
```

The example generates `$work/rizzo.part` with four workers for ten simulation
ranks. Supply a stem without an extension. The generator groups tags by
integer division by two, pairing each myocyte with its corresponding
extracellular tag on the study meshes. Check that convention before using
a new mesh. It expects ASCII tetrahedra and counted .intra and .extra lists.
Each tag has one owner. The first integer in the map is twice the tag count,
followed by alternating tags and zero-based rank IDs.

The default uses ParMETIS followed by FEM-aware refinement. Use
`--seed /path/to/initial.part` to refine a compatible existing map.
The command checks tag coverage, rank coverage and group ownership and
refuses to overwrite a map. The solver-specific selections for the PT-SCOTCH comparison used prior
measurements and can differ from a fresh geometry-only run.

## Run openCARP

Use a build with the usual external EMI tag reader and the features required
by the chosen parameter file. These short PETSc checks use the memory
optimisation build and two time steps on RIZZO.

```sh
exe="$HOME/openCARP/validation/emi-split-20261220/memory/_build/bin/openCARP"
"$MPIEXEC" -n 10 "$exe" +F "$PWD/screen.par" -meshname "$work/rizzo" \
    -simID "$work/p1" -flavor petsc '-phys_region[0].ptype' 6 -p2_parab_pc 0 -emip2_aa 0
PETSC_OPTIONS="-emip2_aa_matrix_free true" "$MPIEXEC" -n 10 "$exe" \
    +F "$PWD/screen.par" -meshname "$work/rizzo" -simID "$work/p2" \
    -flavor petsc '-phys_region[0].ptype' 7 -p2_parab_pc 1 -emip2_aa 1
```

Match the tag IDs, mesh and number of ranks to the map. A missing or
empty map allows the simulator to fall back to its default assignment.
Check the rank element counts in the solver log against the generator's
final counts. Keep P1 and P2 in separate directories for different maps.

## Code and validation

- [Parallel partitioner](tag_search/load_v2/mpi/README.md) and [distributed refinement](tag_search/load_v2/mpi/distributed/README.md)
- [FEM-aware generator and experimental cost models](tag_search/load_v2/mpi/distributed/fem/README.md)
- [PT-SCOTCH comparison and presentation materials](tag_search/load_v2/mpi/distributed/fem/portfolio/README.md)
- [Selected P1 files](tag_search/load_v2/mpi/distributed/fem/portfolio/plan/p1/selected/) and [selected adaptive P2 files](tag_search/load_v2/mpi/distributed/fem/portfolio/plan/adaptive/selected/) for the six original ten-rank test cases

Run `make test MPICXX="$P/bin/mpicxx" PARMETIS_PREFIX="$P"` with NumPy
available. Set PYTHON to select a Python interpreter. MPI must be able to
launch local workers.

## Earlier experiments

This repository preserves the partition study from the openCARP revision
in [history/source-commit](history/source-commit). The original Morton
experiment redistributed individual extracellular tetrahedra inside a
single tag. A standard tag map cannot encode that operation. The original
changes are archived in [history/morton-opencarp.patch](history/morton-opencarp.patch).
The old run.py, local_refinement and early benchmark replay scripts describe
research runs with specific builds, paths and data. They are outside the
generator and build targets. The current workflow uses whole tags only.
