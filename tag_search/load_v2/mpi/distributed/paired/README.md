# Peak load and communication in whole-tag EMI partitions

The local standalone generator writes one map for P1 and adaptive P2 on each
original mesh. The openCARP executable reads this external tag map. Morphology,
bath connectivity and treatment of membrane interfaces remain unchanged.

## Findings

Open the [comparison table](analysis/comparison.html) to toggle absolute
values. [Per-run data](analysis/runs.csv), [the PT-SCOTCH comparison](analysis/ptscotch.csv),
[the previous generator comparison](analysis/previous.csv) and
[the aggregate results](analysis/summary.csv) are available as CSV.

Fifty-four successful solver runs contributed to the results. Negative changes
mean the revised maps used less memory, took less time or sent less data.
Every row below reports the median of the relative changes for the listed
mesh and method combinations.

| Reference and sample | Cases | Peak RSS | Wall time | PETSc payload |
|---|---:|---:|---:|---:|
| Previous distributed maps, RIZZO, ROBIN and KERMIT | 6 | −1.38% | −2.48% | +2.82% |
| PT-SCOTCH, all six meshes | 12 | −0.75% | +0.25% | −2.10% |
| PT-SCOTCH, RIZZO and ROBIN with three repetitions | 4 | −1.19% | +1.03% | +6.70% |
| PT-SCOTCH, excluding both fallback meshes | 8 | −0.71% | +0.69% | +0.57% |

Peak RSS fell in eight of twelve comparisons with PT-SCOTCH. Six runs were
faster and seven sent less logged data. Removing the two meshes that required
a fallback reverses the sign of the median payload change. The data support
using the method experimentally. They do not establish an overall runtime
advantage or justify replacing PT-SCOTCH. The largest accepted differences
between each tested map and PT-SCOTCH were 0.000168 mV on membranes and
0.0000477 mV on discs.

[Resource monitoring](analysis/large_resource.log) also covers rejected
attempts. Columns give local time, case, sampled sum of solver RSS in GiB,
swap used in MiB, free disk in GiB, system free percentage and swap growth
in MiB. The comparison uses per-process maxima collected by /usr/bin/time.

## Refinement

The default configuration still uses one ParMETIS start and no block search.
Two optional parameters control the additional work.

* `--blocks 90` allows 90 extra passes after multilevel refinement. Shuffle
  the ranks into disjoint pairs, then select at most five tag groups on each
  side of a pair. Evaluate all assignments of these groups within the pair.
  A subset sum over incident group masks counts the shared unknowns missing
  from each side. Each worker contributes from its own graph records.
  Every batch is checked against a complete halo recount. A rejected search
  may still explore another state. The best feasible assignment is restored.
  The search stops after the larger of 32 and the requested patience in
  passes without an improvement.
* `--starts 16` tries sixteen deterministic ParMETIS starts, including the
  original order. Additional starts permute graph rows and invert the map
  before refinement. Inputs and incidence lists are reused. The selected
  map minimizes a geometric prediction of communication and load imbalance.
  Multiple starts cannot be combined with an explicit initial map.
  An explicit tetrahedron cap excludes infeasible seeds. Without one each
  start uses its own initial maximum, so competing methods can have different
  peak tetrahedron counts.

Let v and s be relative deviations from mean tetrahedron and interface-side
counts on a rank and let x+ denote the positive part. The extra local penalty is

    3 (v+)² + 0.6 (s+)² + 8 ((0.68 v + 0.32 s)+)².

The selection score across starts is the expected halo cost divided by the
first feasible seed's cost (at least one) plus twice the following quantity

    max(0.68 v + 0.32 s) + 0.35 max(v) + 0.15 max(s).

These coefficients are heuristic. The selection does not use timed solver
results, PT-SCOTCH maps or pilot data. Both methods use whole paired tags.
This study uses shared bath vertices for both solvers to test a reusable
partition. The general generator also supports activity-dependent edge costs.

## Study design

The PT-SCOTCH references come from the earlier 96-trial study. They minimize
the shared bath vertex halo among trials satisfying that study's original
tetrahedron cap. See [the trial records](../../../../restarts.csv). The offline
search policies and budgets differ. Solver comparisons use identical process
counts and inputs on a single Mac. Both methods receive precomputed partitions.
The earlier distributed maps are in [the single-start results](../results/).

The protocol uses PETSc on 10 MPI ranks, mesh-specific stimulation, two steps
of 10 µs and the same openCARP executable. The adaptive configuration uses
matrix-free P2 volume terms and block preconditioning. Runtime covers launch,
setup, both steps and output. Peak memory is the maximum per-rank RSS from
macOS /usr/bin/time -l. PETSc payload is half the summed Main Stage message
length across all ranks. This excludes unlogged communication. It differs
from the static halo count used during partitioning.

The benchmark checks the map's minimum and maximum tetrahedron counts against
the openCARP log, PETSc error output, the presence of three frames, stimulation,
matching surface geometry and a 0.001 mV tolerance for changes relative to
PT-SCOTCH. This is a short consistency check, with no inference about
propagation accuracy or long-run scalability.

On RIZZO and ROBIN each of the three methods occupied each position in
the launch order once. Medians use three runs per method, then the percentage
change is computed from the two medians. Larger runs are exploratory.

## Solver validation exceptions

On GONZO the sixteen-start winner passed the geometric tests, but both P1 attempts
failed. In the retained log PETSc reported indefinite preconditioning at
iteration 14 with residual 0.0720785. This does not identify a root cause.
The [original failed map](failed/gonzo) includes the diagnostic excerpt and
its geometry.
On RMTEST the [sixteen-start partition](failed/rmtest) produced a maximum
membrane difference of 0.001488 mV against the paired PT-SCOTCH run.
This exceeded the preselected 0.001 mV consistency threshold. The disc
difference was 0.0000153 mV. The comparison cannot determine which map is
closer to a converged reference.

The alternative for each failed case is the same block refinement with a single
start. The RMTEST alternative coincides with the earlier distributed P1 map.
The solver settings and tolerance remain fixed. Original failed pairs are
excluded from timing summaries. These fallbacks were selected after validation
failed and do not demonstrate that the search reliably produces valid maps.
The runtime cost of trying and rejecting a map is also excluded.


## Reproduction

From the mpi directory, compile the generator as in the
[standalone instructions](../README.md). Set the environment for the local
PETSc MPI installation and openCARP build. Use a Python environment with
NumPy, the existing serial study files and the original meshes. The timing
harness uses macOS memory statistics and the local large-mesh resource guard.

```sh
tool="$PWD/distributed/paired"
study="$HOME/openCARP/validation/EMI-partition-5"
exe="$HOME/openCARP/validation/emi-split-20261220/field/_build/bin/openCARP"
export MPIEXEC="$HOME/petsc/bin/mpiexec"
export PATH="$HOME/petsc/bin:$PATH"
export DYLD_LIBRARY_PATH="$HOME/petsc/lib:$HOME/sundials_mpich/lib"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
cd "$work"
python3 -B "$tool/select_maps.py" "$study/pt-scotch" regenerated
for record in "$tool"/failed/*/reason.txt
do
    mesh=$(basename "$(dirname "$record")")
    name=$(cat "$study/pt-scotch/$mesh/name")
    mkdir -p fallback
    "$MPIEXEC" -n 10 "$tool/../../emi-refine" "$study/pt-scotch/$mesh/$name" \
        "fallback/$name.part" 10 --blocks 90 > "fallback/$mesh.txt"
    python3 -B "$tool/fallback.py" regenerated "$mesh" fallback "$(cat "$record")"
done
for file in "$tool"/revised/*.part "$tool"/ptscotch/*.part
do
    cmp "$file" "regenerated/$(basename "$(dirname "$file")")/$(basename "$file")" || exit 1
done
python3 -B "$tool/bench.py" "$study" "$exe" small.csv rizzo robin --repeats 3 --previous
python3 -B "$tool/bench.py" "$study" "$exe" kermit.csv kermit --previous
for mesh in gonzo animal rmtest
do
    python3 -B "$tool/bench.py" "$study" "$exe" "$mesh.csv" "$mesh" || exit 1
done
python3 -B "$tool/report.py" analysis small.csv kermit.csv gonzo.csv animal.csv rmtest.csv
```

The timing harness reads the saved map directories next to bench.py.
A successful cmp verifies that these are the regenerated maps.
RMTEST uses cell 139 and the same memory-saving allocator settings for both
adaptive runs. The other meshes use the stimulation from screen.par.
A fresh temporary directory holds simulation outputs for each run. After
reading and checking the output, the harness releases the temporary files.

The [geometry file](geometry.csv) includes the two previous single-start maps
for each mesh. The [generation log](generation.csv) reports timings over all
starts and search counters for the chosen start. The winner index begins at
zero. Generation costs are excluded from solver measurements and should be
added for a one-off run.

The first RMTEST adaptive attempt with the fallback partition hit the local
memory guard at 4,014 MiB swap growth. No timing from it enters the comparison.
The retry launches only the adaptive pair in a fresh process. To reproduce
these two RMTEST launches separately, use `--mode p1` and `--mode adaptive`
with two distinct CSV destinations. Pass both CSV paths to report.py.
Large-mesh RSS is particularly sensitive to compression and swap on this host.
