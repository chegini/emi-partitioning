# Does balancing work across ranks reduce MPI waiting?

This follow-up to the [PETSc profiling study](../profile/README.md)
tests an optional `emi-fem --wait` refinement of an existing external map.
The solver, default partitioner and previous six maps are unchanged.
All three methods use the same intact tag groups and the original meshes.

## Findings

[Comparison chart](comparison.png) · [Per-case changes](results/comparison.csv) · [Measurements](results/runs.csv)

Relative to the previous maps, rank-mean waiting decreased in 8 of 12
mesh and solver combinations and 16 of 24 individual matched trials.
The median reduction was 2.86%. Peak wait fell 5.70%, solve time fell
1.20% and PETSc payload rose 1.66%. The median change in waiting per
Krylov iteration was −1.79%.

| New map relative to | Rank-mean wait | Peak wait | Solve time | Payload |
|---|---:|---:|---:|---:|
| Previous, P1 | −2.54% | −6.17% | −0.66% | +1.70% |
| Previous, adaptive P2 | −3.07% | −5.70% | −1.20% | +1.66% |
| Previous, all | −2.86% | −5.70% | −1.20% | +1.66% |
| PT-SCOTCH, P1 | −2.33% | −2.73% | +1.10% | −4.88% |
| PT-SCOTCH, adaptive P2 | −2.67% | −10.45% | −1.46% | −3.48% |
| PT-SCOTCH, all | −2.33% | −7.99% | −0.63% | −4.46% |

The previous map recorded 3.23% less rank-mean waiting than PT-SCOTCH
in this batch. The earlier batch showed 2.22% more. The sign reversal
on unchanged inputs illustrates timing variability. For each of the
12 cases the two changes relative to PT-SCOTCH and the direct change
between maps are separate ratios. Their medians can give different
rankings. Use the direct matched ratio to assess refinement.

The strongest result on a large mesh was RMTEST. Waiting fell 11.29% for
P1 and 9.24% for adaptive P2 relative to the previous map. Adaptive P2 also
used 8.11% fewer iterations, leaving a 1.23% reduction in waiting per
iteration. Conversely GONZO had about 13% more waiting in both solvers,
and ANIMAL P1 had 21.86% more. Each large case has only one trial. Even
among the smaller cases the KERMIT P1 changes ranged from −3.30% to
+63.39%. These results support keeping the option experimental. They
do not establish a reliable speedup or a general advantage over PT-SCOTCH.

All 72 launches completed. The maximum membrane and disc differences
against both reference maps were 0.0006791 mV and 0.0000458 mV or less,
respectively. Every matched trial passed the active-edge and voltage checks.

## Search

Waiting was uneven across ranks in the earlier profiles. For example, on
ANIMAL adaptive P2, rank 7 waited 2.86 s and rank 5 waited 1.74 s.
A rank with less local work can wait for a busier neighbour. The objective
therefore penalizes both excess work on the busiest rank and differences
between ranks. It does not interpret longer waits as extra work to be
removed from that rank.

For rank r, let V, F and H be the relative deviations from their means
of the local volume stiffness sparsity estimate (vertices plus twice the
edges), interface sides and shared vertices. A deviation is the local
count divided by the rank mean minus one, or zero for an absent feature.
The [two workload estimates](cost.hpp) use fixed heuristic weights.

- P1 uses 0.75 V + 0.10 F + 0.15 H.
- Adaptive P2 uses 0.50 V + 0.30 F + 0.20 H.

The score uses 45% root mean square deviation across both estimates and
all ranks, 35% largest positive deviation, 8% maximum partner count,
7% vertex halo and 5% edge halo. The latter three values are divided by
the corresponding value on the previous map. Partner counts use unique
other ranks sharing a bath vertex. The model targets synchronization
indirectly. It has no exact model of a moving front or AMG hierarchy.

The search starts with the archived profile-guided map for each mesh.
It tests individual moves, exchanges and small neighbouring subdomain
recuts using up to 64 passes. The number of rank pairs, membrane cuts
and disconnected components may not increase. For each of the vertex
and edge halo counts, maximum shared vertices, maximum shared edges,
maximum tetrahedra, maximum interface sides and maximum structural
byte estimate, we allow at most 1% growth from the input map. Limits
use integer rounding down. They do not bound measured PETSc traffic
or peak RSS. A preliminary search prohibiting any halo growth could not
move any group on RIZZO or ROBIN. The 1% budget and all six maps were
fixed before benchmarking. No per-mesh solver result was used to replace
a candidate.

## Matched experiment

Each trial uses three fresh launches. The PT-SCOTCH partition is the
archived [control](../../paired/ptscotch). The previous map is the
[profile-guided partition](../profile/results/profiled). The new map is
the result of the additional refinement. All launches use the same
[rank profiler](../profile/probe.cpp), solver build and single-host setup.
We used ten MPI ranks, one thread per rank, two 10 µs steps, P1 or
matrix-free adaptive P2. The benchmark rotates the first method across
meshes, solvers and repeats. RIZZO, ROBIN and KERMIT have three matched
trials per solver. GONZO, ANIMAL and RMTEST have one. All changes are
computed from the current trials. The previous study's +2.22% is a
historical observation and cannot be subtracted from the new values.

For each rank we sum time in MPI_Wait, Waitall, Waitsome and Waitany in
the two time-step KSPSolve calls, excluding the initial solve. Mean wait
averages these ten rank totals and peak wait takes their maximum. MPI
progress and data transfer can occur within these calls. Wait time
excludes other collectives and does not measure pure idle time. Solve
time is the maximum across ranks of the sum of those two elapsed solves.
The critical rank can differ between metrics. PETSc Main Stage payload
counts the whole run, with the sum divided by two for the two endpoints.
The profiler has overhead. The seconds field in the launch log includes
setup and output and is not an uninstrumented runtime benchmark. No new
RSS measurements are inferred from these trials.

Percentages equal 100 times the paired ratio minus 100. We take the
median of matched changes per mesh and solver, then the median across
cases so each case has equal weight. The comparison includes minima,
maxima and counts of repeats with less waiting. The three pairwise
comparisons are calculated independently. Medians need not compose.
The numerical checks compare canonical interfaces, peak active edges
and voltage traces to both controls. These short probes do not establish
performance for long runs, multiple nodes or BDDC.

## Files

- [Comparison figure](comparison.png) and [overall medians](results/medians.csv)
- [Case comparisons](results/comparison.csv) and [individual paired changes](results/changes.csv)
- [Launch measurements](results/runs.csv), [rank measurements](results/ranks.csv)
  and [per-solve MPI timers](results/events.csv)
- [Refined external partitions](results/maps/wait), [structural data](results/structure.csv)
  and [search logs](results/maps/logs)

Versions are ptscotch, profiled for the previous map and wait for the new
map. Read each comparison as version relative to base. In the changes,
comparison and medians tables the metric values are percent changes,
including fields with names ending in _s. Timings in the ranks, events
and runs tables are in seconds. The total event is a counter snapshot
at entry to MPI_Finalize. It has no measured wall duration.

## Reproduction

Use the [previous environment and study inputs](../profile/README.md).
From the MPI generator directory with absolute paths for study, work,
exe and PETSC_DIR, use Bash in a new scratch directory.

```sh
export MPIEXEC="$PETSC_DIR/bin/mpiexec"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make emi-fem MPICXX="$PETSC_DIR/bin/mpicxx" PARMETIS_PREFIX="$PETSC_DIR"
tool="$PWD/distributed/fem/wait"
mkdir -p "$work"
bash "$tool/../profile/build.sh" "$PETSC_DIR" "$work/probe.dylib"
cd "$work"
meshes="rizzo robin kermit gonzo animal rmtest"
bash "$tool/generate.sh" "$study/pt-scotch" "$work/maps" $meshes
diff -qr maps/wait "$tool/results/maps/wait"
bash "$tool/run.sh" probe.dylib "$study" "$exe" $meshes
python3 -B "$tool/report.py" . --out results
python3 -B "$tool/chart.py" results comparison.png
python3 -B "$tool/../test_fem.py" -v
```

The timing probe and memory guard use macOS. Leave the host resource
guard enabled and retain only complete triplets. The study inputs include
previous solver and mesh files kept outside the generator directory.
