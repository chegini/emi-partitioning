# Memory-aware EMI partition refinement

This local experiment refines the [previous P1 pilot maps](../auto/README.md)
for RIZZO, ROBIN, KERMIT, GONZO, ANIMAL and RMTEST. Each map assigns
intact tag groups to ten MPI ranks. The openCARP executable and the
default solver partitioning remain unchanged.

## Findings

The [standard-tolerance summary](results/standard.csv) covers eleven
mesh and solver combinations with the same CG tolerance of 1e-8. Each
case has three paired trials per map. Changes below are medians across
cases. The [full table](results/comparison.csv) includes RMTEST P1 separately.

| Baseline | Solver | Peak rank RSS | Peak hierarchy entries | Mean MPI wait | Payload | Elapsed time |
|---|---|---:|---:|---:|---:|---:|
| PT-SCOTCH | P1 (5 meshes) | −1.34% | −0.35% | +2.71% | +0.69% | +0.64% |
| PT-SCOTCH | Adaptive P2 (6 meshes) | −0.26% | −2.63% | −2.96% | −3.20% | −0.93% |
| PT-SCOTCH | All 11 | −0.61% | −1.45% | +2.71% | −1.44% | −0.48% |
| Previous pilot | P1 (5 meshes) | +0.91% | −0.95% | +3.98% | +0.93% | +0.62% |
| Previous pilot | Adaptive P2 (6 meshes) | −0.64% | −2.43% | +1.50% | +0.10% | −0.11% |
| Previous pilot | All 11 | +0.02% | −1.79% | +2.04% | +0.72% | +0.48% |

The calibrated model predicted a lower peak RSS than the previous pilot
map in every case. Measured peak hierarchy entries fell in all eleven
standard cases, but median peak RSS fell in only five against the pilot
map and seven against PT-SCOTCH. In each comparison just four cases
used less RSS in every trial. Model-based rejection cannot guarantee a
reduction in actual process memory. Rank RSS includes storage outside
the hierarchy, and the rank with the most entries may differ from the
rank with the largest resident set.

The largest adaptive P2 RSS regression relative to PT-SCOTCH was on
RMTEST (+8.81%, paired range −1.11% to +15.86%). The same map reduced
elapsed time by 7.38% and PETSc payload by 10.95%. Adaptive P2 on GONZO
saved 2.56% RSS relative to PT-SCOTCH in the median while using 1.71%
more than the previous pilot partition. ANIMAL P1 showed a particularly
wide spread on the new map (1,445 to 1,780 MiB). These measurements
support retaining the model as an experimental option.

**RMTEST P1 exception.** The initial three launches at 1e-8 failed the
voltage comparison against the archived pilot map. The original validator
did not log the magnitude. We discarded that entire block and ran all
three trial orders with all three maps at 1e-10. Here the median paired RSS
changes were −1.39% against PT-SCOTCH and −2.18% against the pilot.
The [pooled medians](results/medians.csv) include this sensitivity case.
The figure and main summary exclude it from their medians. Across the
108 accepted launches the maximum observed membrane and disc differences
were below 0.000039 mV and 0.000016 mV respectively. The 0.001 mV
validation threshold was unchanged.

## Measurements and interpretation

The [comparison](results/comparison.csv) reports paired percentage
changes against both the archived pilot map (front) and PT-SCOTCH.
Negative values mean lower use. In this file and [paired.csv](results/paired.csv)
and [medians.csv](results/medians.csv), even columns ending in MiB or s
contain percentages. A trial's peak RSS is the largest process high-water
RSS across the ten ranks, including setup and output. RSS can include
shared pages and allocator effects. It is not a measure of node memory.

- [Paired peak RSS ranges](comparison.png) and [absolute peak RSS variability](results/variability.csv)
- [Complete launches](results/runs.csv) and [per-rank measurements](results/ranks.csv)
- [Prediction checks](results/validation.csv), [partition files](results/maps/memory) and [search logs](results/search)
- [Calibration](calibrate.py), [C++ model](cost.hpp), [search](../main.cpp) and [analysis](analyze.py)

For each mesh and solver the three arms rotate through all three launch
positions. We calculate 100 times the paired ratio minus 100 within a
trial, take its median per case, then take the median over cases. The
range of three observations and sample standard deviation describe
variation. Three trials are insufficient for a statistical speedup
claim. The variability table includes the coefficient of variation,
100 times the sample standard deviation divided by the mean. Comparisons
of group medians in MiB need not reproduce medians of paired ratios.

## Calibration

We use the earlier [rank measurements](../auto/results/ranks.csv) with
two 10 µs steps on the original meshes. The fitting script checks the map
hashes, collapses repeat measurements to rank medians and uses each
distinct map once. It fits separate P1 and adaptive P2 coefficients for
each mesh. For each rank, the input vector contains local volume sparsity
(vertices plus twice the edge count), interface sides, shared vertices
and tetrahedra. The first regression estimates GAMG coarse and
interpolation entries. The fine-level contribution is approximated by
local volume sparsity. This is a storage proxy in entries. Neither the
coarse operator nor its exact allocation can be known from geometry alone.

For each of the two intervals, a regression through the origin estimates
owned active edge rows from the number of rising membrane triangles on a
rank. We count the triangles by tag using the archived pilot, reassign
the counts with each candidate and take each rank's maximum across time.
This approximation misses enrichment spreading to ranks without a pilot
hit. The short horizon covers early activation only. It gives no evidence
about the rest of the propagating wavefront.

The RSS fit uses the four structural variables, measured GAMG extra
entries and peak active rows. Refinement substitutes their predictions.
Slopes are nonnegative and fitted by enumerating active sets for a
standardized ridge regression with penalty 0.25 times the number of rank
observations. Prior slopes are documented in the calibration script.
We shrink each rank's intercept halfway toward the global residual mean.
The rank dependence can capture redistribution across GAMG levels but can
also fit machine noise. The prior, shrinkage and search weights are heuristic.
These results test fresh launches on known meshes and pacing conditions.
They do not measure transfer to other meshes, machines or stimulation sites.

## Search and validation

The generator takes --memory MODEL --front PILOT before the usual mesh
arguments. Each accepted move must keep both predicted peak RSS values
and both peak hierarchy estimates at or below the current values. The
previous geometric and connectivity guards still apply relative to the
starting pilot map. No bound on *measured* RSS follows from these tests.
Allowed moves include swaps of entire rank labels, which can balance
rank-specific costs while preserving the geometry. The objective assigns
30% to the previous pilot score and 70% to the memory score. Within the
memory score the two solvers have equal weight. Each uses 64% maximum
RSS, 20% maximum hierarchy entries and 16% RMS RSS, normalized by the seed.
The predicted number of active rows influences placement through local
RSS even when the global maximum of the pilot signal is unchanged.

We time ten local MPICH ranks using PETSc, original meshes, P1 and
matrix-free adaptive P2 with the same build and the same instrumentation
as the [pilot study](../auto/README.md). Mean wait covers selected MPI
wait calls during the two outer solves. The PETSc main-stage message
payload includes setup and output. Solver time is the maximum over
ranks of the sum of those two solve times. Elapsed time includes setup
and output, excluding offline calibration, partition generation and pilot
costs. The benchmark checks convergence, active-edge maxima and membrane
and disc voltage differences against both comparison maps at a tolerance
of 0.001 mV. A false traffic_ok flag means that message volume or count
exceeded the PT-SCOTCH control. Such trials remain in the comparison.
The analyzer independently reconstructs predicted maxima and checks
serial halo and rank-pair counts, immutable map hashes and full trial order.

## Reproduction

Use the macOS environment and inputs from the previous study. Set
PETSC_DIR, study, exe, PYTHON and work to absolute paths. Start from the
MPI tool directory. Use an empty work directory. All generated files go
into that directory for a fresh run. The commands use Bash.

```bash
set -eu
export MPIEXEC="$PETSC_DIR/bin/mpiexec"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make emi-fem MPICXX="$PETSC_DIR/bin/mpicxx" PARMETIS_PREFIX="$PETSC_DIR"
f="$PWD/distributed/fem"
meshes="rizzo robin kermit gonzo animal rmtest"
mkdir -p "$work/out/controls"
for mesh in $meshes; do
  name=$(cat "$study/pt-scotch/$mesh/name")
  "$MPIEXEC" -n 10 ./emi-fem --front "$f/auto/results/maps/search/$mesh/front.txt" \
    "$study/pt-scotch/$mesh/$name" 10 0 "distributed/paired/ptscotch/$name.part" \
    "$work/$mesh.part" > "$work/out/controls/$mesh.log"
done
"$PYTHON" -B "$f/memory/calibrate.py" "$study/pt-scotch" "$work/out"
cd "$work"
bash "$f/auto/build.sh" "$PETSC_DIR" auto.dylib
bash "$f/memory/repeat.sh" "$study" "$exe" "$work/out/maps" $meshes
"$PYTHON" -B "$f/memory/analyze.py" "$work" $meshes --models "$work/out" --out "$work/out"
"$PYTHON" -B "$f/memory/plot.py" "$work/out" "$work/comparison.png"
```

The large-mesh resource guard stays enabled. Incomplete trial blocks
must be excluded and replaced in full before aggregation.
