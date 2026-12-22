# Automatic EMI partition selection and the value of a P1 pilot

This experiment compares three external maps for the original RIZZO,
ROBIN, KERMIT, GONZO, ANIMAL and RMTEST meshes. All use ten local MPICH
ranks and PETSc. The solver, its default partitioner and the previous
[profiling](../profile/README.md) and [waiting](../wait/README.md) studies
are unchanged. No mesh was coarsened. Every intracellular tag and its
corresponding extracellular group stay together.

## Findings

The [72 validation launches](results/runs.csv) comprise 24 matched
three-way trials. Six P1 pilots were timed separately. The host swap
guard stopped the first RMTEST adaptive control attempt. We excluded
that attempt and repeated the full triplet with the guard enabled.
The largest recorded voltage differences were 0.000344 mV or less on
membranes and 0.000016 mV or less on discs.

The table gives median paired changes against PT-SCOTCH across the six
meshes. Negative values indicate reductions. Solve times exclude the
cost of generating a partition.

| Partition | Solver | Mean MPI wait | Solve time | Peak rank RSS | PETSc payload |
|---|---|---:|---:|---:|---:|
| Automatic | P1 | −11.76% | −6.18% | +0.21% | −4.28% |
| Automatic | Adaptive P2 | +7.55% | +4.20% | +0.27% | −3.28% |
| With pilot | P1 | −10.17% | −4.88% | +1.61% | −5.02% |
| With pilot | Adaptive P2 | −3.16% | ≈0.00% | +0.67% | −3.22% |

Communication improved unevenly. Of the 48 candidate launches, 31
matched or reduced both PETSc payload and message count relative to
the paired PT-SCOTCH control. The other 17 exceeded at least one of
these measures and remain in the analysis. This comparison defines
`traffic_ok` in the raw results. All 72 launches passed the separate
voltage check.

The pilot identified the rank with the most active quadratic rows
in all nine nonempty intervals checked on the pilot maps. Three other
intervals had no active edges. Only KERMIT, GONZO and ANIMAL changed
partition. On these three meshes, adding the pilot to automatic selection
reduced median adaptive P2 solve time by 4.10% and mean MPI wait by
4.58%, while peak rank RSS rose by 7.42%. GONZO and ANIMAL each had
only one matched trial. The [comparison figure](comparison.png) shows
the individual results.

Including search and a dedicated P1 pilot, the [single-run cost](results/costs.csv)
increased on every mesh. For example, on ANIMAL the adaptive run took
78.60 s without the pilot and 77.56 s with it. The pilot alone took
61.24 s, bringing the totals including search to 85.49 s and 145.60 s,
respectively. These measurements support keeping the pilot optional.
Reusing a P1 history from coarsening under the same pacing protocol
would be worth testing over a longer propagation interval.

## Design

1. **PT-SCOTCH** uses the [archived external maps](../../paired/ptscotch).
2. **Automatic** selects a starting map using historical performance on
   the same mesh. It then refines this map using geometric work,
   memory and communication estimates. The files call this variant static.
3. **With pilot** starts from the same selected map. It repeats the same
   search with a term derived from two P1 time steps. The files call this
   variant front. Comparing front directly with static isolates the
   effect of adding that term. Both are tested on both solvers.

All starting maps, objective weights and resulting maps were fixed before
the matched validation launches. Historical data were used for selection.
This tests new launches on known meshes, not generalization to unseen
meshes. PT-SCOTCH is eligible to win the selection. Its pilot map is also
used to run P1. The setup presumes the previous measurements already exist.
No calibration cost is charged for their reuse.

## Historical selection

[choose.py](choose.py) verifies the partition checksums and paired runs
from the [previous study](../wait/results/runs.csv). For each solver and
candidate it computes median matched ratios relative to PT-SCOTCH. The
heuristic score combines 17% PETSc payload, 8% message count, 18% maximum
local hierarchy entries including transfers, 7% maximum local fine operator
nonzeros, 10% iterations, 10% mean rank wait, 20% slowest rank solve time
and 10% maximum time outside intercepted MPI calls. For scoring only, the
three time ratios are clipped to [0.85, 1.15] to limit the influence of a
single observation. The combined score uses 75% of the mean and 25% of
the worse of the two solver scores. The smallest score wins. No runtime
or memory measurement from the new comparison is used for this decision.

## Geometric and pilot refinement

The distributed generator adds `--front FILE` to the previous C++ search.
Each batch counts the shared bath vertices for every unordered pair of
ranks. A vertex shared by three ranks contributes to all three pairs.
The largest pair count is a pressure estimate. Actual routed messages
depend on ownership and solver communication. Workers reduce at most
one batch of rank-pair counters at a time. This optional mode uses
O(batch size × ranks²) counters and supports up to 64 parts.

For each rank, let N be its volume sparsity estimate, local vertex count
plus twice the local edge count, S the interface-side count, H the shared
vertex count and B the existing structural byte estimate. The static rank
work is N + 4S + 8H divided by its mean on the starting map. The proxy
coefficients represent relative costs and were chosen heuristically.
The [objective](front.hpp) combines the following terms.

| Term | Weight |
|---|---:|
| Peak B | 20% |
| Global vertex and edge halo counts | 13% and 7% |
| Largest shared vertex count for a rank pair | 9% |
| Number of distinct communicating rank pairs | 5% |
| Maximum and root mean square normalized rank work | 13% and 8% |
| Mean over intervals of maximum rank work including the pilot | 25% |

The first five individual count or byte terms are divided by their seed
values. Without the pilot, the last term is simply maximum static work.
The search evaluates individual moves, exchanges and small connected
rank-pair recuts for up to 48 passes. Both variants forbid increases
in peak B, largest pair count, rank pair count, membrane cut and disconnected
components. They allow at most 0.5% growth in each halo count and 1% in
peak shared vertices, shared edges, tetrahedra and interface sides. These
are structural bounds. They cannot bound measured RSS or PETSc traffic.

[pilot.py](pilot.py) counts a membrane triangle when its voltage increases,
its previous sample is at most −30 mV and the current value is at least
−50 mV. Counts are grouped by intracellular tag and time interval.
Intercalated discs are excluded. If a candidate assigns C such triangles
to a rank, its additional work for that interval is 192 C divided by
the seed mean work, capped at 0.5. The multiplier is a heuristic, not
a predicted number of edges. The P2 solver expands the marked set over
two layers, so quadratic rows can be owned by neighbouring ranks.
The first two 10 µs intervals capture the stimulus and early response
only. They cannot represent propagation across the whole mesh.

## Measurement and checks

We ran P1 and matrix-free adaptive P2 with the same executable,
same pacing and identical two-step horizon within each matched trial.
The stimulus is tag 103 except for RMTEST, where it is 139. Launch
order rotates among the three maps. RIZZO, ROBIN and KERMIT have three
trials per solver. GONZO, ANIMAL and RMTEST have one. All validation
runs use the same local [macOS probe](../profile/probe.cpp) compiled
with EMI_MEASURE_LAYOUT. The added measurements read owned solution
lengths after KSPSolve and the process high-water RSS immediately before
MPI_Finalize. They do not change the matrix or preconditioner.

Mean wait averages cumulative time per rank in MPI_Wait, Waitall,
Waitany and Waitsome during the two outer time-step solves. This includes
progress and excludes many other MPI calls. Solve time is the maximum
of the rank-wise sums over the two solves. Runtime in seconds includes
launch, setup and output. Measurements include profiler overhead.
Peak RSS is the largest rank high-water value, not the sum over ranks.
The PETSc Main Stage payload and message counts include setup and output
and are divided by two for the two endpoints. The coarse communication
proxy counts local off-diagonal entries in the coarse operators and all
interpolation matrices. It is not a measured network transfer volume.

For each step and rank, we subtract the GAMG fine vertex row count
from the owned solve vector length. The maximum over time of the
summed active rows must match openCARP's active-edge maximum. The
[rank prediction check](results/pilot_check.csv) compares the busiest
rank predicted by tag hits with the measured rank for each interval
using the first trial per map. Empty intervals have blank rank fields.
Other checks include full tag coverage, unsplit groups, geometry, peak
rank pairs recomputed independently from the serial graph, converged
solves, equal active-edge maxima and membrane and disc voltages within
0.001 mV of both control maps.

Changes are 100 times the paired ratio minus 100. We take the median
of paired changes per case, then the median of those case values.
The pilot comparison excludes byte-identical partitions from its medians.
Their timings are kept in the per-case files to show measurement noise.
One to three trials are insufficient for a statistical speedup claim.

## Files

- [Chart](comparison.png), [medians](results/medians.csv) and [per-case changes](results/comparison.csv)
- [Every validation launch](results/runs.csv), [paired changes](results/changes.csv) and [per-rank data](results/ranks.csv)
- [P1 pilot runs](results/pilot.csv), [pilot and search costs](results/costs.csv) and [per-tag measurements](results/pilot)
- [Selection scores](results/selection.csv), [search logs](results/maps/search), [automatic maps](results/maps/static) and [pilot maps](results/maps/front)

In the three change tables metric columns are percentages, including
those ending in _s or _MiB. In the raw files timings are seconds and
RSS is MiB. The [cost table](results/costs.csv) adds the separately
measured P1 launch and the generator duration to median adaptive run
time. It excludes Python postprocessing, historical calibration and
the negligible time to compare three archived scores. The P1 launch
is separate from validation and uses the ordinary benchmark timing.

## Reproduction

Use the [previous environment](../profile/README.md), external study and
macOS PETSc installation. From the MPI tool directory use Bash with
absolute paths for PETSC_DIR, study, exe and a new scratch directory work.

```sh
export MPIEXEC="$PETSC_DIR/bin/mpiexec"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make emi-fem MPICXX="$PETSC_DIR/bin/mpicxx" PARMETIS_PREFIX="$PETSC_DIR"
tool="$PWD/distributed/fem/auto"
mkdir -p "$work/pilot"
cd "$work"
meshes="rizzo robin kermit gonzo animal rmtest"
bash "$tool/build.sh" "$PETSC_DIR" auto.dylib
python3 -B "$tool/../bench.py" "$study" "$exe" pilot.csv $meshes --pilot-tags pilot --candidate ptscotch --mode p1 --steps 2 --maps maps
python3 -B "$tool/choose.py" "$study/pt-scotch" $meshes >generation.log
bash "$tool/run.sh" "$study" "$exe" $meshes
python3 -B "$tool/report.py" . --out results
python3 -B "$tool/chart.py" results comparison.png
python3 -B "$tool/../test_fem.py" -v
python3 -B "$tool/test_auto.py" -v
```

Keep the host resource guard enabled and use only complete trial blocks.
