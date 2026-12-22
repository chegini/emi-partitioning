# Joint search for ten-way EMI partitions

This standalone experiment keeps each myocyte and its associated extracellular
tag group together. It writes external maps for the existing openCARP executable.
The PETSc solver, stimulus and production partitioning have no changes.

## Findings

We completed 32 paired comparisons, 64 successful launches in all. All
met the voltage check. The largest difference was 0.000344 mV when
rounded up. The candidate reduced logged payload on all 12 mesh and
solver combinations. Message counts fell on ten. They rose by 0.10%
for ROBIN P1 and 0.13% for RMTEST adaptive P2.

| Median paired change | P1 | Adaptive P2 | All 12 cases |
|---|---:|---:|---:|
| PETSc payload | −6.96% | −3.64% | −4.97% |
| Messages | −6.01% | −4.32% | −4.83% |
| Krylov iterations | +0.14% | −0.29% | −0.29% |
| Maximum rank RSS | +1.85% | +0.34% | +0.34% |
| Runtime | −0.34% | +0.00% | −0.22% |

Runtime changed sign across repeats for eight cases. Three cases were
consistently faster and one consistently slower. Peak RSS changed sign
in four cases, fell consistently in three and increased consistently
in five. The measured benefit is primarily lower PETSc traffic. We
cannot establish an overall memory or runtime improvement. The largest
payload reduction was 20.39% for RMTEST P1. Its RSS increased by 6.16%.
For RMTEST adaptive P2, RSS fell by 4.64% while runtime increased by 6.97%.
The first two attempts at its control hit the 3,800 MiB swap growth guard.
We restarted this group in a fresh process with the same guard. Only the
two complete pairs enter the comparison. Compression and swap make the
large-mesh timings and observed RSS particularly host dependent.

### Prediction accuracy

The median absolute percentage errors below compare each prediction with
the median measured value for the corresponding new map across repeats.
They cover all 12 cases.

| Predictor | Peak RSS error | Iteration error |
|---|---:|---:|
| Cross-mesh regression without a local reference | 28.94% | — |
| Regression scaled using a prior PT-SCOTCH solve | 6.37% | 2.08% |
| Earlier structural byte ratio times prior PT-SCOTCH RSS | 1.86% | — |
| Reusing the earlier PT-SCOTCH value directly | 1.33% | 1.66% |

The previous control alone gives the smallest median prediction errors
here. The learned costs are experimental ranking terms. They should
remain optional. This comparison does not isolate the effect of any
single objective weight or the larger search budget.

## How to read the files

- [Frozen partitions](chosen/joint) and [geometric selection](chosen/selection.csv)
- [Measured medians and ranges](results/comparison.csv), [paired changes](results/pairs.csv)
  and [individual launches](results/runs.csv)
- [Predictions compared with measured peaks and iterations](results/predictions.csv)
- [Calibrations on earlier data](models/holdout.csv)
- [Communication, memory and runtime figure](comparison.png)

## Partition search

The [earlier MPI generator](../README.md) provides the distributed incidence
lists, tag connectivity and load counters. We generate the 16-start rank-pair
variant for each mesh and a 32-start calibrated variant, using ParMETIS and
16 refinement passes. We also refine the external PT-SCOTCH input as a
diagnostic. Only the two independent candidates compete for selection.
Each candidate uses its own search baseline during refinement. The final
comparison puts them on the same scale by dividing by the rank-pair
candidate's costs. Neither the PT-SCOTCH map for this mesh nor its current
runtime enters selection. The new benchmark evaluates just the frozen
winner and the original PT-SCOTCH map. The additional map files in
[peers](peers) and [maps](maps) are candidate and diagnostic inputs.

The joint search penalizes total potential vertex copies, quadratic edge
copies, distinct rank pairs sharing a bath vertex, maximum local shared
vertices and maximum local shared edges. The corresponding weights within
the communication term are 40%, 15%, 30%, 10% and 5%. Partner sets use a
64-bit mask per rank. This mode supports at most 64 parts.

At each rank we count V local vertices and E local edges including shared
entities. The P1 structural volume nonzero estimate is V+2E, the P1
unknown count is V and the potential P2 count is V+E. Interface matrices
and the actual time-dependent subset of active edges are outside these
estimates. Each maximum can come from a different rank. The cost uses
35% communication, 25% predicted peak memory, 25% iteration-weighted
work and 15% relative iterations. Work combines 40% structural nonzeros,
30% unknowns, 15% tetrahedra and 15% interface sides. The two solver modes
receive equal weight. These objective weights are heuristic.

In addition to the earlier communication and connectivity guards, refinement
rejects increases in any of the three maximum structural counts, either
predicted peak RSS or a predicted iteration increase above 0.5% relative to
the seed. Guards apply within a search, not against PT-SCOTCH. They cannot
guarantee smaller PETSc memory usage or fewer iterations.

## Calibration and checks

We use the earlier [36 PETSc runs](../results/runs.csv) and their
[rank counts](../results/rank_counts.csv). All launches for the target
mesh are excluded when fitting that mesh's model. We fit one P1 model
and one adaptive P2 model per fold. RSS means maximum resident set size
over ten ranks, measured by macOS time for a PETSc-backed openCARP run.
It includes non-PETSc allocations. We have no per-allocation PETSc trace.

The nonnegative memory regression uses an intercept and six peak counts
for P1 unknowns, potential P2 unknowns, structural nonzeros, tetrahedra,
interface sides and shared vertices. Repeated feature profiles are combined
by median. We scale columns by their means and solve a ridge problem
with relative residuals and penalty 0.1. The iteration model uses paired
relative changes on the other meshes, adding halo and pair counts to those
six inputs. It uses ridge penalty 0.12 and clips predicted relative changes
to ±10%. This small sample limits how well it can model changes to AMG.

For an additional estimate of absolute RSS after selection, we multiply
the earlier PT-SCOTCH RSS on that mesh by the ratio of predicted candidate
to predicted PT-SCOTCH RSS. This estimate needs an existing measurement
on the target mesh. The comparison includes that measurement alone and
a version scaled by the earlier structural byte proxy. Iteration estimates
are converted to counts using the prior control's counts. No current
validation launch is used to fit, rank or rescale the candidates.

## Repeated tests

We use the previous PETSc binary and setup, with 10 local MPI ranks.
RIZZO, ROBIN and KERMIT use ten 10 µs steps. GONZO, ANIMAL and RMTEST
use two steps. The first four meshes have three pairs per solver, the
two largest have two. Each pair alternates launch order relative to the
preceding pair. Runtime includes process launch, setup, integration and
output. Partition generation is offline. PETSc Main Stage message and
byte counters count both endpoints, so the benchmark divides summed
values by two. Reductions are recorded separately.

Changes are 100 times the ratio of the candidate to its matched control
minus 100. We take the median across repeats for each mesh and solver,
then the median across cases. Peak RSS and wall-time ranges show the
observed extremes of paired changes. Two or three samples are insufficient
for a confidence interval or claims of statistical significance.
We also check convergence, the maximum number of active quadratic edges,
mesh coverage, canonical membrane and disc geometry and maximum voltage
differences over saved frames below 0.001 mV. This checks consistency
under repartitioning. It does not evaluate spatial discretization error.
These runs on one host do not measure inter-node performance or BDDC.

## Reproduction

Use the [MPI build and local PETSc environment](../README.md) and its
external mesh and harness inputs. The tested solver revision is recorded in
results/runs.csv. Use Python with NumPy and Pillow. The chart uses macOS
Arial fonts. From the MPI tool directory, set study and exe as described
in the parent instructions. Use an absolute, new scratch path for work.

```sh
tool="$PWD/distributed/fem/joint"
mkdir -p "$work"
python3 -B "$tool/calibrate.py"
PEERS=1 bash "$tool/../generate.sh" "$study/pt-scotch" "$work/peers"
bash "$tool/generate.sh" "$study/pt-scotch" "$work/maps"
python3 -B "$tool/choose.py" "$work/peers" "$work/maps" "$work/chosen"
diff -qr "$tool/chosen/joint" "$work/chosen/joint"
python3 -B "$tool/test_joint.py" -v
cd "$work"
bash "$tool/repeat.sh" "$study" "$exe" "$work/runs"
python3 -B "$tool/plot.py" runs/summary/comparison.csv comparison.png
```

The repeat script reads the archived chosen maps. Check the diff first
to establish reproducibility. The analysis rejects unmatched pairs,
inconsistent revisions, different stimulation horizons within pairs,
an active-edge peak mismatch and excessive voltage discrepancies.
