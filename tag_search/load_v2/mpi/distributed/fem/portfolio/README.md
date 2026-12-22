# EMI partitioning for repeated simulations

This local study asks two separate questions. Can we reduce duplicated
extracellular vertices at the same peak element and interface loads?
And when we already have solver measurements for a mesh, can we choose a
partition that reduces PETSc traffic on a subsequent simulation?

Both studies keep each myocyte with its paired extracellular tag. The
group key on these meshes is the integer part of tag / 2. Both use
external ten-rank openCARP partition files. The simulator and its default
partitioner are unchanged.

## Results compared with PT-SCOTCH

[Communication figure](communication.png) · [Raw profiles and attempt logs](results/profiles.zip)

All 24 completed pairs had lower PETSc volume and fewer messages on the
selected maps. The largest P1 payload reduction occurred on RMTEST
(28.84%). The largest observed absolute membrane and disc differences
were 0.00005341 and 0.00001526 mV, respectively.

| Median change relative to PT-SCOTCH | P1 | Adaptive P2 | All 12 cases | Cases lower |
|---|---:|---:|---:|---:|
| PETSc payload | −6.83% | −5.00% | −5.00% | 12 |
| Messages | −10.19% | −5.76% | −6.12% | 12 |
| Peak rank RSS | −1.41% | −0.24% | −0.40% | 8 |
| Instrumented mean wait | −16.24% | −7.37% | −8.43% | 11 |
| Linear solve time | −9.35% | −3.53% | −5.16% | 9 |
| Elapsed time | −4.21% | −3.30% | −3.61% | 10 |

Excluding the tighter RMTEST P1 case, median volume and message count
fell by 4.89% and 5.94% over the remaining 11 cases. The solver maps
increased the maximum element load per rank by up to 3.66%. Elapsed
time decreased in 16 of 24 individual pairs and peak RSS in 13. ANIMAL
P1 peak RSS changed by +17.02% in one pair and −0.88% in the other.
The reproducible result here is the reduction in recorded traffic.

## Geometry at matched peak loads

[Geometry results](caps/geometry.csv) · [Six external maps](caps/) ·
[Search](caps.py)

For each mesh we use the maximum tetrahedra and maximum interface sides
of the archived PT-SCOTCH reference as separate upper bounds. We rescore
all 96 available PT-SCOTCH trials per mesh and compare against the
lowest halo count satisfying both bounds. The two maxima may occur on
different ranks.

For each bath vertex v let r(v) be the number of ranks incident on v.
The halo cost is the sum of r(v) − 1. Vertices touching the same set of
groups form a single hyperedge with multiplicity equal to the vertex
count. For a group moved from rank a to b, a net's cost increases by
its multiplicity if b was absent and decreases by the same amount if
a loses its last group. When two groups swap, a net containing both
keeps the same rank multiplicities.

The reference and three archived assignments seed a local search.
A move or exchange first reduces normalized excess load. At equal
excess it must strictly reduce halo cost. Once feasible it must preserve
both ceilings. The search stops after a sweep with no changes or ten
sweeps. We recompute costs from the exported maps. The final choices
on ROBIN and ANIMAL changed during refinement. The other four were
already in the archive.

The median halo reduction across the six meshes was 6.81%, ranging
from 3.72% to 13.15%. These are geometry estimates only. The PETSc
measurements below use a separate set of maps.

## Solver comparison on a new time horizon

[Locked choices](plan/frozen.csv) · [All scores](plan/scores.csv) ·
[Selector](freeze.py) · [Analysis](analyze.py)

For each mesh and solver we group earlier two- and ten-step measurements
by partition file SHA-256. Within each study we take the median signed
percentage change against that trial's PT-SCOTCH run, then take the
median across available studies. The six input studies are the original
FEM comparison, joint, profile, wait, auto and memory. Some records
predate the hash fields. For those we rely on the saved maps and checks
of build, steps, active counts, voltage and solver settings.

Let B, M, I, T and R denote these percentage changes in bytes, messages,
Krylov iterations, elapsed time and peak rank RSS, respectively.
The heuristic cost is

    0.50 B + 0.20 M + 0.10 I + 0.10 max(0,T) + 0.10 max(0,R).

We require B and M below zero, T at most 6 and observed R at most 5.
Missing R incurs the full five-point RSS penalty before weighting.
We choose the lowest negative cost, breaking ties by hash, with the
reference as fallback. These are selection rules on historic data.
They give no guarantee on future runs. The solver comparison allows
different peak loads. It does not impose the geometry study's ceilings.

We froze all twelve map choices before running four 10 µs steps on
the same meshes and pacing sites. Each pair uses the same openCARP
build, PETSc, original mesh and ten local MPICH ranks. Both runs
read external files with bath rebalancing disabled. Adaptive P2 uses
matrix-free quadratic contributions and a block preconditioner. The
second trial reverses the order within each pair. The CG tolerance
is 1e-8 except for both sides of RMTEST P1, which use 1e-10 following
the earlier voltage discrepancy. The standard subset omits that case.

Each run must pass solver checks and reproduce the expected minimum
and maximum number of local elements. Each pair must agree on interface
keys, peak active rows and membrane and disc voltages to within 0.001 mV
over the recorded samples. These are consistency checks over 0.04 ms,
not an accuracy study of wave propagation.

### Interrupted runs and stimulus check

Two incomplete launches are outside the 48 measurements. In the first
RMTEST P1 attempt the final sample fell below the stimulus threshold.
We corrected the check to require a maximum above −60 mV at any
post-step sample. A passing last sample on the other five meshes already
satisfies this rule. The repeated RMTEST P1 pair had identical spatial
maxima of −45.22 mV at the end of the 20 µs stimulus and −65.49 mV
at 40 µs. The workstation swap guard stopped the first RMTEST adaptive
control attempt. We restarted the full pair with the same guard. We
kept the maps, solver settings, voltage agreement criterion and original
launch order throughout.

## Reading the results

[48 runs](results/runs.csv) · [Rank profiles](results/ranks.csv) ·
[24 matched comparisons](results/paired.csv) ·
[12 case medians](results/comparison.csv) · [Summary](results/medians.csv)

Raw payload and message counts use the PETSc Main Stage summary, summed
over ranks and divided by two for the two endpoints. Peak RSS is the
highest per-process high-water mark. The mean wait covers the selected
instrumented MPI wait calls in the four outer solves, averaged over
ranks. Solve time is the maximum cumulative solve time on any rank.
The hierarchy count includes operator and interpolation nonzeros.
Process elapsed time includes launch, setup and output. It excludes
offline search, profiling for selection and partition generation.

The paired, comparison and medians tables express changes in percent,
including columns whose names retain the original units.
Each matched change is 100 × (selected / PT-SCOTCH − 1). Negative
values mean reductions. The median of two paired changes is their
midpoint. The overall median gives each mesh and solver case one vote.
The check against both launch orders appears in paired.csv.

The selector has access to previous solver history. The reference
was selected by halo cost. Preprocessing budgets differ. This is a
comparison of saved maps for a recurring workload. It cannot establish
a general advantage of one partitioning library. The duration is new
but the meshes and pacing are familiar. Timings are exploratory because
there are two pairs per case on a shared workstation, and local analysis
work overlapped some runs. MPI traffic logged on one host does not
measure network throughput or energy. A follow-up should match tuning
budgets and test new meshes, different pacing, BDDC and multiple nodes.

## Reproduction on the study Mac

Run from this directory. The study inputs, executable, PETSc installation,
matching MPICH launcher, Python environment and build requirements are
described in the [pilot study](../auto/README.md) and [FEM driver](../README.md).
Use absolute paths for study, exe and PETSC_DIR. Set PYTHON to an interpreter
with NumPy. Keep the resource guard enabled on large meshes.

```sh
f=$(cd .. && pwd)
work=$(mktemp -d)
"$PYTHON" -B test_portfolio.py
"$PYTHON" -B freeze.py "$work/plan"
diff -r plan "$work/plan"
"$PYTHON" -B caps.py "$work/caps"
diff -r caps "$work/caps"
mkdir "$work/launch"
cd "$work/launch"
bash "$f/auto/build.sh" "$PETSC_DIR" auto.dylib
export PYTHON
bash "$f/portfolio/repeat.sh" "$study" "$exe" "$work/plan" rizzo robin kermit gonzo animal rmtest
"$PYTHON" -B "$f/portfolio/analyze.py" "$PWD" "$work/results" rizzo robin kermit gonzo animal rmtest
```

The analysis checks every selected partition and reference digest against
the locked plan and verifies the stored PETSc totals and rank profiles.
Replays should use a new temporary directory to preserve previous runs.
