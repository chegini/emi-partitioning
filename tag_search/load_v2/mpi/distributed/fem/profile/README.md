# Profiling the solver to guide EMI partitioning

This local experiment adds an optional `--profile FILE` mode to the external
[ten-way partition generator](../README.md). It requires a calibration run on
the target mesh. The baseline uses the same archived PT-SCOTCH partition for
both solver modes. The generator receives per-group weights from this pilot.
It does not refine the PT-SCOTCH assignment. This is a comparison of the cost
of solving with two maps. Pilot and search costs are **additional** costs for
the profile-guided method.

## Findings

[Comparison figure](comparison.png) · [Per-case changes](results/comparison.csv) ·
[Absolute values](results/absolute.csv) · [Six external maps](results/profiled)

In 18 matched pairs, the selected maps transferred fewer PETSc message bytes
in all 12 mesh and solver cases. The reduction ranged from 0.03% on KERMIT
P1 to 22.11% on RMTEST P1. Message counts fell in ten cases. They increased
on KERMIT P1 and RMTEST adaptive P2. Peak rank RSS fell in five cases and
wall time fell in seven. The measurements support lower payload across
this sample. Neither a reliable speedup nor lower peak memory is established.

| Median change relative to PT-SCOTCH | P1 | Adaptive P2 | All cases |
|---|---:|---:|---:|
| PETSc payload | −7.14% | −4.14% | −5.06% |
| Messages | −6.29% | −3.64% | −4.76% |
| Iterations | +0.92% | 0.00% | +0.19% |
| Maximum rank RSS | +0.04% | +0.44% | +0.44% |
| Wall time | −1.46% | −0.29% | −1.09% |
| Peak fine NNZ | +0.28% | +0.28% | +0.28% |
| Peak coarse and transfer NNZ | +0.29% | +1.87% | +0.76% |
| Mean rank time in MPI_Wait* during solves | −0.27% | +4.42% | +2.22% |

The [structural counts](results/structural.csv) show median reductions of
11.87% and 12.39% in the largest rank counts of shared vertices and edges.
However, smaller interfaces do not imply smaller AMG hierarchies. For
example, on ANIMAL adaptive P2, payload fell 9.30%, while peak coarse and
transfer NNZ rose 3.35% and peak RSS rose 6.77%. RMTEST P1 reduced payload
by 22.11% and wall time by 7.67%, with a 7.24% increase in peak rank RSS.
The first RMTEST adaptive control exceeded the 3,800 MiB swap growth guard.
We excluded the failed attempt and repeated the pilot with the guard enabled.
Host compression and paging can affect both timings and resident memory.

The [predictions](results/predictions.csv) had median absolute errors of
1.64, 2.47 and 5.61 percentage points for changes in peak fine NNZ, extra
hierarchy NNZ and estimated work. Predicting zero change gave smaller errors
of 0.81, 1.45 and 3.58 points respectively. Keep the new mode experimental.
The pilot measures each rank as a whole, so its work cannot be reliably
attributed to individual tags from volumes and surface counts alone.

The selected maps for RIZZO and GONZO are byte-identical to the previous
joint search. Four maps changed. This experiment compares with PT-SCOTCH
and does not establish that the new objective improves over the previous
one. The latter would require a separate matched benchmark.

## Numerical checks

The [36 uninstrumented launches](results/runs.csv) all passed the voltage
checks. The largest membrane and disc discrepancies between partitions were
0.000320435 mV and 0.000015259 mV. Across all cases the corresponding
[24 instrumented launches](results/profiles.csv) matched the uninstrumented
solver counters. Only eight of the 36 comparisons had identical trace hashes.
Even repeated plain launches can differ at the bit level. In an additional
[same-map ROBIN check](results/verify-robin.csv), enabling the profiler
gave zero membrane voltage difference and a maximum disc difference of
2.91 × 10⁻¹¹ mV across the two solvers. This same-map tolerance check was
specific to ROBIN. The original bulk pilot traces were discarded.

[Rank summaries](results/ranks.csv), [GAMG levels](results/levels.csv),
[solve timers](results/events.csv) and [PETSc events](results/petsc.csv)
retain the rank measurements. The [medians](results/medians.csv),
[comparison](results/comparison.csv) and [structural changes](results/structural.csv)
use percent changes for metric columns. Other tables use the indicated
absolute units unless a suffix specifies percent or percentage points.

## What was measured

The [probe](probe.cpp) records local PETSc counts when it first sees the GAMG
preconditioner, including each level operator and interpolation matrix. In
adaptive P2 this measures the assembled vertex preconditioner. The quadratic
operator is matrix-free. No entry count is inferred for the shell. Local NNZ
means MatGetInfo with MAT_LOCAL and nz_used. Off-diagonal entries and ghost
columns refer to MPIAIJ matrices. Empty ranks on a coarse level contribute zero.

For a hierarchy with fine operator A and successively coarser operators A_l,
operator complexity is the sum of all level NNZ, including A, divided by NNZ(A).
We first sum each level over ranks. Transfer matrices are reported separately.
The rank memory proxy counts local coarse operators plus all interpolation
entries. The full hierarchy peak is the maximum of the rank-wise sums of fine,
coarse and interpolation NNZ. These are counts of entries, not bytes of RSS.

The macOS profiler runs only in the ten simulator processes using one thread
each. It records wall time, process user CPU time, and time in MPI_Wait,
Waitall, Waitsome, Waitany, selected blocking collectives and blocking
point-to-point calls. Timers suppress double counting in nested MPI calls.
We measure the second and third outer KSPSolve calls for two time steps,
excluding the first call. We also retain whole-program MPI counters through
entry to MPI_Finalize. Work is elapsed solve time outside the timed MPI calls.
It includes scheduling delays and unobserved communication. MPI waiting
includes progress and data movement. It does not isolate idle time, network
latency or inter-node traffic. PETSc events are inclusive and can overlap.

## From pilot to new maps

[search.py](search.py) assigns each pilot rank's measured fine NNZ, extra
hierarchy NNZ and work time to its intact tag groups. Each quantity is
normalized by its measured maximum rank value. For each group the distribution
proxy mixes the group fraction of global tetrahedra and the group fraction
of interface sides. The respective surface weights are 10%, 20% and 32%.
We renormalize within the pilot rank and verify that the tag weights sum back
to the observed rank totals. This approximation cannot predict changes in
matrix ownership, AMG aggregation or active-edge locations exactly.

[cost.hpp](cost.hpp) estimates new peaks by summing group weights per rank
and taking the maximum separately for each quantity. Each solver contributes
9% fine NNZ, 7% extra hierarchy NNZ and 7% work. The remaining 54% combines
the maximum local shared vertices (12%) and edges (8%), global vertex (14%)
and edge (7%) halo copies, rank pairs (8%) and maximum tetrahedra (5%).
The latter six counts are structural quantities normalized by their
PT-SCOTCH values. All weights are heuristic. The raw solve measurements
are used only for the two PT-SCOTCH pilots per mesh. Candidate solver
measurements have no role in selecting the winning map.

Each search evaluates 32 ParMETIS starts, then refines the best, the
[previous joint winner](../joint/chosen/joint) and the earlier
[peer-count candidate](../joint/peers/independent) separately. Each uses
up to 16 passes and the same connectivity, halo and workload guards as
[the joint search](../joint/README.md). Guards apply against each seed.
The lowest profile score wins across connected finalists. The same saved
map serves P1 and adaptive P2. Each pair of intracellular and extracellular
tags grouped by integer division by two stays together.

## Measurement protocol

- One host, ten MPICH ranks, PETSc, original meshes, two 10 µs steps.
  openCARP revision f5055d9db70d98a52153c766b9de13c48bff6d43. The
  solver is unchanged and reads external partition files.
- One instrumented run of each map for each solver. Separate runs without
  the probe measure peak rank RSS and total elapsed time from launch through
  setup, solve and output. RIZZO, ROBIN and KERMIT have two pairs in opposite
  order. GONZO, ANIMAL and RMTEST have one pair each. Their launch order
  alternates by mesh and solver.
- PETSc Main Stage payload and message counts include both endpoints. We
  halve their sums. These include setup and output. They cover more work
  than the two solve timers. Reductions are recorded separately.
- Compare each profiled launch with the same map without the probe. Check
  active edge maxima, message and reduction counts,
  payload, iterations, revision and step count. Record trace hash agreement separately. Across maps check canonical
  interface geometry, edge maximum and voltage differences below 0.001 mV.
- Percent changes are 100 times the candidate / PT-SCOTCH ratio minus 100.
  First take the median of matched changes per mesh and solver, then the
  median across cases. Percentage comparisons of rank maxima allow the peak
  to occur on a different rank. Different metrics can peak on different ranks.
- Short single-host measurements do not establish an advantage for long
  simulations, BDDC, different stimuli, or multiple nodes. Profile changes
  include timer overhead and noise. The previous ten-step measurements on
  small meshes cannot be used as paired controls for this two-step study.

## Reproduction

Use the [parent build instructions](../README.md), the existing external
study inputs, a compatible dynamically linked PETSc/MPICH build on macOS
and Python with NumPy and Pillow. Use a fresh scratch directory. From
the MPI generator directory, with PETSC_DIR, study, exe and work set to
absolute paths and the solver libraries on the loader path, run

```sh
export MPIEXEC="$PETSC_DIR/bin/mpiexec"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make emi-fem MPICXX="$PETSC_DIR/bin/mpicxx" PARMETIS_PREFIX="$PETSC_DIR"
tool="$PWD/distributed/fem/profile"
mkdir -p "$work"
bash "$tool/build.sh" "$PETSC_DIR" "$work/probe.dylib"
cd "$work"
meshes="rizzo robin kermit gonzo animal rmtest"
bash "$tool/pilot.sh" probe.dylib "$study" "$exe" $meshes
python3 -B "$tool/search.py" . "$study/pt-scotch" maps $meshes
bash "$tool/validate.sh" probe.dylib "$study" "$exe" $meshes
python3 -B "$tool/summarize.py" . results
python3 -B "$tool/../bench.py" "$study" "$exe" results/verify-robin.csv robin \
  --candidate profiled --maps maps --steps 2 --probe probe.dylib --verify-probe
python3 -B "$tool/chart.py" results comparison.png
python3 -B "$tool/../test_fem.py" -v
python3 -B "$tool/test_profile.py" -v
```

The commands assume Bash. PYTHON can override python3 in the shell scripts.
Work timing varies, so a new pilot can select a different map. For a fixed
partition comparison use the archived [maps](results/profiled). To regenerate
a search with the same weights, use the saved weights.txt for each mesh in
[search](results/search) with `emi-fem --profile weights.txt --joint MODEL`
and the same three seeds defined in search.py. Keep the existing host memory
guard enabled and exclude aborted runs.
