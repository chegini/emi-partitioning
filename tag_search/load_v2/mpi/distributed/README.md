# Distributed refinement of EMI partitions

Run the commands below from the parent directory, `mpi`. This is a standalone
generator for openCARP external tag maps. It preserves whole groups defined by
integer division of the tag by two. Check that the mesh uses this convention.
There is no redistribution of individual bath tetrahedra within a group.

See [the follow-up solver comparison](paired/README.md) for the optional
block search, multiple starts and matched PT-SCOTCH controls. The measurements
below are from the earlier single-start search.

## Quick start

Use a C++17 compiler and compatible MPI, ParMETIS and METIS installations.
The example uses a shared directory and the local PETSc installation.

```sh
P="$HOME/petsc"
make -j2 MPICXX="$P/bin/mpicxx" PARMETIS_PREFIX="$P"
export MPIEXEC="$P/bin/mpiexec"
python3 -B test_mpi.py -v
python3 -B distributed/test_refine.py -v

base="$HOME/openCARP/validation/EMI-partition-5/pt-scotch"
name=rizzo36-sep-domi
stem="$base/rizzo/$name"
out=$(mktemp -d)
"$MPIEXEC" -n 10 ./emi-refine "$stem" "$out/$name.part" 10 --nodes auto
```

Supply ASCII .elem, .pts, .intra and .extra files with the same stem.
The output must be new. Use the resulting .part file alongside a matching
copy of the solver mesh. The solver rank count must match the part count.
The number of workers and the number of parts must each fit the group count.

## Search and modelling choices

* The initial map comes from a distributed ParMETIS projection, or from
  `--initial FILE.part`. The latter lets the user refine a feasible external
  partition. Degenerate cases can use trivial or round-robin assignments.
  `--cap N` limits tetrahedra per part and defaults to the maximum in the
  starting map. The seed must already satisfy an explicit cap.
* Identical sets of incident groups are combined and assigned to a single
  owner at each level. Group weights, assignments and move proposals remain
  replicated. Each worker scores only the incidence lists it owns. The
  reductions communicate proposal deltas. The method still needs global
  synchronization and MPI counts within the integer range.
* A shared extracellular vertex spanning k parts adds k−1 copies. For P2
  an edge adds its estimated active fraction times k−1. Use no additional
  flags for P1, `--edge-weight 1` for full P2 or a fraction in [0,1] for
  adaptive P2. An optional headerless `--activity FILE` supplies overrides,
  one zero-based endpoint pair and activation fraction per line. Unspecified
  edges use the global fraction, default zero. Frequencies are rounded to
  millionths. The model omits solver collectives and message latency.
* `--pilot FILE.part PROFILE.csv` fits nonnegative relative weights on total
  tetrahedra, interface sides and intracellular tetrahedra to per-rank
  PETSc Main Stage summary FLOP counts. The files must correspond to the
  same pilot simulation and mesh. Use PETSc `-log_view ascii:PROFILE.csv:ascii_csv`
  with at least three ranks. The fit searches the unit simplex in 0.01
  increments with a small ridge penalty towards (0.57, 0.38, 0.05).
  Without a pilot it uses these defaults. The separate load penalties in
  fields.hpp remain heuristic. FLOP counts do not measure waiting time.
* Mutual strongest neighbours within each part contract up to `--levels 4`
  times by default. Combined groups are limited to half the load cap.
  Set `--levels 0` for a single level. Refinement proceeds coarse to fine.
  Local owner counts support incremental halo updates. A batch uses disjoint
  source and destination part pairs. A short annealing phase allows temporary
  increases. Each level restores its best feasible map and checks the costs
  by full recomputation. Defaults are `--rounds 40 --patience 6` per level.
* `--bddc W` adds W times the number of extracellular vertices shared by
  at least three parts. Positive W also prevents increases in this count
  and excludes conflicting moves on shared incidence lists. This crosspoint
  count is a proxy for possible coarse-space complexity. No BDDC solve,
  constraint construction or convergence estimate is performed.
* `--nodes auto` detects shared-memory domains of the generator using MPI.
  It requires one worker per part and the same rank layout as the solver.
  Alternatively, `--nodes FILE` takes one nonnegative node ID per solver
  rank in rank order. Pair swaps relabel parts to reduce expected copies
  across nodes while preserving rank loads up to permutation. The launcher
  controls physical binding. This model does not resolve NUMA or network
  distance within a node.

The objective combines normalized expected communication including any
crosspoint penalty with 0.67 times the sum of rank load losses. The output
must have no higher objective or expected halo than its own seed. Bounds
do not apply to a different generator, a different seed or real MPI bytes.

## Results and reproduction

Run the following checks using the existing local EMI study inputs.
Regeneration also reads pilot logs and maps from the sibling tag_search/load_v2
tree, and two starting maps from study-results. For solver checks use a
Python environment with NumPy and the local measure.py dependencies. The
solver harness uses macOS /usr/bin/time -l and the specified openCARP build.

```sh
python3 -B distributed/study.py distributed/results
python3 -B distributed/study.py "$out/regenerated" --meshes "$base"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export DYLD_LIBRARY_PATH="$P/lib:$HOME/sundials_mpich/lib"
exe="$HOME/openCARP/validation/emi-split-20261220/field/_build/bin/openCARP"
python3 -B distributed/solver_check.py "$base/.." "$exe" "$out/solver.csv"
```

[Six-mesh generation data](results/generation.csv) include P1 and adaptive P2
on RIZZO, ROBIN, KERMIT, GONZO, ANIMAL and RMTEST with ten workers and ten
parts. The adaptive runs use a global mean of earlier post-step edge fractions.
Sparse overrides were tested on the small synthetic mesh. The serial check
recomputes tag coverage, loads, vertex halo and crosspoints from saved mesh
statistics. It does not independently reconstruct every P2 edge on large meshes.
All 16 maps reproduced byte for byte after buffer preallocation changed.

On adaptive RMTEST the largest owner held 2,595 of 25,342 compressed incidence
lists. The search used five levels and accepted up to five moves in one batch.
In two synthetic five-rank-per-node layouts with full P2 and a unit crosspoint
penalty, rank relabelling reduced estimated inter-node copies from 26,761 to
19,475 on RIZZO and 119,959 to 39,109 on KERMIT. These runs used one computer.
Two additional full P2 checks started from the saved 96-trial maps.

### KERMIT partition generation

[Three alternating paired runs](kermit-benchmark.csv) used ten local workers,
ten parts, P1 and a common cap of 309,457 tetrahedra. Commands for each pair
are below. Choose new output paths for each repetition and reverse order for
the second pair. Times exclude MPI startup. Peak RSS is the largest worker
value in each run, converted from bytes. Table entries are medians.

```sh
stem="$base/kermit/kermit36-sep-domi"
"$MPIEXEC" -n 10 /usr/bin/time -l ./emi-partition "$stem" "$out/old.part" 10 10 309457
"$MPIEXEC" -n 10 /usr/bin/time -l ./emi-refine "$stem" "$out/new.part" 10 --cap 309457
```

| Generator | Total (s) | Refinement (s) | Peak MiB | Vertex copies |
|---|---:|---:|---:|---:|
| Original, ten trials | 0.591665 | 0.106926 | 118.80 | 40,535 |
| Distributed, adaptive stopping | 0.498841 | 0.011829 | 98.19 | 41,609 |

The searches have different budgets. The distributed run used 17.35% less
peak memory and finished 15.69% sooner, with 2.65% more vertex copies.
This comparison includes temporary mesh buffer preallocation and cannot
isolate the effect of any single change.

### Short PETSc runs

[Paired solver data](solver-check.csv) compare the earlier ten-trial maps
in mpi/results with the distributed maps on the same local build f5055d9db.
Each configuration ran once for two steps (0.02 ms) with ten ranks. Logged
payload is half the sum of Main Stage message lengths across ranks to account
for both endpoints. It is an estimate, not a network measurement. Peak RSS
uses the maximum across ranks. Wall time includes startup, setup and output.

| Mesh and method | Logged payload | Peak RSS | Wall time |
|---|---:|---:|---:|
| RIZZO P1 | −7.74% | +3.37% | +3.01% |
| RIZZO adaptive P2 | −6.76% | +2.31% | +1.53% |
| ROBIN P1 | −4.21% | +2.68% | −0.41% |
| ROBIN adaptive P2 | −3.38% | +2.46% | +3.14% |

The largest membrane and disc voltage differences were 7.63e−6 and 3.81e−6 mV.
These runs check solver compatibility. They cannot establish a runtime gain,
multi-node scalability, BDDC convergence or superiority over PT-SCOTCH.
