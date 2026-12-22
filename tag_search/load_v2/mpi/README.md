# MPI generation of whole-tag EMI partitions

This standalone tool reads a tetrahedral mesh, generates an external openCARP
`.part` file, and exits. The number of MPI processes generating a partition
can differ from the number of parts used by the subsequent simulation.
It uses the standard openCARP tag reader without any simulator changes.

For distributed multilevel refinement, FEM-aware weights and MPI placement,
see [emi-refine](distributed/README.md). For whole-tag communication refinement and matched PETSc tests, see
[emi-fem](distributed/fem/README.md). All three tools use the same tag grouping
and output format. The results below describe the original emi-partition tool.

## Build and run

Use C++17 and a matching MPI, ParMETIS and METIS installation. The compiler
wrapper, launcher and ParMETIS library must use the same MPI implementation.
For the local PETSc installation, run the following in this directory.

```sh
P="$HOME/petsc"
make MPICXX="$P/bin/mpicxx" PARMETIS_PREFIX="$P"
MPIEXEC="$P/bin/mpiexec" python3 -B test_mpi.py -v

base="$HOME/openCARP/validation/EMI-partition-5/pt-scotch"
mkdir -p /private/tmp/emi-maps
"$P/bin/mpiexec" -n 4 ./emi-partition "$base/rizzo/rizzo36-sep-domi" \
    /private/tmp/emi-maps/rizzo36-sep-domi.part 10 16
```

The example uses four workers for 16 trials and produces ten parts. The
destination must be new. For simulation, put the map beside a matching copy
of the mesh, sharing its stem, and use ten solver ranks. An explicit tag
map takes precedence over automatic redistribution.

```text
emi-partition MESH_STEM OUTPUT.part PARTS [TRIALS [MAX_TETS [HALO_BOUND]]]
```

- Supply ASCII `.elem` (Tt only), `.pts`, `.intra` and `.extra` files on a
  shared filesystem. The input must be a conforming manifold mesh, with the
  same tag convention as the study. Tags 2g and 2g+1 belong to group g.
  A tag without a partner stays in its own group. All declared tags must occur.
- Each worker and each part require at least one group. Every part must be
  nonempty. The default is eight annealing trials across all workers.
- MAX_TETS caps each part. By default it is the larger of 105% of the mean
  rounded up and the largest load of a greedy whole-group assignment. The
  latter ensures a feasible fallback for indivisible groups.
- HALO_BOUND optionally requires strictly fewer extra shared bath vertex
  copies than its value. Without it, the tool uses the starting halo to
  normalize its objective. It needs no reference map. Explicit constraints
  may be infeasible, or a search may exhaust its trials. Either failure
  returns a nonzero exit code without writing a map.

## Method and limits

Each worker reads its own byte range of the element file. It counts volume
and intracellular tetrahedra, matches local faces and routes unmatched
faces by sorted vertex IDs for cross-worker matching. A membrane and a disc
each contribute two interface sides. The exterior boundary contributes zero.
Bath vertex incidences go to a unique worker for deduplication. Repeated
sets of incident groups are counted together.

The seed graph uses one row per tag group with tetrahedron count as vertex
weight. A vertex shared by s groups contributes max(1, floor(60/(s-1)))
to each pair's edge weight. Each worker builds its own CSR rows and calls
ParMETIS collectively with a 5% seed imbalance target. One part or one
group per part needs no search. A shard without edges triggers a round-robin
seed. The program reports the actual seed method.

For refinement, each worker gets the compressed group incidence sets and
group weights. Raw volume connectivity and the distributed CSR are released
before refinement. Each trial starts from the seed, a greedy assignment, or
a previous round's best candidate. It moves and swaps whole groups using
simulated annealing. After each round the workers reduce the best feasible
score with MPI_MINLOC and broadcast the winning assignment. Only rank zero
writes the map.

The score is H / normalization + 0.67 times the sum of the
[original per-part workload penalties](../methods.md). H counts one copy
per additional owner of each shared bath vertex. The optional halo bound,
when supplied, also sets the normalization. Workload weights are unchanged.
Parallel seeding and restart order can produce different assignments at
different worker counts. The earlier serial search used prior solutions as
warm starts and a different cooling schedule.

Memory per worker still depends on the compressed group hypergraph. Input
IDs and MPI counts must fit signed 32-bit integers. Graph weights must fit
the installed ParMETIS index width. This experiment does not establish
multi-node performance, BDDC behaviour, or solver speedup.

## Reproduce the checks

```sh
python3 -B verify.py results
python3 -B verify.py study-results
python3 -B study.py "$base" /private/tmp/emi-ten-trial --mpiexec "$P/bin/mpiexec"
python3 -B study.py "$base" /private/tmp/emi-96-trial --mpiexec "$P/bin/mpiexec" \
    --trials 96 --study-bound
```

The two study commands require new output directories. Both apply the
original maximum load from the saved reference. The first uses ten trials
and no halo constraint. The second uses 96 trials with the strict bound
from the historical PT-SCOTCH study. The bound is a selection criterion.
A lower H in that experiment cannot establish a communication speedup.
The verifier independently recomputes load, interface and halo statistics
from the saved serial geometry. The six strict maps were also checked
against the raw meshes with the existing check_maps.cpp utility.

## Local measurements

The [six 96-trial maps and measurements](study-results/generation.csv) and
[ten-trial measurements](results/generation.csv) used ten local MPI workers
and ten target parts. Times start after MPI initialization and include input,
graph construction, seed, refinement and map writing. The [short PETSc runs](distributed/solver-check.csv)
use the ten-trial RIZZO and ROBIN maps as baselines.

| Mesh | Tetrahedra | 96-trial generation (s) | Halo copies | Maximum load |
|---|---:|---:|---:|---:|
| RIZZO | 878,449 | 0.417 | 14,976 | 97,762 |
| ROBIN | 1,661,882 | 0.788 | 24,924 | 173,350 |
| KERMIT | 2,994,145 | 1.482 | 40,208 | 307,203 |
| GONZO | 6,665,245 | 2.067 | 71,413 | 673,786 |
| ANIMAL | 13,680,489 | 3.703 | 139,040 | 1,381,186 |
| RMTEST | 20,878,700 | 6.956 | 135,469 | 2,097,675 |

The [KERMIT worker sweep](kermit-scaling.csv) held the target at ten parts,
ten trials and a 309,457-tetrahedron cap. Median of three runs on one Mac.

| Workers | Generation (s) | Relative to one worker |
|---:|---:|---:|
| 1 | 3.484 | 1.00× |
| 2 | 2.119 | 1.64× |
| 4 | 1.094 | 3.19× |
| 10 | 0.614 | 5.68× |

PEPE has ten groups for ten parts. Only the rank labels can change.
The three-worker check produced 12,003 halo copies and a maximum of
195,697 tetrahedra. This is a useful control for the tag grouping rule.
