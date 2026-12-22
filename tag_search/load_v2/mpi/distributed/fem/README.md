# Communication-aware refinement of EMI tag partitions

The [comparison with PT-SCOTCH](portfolio/README.md) tests halo refinement with matched load limits and solver-specific map selection on a fresh four-step run.

See the [joint search and repeated benchmark](joint/README.md) and the
[PETSc rank profiling experiment](profile/README.md) for the follow-up studies.
The [MPI waiting-time study](wait/README.md) compares three matched maps.
The [automatic selection study](auto/README.md) tests whether adding a
short P1 pilot improves adaptive P2 partitions and accounts for its cost. The [memory refinement study](memory/README.md)
uses the recorded rank profiles to constrain peak RSS and GAMG storage.

This local study reads a tetrahedral mesh and writes external ten-way
openCARP partition files. The simulator, its default partitioning, and the
previous study are unchanged. No bath tetrahedra are moved out of their tag.
The group identifier is integer division of the tag by two, using the supplied
intracellular and extracellular tag lists to determine the compartment.

## Findings on 22 December 2026

[Communication figure](communication.png) · [Per-case comparison](results/comparison.csv) · [GONZO follow-up](peer_results/comparison.csv)

The 36 primary launches cover six meshes, two solvers and three maps.
The table reports median signed percentage changes relative to PT-SCOTCH.
Each comparison has equal weight regardless of mesh size and step count.

| Candidate | Solver | Logged bytes | Messages | Peak RSS/rank | Elapsed time |
|---|---|---:|---:|---:|---:|
| Independent | P1 | −6.17% | −2.76% | −0.06% | −0.30% |
| Independent | Adaptive P2 | −4.21% | −4.67% | +1.76% | +0.63% |
| Independent | Both | −5.11% | −4.67% | +0.81% | +0.08% |
| Hybrid | Both | −0.33% | −0.80% | −0.17% | +1.12% |

The independent map reduced payload in all 12 comparisons and reduced
messages in 10. Only GONZO had more messages, up 6.08% in P1 and 1.86%
in adaptive P2. In six additional GONZO launches, penalizing shared rank
pairs reduced independent P1 payload and messages by 9.92% and 7.79%
and adaptive P2 payload and messages by 4.62% and 4.24%. The P1 run still
took 5.00% longer. Evaluate this optional cost on unseen meshes before
changing defaults. The hybrid method left ROBIN unchanged.

Every completed comparison passed the voltage and peak active-edge count checks.
The largest discrepancy was 0.0007782 mV in RMTEST P1. The RMTEST
independent map increased peak RSS by 27.12% for P1 and 17.81% for
adaptive P2. The first adaptive control hit the guard at 3,800.3 MiB swap
growth. We restarted the entire adaptive group with the same guard, running
the control first, followed by independent and hybrid. Only complete runs
enter the results. No general memory or runtime improvement is established.

## What to compare

- **PT-SCOTCH** uses the previously selected [external maps](../paired/ptscotch)
  from the PT-SCOTCH study. The [selection protocol](../paired/README.md) describes
  the eligible trials. This is a comparison to those particular files.
- **Independent** uses 16 ParMETIS starts on a volume-weighted graph with a
  clique projection of shared bath vertices. It selects a start using the
  mesh measures below and applies our refinement. There is no PT-SCOTCH
  input to this search.
- **Hybrid** starts from the same PT-SCOTCH file used for the control. This
  isolates the effect of applying the extra refinement to that map.
- **Peer experiment** repeats the GONZO search with an additional cost for
  distinct MPI rank pairs. We added this experiment after observing the
  GONZO message counts. Treat it as exploratory.

## Communication and memory model

The generator distributes the mesh by file range, deduplicates vertex and
edge incidences at their respective MPI owners and routes shared nets to
workers by tag set. Intracellular vertices and edges are private to the
cell. Bath entities belong to every part touching them. For an entity with
support on s distinct ranks, the halo includes s−1 copies. We count bath
vertices and quadratic edges separately. The edge count assumes every
quadratic edge is active. It is an upper bound on the number of copies of
active edges for this fixed layout. A rank's shared counts include every
entity it shares, regardless of ownership. These quantities describe
topology. PETSc traffic also depends on assembly, iteration counts,
preconditioners, output and the evolving enrichment mask.

For local vertex, edge, tetrahedron and interface-side counts V, E, T and F,
the structural nonzero count of the volume P1 block is N = V + 2E.
We estimate a local storage cost in bytes as

    12N + 4(V+1) + 48V + 16T + 48F + 4E.

This proxy assumes double values, 32-bit CSR indices, six vertex arrays,
tetrahedron indices, six scalars per interface side and an edge index array.
It omits interface matrix structure, MPI buffers, AMG levels, the allocator,
and many other solver data structures. Peak RSS is measured separately.

The default objective uses the ratios to the starting partition, weighted
0.40 and 0.20 for global vertex and edge halos, 0.08 and 0.06 for the largest
local counts of shared vertices and edges, 0.20 for the largest storage proxy
and 0.06 for the largest interface-side count. Each denominator is at least
one. The initial ParMETIS ranking uses the first valid seed for normalization
and adds 0.20 times the peak tetrahedron ratio. Each excess connected
component adds two to the score. These are heuristic weights.

The optional `--peers` mode adds 0.45 times the relative number of distinct
rank pairs sharing a bath vertex. Workers merge bit sets with MPI_BOR.
Each rank uses a 64-bit partner mask, so this mode supports up to 64 parts.
A pair indicates a potential exchange, regardless of actual PETSc ownership.

## Refinement and checks

We try boundary moves and exchanges and enumerate connected recuts of
adjacent part pairs containing at most 14 groups. We score at most 512
candidates per pass, including up to 160 moves or swaps. The search uses
a fixed shuffle seed and 16 passes here. Workers evaluate incidence lists
locally and reduce batched counts. Tag assignments and the sparse tag
adjacency graph are replicated, while the full incidence data stay sharded.

A candidate cannot exceed its own seed's global halos, peak shared counts,
peak storage proxy, maximum tetrahedron count, maximum interface count,
cut membrane faces or number of excess components. Peer mode also caps the
rank pair count. This guard compares to the seed. An independent seed can
already differ from PT-SCOTCH. We separately compare the resulting solvers.

Connectivity is checked at the tag-group level using shared bath faces.
Cell-only groups use membrane contacts, or intercalated discs if they have no
membrane contacts. RMTEST tag 2001 contains seven tetrahedra and has a
single disc neighbour. Keeping that fragment with its neighbour avoids an
isolated group. RMTEST still has four pre-existing membrane faces crossing
ranks in all three partitions. A disconnected final map is withheld.
These tests do not establish element-level connectivity within each tag,
positive definiteness of an arbitrary preconditioner or BDDC convergence.

## Reproduction

Build from the [MPI directory](../../README.md) using the same MPI stack as
ParMETIS. Run the following in a fresh writable scratch directory with
`tool` set to the absolute path of this directory, `study` to the local
EMI-partition-5 study containing pt-scotch, screen.par, measure.py and
tag_search/large_guard.py, and `exe` to the tested openCARP executable.
Use Python with NumPy. The harness uses macOS /usr/bin/time -l, sysctl
and memory_pressure. It stops large cases on memory or disk pressure.

```sh
export MPIEXEC="$HOME/petsc/bin/mpiexec"
export PATH="$HOME/petsc/bin:$PATH"
export DYLD_LIBRARY_PATH="$HOME/petsc/lib:$HOME/sundials_mpich/lib"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$tool/test_fem.py" -v
bash "$tool/generate.sh" "$study/pt-scotch" "$PWD/maps"
PEERS=1 bash "$tool/generate.sh" "$study/pt-scotch" "$PWD/peer_maps" gonzo
python3 -B "$tool/bench.py" "$study" "$exe" short.csv rizzo robin kermit --maps maps
python3 -B "$tool/bench.py" "$study" "$exe" medium.csv gonzo animal --maps maps --steps 2
python3 -B "$tool/bench.py" "$study" "$exe" rm1.csv rmtest --maps maps --steps 2 --mode p1
python3 -B "$tool/bench.py" "$study" "$exe" rm2.csv rmtest --maps maps --steps 2 --mode adaptive
python3 -B "$tool/report.py" maps results short.csv medium.csv rm1.csv rm2.csv
python3 -B "$tool/bench.py" "$study" "$exe" peers.csv gonzo --maps peer_maps --steps 2
python3 -B "$tool/report.py" peer_maps peer_results peers.csv
```

The archived maps are the reproducible inputs if a different installation
of ParMETIS produces other cuts. Use the same binary revision and mesh for
all three runs of a comparison. The memory guard can interrupt RMTEST
on this laptop. Keep failed attempts separate from completed comparisons.

## Reading the results

[Comparison](results/comparison.csv) gives signed changes for every candidate
as 100 × (candidate / control − 1). Negative values indicate reductions.
The [raw runs](results/runs.csv) include PETSc reduction counts, Krylov
iterations, active-edge maxima, maximum rank RSS in MiB and elapsed seconds.
The [geometry audit](results/maps.csv) and [per-rank structural counts](results/rank_counts.csv)
are computed independently of solver timings. The [GONZO follow-up](peer_results/comparison.csv)
uses a fresh control and is excluded from all primary statistics.

The screen uses one host, PETSc, ten ranks, a 10 µs step and a 20 µs stimulus,
with cell 139 for RMTEST and 103 otherwise. RIZZO, ROBIN and KERMIT use
ten steps. GONZO, ANIMAL and RMTEST use two for cost and memory reasons.
The latter cover stimulation only. All three versions use the same duration,
stimulation, output and tolerances on a given mesh. The runtime starts at
launch and includes setup and output. No partition generation is timed
inside these runs. Run order rotates across mesh and solver combinations.

The payload and message totals use half the sum of PETSc Main Stage summary
counters over ranks, following the send/receive convention used in this
study. Collective reductions are recorded separately as a mean per rank.
No MPI transport profiler was used. The counts omit traffic outside PETSc's
logging coverage. The data do not establish inter-node latency, bandwidth,
parallel scalability, BDDC performance or a general advantage over another
partitioner. These single local runs are particularly sensitive to memory
compression, swap and background activity. Some small tests and partition
generation overlapped the screen. Treat wall times and RSS as diagnostics.

We check the external map's element-count range, solver exit and PETSc logs,
time axis, stimulus, matrix-free enrichment, geometry and voltage traces.
The maximum absolute membrane and disc differences over all saved frames
must each be below 0.001 mV relative to the corresponding PT-SCOTCH solve.
These are reproducibility checks against another decomposition of the same
problem. They do not measure discretization error. The report also checks
the peak active-edge count. A row passes the traffic screen only when both
logged payload and point-to-point messages do not increase and the
numerical checks pass. An unchanged partition can pass by equality.
The both-modes flag requires passing for P1 and adaptive P2 separately.
This flag is a screen for communication only. Inspect reductions, iterations,
memory and time before choosing a map.

To redraw the figure on macOS with Pillow and the Arial system fonts, run

```sh
python3 -B plot.py results/comparison.csv peer_results/comparison.csv communication.png
```
