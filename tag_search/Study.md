# Local EMI study of tag partitioning on ten MPI ranks

## What changed

The earlier Morton experiment kept the original assignment of myocytes to ranks and moved eligible bath tetrahedra. This experiment changes which groups of tags share a rank. Like the PT-SCOTCH reference implementation, it keeps each intracellular tag and its paired extracellular tag together. It handles unpaired tags as groups too. All output maps use openCARP's existing .part format. There are no changes to the solver. These research maps are specific to their original meshes.

For each bath vertex, collect the distinct groups incident on it. If those groups span k ranks, storing the vertex on each participating rank needs k − 1 extra copies. The objective sums k − 1 over the bath vertices. Identical sets of incident groups are counted together with a weight equal to their frequency. This is a hypergraph connectivity objective. It counts every shared vertex once per additional rank and ignores message start-up, adaptive edge activity, preconditioner communication and the placement of processes on hardware.

The starting assignments use serial METIS with element counts as vertex weights. No Morton redistribution follows the grouping. Pairwise graph weights distribute each vertex's contribution over pairs of its incident groups. The search uses simulated annealing to move and swap whole groups. It updates the exact number of shared vertex copies and penalizes element counts outside the load bounds. It considers 96 runs per mesh, with some runs starting from the best feasible map already found. Selection uses mesh geometry, independently of PETSc timings. The baseline assignment supplies scalar load limits. Its group placement is never used to initialize the search.

## Controls

- The reference is the existing ten-rank PT-SCOTCH map for each original mesh from the PT-SCOTCH experiment with openCARP implementation 7266e85ff. PEPE has ten paired groups, so every nonempty ten-rank assignment just permutes ranks. The original PEPE result left two ranks empty. Neither that output nor its repaired version is included in the six-mesh comparison.
- The primary search, called new in the files, caps each rank at the reference maximum. On RIZZO that permits 11.40% above the mean. Some maps increase load variation across ranks. RIZZO, for example, has a lighter minimum rank. See geometry.csv for all minima and maxima.
- The separate matched search keeps the minimum at least as high and the maximum at most as high as the reference. The maximum is also capped at 105% of the mean and the population coefficient of variation cannot increase. These six alternatives only have geometric measurements. A separate RIZZO sensitivity run called tight uses just a 5% upper bound. Its two PETSc tests are in comparison.csv and excluded from the primary results.
- The restart check repeats the PT-SCOTCH partitioning step on the same distributed quotient graph. It retains the PT-SCOTCH reference graph construction, quality strategy and 0.005 tolerance setting. The first call uses the default state, with explicit seeds for the next 95. Each candidate is scored by the identical vertex objective and checked for ten nonempty ranks. The eligible set also observes the primary maximum rank load. Equal trial counts do not guarantee equal compute budgets. See seeds.csv and restarts.csv for the individual candidates and best results. Page 1 uses the original PT-SCOTCH maps. Page 4 uses the best eligible maps from the restart check.
- The local search is serial and reads the whole mesh. It is an offline experiment. It has not demonstrated distributed scalability, connected rank subdomains, BDDC performance or total preprocessing cost advantages.

## Measurements

openCARP f5055d9db, PETSc, original meshes, ten local MPI ranks and two 10 µs steps. P1 and matrix-free adaptive P2 were both tested on all six original meshes. The comparison uses the same binary and simulation options within each case. The large adaptive P2 cases use separate ten-rank runs of each assignment, with stimulus tag 103 for ANIMAL and 139 for RMTEST. The ANIMAL restart reference uses trial 16. The RMTEST reference uses trial 0. Other comparisons include earlier saved runs. It includes setup and output, excluding offline partition generation. Some runs overlapped offline checks. There was one run per main case, so use the short timings and maximum rank RSS only as diagnostics. A separate RIZZO repeat alternates the order of the two assignments in four blocks per solver.

PETSc payload equals half the sum of Main Stage message lengths across ranks, counting a send and receive together. This does not capture all network or MPI overhead. The largest individual rank's logged bytes include its sends and receives. Scatter time is the largest rank sum of VecScatterBegin and VecScatterEnd times. It includes local work and waiting. A separate halo benchmark sends one double per shared bath vertex from the lowest participating rank to each other participating rank. It measures medians of 40 blocks with 100 exchanges each, alternating map order after ten warm-ups. Each block uses the slowest rank. This excludes packing and solver work.

All main partitions were checked by reading the input tetrahedra and matching owner counts and halo matrices. For the solver comparisons we verified surface keys, step count, successful convergence checks and maximum absolute differences over three output frames against the same case. The short comparison is a consistency check. RMTEST has rare cross-rank membrane faces even with paired tags. The solver reports four such faces for each primary map. Counts alone do not prove that the faces are identical.

## Files

- Tag_partition_study.pdf contains the figures. Partitions_10r.zip contains six primary and six stricter maps in separate folders.
- comparison.csv gives signed differences from the original external maps. Lower is better for communication volume. The columns diff_mV and gap_mV compare the saved signals directly.
- geometry.csv and exchange.csv report mesh counts and halo statistics. halo.csv gives raw microseconds per block. repeat_rizzo.csv and medians_rizzo.csv record the timing check.
- graph.cpp, search.cpp and match.cpp implement the local partition experiments. The input tag-pair convention is specific to these meshes. Assertions are required at compile time. maps.py checks the resulting files with the existing check_maps executable. audit.py and paired.py verify the tables. The scripts use the existing local validation folder and require the original mesh files, software builds and prior reference measurements.

## Reading the comparisons

Pages 1–3 use the original PT-SCOTCH maps. Across all twelve mesh and solver combinations, the primary comparison reduced PETSc payload in 12 cases. The median change was -9.90% for logged bytes, +4.75% for wall time and +0.71% for peak rank memory. In the alternating RIZZO repeats, the new map reduced median wall time by 0.2% for P1 and 4.1% for adaptive P2, and increased peak rank memory by 1.7% and 1.8%, respectively. Given the variation and short runs, the clearest result is the reduction in bytes. In particular, a lower byte count can coexist with more messages or more time spent waiting for other ranks.

Page 4 uses the best eligible PT-SCOTCH maps from the restart check. The initial call reproduced every original assignment. Between 16 and 64 distinct rank assignments were obtained in the 96 PT-SCOTCH calls per mesh. KERMIT, GONZO and ANIMAL had a better eligible assignment among the repeated calls. These three assignments were loaded through openCARP's standard file reader and run under the same options. The remaining cases use the unchanged reference from page 1. In comparison_best.csv, trial gives the index of the selected PT-SCOTCH map, with zero denoting the original. This selection minimizes the static halo measure. A different seed could give a lower wall time or different PETSc traffic. No claim is made about the best possible result for either algorithm.

For the best eligible PT-SCOTCH maps, the median change across twelve comparisons was -8.13% for aggregate PETSc bytes, -11.39% for linear solver bytes, +3.11% for wall time and +0.71% for peak rank memory. The file large_results.csv gives the two additional adaptive P2 cases. Both maps use the same stimulation and interface output for each mesh. The largest observed absolute voltage difference across these two cases was 7.62939e-06 mV. The 0.02 ms simulation window provides a short consistency check.

The two completed RMTEST adaptive runs used the same macOS allocation settings (MallocMaxMagazines=1, MallocNanoZone=0, MallocSpaceEfficient=1). The solver, mesh, time step, stimulus and MPI rank count were unchanged. Two interrupted RMTEST attempts were excluded. The host used swap during the completed reference run, so RMTEST timing and peak resident memory should be interpreted with particular caution. These memory settings apply only to the adaptive RMTEST pair. The ANIMAL adaptive runs used the default allocation settings.

Page 5 uses new runs of the original RIZZO map and the primary RIZZO candidate. The strict balance alternative on page 3 has no dedicated timing run. The two sets of candidate maps in Partitions_10r.zip are labelled new and matched. The matched maps are the more conservative choice if the spread of element loads matters.

## Rechecking the results

The study ZIP includes inputs for recomputing the plots, without the volume meshes or installed libraries. From the extracted tag_search directory, use Python 3 with NumPy and Matplotlib. The sibling tables.py, `pt-scotch` directory and relative paths must stay together.

```sh
python3 audit.py
python3 paired.py seeds
python3 compbest.py solve
python3 large_results.py
python3 timecheck.py
python3 plots.py
```

All method comparisons use the same openCARP revision. The PETSc code paths differ between P1 and adaptive P2, so percentages are paired within the same solver and mesh. The unmodified external and new inputs must only be used with their corresponding original volume mesh, with the same tag IDs. The full ZIP contains private local paths in run metadata.
