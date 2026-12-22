# Local EMI partitioning experiment

Ten local MPI ranks on the seven original meshes, including rmtest-6x5x4-fini. All changes are local to the study. No production source edits. This archive contains measurements, owner maps and analysis code. Repeating the simulations requires the existing local openCARP build, meshes, reference outputs and environment.

## Findings

Compared with the original Morton redistribution, refinement reduced the shared extracellular vertex payload on all seven meshes by 4.7–23.5%. All nine matched solver comparisons also showed a decrease in aggregate PETSc payload (9.9–20.2%, median 15.1%). The median reduction during KSPSolve was 17.1%. Message count fell by only 1.5% at the median. Maximum cumulative scatter time increased in five of nine comparisons. The short runs do not establish a general speedup or a reduction in peak memory.

The maximum tetrahedron count was capped at 105% of the mean. This permits ranks below 95% of the mean. Element counts alone do not measure solver work. Refinement still gave a larger vertex payload than the ordinary tag map on six meshes. ANIMAL was the exception. The original external PT-SCOTCH assignments gave smaller payloads on every mesh with a valid unmodified external control. The RIZZO hybrid improved maximum load but increased vertex payload by 5.34% over its external map. The larger five maps were already within the cap.

## Assignment methods

The .bin files contain one unsigned byte per tetrahedron in input order, giving the owner rank from 0 to 9. These are experimental study files, incompatible with the tag-level .part reader. Ownership of myocytes and extracellular tetrahedra sharing a membrane face stays fixed relative to each starting map. The algorithm does not prove connectedness of every final subdomain.

- tag uses the usual assignment of whole tags.
- morton sends surplus eligible bath elements in Morton order to ranks below the mean, in rank order. The offline replay breaks spatial ties by input index. Its element ranges and shared-vertex totals were checked against the earlier local study. Use this replay as the reference for the present solver comparisons.
- tol follows the same procedure with a 5% upper tolerance.
- near moves face-connected patches to neighbouring ranks, permitting transfers through intermediate neighbours when needed. The local objective weights an extra shared vertex copy eight times as heavily as a cut triangular face.
- opt starts with the lower shared-vertex count from tol and near, before any solver timings. Up to six sweeps transfer patches at shared vertices to a face-neighbour only if this removes vertex copies and respects the cap. This final pass also freezes bath tetrahedra with at least three vertices incident on intracellular elements.
- ext uses the validated external PT-SCOTCH maps from the preceding PT-SCOTCH experiment. PEPE uses a corrected paired-tag control because the raw assignment left two ranks empty. Exclude PEPE from claims about unmodified PT-SCOTCH.
- hybrid applies near to ext only when its heaviest rank exceeds the cap.

## Measurements and checks

The file geometry.csv records the owner-map checksums and load distribution. Each bath vertex present on k ranks contributes k − 1 extra copies. The exchange benchmark sends one double per extra copy from the lowest participating rank. The full quadratic edge counts are a separate diagnostic. They do not predict the number of active edges. Halo matrices give directed counts. The local MPI test uses ten warm-ups, then 14 blocks of 40 exchanges with rotated run order. Reported times are medians of the slowest rank's block average. The test excludes packing, setup and solver work.

The separate study binary was built by make_local.py from f5055d9db. The regular bath redistribution was disabled for all solver comparisons. Each run read a precomputed owner map and checked element numbering and protected ownership. There were 38 runs, including intermediate strategies, with two 10 µs steps each. P1 ran through GONZO and matrix-free adaptive P2 through KERMIT. ANIMAL and RMTEST had geometry and exchange tests only due to local memory limits. Three output frames were checked against matching tag-partition reference data using surface keys. Maximum absolute voltage difference was 7.63e-6 mV. This is a short consistency check.

The aggregate payload is half the summed PETSc Main Stage message lengths across ranks, counting send and receive once together. This excludes uninstrumented calls and protocol overhead. KSPSolve is reported separately. Scatter time is the maximum across ranks of accumulated VecScatterBegin plus VecScatterEnd time and includes local work and waiting. Peak RSS is the largest rank high-water mark. Wall time includes launch, setup and output and excludes offline map generation. Each configuration ran once. Some runs overlapped offline analysis. No conclusions about multi-node performance, BDDC or energy can be drawn.

## Files

- Morton_refinement.pdf and three PNG plots summarize the screen.
- effect.csv and geometry.csv contain the seven mesh comparisons. halo.csv contains raw block times in microseconds.
- solves.csv contains individual runs. comparison.csv gives signed changes relative to morton, with negative values indicating decreases.
- Each mesh directory contains raw logs, halo matrices and owner maps. Parent support scripts and external reference inputs are included where needed to recompute the summary. Run summary.py and plots.py from local_refinement with NumPy and Matplotlib. The simulation launch scripts are specific to the original workspace.
