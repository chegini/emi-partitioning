# Balancing volume and membrane workloads in openCARP

## Question

Can a partition selected from geometry alone reduce peak resident memory per MPI rank and elapsed time while preserving some of the communication savings of a search that minimizes shared bath vertex copies?

## Construction

The new maps retain the earlier tag groups. Each myocyte and its paired bath tag have one owner. The implementation uses the existing openCARP .part reader and leaves the solver and source meshes unchanged. The maps apply only to the six original meshes with the recorded tag IDs and ten ranks.

For each group we count all tetrahedra, intracellular tetrahedra, and the two sides of the EMI interfaces. A membrane contributes one side per neighbouring compartment. A disc contributes one side to each participating cell. For the five meshes with embedded cells the count uses the two sides of each exposed cell face on the paired group. RMTEST also has an outer boundary, so surface.cpp matches tetrahedral faces from both domains and excludes single-sided exterior faces. The counts in validation.csv can be checked against the maximum local surface mesh sizes reported by openCARP.

The earlier search minimized H, the sum of the number of participating ranks minus one over shared extracellular vertices. The new search keeps H strictly below the selected PT-SCOTCH value Href. All ten ranks must be occupied, and no rank may hold more tetrahedra than the busiest rank in the original PT-SCOTCH assignment. This cap uses the original assignment even when a different PT-SCOTCH trial wins the halo comparison.

Let v, s and i denote the relative deviations of a rank's total tetrahedra, interface sides and intracellular tetrahedra from their respective means. Write x+ for max(x,0). The heuristic cost for one rank is

    L = 0.60 v² + 0.13 s² + 0.025 i²
        + 3.60 (0.57 v + 0.38 s + 0.05 i)+² + 0.55 (s+)².

The selected feasible map minimizes H/Href + 0.67 sum L over candidates encountered. The coefficients were chosen heuristically to penalize overloaded ranks. They are not calibrated predictions of runtime or RSS. The same weights and map apply to both solvers. The search uses 96 starts with volume weights in METIS, the two previous local maps as additional initial states in place of the first two starts, and periodic restarts from the incumbent. Candidate moves and swaps use simulated annealing. This reuses previous search effort. The two methods have different offline costs, and neither is guaranteed to reach an optimum.

## Measurement

For each mesh the reference is the lowest H among the original 96 PT-SCOTCH trials satisfying the original load cap. The reference was chosen before these timing tests, without screening on wall time. Both maps were run anew with the same openCARP build (f5055d9db), PETSc and ten local ranks. The first map alternates across meshes and reverses between P1 and adaptive P2. Time includes MPI launch, setup, two 10 µs steps and output. It excludes offline partitioning and subsequent verification. Adaptive P2 uses matrix-free volume edge contributions. The two adaptive RMTEST runs use identical macOS allocator settings to limit memory pressure. See log JSON files for commands and allocator settings.

Peak rank RSS is the largest of the ten maximum resident set sizes from /usr/bin/time -l. PETSc payload is half the sum of Main Stage summary message lengths to count each exchange once. This measure omits unlogged traffic. For each of the 12 pairs the change is 100 (new / PT-SCOTCH − 1). Negative values indicate reductions. The reported medians give each mesh and solver pair equal weight.

The audit checks ten ranks, map ownership, code revision, surface keys, active edges and convergence. The voltage comparison uses three frames in canonical interface order. A maximum difference under 0.001 mV is a short consistency check, with no inference about propagation accuracy over a full action potential.

One run per map and case supports a preliminary comparison. The earlier series and current series were run at different times. reference_repeat.csv quantifies the variation observed when rerunning the same reference. The earlier and current medians cannot isolate the effect of this change by themselves. Repeat in alternating order on dedicated nodes before making performance claims. The study does not test BDDC or distributed scaling.

## Results and limitations

Across twelve fresh pairs, median peak rank RSS changed by −0.80%, elapsed time by −0.74% and PETSc payload by −3.39% relative to the selected PT-SCOTCH maps. These measures fell in nine, eight and ten cases, respectively. Both ROBIN cases sent more bytes. The earlier traffic reduction was 8.13%. A single short comparison cannot establish that the revised map is faster. Across the same PT-SCOTCH maps the median absolute change between earlier and fresh measurements was 1.31% for peak RSS and 3.96% for time. All twelve reference payloads reproduced exactly.

The resource monitor stopped the first RMTEST adaptive reference after swap usage rose by 4.2 GiB. Only the complete retry and its paired run are included. The Mac used swap, so RSS and time on RMTEST merit particular caution. Four membrane faces crossed rank boundaries with the RMTEST reference and none with the new map. The largest membrane voltage difference across all pairs was 0.0003052 mV. No mesh was coarsened.

## Checking the saved study

From this directory, run `python3 verify.py` to validate the six maps, face counts and summary statistics without a solver. To repeat the partition search with C++17 and METIS use `bash optimize.sh rizzo robin kermit gonzo animal rmtest` and rerun the verification. The graph, starting maps and face counts are included. Keep assertions enabled. Use `python3 report.py saved` with NumPy and Matplotlib to render the chart from the measured CSV files.

## Local reproduction

From this directory, the parent study provides graph, tag, trial and prior map files. The original source meshes are linked locally. Run the following in a fresh copy retaining the same layout. The current benchmark runner skips completed outputs.

    c++ -O3 -std=c++17 surface.cpp -o surface
    meshes="rizzo robin kermit gonzo animal rmtest"
    ./surface $meshes
    bash optimize.sh $meshes
    python3 build_map.py $meshes
    bash run.sh rizzo:p1:pt rizzo:p1,aamf:v2 rizzo:aamf:pt robin:p1:v2 robin:p1,aamf:pt robin:aamf:v2 kermit:p1:pt kermit:p1,aamf:v2 kermit:aamf:pt gonzo:p1:v2 gonzo:p1,aamf:pt gonzo:aamf:v2 animal:p1:pt animal:p1,aamf:v2 animal:aamf:pt rmtest:p1:v2 rmtest:p1,aamf:pt rmtest:aamf:v2
    bash local.sh audit_v2.py final
    bash local.sh report.py final
    bash local.sh stability.py final

Use Bash for the commands above. The setup depends on the local openCARP binary, MPI, METIS, macOS resource monitoring and the study's Python environment. The maps ZIP includes only six partition files. The comparison and checks use the surrounding study directory.
