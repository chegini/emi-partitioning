# External EMI partitions versus tag and Morton partitioning

## Methods

We measured P1 on all seven original meshes and matrix-free adaptive P2 on the original and coarsened meshes of PEPE, RIZZO, ROBIN, KERMIT and GONZO. All solver comparisons used the same local build of openCARP (f5055d9db), PETSc, ten ranks on one Mac, and two 10 µs steps of stimulation. The automatic tag and Morton runs came from the earlier study, with a separate retry of the interrupted RMTEST Morton run. The external runs used new maps and the same command settings as the tag runs, changing only mesh and output paths. We checked mesh counts, PETSc logs, convergence, time frames, and membrane and disc voltages after matching surface triangles by coordinates and tag. These checks cover early stimulation. They cannot establish accuracy throughout propagation.

Only tags are placed by the external file. The MPI ranks receive groups of tetrahedra according to the tag pairing in the openCARP PT-SCOTCH implementation. Morton starts from the automatic tag partition and redistributes eligible extracellular tetrahedra, leaving membrane neighbours in place. The ten-rank PEPE controls are separately marked in README.md. The RMTEST Morton retry triggered the swap guard again. Its unavailable solver measurements are shown as dashes. The separate MPI exchange benchmark completed for all seven meshes.

## Findings

Across the 13 complete comparisons using unmodified PT-SCOTCH maps, external partitioning reduced PETSc message volume by 43.6–72.4% versus Morton. The measured wall time fell by 3.0–25.3% in this short screen and peak rank RSS fell in 12 of 13 cases. On ANIMAL P1, peak rank RSS rose by 8.5%. On RMTEST P1, only the automatic tag comparison is available. The external run reduced logged payload from 32,750.8 to 7,680.3 MiB (76.5%) and peak rank RSS from 1,585.6 to 1,367.4 MiB (13.8%). The measured runtime fell from 86.4 to 79.2 s. The separate RMTEST halo test gave 7,463.0 KiB for Morton and 1,206.3 KiB for the external map per exchange.

The largest membrane discrepancy from the tag runs was 0.0003891 mV on RMTEST. The maximum disc discrepancy across runs was 0.00003052 mV.

## Interpretation

The larger meshes highlight a trade-off. Morton nearly equalizes tetrahedron counts but can create more extracellular partition interfaces. The external partition can keep large communicating regions together. On RMTEST it left four membrane faces crossing ranks, compared with 6,510 for automatic tags and Morton. The heaviest external rank carried only 0.48% more tetrahedra than the average. On PEPE there are only ten paired groups, so keeping one group per rank cannot relieve the overloaded rank. Enforcing this requirement gave the same grouping as the tag baseline, up to rank labels.

For a follow-up test, start with the external map and redistribute only from significantly overloaded ranks to neighbouring ranks. Measure the extra cut faces, message volume and maximum rank workload before accepting a move. A hybrid implementation was not benchmarked here.

## Measurements and limitations

- solves.csv contains one row per completed simulation. In compare.csv, baseline tag is the automatic tag map and bal is Morton. Percentages use 100 × (external / baseline − 1). Negative values indicate reductions.
- PETSc logged payload is half the sum of send and receive lengths in the Main Stage summary, aggregated over all ten ranks. It excludes uninstrumented calls and protocol overhead. The KSPSolve columns isolate logged solver events. Scatter time is the maximum over ranks of the sum of VecScatterBegin and VecScatterEnd on each rank. Local packing, copying and waiting contribute to the time.
- The separate halo test uses the same lowest-rank owner for every method, with one double per shared bath vertex sent to each other participating rank. It measures 12 blocks of 40 exchanges, rotating the order of methods after ten warm-ups. Each block time is the maximum over ranks divided by 40. The halo results exclude packing, solver operations and all inter-node effects.
- Wall times include setup and output. External partition generation took place before the run, whereas Morton executes during setup. These single runs do not establish an end-to-end speedup. Some mesh checks overlapped timing. Compression and swap make peak rank RSS sensitive to host load, especially on the largest meshes. Peak rank RSS and total node memory are different metrics. The study does not measure BDDC, energy, or multiple nodes.
- Voltage checks use the maximum absolute difference in mV across all three output frames against the automatic tag run. RMTEST had a larger discrepancy than the smaller meshes. The external run used 280 outer iterations compared with 260 for the tag baseline. A tolerance sweep would help determine how much of the difference comes from the solver.

## Files

The maps/ directory contains validated maps for ten active ranks. raw_empty_ranks/ preserves the original two PEPE outputs for inspection only. checks/ provides tag weights, rank loads and the PEPE edits. The complete plots, raw MPI block results, PETSc summaries, run commands, and validation scripts accompany the results. The scripts use local paths and require the original meshes and the openCARP build. No mesh or binary is included.

For local regeneration, extract physics/unreleased_scotch from commit 7266e85ff into pt-scotch/scotch and save physics/emi.cc from that revision as pt-scotch/emi_source.cc. In a fresh study directory with the earlier reference runs, use build.sh, prepare.py and compile.sh. The wrapper uses the original PT-SCOTCH block, replacing only the openCARP connectivity adapter and exporting its mapping. Run gen.sh with each study directory name, then verify using check_maps.cpp and check.sh. Use the documented PEPE control where needed. The solver comparison used bench.sh. collect.py and draw.py produce the data tables and plots in the original local study directory.
