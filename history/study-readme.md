# Local EMI partitioning studies

This directory records the experiments behind the EMI and EMIP2 partition choices. Start with [the comparison figure](tag_search/load_v2/Comparison.png), [the measured pairs](tag_search/load_v2/paired_results.csv) and [the method](tag_search/load_v2/methods.md).

## Partition choices

- The opt-in openCARP parameter `emi_balance_bath=1` redistributes eligible bath interiors in Morton order after automatic tag assignment. The default remains off. An explicit tag partition takes precedence.
- [Local element refinement](local_refinement/Study.md) explores alternative bath assignments offline. Its experimental per-element loader is confined to the study.
- [The PT-SCOTCH comparison](../pt-scotch/Study.md) uses the openCARP PT-SCOTCH implementation. [Map preparation](../pt-scotch/README.md) explains the PEPE controls.
- [The first whole-tag search](tag_search/Study.md) minimizes extra copies of shared extracellular vertices. [The second search](tag_search/load_v2/methods.md) also considers interface work. Both produce files for the standard openCARP partition reader. The second search is the source of [these six ten-rank maps](tag_search/load_v2/Maps_10r.zip).
- [MPI whole-tag generation](tag_search/load_v2/mpi/README.md) distributes mesh processing and ParMETIS seeding, then refines candidate maps in parallel. Its new maps and generation times are separate from the historical solver measurements.

Apply each map only to its corresponding original mesh, with the same tag IDs. The maps preserve tag groups. They do not request additional Morton redistribution.

## Verify the saved comparison

From the repository root, run

```sh
cd validation/EMI-partition-5/tag_search/load_v2
python3 verify.py
```

This checks all six maps against the saved graphs and verifies the median changes across twelve pairs. To regenerate the final figure from the saved data, run `python3 report.py saved` with NumPy and Matplotlib installed. To rerun the six offline searches, follow the instructions in [methods.md](tag_search/load_v2/methods.md).

The timing and memory tables are historical measurements from openCARP f5055d9db. They are single-machine measurements with PETSc and ten MPI ranks. They have not been retimed on this branch. The current branch contains the bath balancing change on the memory optimization base, with no dependency on the separate Ginkgo field split.

The original study notes describe the full local experiment directories. This snapshot includes the algorithms, input graphs, tag assignments, study scripts, numerical summaries and comparison reports. It omits volume meshes, raw simulation fields, per-element scratch maps, local build trees and system-specific runtime files. Historical launch and analysis scripts require those inputs in the original workspace.
