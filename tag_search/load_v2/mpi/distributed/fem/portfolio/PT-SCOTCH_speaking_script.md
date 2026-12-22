# MPI partitioning for cardiac EMI simulations in openCARP

**Fatemeh Chegini · MICROCARD · PT-SCOTCH comparison · 6 January 2027**

Allow about eleven minutes for slides 1–13. Keep slides 14–17 for questions. The italic lines are speaking cues.

## 1. Why I started looking at partitioning

*Open with the question that came out of your EMIP2 work.*

Hi everyone, and thank you, Mark, for inviting me. My starting point was a memory question in openCARP. While improving algebraic adaptivity for EMIP2, I wanted to understand why some ranks needed so much more memory than others. Could we reduce that imbalance without increasing the amount of data the solver exchanges?

## 2. How the EMI partitioning method evolved

*Trace the five stages from top to bottom. Pause after the PEPE numbers.*

With the default EMI partition, all elements of a tag stay together. While reducing memory use in adaptive EMIP2, I saw how unevenly that could distribute work and memory. On PEPE, the busiest of ten ranks owned nearly seven times as many tetrahedra as the lightest.

I first kept the myocytes and their membrane neighbourhoods in place and moved eligible extracellular tetrahedra in Morton, or Z-order. That left a difference of just four elements between ranks. But in a separate halo test, exchanging one double per shared extracellular vertex took 175.3 KiB, up from 93.8 KiB. That result led me to look at shared vertices directly.

In the first graph prototype, serial METIS gave me starting partitions. I then used simulated annealing to reduce extra copies of shared extracellular vertices while keeping the intracellular and paired extracellular tags together. Annealing sometimes accepts a worse move early on so the search can escape a local minimum.

I later used distributed ParMETIS for parallel starting partitions, added our own refinement, and used earlier PETSc measurements to select maps. Before proposing a merge request to change the default, I compared our maps with the PT-SCOTCH maps. Both went into openCARP as external .part files. PEPE illustrates the motivation. The six-mesh comparison uses whole tag groups throughout.

## 3. How the early model estimated work per rank

*Use the example of a rank with many membrane faces. Keep the full expression for questions.*

Mark asked how I chose the weights. In one early refinement model, I counted all tetrahedra, the sides of membranes and intercalated discs, and intracellular tetrahedra. Each membrane contributes one side to the cell and one to the extracellular domain. Each disc contributes one side to each participating cell.

For each count I divided the local value by the mean across ranks and subtracted one. A rank 10% above the mean therefore has a deviation of 0.10. I combined the three deviations with heuristic weights of 0.57, 0.38 and 0.05. Intracellular tetrahedra already contribute to the total and get a small additional weight.

I penalised positive values of this combination to discourage overloaded ranks. The full cost also included separate penalties for imbalance and a term for shared vertex copies. These coefficients belong to the early search. The ParMETIS graph weights and the later selection score serve different purposes.

## 4. What stays together, and how we choose the weights

*Point to the first two rows. Explain the three-group example aloud.*

Both methods keep each myocyte together with its associated extracellular tag, where one exists. Several groups can share a rank. The partition is fixed during the run, even when the active P2 edges change.

For the initial ParMETIS graph, I use the number of tetrahedra in each group as its workload. To estimate communication, I look at which groups touch the same extracellular vertex. If two groups meet there, their connection gets a weight of 60. If three meet, each pair gets 30. Each group then receives the same total contribution of 60 from that vertex.

The 60 is an integer scaling choice. It has no physical units. Later, we also consider membrane and disc work and, for some candidates, where P2 edges may become active.

## 5. How the two pipelines work

*Follow the blue path first, then the green path. Pause at the row where each method defines a connection.*

The PT-SCOTCH workflow starts from the distributed tetrahedral mesh. Two tetrahedra are neighbours in the dual graph when they share a triangular face. The openCARP wrapper then collapses the tetrahedra of each tag group into one graph vertex. This is called a quotient graph. PT-SCOTCH partitions that graph among ten ranks.

In my distributed generator I start directly from tag groups. I connect groups through shared extracellular vertices and use ParMETIS to produce initial partitions. Then my own code moves or exchanges whole groups. It can also reconsider the boundary between two ranks.

For this study, I repeated the PT-SCOTCH partitioning step 96 times per mesh and chose an eligible map with the fewest extra vertex copies. On my side I also used earlier solver measurements to choose among saved maps for P1 and adaptive P2. Both methods supply external .part files to the same openCARP reader. That difference in selection matters when we interpret the results.

## 6. Why shared vertices matter

*Use the row with three ranks. You can explain the formula in one sentence.*

Imagine three groups meeting at one extracellular vertex. If they all belong to one rank, we need one copy of its value. Put them on three ranks and we need two extra copies. That is what H counts across the mesh.

Two tetrahedra can touch at a vertex without sharing a face. In that case there is no direct face connection between those two tetrahedra, but the finite element calculation can still need that shared value. This is why I count the ranks touching each vertex after making a proposed move. For P2, shared edge values can matter as well.

## 7. What happens when we hold the peak loads fixed?

*Point to the two RMTEST counts, then give the six-mesh median.*

Here I imposed two limits from the PT-SCOTCH reference. No rank could get more tetrahedra than the busiest reference rank, or more interface sides than the reference maximum. These maxima can occur on different ranks.

Under both limits, we reduced extra vertex copies on all six meshes. On RMTEST the count fell from 154,408 to 134,103, a 13.15% reduction. The median reduction across the six meshes was 6.81%.

This answers the geometry question. To see what PETSc actually exchanges, I ran a separate experiment with a different set of maps.

## 8. How I compared the solvers

*State the selection advantage before showing results.*

I used the original meshes, ten MPI ranks on one machine, and two discretizations, P1 and matrix-free adaptive P2. I chose each map from earlier two-step or ten-step runs, then fixed all the choices before testing four steps of ten microseconds each.

For each case I ran the two maps in both orders. That gives 48 completed simulations. All pairs agreed on peak active edge count, and membrane and disc voltage differences stayed below 0.001 millivolts.

The meshes and pacing sites were familiar. I allowed the solver maps to vary in peak load, by up to 3.66% more tetrahedra on the busiest rank. The times exclude offline preparation, and the two methods had different tuning budgets.

## 9. What happened to total PETSc communication?

*Higher bars mean larger reductions. Start with the small bars before pointing to RMTEST.*

We saw fewer logged bytes and fewer messages for both solvers on every mesh, in both launch orders. The median reductions were 5.00% in bytes and 6.12% in messages.

The size of the benefit varied. For KERMIT P1 it was just over 1% in bytes. For RMTEST it was almost 29% for P1 and 12% for adaptive P2. We need more meshes before we can say whether the benefit systematically grows with mesh size.

The next question is whether we simply took fewer solver iterations.

## 10. Why did the solver exchange fewer bytes?

*Start with RIZZO. Then use RMTEST to explain why two effects can occur together.*

RIZZO gives the cleanest example. For adaptive P2 both partitions took exactly 184 Krylov iterations. Yet PETSc logged 435.3 MiB during the linear solves with the PT-SCOTCH partition and 406.3 MiB with ours. That is 6.68% less data for the same iteration count.

Across all twelve cases, logged solve traffic per iteration fell by a median of 5.81%. On RMTEST P1 we also needed fewer iterations, 723 instead of 796. Both effects contributed there.

The partition changes which values have to cross a rank boundary. It can also change the multigrid hierarchy. We measured the combined effect. We would need a separate experiment to isolate the contribution of each change.

## 11. Did this make the simulations faster?

*Negative values here mean reductions. Give a counterexample so the audience can judge the variability.*

Median elapsed time fell by 3.61% and mean time in the MPI wait calls we measured fell by 8.43%. Peak memory per rank changed very little overall, by about 0.4%.

In individual pairs, elapsed time fell in 16 out of 24 and peak memory fell in 13. For ANIMAL P1, the memory difference changed from 17% higher to about 1% lower when we reversed the order.

The most consistent finding is lower communication volume. I would treat the timing and memory results as preliminary.

## 12. What I would like to test with PT-SCOTCH

*Describe the next experiment before summarizing the findings.*

So far, we’ve measured four time steps on a single machine. What I’d like to know next is whether lower communication volume translates into a shorter simulation when the wave travels across the mesh on multiple nodes.

I’d start with a new mesh and pacing site, give both methods the same preparation budget and enforce the same limits on rank load. I’d measure partition generation time separately and include it in the total cost. With BDDC, I’d also track convergence, communication between nodes and how long the slowest rank waits.

## 13. Conclusions and outlook

*Point to the first two rows. Pause after the question and leave this slide on screen.*

| Metric | Median reduction vs. PT-SCOTCH |
|---|---:|
| PETSc message volume | 5.00% |
| MPI message count | 6.12% |
| Mean MPI wait time | 8.43% |
| Linear solve time | 5.16% |
| Total runtime | 3.61% |
| Peak RSS per rank | 0.40% |

Both approaches kept each myocyte with its associated extracellular tag. We used finite element connectivity and earlier solver measurements to choose our partitions. On all six meshes, for both P1 and adaptive P2, PETSc exchanged fewer bytes and sent fewer messages in both launch orders.

Across the twelve cases, the median reductions were 5% in bytes and 6.12% in message count. That was our most consistent finding. Median runtime fell by 3.61% and peak memory per rank by 0.40%, but both varied between runs. We need longer tests to know whether those gains hold up.

How much of the improvement over PT-SCOTCH comes from the refinement itself? We could start with exactly the same PT-SCOTCH partition and compare it with and without our refinement.

**Could we refine a PT-SCOTCH partition together?**

## 14. Backup — How I selected a map

*Use if Mark asks about the 50% and 20% weights. These are separate from the graph weights on slide 4.*

I gave message volume 50% of the score and message count 20%. Iteration count gets 10%, and increases in elapsed time and peak memory each get 10%. Those weights reflect my aim of reducing communication. I chose them heuristically.

I required both traffic measures to improve in the earlier runs and rejected observed memory increases above 5% or time increases above 6%. If no eligible candidate scored below zero, I would keep the reference. These thresholds guide selection. They do not guarantee the same outcome on a fresh run.

## 15. Backup — How to read the per-mesh numbers

*Use if someone asks about variability or the RMTEST solver tolerance.*

Each entry is the midpoint of two percentage changes, one for each launch order. For RMTEST P1 we tightened the CG tolerance on both sides to ten to the minus ten because we had seen a voltage discrepancy in an earlier study. The other cases used ten to the minus eight. If we leave RMTEST P1 out, the median reduction in logged bytes is still 4.89%.

We repeated an incomplete RMTEST P1 attempt after correcting the check for a stimulus that ended before the last sample. We also repeated an interrupted adaptive pair after the workstation reached its swap limit. The numerical agreement threshold stayed the same throughout.

## 16. Backup — PT-SCOTCH and the reference partition

*Use this if someone asks which steps belong to the PT-SCOTCH implementation and which belong to our benchmark.*

The openCARP PT-SCOTCH wrapper builds the distributed mesh and connects tetrahedra sharing a face. Contracting each tag group gives a smaller weighted graph. PT-SCOTCH partitions that graph. For this benchmark I kept the graph fixed and asked for 96 partitions using different random states. I then applied the load and halo checks. These are 96 calls, and some calls produced identical assignments. For the separate matched-load analysis on slide 7 I also imposed the cap on interface sides.

## 17. Backup — ParMETIS and EMI partition refinement

*Use this if someone asks how we generate candidate maps and select a partition for each solver.*

For the initial graph, the scaling factor 60 keeps the pair weights integral while distributing each shared vertex’s contribution. The refinement can then count the actual number of additional ranks per vertex without relying on the pairwise approximation. Candidate variants use different costs, including rank pairs, memory predictions, waiting time and a P1 pilot. They are alternatives. We fix the selected map before measuring the four-step validation run. Slide 14 gives the separate selection score.

## Questions you may hear

**What was the complete workload penalty in the early model on slide 3?**

Let v, s and i denote the relative deviations in all tetrahedra, interface sides and intracellular tetrahedra. Each deviation is the local count divided by its mean across ranks, minus one. Set W = 0.57v + 0.38s + 0.05i and let x₊ = max(x, 0). The penalty per rank was

**L = 0.60v² + 0.13s² + 0.025i² + 3.60(W₊)² + 0.55(s₊)².**

Among feasible candidates, we minimised H/Href + 0.67 Σᵣ Lᵣ. H counts the extra rank copies of shared extracellular vertices and Href is the PT-SCOTCH reference count. The first three terms in L penalise deviations in either direction. The last two penalise excess work and excess interface load. I chose these coefficients heuristically. The separate selection score on slide 14 uses previous solver measurements.

**Did the Morton test measure PETSc traffic?**

The PEPE test exchanged one double per shared extracellular vertex from the lowest participating rank to each other participating rank. We packed one message per directed rank pair. The resulting 93.8 and 175.3 KiB figures describe one such exchange. Slide 9 reports PETSc measurements for the six other meshes.

**Which algorithm did you actually use?**

The first graph prototype used serial METIS and simulated annealing. In the distributed version I use ParMETIS to generate starting partitions, then refine whole groups in my own code. I compare several saved variants. The full sequence depends on the map selected. Morton redistribution is a separate earlier experiment.

**Where is the parallelism?**

The generator distributes the mesh incidence data. MPI workers evaluate batches of candidate changes and reduce the counts. They share the tag assignment and the smaller tag adjacency graph. The separate matched-load check on slide 7 runs offline in Python.

**What weights did the PT-SCOTCH workflow use?**

In the implementation we tested, one tetrahedron contributes one unit of vertex load. A face connection contributes one unit to a dual edge. Contracting the groups adds up the tetrahedra and the intergroup face connections. The PT-SCOTCH call requests the quality strategy with tolerance 0.005. The ParMETIS starting partitions use an imbalance parameter of 1.05. These settings are different, so slide 7 explicitly checks the realized peak loads.

**How did you update the halo cost?**

When I move one group from rank A to B, I visit the vertices it touches. If B did not have that vertex, I add one copy. If A loses its last use of the vertex, I subtract one. Both can occur for the same vertex. If two swapped groups share a vertex, the swap leaves their combined rank counts for that vertex unchanged.

**Which maps did the solver comparison use?**

| Mesh | P1 | Adaptive P2 |
|---|---|---|
| RIZZO | Pilot | Pilot |
| ROBIN | Independent | Joint |
| KERMIT | Independent | Independent |
| GONZO | Joint | Joint |
| ANIMAL | Pilot | Memory |
| RMTEST | Pilot | Wait |

Independent uses the distributed geometric search. Joint incorporates work, storage and communication estimates. Pilot adds a short P1 estimate of activity. Memory and Wait use rank profiles for further refinement. Some variants produced identical files, so the labels alone cannot establish that a specific refinement helped. The two solvers used different files on ROBIN, ANIMAL and RMTEST.

**How much of the gain comes from using solver history?**

We have not isolated that contribution. The comparison tests a workflow for recurring workloads. A fair next experiment would use the same starting map and budget, then add refinement and solver history one at a time. We would measure preprocessing cost and include it when reporting total time.

**Does a smaller vertex halo always explain lower traffic?**

No. The solver maps reduced the vertex halo in nine of twelve cases, while logged bytes fell in all twelve. On ROBIN P1 the halo increased 2.08% and total bytes fell 1.25%. Matrix structure, communication on multigrid levels and solver iterations can all contribute.

**Why are the numbers on slides 9 and 10 different?**

Slide 9 covers the entire logged PETSc main stage. Slide 10 focuses on the linear solves. We divide the total logged linear-solve bytes by the recorded Krylov iteration count, so this is an average including any fixed work inside the solve. PETSc events can be nested, so their volumes must not be added together.

**Can we conclude that the method beats PT-SCOTCH in general?**

These maps exchanged fewer bytes and messages for the six tested meshes. We have no evidence yet for other machines, new geometries or complete wave propagation. A promising direction is to test the extra refinement on partitions generated by PT-SCOTCH.

## Technical references for rehearsal

- Early experiments under `EMI-partition-5` use `geometry.csv`, `halo_summary.csv` and `limits.md` for PEPE and `tag_search/Study.md` for the serial search. The early workload model is in `tag_search/load_v2/methods.md`, `opt.cpp` and `surface.cpp`.

- The openCARP PT-SCOTCH implementation at revision `7266e85ff`, `physics/emi.cc` lines 2893–2974. The study driver in `tag_search/repeat.cpp` adds the repeated trials. The distributed dual and quotient implementations are in `physics/unreleased_scotch/src/libscotch/dmesh_dgraph.c` and `dgraph_quotient.c` at that revision.
- Local comparison revision `e2506bdca`. See `mpi/seed.hpp` for the integer weights, `distributed/fem/main.cpp` for refinement, `portfolio/caps.py` for the matched-load test, and `portfolio/freeze.py` for selection.
- The [case results](results/comparison.csv), [locked map choices](plan/frozen.csv), [PETSc event comparison](results/event_comparison.csv) and [study methodology](README.md) are stored alongside this guide. The event comparison comes from the existing 48 runs, computed with `explain_traffic.py`.
