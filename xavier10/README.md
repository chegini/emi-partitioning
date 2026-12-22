# EMI partition files for ten MPI ranks

These maps correspond to the seven original meshes and the five available H10 coarsened meshes in the local EMI partition study. Each directory contains one map. The filename matches the mesh stem. Check the directory and mesh counts in `maps.csv`, especially for the five files named `H10.part`. Keep each map beside the matching mesh only. The original inputs were left unchanged.

## Usage

Run openCARP with ten MPI processes, using the mesh stem in the directory containing the desired map. In this study the local mesh inputs are symlinks. When reusing the ZIP, put the matching mesh files in the corresponding extracted directory. The openCARP reader looks for `<meshname>.part`. The first line is twice the number of tags. Subsequent lines alternate tag ID and zero-based rank ID. An explicit mapping bypasses Morton balancing on local build f5055d9db. To run the automatic tag or Morton baseline, use a separate mesh directory without a .part file.

## How the maps were generated

The local wrapper exports the in-memory PT-SCOTCH mapping from Xavier Muller's [openCARP branch](https://git.opencarp.org/openCARP/openCARP/-/blob/7266e85ffbd6046c402e55f7cd0bc6c1b5e7726b/physics/emi.cc#L2893). It reads tetrahedra in file order as contiguous blocks, using global node IDs directly. The branch's bundled PT-SCOTCH code constructs a tetrahedral dual graph with three common nodes per adjacency. The quotient graph groups tags by floor((tag − 100)/2) for these meshes, pairing adjacent even and odd tags. It uses SCOTCH_STRATQUALITY with tolerance 0.005. This parameter is a target. Individual groups cannot be split. Generation ran with ten ranks, deterministic mode, 32-bit indices and threaded operation disabled.

All maps were checked for unique and complete tag coverage and valid rank IDs. A second pass over every tetrahedron independently verified all ten rank loads. The largest relative load in maps.csv is 100 × (maximum / mean − 1). The maps are specific to these meshes and the tag convention above.

## PEPE exception

PEPE has just ten paired groups, one per requested rank if every rank must be occupied. The original PT-SCOTCH mapping left ranks 2 and 4 empty. The H10 mapping left rank 4 empty. Five seed trials also left empty ranks. The PEPE maps in this ZIP are corrected controls. On the original mesh the intact pairs 128/129 and 136/137 moved to ranks 2 and 4. On H10, 124/125 moved to rank 4. The resulting grouping is equivalent to standard tag ownership up to rank labels. Exclude both controls from conclusions about unmodified PT-SCOTCH. The raw files are retained separately in the full study archive.
