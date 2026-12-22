# SPDX-License-Identifier: Apache-2.0
"""MPI checks with a hand-counted tetrahedral junction."""
import os
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import test_mpi


class RefineTest(test_mpi.PartitionTest):
    def launch(self, workers, *args):
        return subprocess.run([os.environ.get("MPIEXEC", "mpiexec"), "-n", str(workers),
                               HERE.parent / "emi-refine", self.mesh, self.dest, *args],
                              capture_output=True, text=True, timeout=30)

    def test_shared_vertices_and_interfaces(self):
        # Shared vertex 1 has three owners. Shared edges are 1-2, 1-5, 1-6 and 5-6.
        profile = self.mesh.with_suffix(".activity")
        profile.write_text("2 1 0.75\n5 6 0.25")
        places = self.mesh.with_suffix(".hosts")
        places.write_text("0 1 1\n")
        for workers in (1, 2, 3):
            for args, expected in [((), 5), (("--edge-weight", "1"), 9),
                                   (("--activity", profile), 6)]:
                run = self.launch(workers, "3", "--bddc", "1", "--nodes", places, *args)
                self.assertEqual(run.returncode, 0, run.stderr)
                row = dict(token.split("=") for token in run.stdout.splitlines()[-1].split())
                for key, value in dict(parts=3, groups=3, tetrahedra=5, inside=2,
                                       sides=6, max_tets=2, halo=5, junctions=1,
                                       expected=expected, edges=4 if args else 0).items():
                    self.assertEqual(float(row[key]), value, key)
                self.assertLessEqual(float(row["node_after"]), float(row["node_before"]))
                self.dest.unlink()

    def test_simultaneous_blocks(self):
        # A chain of bath tets with a shared edge. Odd and even part
        # counts exercise the unpaired slot and simultaneous pair exchanges.
        n = 18
        self.mesh.with_suffix(".pts").write_text(f"{n+5}\n"+"0 0 0\n"*(n+5))
        self.mesh.with_suffix(".intra").write_text("1\n103\n")
        tags = [102+2*i for i in range(n)]
        self.mesh.with_suffix(".extra").write_text(f"{n}\n"+" ".join(map(str,tags)))
        cells = [(0,1,2+i,3+i) for i in range(n)]
        text = "".join(f"Tt 0 1 {i+2} {i+3} {tag}\n" for i,tag in enumerate(tags))
        self.mesh.with_suffix(".elem").write_text(f"{n+1}\n"+text+f"Tt 0 2 3 {n+2} 103\n")
        from itertools import combinations
        for parts in (5,6):
            initial = self.mesh.with_suffix(".initial")
            initial.write_text(f"{2*(n+1)}\n103 0\n"+"".join(
                f"{tag} {i%parts}\n" for i,tag in enumerate(tags)))
            for seed in [("--initial", initial), ("--starts", "3")]:
                run = self.launch(2,str(parts),*seed,"--blocks","36","--edge-weight","0.25",
                                  "--bddc","0.1")
                self.assertEqual(run.returncode,0,run.stderr)
                stats=dict(x.split("=") for x in run.stdout.splitlines()[-1].split())
                self.assertGreater(int(stats["block_passes"]),0)
                data=list(map(int,self.dest.read_text().split()))
                owners=dict(zip(data[1::2],data[2::2]))
                self.assertEqual(owners[102],owners[103])
                self.assertEqual(set(owners.values()), set(range(parts)))
                def copies(k):
                    by_id={}
                    for tag,tet in zip(tags,cells):
                        for item in combinations(tet,k):
                            by_id.setdefault(item,set()).add(owners[tag])
                    return sum(len(x)-1 for x in by_id.values())
                self.assertEqual(int(stats["halo"]),copies(1))
                self.assertEqual(int(stats["edges"]),copies(2))
                self.assertEqual(float(stats["expected"]),copies(1)+.25*copies(2))
                self.assertLessEqual(float(stats["expected"]),float(stats["seed_expected"]))
                self.dest.unlink()

    def test_rejects_invalid_input(self):
        invalid = self.mesh.with_suffix(".bad")
        invalid.write_text("1 2 0.2\n2 1 0.7\n")
        for args in [("3","--starts","0"),("3","--starts","2","--initial",invalid),("4",), ("3", "--cap", "1"), ("3", "--edge-weight", "1.1"),
                     ("3", "--activity", invalid), ("3", "--nodes", "auto")]:
            self.assertNotEqual(self.launch(2, *args).returncode, 0)
            self.assertFalse(self.dest.exists())


if __name__ == "__main__":
    unittest.main()
