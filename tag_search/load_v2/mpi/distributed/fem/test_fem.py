# SPDX-License-Identifier: Apache-2.0
"""MPI tests of structural counts, contact types, and file guards."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

EXE = Path(__file__).resolve().parents[2] / "emi-fem"


class FEMTest(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.mesh = Path(work.name) / "tiny"
        self.mesh.with_suffix(".pts").write_text("12\n" + "0 0 0\n"*12)
        self.mesh.with_suffix(".extra").write_text("2\n102\n104\n")
        self.mesh.with_suffix(".intra").write_text("2\n103\n105\n")
        self.elem = self.mesh.with_suffix(".elem")
        self.elem.write_text("4\nTt 0 1 2 3 102\nTt 1 2 3 4 104\n"
                             "Tt 0 2 3 5 103\nTt 1 2 4 6 105\n")
        self.src = self.mesh.with_suffix(".part")
        self.src.write_text("8\n102\n0\n103\n0\n104\n1\n105\n1\n")
        self.dest = self.mesh.with_suffix(".out")

    def launch(self, workers=2, seed=None, peers=False, profile=None, wait=False, front=None, memory=None):
        return subprocess.run([os.environ.get("MPIEXEC", "mpiexec"), "-n", str(workers),
                               EXE, *(["--memory",memory] if memory else []), *(["--front",front] if front else []), *(["--wait"] if wait else []), *(["--profile",profile] if profile else []), *(["--peers"] if peers else []), self.mesh, "2", "2", seed or self.src, self.dest],
                              capture_output=True, text=True, timeout=30)

    def test_memory(self):
        front = self.mesh.with_suffix(".front")
        front.write_text("2 2\n103 2 1 0\n105 2 0 1\n")
        model = self.mesh.with_suffix(".model")
        # Prefer rank 1 for the peak pulse. Peak P1 and both hierarchy
        # estimates are invariant. Increasing the P2 peak must be rejected.
        valid = ("RSS1 2 2\n10 2\n" + "0 0 0 0 0 0 0 0 0 0 1 1 30 30\n"
                 + "0 0 0 0 0 0 0 0 0 1 1 1 20 10\n")
        model.write_text(valid)
        for workers in (1, 2, 3):
            run = self.launch(workers, front=front, memory=model)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn("rss_p1=30 rss_p2=30 ", run.stdout)
            self.assertIn("rss_p1=30 rss_p2=22 ", run.stdout)
            self.assertEqual(self.dest.read_text(), "8\n102\n1\n103\n1\n104\n0\n105\n0\n")
            self.dest.unlink()
        for bad in (valid.replace("RSS1 2","RSS1 1"), valid.replace("10 2","-10 2"),
                    valid.replace("10 2","nan 2"), valid[:-5], valid+"tail"):
            model.write_text(bad)
            self.assertNotEqual(self.launch(front=front, memory=model).returncode, 0)
            self.assertFalse(self.dest.exists())

    def test_front(self):
        path=self.mesh.with_suffix(".front")
        valid="2 2\n103 2 1 0\n105 2 0 1\n"
        for text in (valid, "2 0\n103 2\n105 2\n"):
            path.write_text(text)
            for workers in (1,2,3):
                run=self.launch(workers,front=path)
                self.assertEqual(run.returncode,0,run.stderr)
                self.assertEqual(run.stdout.count("peak_pair=3 "),2)
                self.assertEqual(self.dest.read_bytes(),self.src.read_bytes())
                self.dest.unlink()
        for bad in (valid.replace("105","102"), valid.replace("103 2","103 3"),
                    valid.replace("1 0","-1 0"),valid[:-3],valid+"excess"):
            path.write_text(bad)
            self.assertNotEqual(self.launch(front=path).returncode,0)
            self.assertFalse(self.dest.exists())

    def test_wait(self):
        for workers in (1, 2, 3):
            run=self.launch(workers, wait=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(run.stdout.count("spread=0 excess=0 max_partners=1"),2)
            self.assertEqual(self.dest.read_bytes(), self.src.read_bytes())
            self.dest.unlink()
        self.assertNotEqual(self.launch(seed="-",wait=True).returncode,0)
        self.assertFalse(self.dest.exists())

    def test_profile(self):
        profile=self.mesh.with_suffix(".weights")
        valid="2 2\n3 3 3 3 1 2\n103 2 1 1 1 1 1 1\n105 2 1 1 1 1 1 1\n"
        profile.write_text(valid)
        run=self.launch(profile=profile)
        self.assertEqual(run.returncode,0,run.stderr)
        self.assertEqual(run.stdout.count("profile_score=1\n"),2)
        self.assertEqual(self.dest.read_bytes(),self.src.read_bytes())
        self.dest.unlink()
        for bad in (valid.replace("105","102"), valid.replace("105 2","105 9"),
                    valid.replace("3 3","0 3"), valid[:-4],valid+"garbage"):
            profile.write_text(bad)
            self.assertNotEqual(self.launch(profile=profile).returncode,0)
            self.assertFalse(self.dest.exists())

    def test_counts(self):
        for workers in (1, 2, 3):
            run = self.launch(workers, "-", peers=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn("pairs=1",run.stdout)
            self.assertIn("vertices=13 edges=21 ", run.stdout)
            self.assertEqual(run.stdout.count("splits=0 membrane_cut=0 halo=3 edge_halo=3 "), 2)
            self.assertEqual(run.stdout.count("vertices=8 edges=12 nnz=32 "), 4)
            self.assertEqual(self.dest.read_bytes(), self.src.read_bytes())
            self.dest.unlink()

    def test_refuse_overwrite_and_split(self):
        self.dest.write_text("saved")
        self.assertNotEqual(self.launch().returncode, 0)
        self.assertEqual(self.dest.read_text(), "saved")
        self.dest.unlink()
        self.src.write_text("8\n102\n0\n103\n1\n104\n1\n105\n1\n")
        self.assertNotEqual(self.launch().returncode, 0)
        self.assertFalse(self.dest.exists())

    def test_disc_only_fragment(self):
        self.mesh.with_suffix(".intra").write_text("3\n103\n105\n107\n")
        self.elem.write_text(self.elem.read_text().replace("4\nTt 0", "5\nTt 0", 1)
                             + "Tt 0 2 5 7 107\n")
        self.src.write_text("10\n102\n0\n103\n0\n104\n1\n105\n1\n107\n0\n")
        run = self.launch()
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("tag=107 degree=1", run.stdout)
        self.assertIn("splits=0 membrane_cut=0", run.stdout)
        self.assertTrue(self.dest.exists())

    def test_disconnected_fragment_withheld(self):
        self.mesh.with_suffix(".intra").write_text("3\n103\n105\n107\n")
        self.elem.write_text(self.elem.read_text().replace("4\nTt 0", "5\nTt 0", 1)
                             + "Tt 8 9 10 11 107\n")
        self.src.write_text("10\n102\n0\n103\n0\n104\n1\n105\n1\n107\n0\n")
        run = self.launch()
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("stage=1 pairs=-1 splits=1", run.stdout)
        self.assertFalse(self.dest.exists())


if __name__ == "__main__":
    unittest.main()
