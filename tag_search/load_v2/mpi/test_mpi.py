# SPDX-License-Identifier: Apache-2.0
"""Small, self-contained MPI regression including a disc and a three-way bath vertex."""
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

EXE = Path(__file__).resolve().with_name("emi-partition")


class PartitionTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.mesh = Path(temp.name) / "junction"
        self.mesh.with_suffix(".pts").write_text("8\n" + "0 0 0\n" * 8)
        self.mesh.with_suffix(".intra").write_text("2\n103\n105\n")
        self.mesh.with_suffix(".extra").write_text("3\n102\n104\n106\n")
        # Deliberately separate neighbouring elements and omit the final newline.
        self.mesh.with_suffix(".elem").write_bytes(
            b"5\r\nTt 0 1 2 3 102\r\nTt 1 2 4 5 105\r\nTt 1 5 6 7 106\r\n"
            b"Tt 0 1 2 4 103\r\nTt 1 2 5 6 104")
        self.dest = self.mesh.with_suffix(".part")

    def launch(self, workers, *args):
        return subprocess.run([os.environ.get("MPIEXEC", "mpiexec"), "-n", str(workers),
                               EXE, self.mesh, self.dest, *args],
                              capture_output=True, text=True, timeout=30)

    def test_shared_vertices_and_interfaces(self):
        for workers in (1, 2, 3):
            run = self.launch(workers, "3", "2")
            self.assertEqual(run.returncode, 0, run.stderr)
            row = dict(token.split("=") for token in run.stdout.splitlines()[-1].split())
            for key, value in dict(parts=3, groups=3, tetrahedra=5, inside=2, sides=6,
                                   max_sides=3, max_tets=2, nets=3, halo=5).items():
                self.assertEqual(int(row[key]), value, key)
            values = list(map(int, self.dest.read_text().split()))
            self.assertEqual(values[0], 10)
            tags = dict(zip(values[1::2], values[2::2]))
            self.assertEqual(tags[102], tags[103])
            self.assertEqual(tags[104], tags[105])
            self.assertEqual(set(tags.values()), {0, 1, 2})
            self.dest.unlink()

    def test_does_not_replace_an_existing_map(self):
        self.dest.write_text("original")
        self.assertNotEqual(self.launch(2, "3").returncode, 0)
        self.assertEqual(self.dest.read_text(), "original")

    def test_rejects_invalid_input(self):
        for args in [("4",), ("3", "1", "1"), ("3", "1", "2", "5")]:
            self.assertNotEqual(self.launch(2, *args).returncode, 0)
            self.assertFalse(self.dest.exists())
        with self.mesh.with_suffix(".elem").open("a") as out:
            out.write("\nTt 0 1 2 7 102")
        self.assertNotEqual(self.launch(2, "3").returncode, 0)
        self.assertFalse(self.dest.exists())


if __name__ == "__main__":
    unittest.main()
