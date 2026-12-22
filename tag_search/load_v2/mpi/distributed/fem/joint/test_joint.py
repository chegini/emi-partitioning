# SPDX-License-Identifier: Apache-2.0
"""Tests for calibration isolation, partition invariants and paired reporting."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
import sys
import numpy as np
from analyze import METRICS, paired, summarize
from calibrate import HERE, MODES, fit, history, read
from choose import CASES, DATA, assess, geometry, stages
sys.path.insert(0,str(HERE.parent))
import test_fem


class JointTests(unittest.TestCase):
    def test_exclusion(self):
        rows = history()
        altered = {k: (x, y*123, it*37) if k[0]=="rmtest" else (x,y,it)
                   for k,(x,y,it) in rows.items()}
        for mode in MODES:
            for a,b in zip(fit(rows,"rmtest",mode),fit(altered,"rmtest",mode)):
                np.testing.assert_array_equal(a,b)

    def test_profiles(self):
        selection = read(HERE/"chosen/selection.csv")
        for mesh in CASES:
            model = [np.fromstring(line, sep=" ") for line in
                     (HERE/"models"/(mesh+".txt")).read_text().splitlines()]
            q0,q1,p0,p1 = stages(HERE/"maps"/(mesh+".txt"))
            for base,refined in ((q0,q1),(p0,p1)):
                self.assertTrue(np.all(refined["features"] <= base["features"]))
                self.assertEqual(int(refined["splits"]),0)
                for key in ("membrane_cut","peak_shared_e","edge_halo","peak_bytes"):
                    self.assertLessEqual(int(refined[key]),int(base[key]))
                a,b = assess(base,base,model),assess(refined,base,model)
                self.assertLessEqual(b["cost"],a["cost"]+1e-10)
                for mode in MODES:
                    self.assertLessEqual(b[mode+"_MiB"],a[mode+"_MiB"]+1.e-8)
                    self.assertLessEqual(b[mode+"_iteration_ratio"],1.005)
            selected, = [r for r in selection if r["mesh"]==mesh and r["selected"]=="True"]
            name=(DATA/mesh/"name").read_text().strip()+".part"
            path=HERE/"chosen/joint"/name
            self.assertEqual(geometry(mesh,path)["halo"],int(selected["halo"]))
            folder = "maps/joint" if selected["version"]=="joint" else "peers/independent"
            self.assertEqual(path.read_bytes(),(HERE/folder/name).read_bytes())

    def test_reject_incomplete_and_inconsistent(self):
        base=dict(mesh="rizzo",case="p1",repeat="1",order="1",version="ptscotch",
                  steps="10",active_max="0",revision="fake",voltage_ok="True",
                  max_vm_diff_mV="0",max_disc_diff_mV="0",**{k:"10" for k in METRICS})
        q=dict(base,version="joint",order="2",messages="9",seconds="11")
        for runs in ([base],[base,q,q],[base,dict(q,max_disc_diff_mV=".001")],
                     [base,dict(q,active_max="2")],[base,dict(q,steps="2")]):
            with self.assertRaises(ValueError):
                paired(runs)
        actual=summarize(paired([base,q]))[0]
        self.assertEqual(actual["messages_pct"],-10.)
        self.assertEqual(actual["seconds_pct"],10.)


class LauncherTests(unittest.TestCase):
    def test_mpi_model(self):
        fixture = test_fem.FEMTest()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        with TemporaryDirectory() as work:
            for i,model in enumerate((HERE/"models/robin.txt",Path(work)/"invalid")):
                if i:
                    model.write_text("nan\n")
                out=Path(work)/("dest"+str(i))
                cmd=[os.environ.get("MPIEXEC","mpiexec"),"-n","2",test_fem.EXE,
                     "--joint",model,fixture.mesh,"2","4",fixture.src,out]
                launch=subprocess.run(cmd,capture_output=True,text=True,timeout=30)
                if i:
                    self.assertNotEqual(launch.returncode,0)
                    self.assertFalse(out.exists())
                else:
                    self.assertEqual(launch.returncode,0,launch.stderr)
                    self.assertEqual(out.read_bytes(),fixture.src.read_bytes())
                    self.assertIn("p1=8 p2=20 nnz=32",launch.stdout)
                    self.assertIn("pairs=1",launch.stdout)


if __name__=="__main__":
    unittest.main()
