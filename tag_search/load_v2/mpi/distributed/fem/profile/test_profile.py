# SPDX-License-Identifier: Apache-2.0
"""Check archived rank profiles, matched pairs and pilot accounting."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from summarize import compare,metrics,profile,read,write,VERSIONS,RUNTIME
from search import CASES,MODES,geometry,DATA,F


class Checks(unittest.TestCase):
    def test_solve_attribution(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            levels=[dict(rank=r,setup=1,depth=2,level=j,rows=10,nnz=5+j*15,
                         interpolation_nnz=j*3,offdiag=1,ghosts=1)
                    for r in range(10) for j in (0,1)]
            write(p/'levels.csv',levels)
            events=[dict(rank=r,event='total' if j==0 else 'solve',index=j,
                         wall_s=100 if j==1 else 2,user_s=1,wait_s=.5,collective_s=.1,send_recv_s=.15)
                    for r in range(10) for j in (1,2,3,0)]
            write(p/'events.csv',events)
            values=metrics(profile(p))
            self.assertEqual(values['peak_hierarchy'],28)
            self.assertEqual(values['operator_complexity'],1.25)
            self.assertAlmostEqual(values['peak_work_s'],2.5)
            self.assertAlmostEqual(values['mean_wait_s'],1.)
            with (p/'levels.csv').open('a') as f:
                f.write('0,1,2,0,10,5,0,1,1\n')
            with self.assertRaises(ValueError):
                profile(p)

    def test_reject_wrong_voltage_or_pair(self):
        rows=[dict(mesh='a',case='p1',revision='rev',steps='2',trace_sha256=v,
                   version=v,active_max='0',order=str(i),repeat='1',reductions='1',
                   voltage_ok='True',max_vm_diff_mV='0',max_disc_diff_mV='0',
                   **dict.fromkeys(RUNTIME,str(i))) for i,v in enumerate(VERSIONS,1)]
        pilots={r['version']:r.copy() for r in rows}
        self.assertEqual(compare(pilots,rows)['messages'],100)
        with self.assertRaises(ValueError):
            compare(pilots,rows[:1])
        rows[1]['max_vm_diff_mV']='0.01'
        with self.assertRaises(ValueError):
            compare(pilots,rows)

    def test_archive(self):
        root=F/'profile/results'
        if not root.exists():
            self.skipTest('no archived measurements')
        runs=read(root/'runs.csv')
        pilots=read(root/'profiles.csv')
        actual=read(root/'comparison.csv')
        self.assertEqual(len(actual),12)
        self.assertEqual(len(read(root/'ranks.csv')),240)
        for mesh in CASES:
            name=(DATA/mesh/'name').read_text().strip()
            geometry(mesh,root/'profiled'/(name+'.part'))
            for c in MODES:
                def case(rows):
                    return [r for r in rows if r['mesh']==mesh and r['case']==c]
                r,=case(actual)
                changes=compare({r['version']:r for r in case(pilots)},case(runs))
                for k,v in changes.items():
                    self.assertAlmostEqual(v,float(r[k]))


if __name__=='__main__':
    unittest.main()
