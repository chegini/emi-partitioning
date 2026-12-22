# SPDX-License-Identifier: Apache-2.0
"""Unit tests for pilot marking and independent audits of frozen files."""
from pathlib import Path
import unittest
import numpy as np
from report import CASES, F, MODES, ORDER, audit, diff, median, part, read, rank_seeds
from pilot import rising


class Tests(unittest.TestCase):
    def test_crossing(self):
        v=np.array([[-80,-80,-30,-20,-50,-40,-10],
                    [20,-50,0,20,-50,-45,-80]])
        self.assertEqual(rising(v).tolist(),[[True,True,True,False,False,False,False]])

    def test_reject_stale_history(self):
        rows=read(F/'wait/results/runs.csv')
        name=part('rizzo',Path('.')).name
        rank_seeds('rizzo',name,rows)
        rows[0]['part_sha256']='stale'
        with self.assertRaises(ValueError):
            rank_seeds('rizzo',name,rows)

    def test_frozen(self):
        folder=F/'auto/results'
        if not folder.exists():
            self.skipTest("measurements pending")
        runs=read(folder/'runs.csv')
        ranks=read(folder/'ranks.csv')
        comparisons=read(folder/'comparison.csv')
        self.assertEqual(len(runs),72)
        self.assertEqual(len(ranks),720)
        for mesh in CASES:
            _,hashes,_hits,pairs=audit(folder,mesh)
            for mode in MODES:
                blocks={}
                for row in runs:
                    if row['mesh']!=mesh or row['case']!=mode:
                        continue
                    v=row['version']
                    self.assertEqual(hashes[v],row['part_sha256'])
                    self.assertEqual(int(row['peak_pair_vertices']),pairs[v])
                    blocks.setdefault(row['repeat'],{})[v]=row
                    subset=[r for r in ranks if (r['mesh'],r['case'],r['version'],r['trial'])==
                            (mesh,mode,v,row['repeat'])]
                    self.assertEqual(len(subset),10)
                    self.assertEqual(max(sum(int(r[f'edges_{i}']) for r in subset)
                                         for i in [1,2]),int(row['active_max']))
                for r in comparisons:
                    if r['mesh']==mesh and r['case']==mode:
                        for k in ('mean_wait_s','peak_MiB','peak_solve_s','payload_MiB'):
                            expected=median(diff(float(block[r['base']][k]),float(block[r['version']][k]))
                                            for block in blocks.values())
                            self.assertAlmostEqual(expected,float(r[k]))


if __name__=='__main__':
    unittest.main()
