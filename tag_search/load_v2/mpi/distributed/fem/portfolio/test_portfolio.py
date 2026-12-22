# SPDX-License-Identifier: Apache-2.0
"""Regression checks for the PT-SCOTCH partition comparison."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import freeze
from analyze import validate_plan, change
from caps import Graph
from freeze import CASES, MODES, PT, filename, read, geometry, score, F
import sys
sys.path.insert(0,str(F/'auto'))
from layout import collect_layout


class PortfolioTests(unittest.TestCase):
    def test_scoring(self):
        def sample(study='a',b=-3,m=-5,t=2,r=1):
            return dict(study=study,payload_MiB=b,messages=m,seconds=t,peak_MiB=r,iterations=0)
        self.assertAlmostEqual(score([sample()])['score'],-2.2)
        for kw in (dict(m=0),dict(b=1),dict(r=5.1),dict(t=6.01)):
            self.assertFalse(score([sample(**kw)])['eligible'])
        self.assertTrue(score([sample(t=6,r=5)])['eligible'])
        self.assertEqual(score([sample()]*4+[sample('b',b=-9)])['payload_MiB'],-6)
        row=sample()
        del row['peak_MiB']
        self.assertAlmostEqual(score([row])['score'],-1.8)
        self.assertAlmostEqual(change(500,400),-20)
        for invalid in [0,-1,float('nan')]:
            with self.assertRaises(ValueError):
                change(invalid,2)

    def test_fallback(self):
        with patch.object(freeze,'candidates',return_value={}):
            _,rows=freeze.select()
        self.assertEqual(len(rows),12)
        for row in rows:
            self.assertEqual(row['method'],'ptscotch')
            self.assertEqual(row['sha256'],row['control_sha256'])

    def test_frozen_hashes(self):
        rows=validate_plan()
        self.assertEqual({(r['mesh'],r['case']) for r in rows},
                         {(m,c) for m in CASES for c in MODES})

    def test_geometry(self):
        folder=F/'portfolio/caps'
        rows=read(folder/'geometry.csv')
        self.assertEqual([x['mesh'] for x in rows],CASES)
        for row in rows:
            mesh=row['mesh']
            stats=geometry(mesh,folder/filename(mesh))
            ref=geometry(mesh,PT/filename(mesh))
            for key,field in [('max_tets','tets'),('max_sides','sides'),('halo','halo')]:
                self.assertEqual(stats[key],int(row[field]))
                self.assertEqual(ref[key],int(row['PT_'+field]))
                self.assertLessEqual(stats[key],ref[key])
            self.assertAlmostEqual(change(ref['halo'],stats['halo']),float(row['halo_change_pct']))

    def test_layout(self):
        for steps in [2,4]:
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)
                for rank in range(10):
                    (p/f'rss-{rank}.csv').write_text(str(rank+1))
                    (p/f'rows-{rank}.csv').write_text(''.join(f'{i},15\n' for i in range(1,steps+2)))
                self.assertEqual(collect_layout(p,p,steps),list(range(1,11)))
                self.assertEqual(read(p/'layout.csv')[9][f'step{steps}'],'15')

    def test_tag_swap(self):
        # Exchanging two groups repairs the cut while a
        # one-way move violates a cap. One net spans all ranks.
        graph=Graph.__new__(Graph)
        graph.n=20
        graph.w=graph.s=[1]*20
        graph.caps=(2,2)
        graph.nets=[(10,[0,3]),(10,[1,2]),(1,list(range(20)))]
        graph.inc=[{z for z,(_,ids) in enumerate(graph.nets) if g in ids} for g in range(20)]
        initial=[i//2 for i in range(20)]
        self.assertEqual(graph.measure(initial)[2],29)
        self.assertEqual(graph.measure(graph.refine(initial)),([2]*10,[2]*10,9))


if __name__=='__main__':
    unittest.main()
