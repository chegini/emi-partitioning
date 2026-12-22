# SPDX-License-Identifier: Apache-2.0
"""Tests of frozen inputs and independently recomputed predictions."""
import unittest
import numpy as np
from analyze import audit, CASES
from calibrate import fit


class ModelTest(unittest.TestCase):
    def test_negative_slope_is_excluded(self):
        x = np.arange(20).reshape(-1,1)
        w, b = fit(x, 100-x[:,0], [0.])
        self.assertEqual(w[0],0.)
        self.assertEqual(len(b),10)

    def test_constant_columns(self):
        w,b = fit(np.ones((10,2)),np.full(10,10.),[0.,1.])
        np.testing.assert_allclose(w,[0.,1.])
        np.testing.assert_allclose(b,9.)

    def test_all_meshes(self):
        for mesh in CASES:
            with self.subTest(mesh=mesh):
                hashes, hits, pred = audit(mesh)
                self.assertEqual(len(hashes),3)
                for mode in ('p1','adaptive'):
                    rss, amg, edges = pred['memory',mode]
                    self.assertLessEqual(max(rss),max(pred['front',mode][0])+1.e-8)
                    self.assertLessEqual(max(amg),max(pred['front',mode][1])+1.e-8)
                    self.assertEqual(edges.shape,(10,2))
                    self.assertEqual(edges.max()>0,mode=='adaptive')


if __name__=='__main__':
    unittest.main()
