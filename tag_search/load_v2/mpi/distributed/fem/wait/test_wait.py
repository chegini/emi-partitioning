# SPDX-License-Identifier: Apache-2.0
"""Recheck the frozen study without launching a solver."""
import unittest
from report import HERE, CASES, MODES, PAIRS, audit, read, validate, median, diff


class ArchiveTest(unittest.TestCase):
    def test_counts_and_derived_values(self):
        folder=HERE/'results'
        runs=read(folder/'runs.csv')
        changes=read(folder/'comparison.csv')
        self.assertEqual(len(runs),72)
        self.assertEqual(len(read(folder/'ranks.csv')),720)
        for mesh in CASES:
            _, hashes=audit(folder,mesh)
            for mode in MODES:
                blocks=[]
                for t in range(1,4 if mesh in CASES[:3] else 2):
                    group=[r for r in runs if (r['mesh'],r['case'],int(r['repeat']))==(mesh,mode,t)]
                    validate(group,mesh,mode,t)
                    for r in group:
                        self.assertEqual(r['part_sha256'],hashes[r['version']])
                    blocks.append({r['version']:float(r['mean_wait_s']) for r in group})
                for v,b in PAIRS:
                    row,=[r for r in changes if (r['mesh'],r['case'],r['version'],r['base'])==(mesh,mode,v,b)]
                    self.assertAlmostEqual(float(row['mean_wait_s']), median(diff(x[b],x[v]) for x in blocks))

    def test_reject_incomplete_or_wrong_order(self):
        triplet=read(HERE/'results/runs.csv')[:3]
        for rows in (triplet[:2],triplet[::-1]):
            with self.assertRaises(ValueError):
                validate(rows,'rizzo','p1',1)


if __name__=='__main__':
    unittest.main()
