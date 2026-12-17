"""Small standalone checks for marker eligibility, missingness and ranking."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from screen_sl_markers import association, adjust, annotate, PAIR_COLUMNS

CONFIG = json.loads((ROOT / 'configs/resistance_markers.json').read_text())


class MarkerTests(unittest.TestCase):
    def test_incomplete_or_constant(self):
        x = pd.Series(range(20))
        for y in [pd.Series([0] * 20), x.where(x > 0)]:
            n, rho, p, _ = association(x, y, CONFIG)
            self.assertEqual(n, y.count())
            self.assertTrue(np.isnan(rho) and np.isnan(p))

    def test_permutations_and_direction(self):
        x = pd.Series(np.arange(24) // 2)
        cfg = dict(CONFIG, permutations=999)
        n, rho, p, _ = association(x, -x, cfg)
        self.assertAlmostEqual(rho, -1)
        self.assertEqual(p, .001)
        self.assertEqual(association(-x, x, cfg)[2], p)

    def test_bh_with_missing_and_boundary(self):
        e = adjust(pd.DataFrame(dict(p=[.01, .05, np.nan, .002], rho=[-.33,.9,np.nan,.29])), CONFIG)
        np.testing.assert_allclose(e.q, [.015, .05, np.nan, .006])
        self.assertEqual(e.protein_pass.tolist(), [True,False,False,False])

    def test_priority_and_exclusion(self):
        pairs = [('X','Y'),('A','Y'),('A','B'),('C','Y'),('X','B'),('C','B'),('Z','Y'),('X','D')]
        core = pd.DataFrame([[i, m+'|'+c,m,c,0 if i==5 else -.5,.01,{3:1,4:2}.get(i,0),'',0]
                            for i,(m,c) in enumerate(pairs)],columns=PAIR_COLUMNS)
        rows = []
        for m, hit in [('SERPINE1','ABCD'),('ERCC1','X')]:
            for g in sorted(set(sum(pairs,()))):
                rows.append(dict(marker=m,gene=g,protein_pass=g in hit,rho=-.4,p=.001,q=.01,n=40,
                                 reactome_ids='pathway',bioplex=''))
        evidence = pd.DataFrame(rows)
        f = annotate(core,core.iloc[:-1],core.iloc[:2],evidence,CONFIG)
        self.assertEqual(f.sort_values('marker_rank').dropna(subset=['marker_rank']).pair_key.tolist(),
                         ['A|B','A|Y','X|Y'])
        self.assertEqual(f.loc[6,'protein_link'],'none_passing')
        self.assertEqual(f.loc[7,'protein_link'],'both')
        self.assertFalse(f.loc[7,'eligible'])
        self.assertTrue(f.delivery_rank.equals(core.delivery_rank))
        evidence['protein_pass'] = False
        self.assertFalse(annotate(core,core,core,evidence,CONFIG).eligible.any())


if __name__ == '__main__':
    unittest.main()
