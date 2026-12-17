"""Protein annotations preserve candidate scores, missingness and order."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from annotate_sl_markers import association, adjust, annotate, write_annotated, read, FIELDS
from tempfile import TemporaryDirectory

CONFIG = json.loads((ROOT / 'configs/resistance_markers.json').read_text())


class MarkerTests(unittest.TestCase):
    def test_incomplete_or_constant(self):
        x = pd.Series(range(20))
        for y in [pd.Series([0] * 20), x.where(x > 0)]:
            n, rho, p = association(x, y, CONFIG)
            self.assertEqual(n, y.count())
            self.assertTrue(np.isnan(rho) and np.isnan(p))

    def test_permutations_and_direction(self):
        x = pd.Series(np.arange(24) // 2)
        cfg = dict(CONFIG, permutations=999)
        n, rho, p = association(x, -x, cfg)
        self.assertAlmostEqual(rho, -1)
        self.assertEqual(p, .001)
        self.assertEqual(association(-x, x, cfg)[2], p)

    def test_bh_with_missing_and_boundary(self):
        e = adjust(pd.DataFrame(dict(p=[.01, .05, np.nan, .002], rho=[-.33,.9,np.nan,.29])), CONFIG)
        np.testing.assert_allclose(e.q, [.015, .05, np.nan, .006])
        self.assertEqual(e.protein_pass.tolist(), [True,False,False,False])

    def test_hit_on_either_side(self):
        tests = {'PAI-1':{'a':'inverse', 'b':'below_cutoff'},
                 'ERCC1':{'a':'not_evaluable', 'b':'positive'}}
        for genes in [('a','b'), ('b','a')]:
            name, detail = annotate(genes, tests)
            self.assertEqual(name, 'PAI-1 / ERCC1')
            self.assertIn('a 与 PAI-1 负相关',detail)
            self.assertIn('b 与 ERCC1 正相关',detail)
            self.assertIn('不可评估',detail)

    def test_missingness(self):
        for status, expected in [('not_evaluable','不可评估'), ('below_cutoff','未达标（部分缺测）')]:
            self.assertEqual(annotate(('a','b'),{'PAI-1':{'a':'not_evaluable','b':status}})[0],expected)
        self.assertEqual(annotate(('a','b'),{'ERCC1':{'a':'below_cutoff','b':'below_cutoff'}})[0],'未达标')

    def test_idempotent_and_unchanged_scores(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'pairs.csv'
            path.write_text('pair_key,chromatin_gene,score\nb,X,0.1200\na,Y,7.123456789012345678\n')
            before = read(path)
            labels = {'a': ('PAI-1','related'), 'b': ('未达标','none')}
            write_annotated(path, labels)
            first = path.read_bytes()
            write_annotated(path, labels)
            self.assertEqual(first, path.read_bytes())
            self.assertEqual([{k:v for k,v in r.items() if k not in FIELDS} for r in read(path)],before)


if __name__ == '__main__':
    unittest.main()
