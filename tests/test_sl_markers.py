"""Protein annotations preserve candidate scores, missingness and order."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from annotate_sl_markers import association, adjust, annotate, write_annotated, read, FIELDS, marker_links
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
        self.assertEqual(e.status.tolist(), ['negative_correlation', 'estimated', 'limited_data', 'estimated'])

    def test_hit_on_either_side(self):
        tests = {'PAI-1':{'a':'negative_correlation', 'b':'estimated'},
                 'ERCC1':{'a':'limited_data', 'b':'positive_correlation'}}
        for genes in [('a','b'), ('b','a')]:
            name, detail = annotate(genes, tests)
            self.assertEqual(name, 'PAI-1 / ERCC1')
            self.assertIn('a 与 PAI-1 负相关',detail)
            self.assertIn('b 与 ERCC1 正相关',detail)
            self.assertIn('蛋白数据有限（a–ERCC1）',detail)

    def test_missingness(self):
        for status in ['limited_data','estimated']:
            name, detail = annotate(('a','b'),{'PAI-1':{'a':'limited_data','b':status}})
            self.assertEqual(name, '—')
            self.assertIn('a–PAI-1',detail)
        self.assertEqual(annotate(('a','b'),{'ERCC1':{'a':'estimated','b':'estimated'}}),('—','—'))

    def test_shared_link_is_reused_only_for_matching_pairs(self):
        pairs = [dict(top30_rank=str(i), top500_rank=str(i+2), metabolic_gene=a, chromatin_gene=b)
                 for i,(a,b) in enumerate([('A','B'),('C','D'),('E','B')],1)]
        hit = dict(protein='PAI-1', marker='SERPINE1', gene='B', status='negative_correlation',
                   n='70', rho='-0.4', q='0.016')
        links = list(marker_links(pairs,[hit,dict(hit,gene='C',status='estimated')]))
        self.assertEqual([r['top30_rank'] for r in links],['1','3'])
        self.assertTrue(all(r['associated_target']=='B' and r['direction']=='负相关' for r in links))

    def test_idempotent_and_unchanged_scores(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'pairs.csv'
            path.write_text('pair_key,chromatin_gene,score\nb,X,0.1200\na,Y,7.123456789012345678\n')
            before = read(path)
            labels = {'a': ('PAI-1','related'), 'b': ('—','—')}
            write_annotated(path, labels)
            first = path.read_bytes()
            write_annotated(path, labels)
            self.assertEqual(first, path.read_bytes())
            self.assertEqual([{k:v for k,v in r.items() if k not in FIELDS} for r in read(path)],before)


if __name__ == '__main__':
    unittest.main()
