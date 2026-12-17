"""Protein annotations preserve candidate scores, missingness and order."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from annotate_sl_markers import association, adjust, annotate, write_annotated, read, FIELDS, marker_links, select_representatives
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

    def test_both_markers_one_cell_and_target_deduplication(self):
        tests = {'PAI-1':{'a':'negative_correlation', 'b':'negative_correlation'},
                 'ERCC1':{'a':'limited_data', 'b':'positive_correlation'}}
        for genes in [('a','b'), ('b','a')]:
            self.assertEqual(annotate(genes, tests), 'PAI-1 / ERCC1')
        self.assertEqual(annotate(('a','b'),{'PAI-1':tests['PAI-1']}),'PAI-1')

    def test_missing_and_measured_do_not_add_a_marker(self):
        for status in ['limited_data','estimated']:
            self.assertEqual(annotate(('a','b'),{'PAI-1':{'a':'limited_data','b':status}}),'—')

    def pool(self):
        rows = [dict(top30_rank=str(i), top500_rank=str(i+2), metabolic_gene=a, chromatin_gene=b,
                     pair_key=a+'|'+b, protein_marker='PAI-1', single_effect_tier='0', pred_dlfc='-0.6')
                for i,(a,b) in enumerate([('A','B'),('C','B'),('D','B'),('E','F'),('G','F')],1)]
        return rows, [dict(gene=g,status='negative_correlation') for g in ('B','F')]

    def test_coverage_then_rank(self):
        rows, genes = self.pool()
        reps = select_representatives(rows[::-1],genes)
        self.assertEqual([r['top30_rank'] for r in reps],['1','2','4'])
        self.assertEqual([r['representative_rank'] for r in reps],['1','2','3'])

    def test_maximize_distinct_genes_after_target_coverage(self):
        rows, genes = self.pool()
        rows[4].update(metabolic_gene='G', chromatin_gene='H', pair_key='G|H')
        genes.append(dict(gene='H', status='positive_correlation'))
        self.assertEqual([r['top30_rank'] for r in select_representatives(rows, genes)],['1','4','5'])
        rows[0].update(metabolic_gene='E', pair_key='E|B')
        self.assertEqual([r['top30_rank'] for r in select_representatives(rows, genes)],['2','4','5'])

    def test_no_unmarked_or_missing_fallback(self):
        rows, genes = self.pool()
        rows[0]['protein_marker'] = '—'
        rows[1]['single_effect_tier'] = '1'
        rows[2]['pred_dlfc'] = '0'
        rows[3]['single_effect_tier'] = '2'
        self.assertEqual([r['top30_rank'] for r in select_representatives(rows, genes)], ['5'])
        self.assertEqual(select_representatives(rows[:4],genes), [])

    def test_one_row_in_summary_and_priority_independence(self):
        rows, genes = self.pool()
        rows[0]['protein_marker'] = 'PAI-1 / ERCC1'
        rows[4]['protein_marker'] = '—'
        reps = select_representatives(rows, genes)
        links = list(marker_links(rows, reps))
        self.assertEqual(len(links),4)
        self.assertEqual(links[0]['protein_marker'],'PAI-1 / ERCC1')
        self.assertEqual([r['representative_rank'] for r in links],['1','2','','3'])

    def test_idempotent_and_unchanged_scores(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'pairs.csv'
            path.write_text('pair_key,chromatin_gene,score,marker_evidence\nb,X,0.1200,note\na,Y,7.123456789012345678,note\n')
            before = read(path)
            for row in before:
                row.pop('marker_evidence')
            labels = {'a': 'PAI-1 / ERCC1', 'b': '—'}
            write_annotated(path, labels)
            self.assertEqual(read(path)[1]['protein_marker'],'PAI-1 / ERCC1')
            self.assertNotIn('marker_evidence',read(path)[0])
            first = path.read_bytes()
            write_annotated(path, labels)
            self.assertEqual(first, path.read_bytes())
            self.assertEqual([{k:v for k,v in r.items() if k not in FIELDS} for r in read(path)],before)


if __name__ == '__main__':
    unittest.main()
