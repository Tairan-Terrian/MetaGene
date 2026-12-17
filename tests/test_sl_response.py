"""Tests of coverage, sign, specificity and arm symmetry for response proxies."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from screen_sl_response import correlations, pairs_with_proxies

CFG = dict(json.loads((ROOT/'configs/response.json').read_text()), min_landmarks=3)


class ResponseTests(unittest.TestCase):
    def test_target_and_marker_exclusion_and_replication(self):
        names = ['A','SERPINE1','ERCC1','X','Y','Z']
        kd = pd.DataFrame({'entrez_id':range(6), 'A':[100,100,100,3,2,1],
                           'B':[100,100,100,1,1,1]}, index=names)
        expr = pd.DataFrame({'gse76092':range(6),'gse42387':range(6),'gse76092_q':.1}, index=names)
        inv, landmarks = correlations(expr, kd, ['A','B','C'], CFG)
        self.assertEqual(list(landmarks.index), ['X','Y','Z'])
        self.assertAlmostEqual(inv.loc['A','inverse_min'], 1.0)
        self.assertTrue(inv.loc[['B','C'],'inverse_min'].isna().all())
        expr['gse42387'] *= -1
        inv,_ = correlations(expr,kd,['A','B','C'],CFG)
        self.assertAlmostEqual(inv.loc['A','inverse_min'], -1.0)
        with self.assertRaises(ValueError):
            correlations(expr, kd, ['A','B','C'], dict(CFG,min_landmarks=4))

    def test_pair_evidence_requires_both_arms_without_addition(self):
        annot = pd.DataFrame(dict(metabolic_gene=['A','B','A','A','A'],
                                  chromatin_gene=['B','A','C','D','E'],
                                  pair_key=list('12345'), delivery_rank=range(1,6),
                                  single_effect_tier=0,in_top500=True,in_top30=False,
                                  marker_rank=1,SERPINE1_n=1,ERCC1_n=0))
        genes = pd.DataFrame(dict(inverse_min=[.1,.3,np.nan,.3,.3],inverse_status='supported',
                               screen_status=['depleted','depleted','incomplete','baseline_depleted','discordant'],
                               drug_min=[.5,1,np.nan,np.nan,-.6],hct8_vitro_cs=-1.,hct8_vivo_cs=-.7,
                               hct8_min=[.7,.7,np.nan,.7,.7]),index=list('ABCDE'))
        p = pairs_with_proxies(annot, genes, CFG)
        self.assertEqual(p.oxa_status.tolist(),['both_depleted','both_depleted','incomplete',
                                               'baseline_review','discordant'])
        self.assertEqual(p.joint_priority.tolist(),[True,True,False,False,False])
        for key, value in [('inverse_proxy',.1),('oxa_proxy',.5),('hct8_or_proxy',.7)]:
            self.assertAlmostEqual(p[key].iat[0],value)
            self.assertEqual(p[key].iat[0],p[key].iat[1])
            self.assertTrue(pd.isna(p[key].iat[2]))
        self.assertTrue(p.pair_outcome.eq('unmeasured').all())


if __name__ == '__main__':
    unittest.main()
