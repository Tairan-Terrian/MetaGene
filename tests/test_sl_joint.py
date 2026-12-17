"""Small synthetic cases covering sign, held-out pairs, symmetry and transfer scaling."""
from pathlib import Path
import sys
import unittest
import numpy as np
import pandas as pd
import torch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from joint_sl_models import JointExpression, graph, context, additive, train_one
from benchmark_sl_joint import inverse, split, pearson, bootstrap_ci

CFG=dict(folds=5,split_seed=13,neighbors=2,readout_neighbors=2,hidden=6,
         dropout=0.05,weight_decay=.001,lr=.01,epochs=4,patience=2,bootstrap=100)


class JointTest(unittest.TestCase):
    def setUp(self):
        torch.set_num_threads(1)
        self.x=np.random.default_rng(17).normal(size=(4,12))
        self.prior=pd.DataFrame([['go','A','C',.8],['bioplex','A','D',1.]],
                                columns=['relation','a','b','similarity'])
        self.ctx=context(list('ABCD'),self.x,self.prior,CFG)
        self.pairs=torch.tensor([[0,1],[0,2],[1,2],[2,3]])

    def test_heldout_pairs(self):
        keys=['A|B','A|C','B|C','C|D','D|E','E|F']
        held=[]
        for tr,va,te in split(keys,CFG):
            self.assertEqual(len(set(np.r_[tr,va,te])),len(keys))
            self.assertFalse(set(tr)&set(va) or set(te)&set(np.r_[tr,va]))
            held.extend(te)
        self.assertEqual(sorted(held),list(range(len(keys))))
        for bad in ['A|B','B|A','C|C']:
            with self.assertRaises(ValueError):
                list(split(keys+[bad],CFG))

    def test_sign_and_constant(self):
        x=np.arange(6.)
        y=inverse(np.stack([x,-x]),np.stack([x,-x],1))
        np.testing.assert_allclose(y,[[-1,1],[1,-1]])
        self.assertTrue(np.isnan(pearson(np.zeros((1,6)),x[None,:])[0]))
        np.testing.assert_allclose(bootstrap_ci(np.ones(10),CFG),1.)

    def test_no_double_labels_in_sum(self):
        ctx=self.ctx
        direct=additive(ctx,self.pairs).numpy()*ctx['scale']
        np.testing.assert_allclose(direct,self.x[self.pairs[:,0]]+self.x[self.pairs[:,1]],atol=1e-6)
        doubled=context(list('ABCD'),self.x*2,self.prior,CFG)
        torch.testing.assert_close(doubled['x'],ctx['x'])
        self.assertAlmostEqual(doubled['scale'],ctx['scale']*2)

    def test_isolated_and_weighted(self):
        g=graph([[0,.5,0],[0,0,0],[0,0,0]],1)
        torch.testing.assert_close(g,g.T)
        self.assertEqual(g[2,2],1.)
        self.assertGreater(g[0,1],0.)

    def test_symmetric_transfer_after_learning(self):
        for name in ['gears_like','metagene']:
            y=.5*additive(self.ctx,self.pairs)
            model,epoch,loss=train_one(name,self.ctx,self.pairs,y,[0,1,2],[3],CFG,101)
            self.assertTrue(np.isfinite(loss))
            self.assertGreater(epoch,0)
            p=model(self.ctx,self.pairs)
            torch.testing.assert_close(p,model(self.ctx,self.pairs.flip(1)))
            other=context(['A','B','C'],self.x[:3],self.prior,CFG)
            self.assertEqual(model(other,self.pairs[:2]).shape,(2,12))
            new=JointExpression(name,12,CFG)
            new.load_state_dict(model.state_dict())
            torch.testing.assert_close(new.eval()(self.ctx,self.pairs),p)


if __name__=='__main__':
    unittest.main()
