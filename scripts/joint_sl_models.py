"""Symmetric, transferable joint-expression models. No pair labels in the graph inputs."""
import sys
from pathlib import Path
import copy
import numpy as np
import torch
from torch import nn

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from metagene.models import invariant_pair
from metagene.residual_models import GatedGeneEncoder, ResidualModelConfig

MODELS = ('additive','gears_like','metagene')


def graph(values, k):
    """Symmetrized positive top-k neighbors with self loops and D^-1/2 A D^-1/2."""
    a=np.asarray(values,dtype=np.float64).copy()
    np.fill_diagonal(a,0)
    a[~np.isfinite(a) | (a<0)] = 0
    keep=np.argsort(-a,axis=1,kind='stable')[:,:k]
    b=np.zeros_like(a)
    i=np.arange(len(a))[:,None]
    b[i,keep]=a[i,keep]
    b=np.maximum(b,b.T)
    np.fill_diagonal(b,1.)
    z=b.sum(1)**-.5
    return torch.tensor(z[:,None]*b*z[None,:],dtype=torch.float32)


def context(names, singles, priors, cfg):
    """Build a new context for each study from its known single perturbations only."""
    if len(names)!=len(set(names)) or not np.isfinite(singles).all():
        raise ValueError('Singular target names or nonfinite profiles')
    scale=float(np.sqrt(np.mean(singles.astype(float)**2)))
    if scale<1e-10:
        raise ValueError('No single-perturbation signal')
    x=torch.tensor(singles/scale,dtype=torch.float32)
    m={g:i for i,g in enumerate(names)}
    adj={}
    sub=priors[priors.a.isin(names)&priors.b.isin(names)]
    for source in ['go','reactome','bioplex']:
        w=np.zeros((len(m),len(m)))
        for r in sub[sub.relation==source].itertuples():
            i,j=m[r.a],m[r.b]
            w[i,j]=w[j,i]=r.similarity
        adj[source]=graph(w,cfg['neighbors'])
    with np.errstate(divide='ignore',invalid='ignore'):
        readout=graph(np.corrcoef(singles.T),cfg['readout_neighbors'])
        adj['response']=graph(np.corrcoef(singles),cfg['neighbors'])
    return dict(x=x,graphs=adj,smooth=x@readout,scale=scale)


def additive(ctx, pairs):
    return ctx['x'][pairs[:,0]]+ctx['x'][pairs[:,1]]


class JointExpression(nn.Module):
    """Predict a residual on top of the sum. Both genes share an encoder and decoder."""
    def __init__(self, variant, n_genes, cfg):
        super().__init__()
        if variant not in MODELS[1:]:
            raise ValueError(variant)
        self.variant=variant
        h=cfg['hidden']
        if variant=='gears_like':
            self.self_proj=nn.Linear(n_genes,h)
            self.go_proj=nn.Linear(h,h,bias=False)
            self.fuse=nn.Sequential(nn.Linear(h,h),nn.GELU(),nn.Dropout(cfg['dropout']))
            local=2
        else:
            spec=ResidualModelConfig(hidden_dim=h,dropout=cfg['dropout'],
                                    graph_names=('go','reactome','bioplex','response'))
            self.encoder=GatedGeneEncoder(n_genes,spec)
            self.fuse=nn.Sequential(nn.Linear(3*h,h),nn.GELU(),nn.Dropout(cfg['dropout']))
            local=6
        self.decoder=nn.Linear(h,n_genes)
        self.local=nn.Sequential(nn.Linear(local,8),nn.GELU(),nn.Linear(8,1))
        for layer in (self.decoder,self.local[-1]):
            nn.init.zeros_(layer.weight)
            nn.init.zeros_(layer.bias)

    def forward(self,ctx,pairs):
        a,b=pairs.T
        x,adj=ctx['x'],ctx['graphs']
        single=torch.stack([x,ctx['smooth']],dim=-1)
        if self.variant=='gears_like':
            z=torch.nn.functional.gelu(self.self_proj(x))
            z=z+torch.nn.functional.gelu(self.go_proj(adj['go']@z))
            joint=z[a]+z[b]
            local=single[a]+single[b]
        else:
            z=self.encoder(x,adj)
            joint=invariant_pair(z[a],z[b])
            local=invariant_pair(single[a],single[b])
        return additive(ctx,pairs)+self.decoder(self.fuse(joint))+self.local(local).squeeze(-1)


def train_one(variant,ctx,pairs,y,train,val,cfg,seed):
    """Train and select by validation RMSE. Test responses are never passed to this routine."""
    torch.manual_seed(int(seed))
    model=JointExpression(variant,ctx['x'].shape[1],cfg)
    opt=torch.optim.AdamW(model.parameters(),lr=cfg['lr'],weight_decay=cfg['weight_decay'])
    best,step,state=float('inf'),0,None
    for epoch in range(1,cfg['epochs']+1):
        model.train()
        opt.zero_grad(set_to_none=True)
        loss=(model(ctx,pairs[train])-y[train]).square().mean()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(),5.)
        opt.step()
        model.eval()
        with torch.no_grad():
            err=(model(ctx,pairs[val])-y[val]).square().mean().sqrt().item()
        if err<best:
            best,step,state=err,epoch,copy.deepcopy(model.state_dict())
        elif epoch-step>=cfg['patience']:
            break
    if state is None:
        raise ValueError('Nonfinite validation loss')
    model.load_state_dict(state)
    return model,step,best*ctx['scale']
