"""Cross-fitted, cross-study and HT29 joint perturbation predictions."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata
from joint_sl_models import context, additive, train_one, MODELS

ROOT=Path(__file__).resolve().parents[1]
REF='data/reference/joint'
OUT='results/joint'
CHECK='scaled_sum'
OFFSET='affine_sum'


def array(x):
    return x.detach().numpy().astype('float64')


def index_pairs(names,keys):
    mapping={g:i for i,g in enumerate(names)}
    return torch.tensor([[mapping[g] for g in key.split('|')] for key in keys],dtype=torch.long)


def dataset(root,name,prior,cfg):
    frame=pd.read_csv(root/REF/(name+'.csv')).set_index('condition',verify_integrity=True)
    if frame.cells.min()<cfg['min_cells']:
        raise ValueError('Condition below preprocessing minimum')
    values=frame.drop(columns='cells')
    single=sorted(k for k in frame.index if k!='control' and '|' not in k)
    keys=sorted(k for k in frame.index if '|' in k)
    delta=values-values.loc['control']
    ctx=context(single,delta.loc[single].to_numpy(),prior,cfg)
    return dict(ctx=ctx,names=single,keys=keys,pairs=index_pairs(single,keys),
                truth=delta.loc[keys].to_numpy(),genes=list(values.columns),
                n_cells=int(frame.cells.sum()),n_controls=int(frame.at['control','cells']))


def ht29(root,panel,prior,cfg):
    frame=pd.read_csv(root/'results/response/pair_proxies.csv')
    kd=pd.read_csv(root/'data/reference/response/ht29_kd.csv',index_col='gene').drop(columns='entrez_id')
    names=sorted(kd.columns)
    covered=frame.metabolic_gene.isin(names)&frame.chromatin_gene.isin(names)
    keys=frame.loc[covered,'pair_key'].tolist()
    ctx=context(names,kd.loc[panel,names].to_numpy().T,prior,cfg)
    return dict(ctx=ctx,names=names,keys=keys,pairs=index_pairs(names,keys),frame=frame,genes=panel)


def split(keys,cfg):
    if len(keys)!=len(set(keys)) or any(k!='|'.join(sorted(k.split('|'))) or
                                         len(set(k.split('|')))!=2 for k in keys):
        raise ValueError('Unique canonical unordered pairs required')
    groups=np.array_split(np.random.default_rng(cfg['split_seed']).permutation(len(keys)),cfg['folds'])
    for i,test in enumerate(groups):
        valid=groups[(i+1)%len(groups)]
        train=np.setdiff1d(np.arange(len(keys)),np.r_[test,valid])
        if min(map(len,[test,valid,train]))==0:
            raise ValueError('Empty partition')
        yield train,valid,test


def pearson(x,y):
    a=x-x.mean(axis=1,keepdims=True)
    b=y-y.mean(axis=1,keepdims=True)
    denom=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)
    return np.divide((a*b).sum(1),denom,out=np.full(len(a),np.nan),where=denom>1e-12)


def bootstrap_ci(d, cfg):
    draws=np.random.default_rng(cfg['split_seed']).integers(0,len(d),(cfg['bootstrap'],len(d)))
    return np.quantile(np.asarray(d)[draws].mean(axis=1),[.025,.975])


def metrics(source,study,ds,preds,folds,cfg):
    y=ds['truth']
    base=preds['additive']
    rmses={m:np.sqrt(np.mean((p-y)**2,axis=1)) for m,p in preds.items()}
    details=[]
    summary=[]
    for m,p in preds.items():
        error=rmses[m]
        corr=pearson(p,y)
        residual=pearson(p-base,y-base)
        gain=rmses['additive']-error
        vs_scaled=rmses[CHECK]-error
        vs_affine=rmses[OFFSET]-error
        alo,ahi=bootstrap_ci(vs_affine,cfg)
        low,high=bootstrap_ci(gain,cfg)
        xlo,xhi=bootstrap_ci(vs_scaled,cfg)
        protocol='held_pair' if source==study else 'other_study'
        tag=dict(protocol=protocol,source=source,study=study,model=m)
        details.append(pd.DataFrame(dict(**tag,pair_key=ds['keys'],fold=folds,rmse=error,
                                         pearson=corr,residual_pearson=residual,gain=gain,
                                         gain_vs_scaled=vs_scaled,gain_vs_affine=vs_affine)))
        summary.append(dict(**tag,pairs=len(y),rmse=error.mean(),pearson=np.nanmean(corr),
                            residual_pearson=np.nanmean(residual) if np.isfinite(residual).any() else None,
                            improvement_pct=100*gain.mean()/rmses['additive'].mean(),
                            wins=int((gain>0).sum()),gain=gain.mean(),ci_low=low,ci_high=high,
                            gain_vs_scaled=vs_scaled.mean(),scaled_ci_low=xlo,scaled_ci_high=xhi,
                            gain_vs_affine=vs_affine.mean(),affine_ci_low=alo,affine_ci_high=ahi))
    return pd.concat(details),summary


def base_prediction(ds):
    return array(additive(ds['ctx'],ds['pairs']))*ds['ctx']['scale']


def fit_source(name,data,target,cfg):
    ds=data[name]
    ctx,pairs=ds['ctx'],ds['pairs']
    out={m:np.full_like(ds['truth'],np.nan) for m in (*MODELS,CHECK,OFFSET)}
    out['additive']=base_prediction(ds)
    external={k:v for k,v in data.items() if k!=name}
    external['ht29']=target
    transfer={k:{m:[] for m in (*MODELS[1:],CHECK,OFFSET)} for k in external}
    folds=np.full(len(pairs),-1)
    records,partitions,weights=[],[],{}
    max_error=0.
    for fold,(train,val,test) in enumerate(split(ds['keys'],cfg)):
        folds[test]=fold
        for role,ids in [('train',train),('validation',val),('test',test)]:
            partitions.extend(dict(study=name,fold=fold,pair_key=ds['keys'][j],role=role) for j in ids)
        x=out['additive'][train]
        scale=float((x*ds['truth'][train]).sum()/max((x*x).sum(),1e-12))
        out[CHECK][test]=scale*out['additive'][test]
        # Remove a global gain and readout-specific offset predictable without pair interactions.
        xc=x-x.mean(0)
        yc=ds['truth'][train]-ds['truth'][train].mean(0)
        slope=float((xc*yc).sum()/max((xc*xc).sum(),1e-12))
        shift=ds['truth'][train].mean(0)-slope*x.mean(0)
        out[OFFSET][test]=slope*out['additive'][test]+shift
        for k,d in external.items():
            transfer[k][CHECK].append(base_prediction(d)*scale)
            transfer[k][OFFSET].append(slope*base_prediction(d)+shift*d['ctx']['scale']/ctx['scale'])
        # Remove the held-out rows entirely before entering the trainer.
        seen=np.r_[train,val]
        yy=torch.tensor(ds['truth'][seen]/ctx['scale'],dtype=torch.float32)
        for m in MODELS[1:]:
            ensemble=[]
            for seed in cfg['seeds']:
                mdl,epoch,err=train_one(m,ctx,pairs[seen],yy,np.arange(len(train)),
                                        np.arange(len(train),len(seen)),cfg,seed)
                records.append(dict(study=name,fold=fold,model=m,seed=seed,epoch=epoch,
                                    val_rmse=err,train_scale=scale))
                weights[f'{name}.{fold}.{m}.{seed}']=mdl.state_dict()
                with torch.no_grad():
                    pred=mdl(ctx,pairs[test])
                    max_error=max(max_error,(pred-mdl(ctx,pairs[test].flip(1))).abs().max().item())
                    ensemble.append(array(pred)*ctx['scale'])
                    for k,d in external.items():
                        v=mdl(d['ctx'],d['pairs'])
                        transfer[k][m].append(array(v)*d['ctx']['scale'])
            out[m][test]=np.mean(ensemble,axis=0)
    if any(not np.isfinite(x).all() for x in out.values()):
        raise ValueError('Incomplete cross-fitted predictions')
    predictions={name:out}
    for k,d in external.items():
        predictions[k]={'additive':base_prediction(d)}
        predictions[k].update({m:np.mean(ps,axis=0) for m,ps in transfer[k].items()})
    return predictions,folds,records,partitions,weights,max_error


def inverse(profiles,ref):
    # Compare ranks only. Never mix standardized L1000 values with resistant-cell log fold changes.
    a=rankdata(profiles,axis=1)
    return np.column_stack([-pearson(a,np.broadcast_to(rankdata(r),a.shape)) for r in ref.T])


def screen(root,ds,all_predictions,cfg):
    frame=ds['frame']
    annotations=['delivery_rank','pair_key','metabolic_gene','chromatin_gene','in_top500','in_top30',
                 'marker_rank','SERPINE1_n','ERCC1_n','oxa_status','hct8_both_contexts','joint_priority']
    tab=frame[annotations].rename(columns={'joint_priority':'single_evidence_priority'}).copy()
    tab['joint_covered']=tab.pair_key.isin(ds['keys'])
    ref=pd.read_csv(root/'data/reference/response/ht29_resistance.csv',index_col='gene').loc[
        ds['genes'],['gse76092','gse42387']].to_numpy()
    if not np.isfinite(ref).all():
        raise ValueError('Missing resistance references')
    single=inverse(array(ds['ctx']['x']),ref)
    better=single[ds['pairs'].numpy()].max(axis=1)
    valid=pd.DataFrame(index=ds['keys'])
    for i,s in enumerate(['76092','42387']):
        valid[f'best_single_{s}']=better[:,i]
    profiles={}
    for m in MODELS:
        by_source=[]
        for src,preds in all_predictions.items():
            key=m if m=='additive' else src+'_'+m
            profiles[key]=preds[m].astype(np.float32)
            score=inverse(profiles[key],ref)
            valid[key+'_76092']=score[:,0]
            valid[key+'_42387']=score[:,1]
            by_source.append(score)
            if m=='additive':
                break
        valid[m+'_min']=np.min(by_source,axis=(0,2))
        valid[m+'_gain_vs_single']=np.min(np.asarray(by_source)-better,axis=(0,2))
    valid['all_directions']=valid[[m+'_min' for m in MODELS]].min(axis=1)>0
    valid['all_stronger_than_single']=valid[[m+'_gain_vs_single' for m in MODELS]].min(axis=1)>0
    valid['direction_and_gain']=valid.all_directions & valid.all_stronger_than_single
    valid['all_at_threshold']=valid[[m+'_min' for m in MODELS]].min(axis=1)>=cfg['direction_threshold']
    tab=tab.join(valid,on='pair_key',validate='one_to_one')
    tab['drug_reversal']='unmeasured'
    return tab,profiles


def fingerprint(root):
    files=[root/'configs/joint.json',root/'scripts/benchmark_sl_joint.py',root/'scripts/joint_sl_models.py',
           root/'metagene/residual_models.py',root/'metagene/models.py',root/'results/response/pair_proxies.csv',
           root/'data/reference/response/ht29_kd.csv',root/'data/reference/response/ht29_resistance.csv',
           *(root/REF).glob('*')]
    return {str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}


def run(root):
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    cfg=json.loads((root/'configs/joint.json').read_text())
    src=json.loads((root/REF/'sources.json').read_text())
    for col in ['min_cells','min_control_detection']:
        if src[col]!=cfg[col]:
            raise ValueError('Rebuild fixed inputs for preprocessing changes')
    out=root/OUT
    out.mkdir(exist_ok=True,parents=True)
    priors=pd.read_csv(root/REF/'priors.csv')
    data={s:dataset(root,s,priors,cfg) for s in cfg['datasets']}
    panel=next(iter(data.values()))['genes']
    assert all(d['genes']==panel for d in data.values())
    ht=ht29(root,panel,priors,cfg)
    summaries,details,training,splits,weights,transferred=[],[],[],[],{},{}
    max_asymmetry=0.
    arrays={'genes':np.asarray(panel),'ht29_keys':np.asarray(ht['keys'])}
    for study in data:
        predictions,folds,runs,partitions,ws,asym=fit_source(study,data,ht,cfg)
        max_asymmetry=max(max_asymmetry,asym)
        weights.update(ws)
        training+=runs
        splits+=partitions
        transferred[study]=predictions.pop('ht29')
        for name,pred in predictions.items():
            ds=data[name]
            arrays[name+'_keys']=np.asarray(ds['keys'])
            for m,p in pred.items():
                arrays[study+'__'+name+'__'+m]=p.astype(np.float32)
            ids=folds if name==study else -1
            df,rows=metrics(study,name,ds,pred,ids,cfg)
            details.append(df)
            summaries+=rows
        print('Completed',study,len(runs),'graph fits',flush=True)
    table,htprofiles=screen(root,ht,transferred,cfg)
    for k,p in htprofiles.items():
        arrays['ht29__'+k]=p
    np.savez_compressed(out/'profiles.npz',**arrays)
    torch.save(weights,out/'models.pt')
    table.to_csv(out/'ht29_pairs.csv',index=False)
    markers=table.dropna(subset=['marker_rank']).sort_values('marker_rank')
    markers.to_csv(out/'marker_review.csv',index=False)
    pd.concat(details).to_csv(out/'pair_metrics.csv',index=False)
    pd.DataFrame(summaries).to_csv(out/'metrics.csv',index=False)
    pd.DataFrame(splits).to_csv(out/'splits.csv',index=False)
    pd.DataFrame(training).to_csv(out/'training.csv',index=False)
    def counts(f):
        return dict(total=len(f),covered=int(f.joint_covered.sum()),
                    **{col:int(f[col].eq(True).sum()) for col in ('all_directions','all_stronger_than_single','all_at_threshold')},
                    direction_and_gain=int((f.all_directions.eq(True)&f.all_stronger_than_single.eq(True)).sum()),
                    with_oxa=int((f.all_at_threshold.eq(True)&f.oxa_status.eq('both_depleted')).sum()))
    summary=dict(config=cfg,version=json.loads((root/'configs/experiment_sl.json').read_text())['version'],
                 hashes=fingerprint(root),fits=len(weights),max_swap_error=max_asymmetry,panel_size=len(panel),
                 studies={s:dict(singles=len(d['names']),pairs=len(d['keys']),cells=d['n_cells'],
                                  controls=d['n_controls'],project_pairs=len(set(d['keys'])&set(table.pair_key)),
                                  overlap=sorted(set(d['names'])&set(ht['names']))) for s,d in data.items()},
                 ht29=counts(table),markers=counts(markers),top500=counts(table[table.in_top500]),
                 double_drug_labels=0,changes_synergy_rank=False)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary['ht29']),flush=True)

def audit_joint(root,check):
    out=root/OUT
    s=json.loads((out/'summary.json').read_text())
    cfg=json.loads((root/'configs/joint.json').read_text())
    check('joint_inputs_and_config',cfg==s['config'] and s['hashes']==fingerprint(root))
    split_table=pd.read_csv(out/'splits.csv')
    scores=pd.read_csv(out/'pair_metrics.csv')
    metrics_table=pd.read_csv(out/'metrics.csv')
    seen=pd.read_csv(out/'training.csv')
    panel=pd.read_csv(root/REF/'control_detection.csv',index_col=0)
    check('joint_panel_control_detection',panel.ge(cfg['min_control_detection']).all().all()
          and panel.index.is_unique and len(panel)==s['panel_size'])
    check('joint_order_symmetry',s['max_swap_error']<1e-6)
    sizes=len(cfg['datasets'])*len(cfg['seeds'])*cfg['folds']*(len(MODELS)-1)
    states=torch.load(out/'models.pt',map_location='cpu',weights_only=True)
    check('joint_checkpoint_count',len(seen)==len(states)==s['fits']==sizes and
          all(f'{r.study}.{r.fold}.{r.model}.{r.seed}' in states for r in seen.itertuples()))
    check('joint_checkpoint_selection',seen.epoch.between(1,cfg['epochs']).all() and np.isfinite(seen.val_rmse).all())
    ht=pd.read_csv(out/'ht29_pairs.csv')
    ref=pd.read_csv(root/'results/response/pair_proxies.csv')
    check('joint_preserve_all_candidates',ht.pair_key.equals(ref.pair_key) and ht.delivery_rank.equals(ref.delivery_rank))
    marker=ht.dropna(subset=['marker_rank']).sort_values('marker_rank')
    check('joint_preserve_marker_order',pd.read_csv(out/'marker_review.csv').pair_key.tolist()==marker.pair_key.tolist())
    check('joint_no_drug_label',ht.drug_reversal.eq('unmeasured').all() and s['double_drug_labels']==0)
    genes=set(ht.metabolic_gene)|set(ht.chromatin_gene)|{'SERPINE1','ERCC1'}
    kd=pd.read_csv(root/'data/reference/response/ht29_kd.csv',index_col='gene').drop(columns='entrez_id')
    cover=ht.metabolic_gene.isin(kd)&ht.chromatin_gene.isin(kd)
    fields=[m+'_min' for m in MODELS]
    check('joint_missing_arm_not_imputed',cover.equals(ht.joint_covered) and ht.loc[~cover,fields].isna().all().all()
          and np.isfinite(ht.loc[cover,fields]).all().all())
    with np.load(out/'profiles.npz',allow_pickle=False) as profiles:
        check('joint_panel_alignment',profiles['genes'].tolist()==list(panel.index)
              and profiles['ht29_keys'].tolist()==ht.loc[cover,'pair_key'].tolist())
        direct=kd.loc[panel.index,ht.loc[cover,'metabolic_gene']].to_numpy().T+kd.loc[
            panel.index,ht.loc[cover,'chromatin_gene']].to_numpy().T
        check('joint_ht29_sum',np.allclose(direct,profiles['ht29__additive'],atol=1e-6))
        res=pd.read_csv(root/'data/reference/response/ht29_resistance.csv',index_col='gene').loc[
            panel.index,['gse76092','gse42387']].to_numpy()
        good=True
        for k in profiles.files:
            if not k.startswith('ht29__'):
                continue
            score=inverse(profiles[k],res)
            good &= np.allclose(score,ht.loc[cover,[k[6:]+'_76092',k[6:]+'_42387']],atol=1e-8)
        check('joint_recompute_ht29_directions',good)
        for study in cfg['datasets']:
            raw=pd.read_csv(root/REF/(study+'.csv'),index_col='condition')
            keys=profiles[study+'_keys'].tolist()
            genes.update(k for k in raw.index if '|' not in k)
            check(study+'_real_doubles',len(keys)==len(set(keys))==s['studies'][study]['pairs']
                  and all('|' in k and k in raw.index and set(k.split('|'))<=set(raw.index) for k in keys))
            split_rows=split_table[split_table.study==study]
            exp={(i,keys[j],role) for i,(train,val,test) in enumerate(split(keys,cfg))
                 for role,idx in [('train',train),('validation',val),('test',test)] for j in idx}
            actual=set(zip(split_rows.fold,split_rows.pair_key,split_rows.role))
            check(study+'_disjoint_splits',len(split_rows)==len(actual)==len(exp) and actual==exp and
                  sorted(split_rows[split_rows.role=='test'].pair_key)==keys)
            truth=raw.loc[keys,panel.index].to_numpy()-raw.loc['control',panel.index].to_numpy()
            valid=True
            for source in cfg['datasets']:
                for model in (*MODELS,CHECK,OFFSET):
                    sub=scores[(scores.study==study)&(scores.source==source)&(scores.model==model)]
                    pred=profiles[source+'__'+study+'__'+model]
                    er=np.sqrt(np.mean((pred-truth)**2,axis=1))
                    valid &= sub.pair_key.tolist()==keys and np.allclose(er,sub.rmse,atol=1e-6)
                    st=metrics_table[(metrics_table.study==study)&(metrics_table.source==source)&(metrics_table.model==model)]
                    valid &= len(st)==1 and np.isclose(er.mean(),st.rmse.iloc[0],atol=1e-6)
            check(study+'_recompute_all_errors',valid)
    check('joint_no_direct_target_readouts',not genes.intersection(panel.index))


if __name__=='__main__':
    run(ROOT)
