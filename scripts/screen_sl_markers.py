"""Post-fit resistance marker screen. No outcome labels or score recalibration."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr, rankdata

ROOT = Path(__file__).resolve().parents[1]
REF = 'data/reference/markers'
CFG = 'configs/resistance_markers.json'
PAIR_COLUMNS = ['delivery_rank','pair_key','metabolic_gene','chromatin_gene','pred_dlfc',
                'synergy_probability','single_effect_tier','single_effect_status',
                'target_resistance_association_count']


def fingerprint(root):
    inputs = [root / CFG, Path(__file__).resolve(), root / 'results/candidates/core_candidates.csv',
              root / 'results/candidates/top500.csv', root / 'results/candidates/top30.csv']
    manifest = json.loads((root / 'data/reference/input_manifest.json').read_text())
    inputs.extend(root / r['path'] for r in manifest['files'] if r['path'].startswith(REF + '/'))
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}


def load_matrix(ref, spec, ids):
    path = ref / spec['matrix']
    raw = pd.read_csv(path, sep='\t', index_col=0)
    if spec['index'] == 'ensembl_gene_id':
        mapping = ids.reset_index().set_index('ensembl_gene_id').gene
        raw.index = raw.index.str.split('.', regex=False).str[0].map(mapping)
        raw = raw[raw.index.notna()]
    elif spec['index'] != 'gene':
        raise ValueError('Unknown proteomics identifier type')
    if not raw.index.is_unique or not raw.columns.is_unique:
        raise ValueError(f'Ambiguous gene/sample identifiers in {path}')
    return raw.reindex(ids.index).T


def association(x, y, config):
    values = pd.concat([x, y], axis=1).dropna()
    n = len(values)
    if n < config["min_complete_samples"] or values.nunique().min() < 2:
        return n, np.nan, np.nan, np.nan
    rho, p = spearmanr(values.iloc[:, 0], values.iloc[:, 1], alternative='two-sided')
    # Condition on both sets of observed ranks, including ties. Centered
    # ranks are multiples of 0.5, so integer products count exact ties.
    a, b = [(2 * rankdata(v) - n - 1).astype(np.int32) for _, v in values.items()]
    observed = abs(a @ b)
    rng = np.random.default_rng(config['permutation_seed'])
    count = 0
    for start in range(0, config['permutations'], 4096):
        block = min(4096, config['permutations'] - start)
        permuted = rng.permuted(np.broadcast_to(a, (block, n)), axis=1)
        count += np.count_nonzero(np.abs(permuted @ b) >= observed)
    return n, rho, (count + 1) / (config['permutations'] + 1), p


def adjust(frame, config):
    tested = frame.p.notna()
    frame['q'] = np.nan
    if tested.any():
        frame.loc[tested, 'q'] = false_discovery_control(frame.loc[tested, 'p'], method='bh')
    frame['protein_pass'] = (frame.q.lt(config['max_bh_q_exclusive']) &
                             frame.rho.abs().ge(config['min_abs_spearman']))
    frame['status'] = np.select([~tested, frame.protein_pass & frame.rho.lt(0), frame.protein_pass],
                                ['not_evaluable', 'inverse', 'positive'], default='below_cutoff')
    return frame


def collect(root, config, genes):
    ref = root / REF
    ids = pd.read_csv(ref/'identifiers.csv', index_col='gene')
    markers = [config['primary'], config['secondary']]
    if set(markers) != {'SERPINE1','ERCC1'} or not set(genes + markers) <= set(ids.index):
        raise ValueError('Marker identities or candidate genes differ from the reference panel')
    expr = pd.read_csv(ref/'gse299428.csv', index_col='gene')
    pathways = pd.read_csv(ref/'reactome.csv')
    pathways = pathways[pathways.n_genes.between(2, config['max_pathway_size'])]
    network = pd.read_csv(ref/'bioplex.csv')
    rows, backgrounds = [], []
    for marker in markers:
        spec = config['markers'][marker]
        matrix = load_matrix(ref, spec, ids)
        if not matrix[marker].notna().any():
            raise ValueError(f'No protein data for {marker} in {spec["matrix"]}')
        shared = pathways[pathways.pathway_id.isin(pathways.loc[pathways.gene.eq(marker),'pathway_id'])]
        for cell in ['HCT116','SW480']:
            for state in ['MD','HD']:
                prefix = f'GSE299428_{cell}_{state}_vs_PAR_'
                fc, padj = [expr.loc[marker, prefix + c] for c in ['log2fc', 'padj']]
                backgrounds.append(dict(marker=marker, protein=spec['protein'], cell=cell, contrast=state+'_vs_PAR',
                    rna_log2fc=fc, padj=padj, up_pass=bool(fc >= config['rna_min_up_log2fc'] and
                    padj < config['rna_max_padj_exclusive']), study='GSE299428', marker_reference=spec['reference']))
        for gene in genes:
            n, rho, p, asym = association(matrix[gene], matrix[marker], config)
            sub = shared[shared.gene.eq(gene)]
            edges = network[network.marker.eq(marker) & network.partner_entrez.eq(ids.loc[gene,'entrez_id'])]
            rows.append(dict(marker=marker, protein=spec['protein'], gene=gene, n_total=len(matrix),
                n_marker=int(matrix[marker].count()), n_gene=int(matrix[gene].count()), n=n, rho=rho, p=p, p_asymptotic=asym,
                matrix=spec['matrix'], reactome_ids=' / '.join(sub.pathway_id),
                pathways=' / '.join(sub.pathway_name), bioplex=' / '.join(sorted(set(edges.cell))),
                caution_source=config['direction_cautions'].get(gene,'') if marker=='SERPINE1' else ''))
    evidence = adjust(pd.DataFrame(rows), config)
    valid = evidence.p.notna()
    if valid.any():
        evidence.loc[valid, 'q_asymptotic'] = false_discovery_control(evidence.loc[valid,'p_asymptotic'])
    else:
        evidence['q_asymptotic'] = np.nan
    return evidence, pd.DataFrame(backgrounds)


def annotate(core, top, short, evidence, config):
    frame = core[PAIR_COLUMNS].copy()
    frame['in_top500'] = frame.pair_key.isin(top.pair_key)
    frame['in_top30'] = frame.pair_key.isin(short.pair_key)
    primary, secondary = config['primary'], config['secondary']
    for marker in [primary, secondary]:
        look = evidence[evidence.marker.eq(marker)].set_index('gene')
        hits = set(look.index[look.protein_pass])
        def join_arms(pair, field):
            return ' / '.join(f'{g} ({look.loc[g,field]})' for g in pair if look.loc[g,field])
        genes = list(zip(frame.metabolic_gene, frame.chromatin_gene))
        frame[marker+'_arms'] = [' / '.join(g for g in pair if g in hits) for pair in genes]
        frame[marker+'_n'] = [sum(g in hits for g in pair) for pair in genes]
        frame[marker+'_evidence'] = [' / '.join(
            f'{g} (rho={look.loc[g,"rho"]:+.3f}, q={look.loc[g,"q"]:.3g}, n={look.loc[g,"n"]})'
            for g in pair if g in hits) for pair in genes]
        frame[marker+'_testable'] = [sum(pd.notna(look.loc[g,'p']) for g in pair) for pair in genes]
        for name in ['reactome_ids','bioplex']:
            frame[marker+'_'+name] = [join_arms(pair, name) for pair in genes]
    frame['direction_caution'] = [
        '其他细胞模型中抑制HDAC1或HDAC2后PAI-1可升高，组合方向待测'
        if set(pair) & config['direction_cautions'].keys() else '' for pair in genes]
    main = frame[primary+'_n'].gt(0)
    aux = frame[secondary+'_n'].gt(0)
    frame['protein_link'] = np.select([main & aux, main, aux],
                                     ['both',primary,secondary], default='none_passing')
    frame['eligible'] = (frame.in_top500 & frame.single_effect_tier.eq(0) & frame.pred_dlfc.lt(0) & (main | aux))
    frame['marker_rank'] = pd.Series(pd.NA, index=frame.index, dtype='Int64')
    order = frame[frame.eligible].sort_values([primary+'_n',secondary+'_n','delivery_rank'],
                                            ascending=[False,False,True]).index
    frame.loc[order,'marker_rank'] = np.arange(1,len(order)+1)
    frame['interpretation'] = '单臂蛋白关联筛查，干预后蛋白方向及奥沙利铂药敏均待测'
    return frame


def summarize(frame, evidence, config):
    result = {}
    for group, f in [('all',frame),('top500',frame[frame.in_top500]),('top30',frame[frame.in_top30]),
                     ('shortlist',frame[frame.eligible])]:
        result[group] = {'total':len(f), 'associated':int(f.protein_link.ne('none_passing').sum()),
                         'both':int(f.protein_link.eq('both').sum()),
                         'eligible':int(f.eligible.sum())}
        for marker in config['markers']:
            result[group][marker] = int(f[marker+'_n'].gt(0).sum())
    result['tested'] = int(evidence.p.notna().sum())
    result['linked_genes'] = {m: sorted(evidence.loc[evidence.marker.eq(m) & evidence.protein_pass,'gene'])
                              for m in config['markers']}
    return result


def main():
    config = json.loads((ROOT/CFG).read_text())
    cand = ROOT/'results/candidates'
    core, top, short = [pd.read_csv(cand / (name+'.csv')) for name in ['core_candidates','top500','top30']]
    genes = sorted(set(core.metabolic_gene) | set(core.chromatin_gene))
    evidence, bg = collect(ROOT, config, genes)
    frame = annotate(core, top, short, evidence, config)
    summary = summarize(frame, evidence, config)
    out = ROOT/'results/markers'
    out.mkdir(exist_ok=True)
    evidence.to_csv(out/'gene_marker_evidence.csv',index=False)
    bg.to_csv(out/'resistance_rna.csv',index=False)
    frame.to_csv(out/'pair_annotations.csv',index=False)
    frame[frame.eligible].sort_values('marker_rank').to_csv(out/'marker_shortlist.csv',index=False)
    frame[frame.in_top500 & ~frame.eligible & frame.protein_link.ne('none_passing')].to_csv(
        out/'marker_review.csv',index=False)
    summary.update(inputs=fingerprint(ROOT), policy=config, protein_response_measured=False,
                   oxaliplatin_resensitization_measured=False)
    (out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(summary['top500']))


def audit_markers(root, check):
    out = root/'results/markers'
    cfg = json.loads((root/CFG).read_text())
    summary = json.loads((out/'summary.json').read_text())
    check('marker_input_identity',summary['inputs']==fingerprint(root) and cfg==summary['policy'])
    f, e, bg, selected, review = [pd.read_csv(out/(s+'.csv')) for s in
        ['pair_annotations','gene_marker_evidence','resistance_rna','marker_shortlist','marker_review']]
    core = pd.read_csv(root/'results/candidates/core_candidates.csv')
    top = pd.read_csv(root/'results/candidates/top500.csv')
    short = pd.read_csv(root/'results/candidates/top30.csv')
    fixed = [k for k in PAIR_COLUMNS if k not in ['pred_dlfc','synergy_probability']]
    check('marker_all_pairs_and_predictions_unchanged',
          (f[fixed].equals(core[fixed]) and
           np.allclose(f[['pred_dlfc','synergy_probability']],core[['pred_dlfc','synergy_probability']],rtol=1e-12,atol=1e-14)))
    check('marker_reference_membership',f.in_top500.equals(f.pair_key.isin(top.pair_key)) and
          f.in_top30.equals(f.pair_key.isin(short.pair_key)))
    genes = sorted(set(core.metabolic_gene) | set(core.chromatin_gene))
    check('marker_all_gene_tests',not e.duplicated(['marker','gene']).any() and
          set(zip(e.marker,e.gene))=={(m,g) for g in genes for m in cfg['markers']})
    valid = e.p.notna()
    check('marker_no_imputed_tests',e.loc[valid,'n'].ge(cfg['min_complete_samples']).all() and
          e.loc[~valid,['rho','q']].isna().all().all() and not e.loc[~valid,'protein_pass'].any())
    check('marker_bh_family',not valid.any() or np.allclose(
        e.loc[valid,'q'],false_discovery_control(e.loc[valid,'p']),rtol=1e-9,atol=1e-13))
    check('marker_protein_thresholds',e.protein_pass.equals(e.q.lt(cfg['max_bh_q_exclusive']) &
                                                          e.rho.abs().ge(cfg['min_abs_spearman'])))
    check('marker_rna_context_separate',len(bg)==8 and not bg.duplicated(['marker','cell','contrast']).any()
          and bg.up_pass.equals(bg.rna_log2fc.ge(cfg['rna_min_up_log2fc']) & bg.padj.lt(cfg['rna_max_padj_exclusive'])))
    keys = []
    for m in [cfg['primary'],cfg['secondary']]:
        hit = set(e.loc[e.marker.eq(m)&e.protein_pass,'gene'])
        key = m+'_n'
        keys.append(key)
        check(m+'_arm_membership',f[key].equals(f.metabolic_gene.isin(hit).astype(int)+f.chromatin_gene.isin(hit).astype(int)))
    linked = f[keys].sum(axis=1).gt(0)
    expected = linked & f.in_top500 & f.single_effect_tier.eq(0) & f.pred_dlfc.lt(0)
    order = f[expected].sort_values(keys+['delivery_rank'],ascending=[False,False,True])
    check('marker_strict_shortlist',selected.pair_key.tolist()==order.pair_key.tolist() and
          selected.marker_rank.tolist()==list(range(1,len(order)+1)) and f.eligible.equals(expected))
    check('marker_review_separate',review.pair_key.tolist()==f.loc[linked&f.in_top500&~expected,'pair_key'].tolist())
    check('marker_shortlist_complete_rows',selected.astype(str).reset_index(drop=True).drop(columns='marker_rank').equals(
          order.astype(str).reset_index(drop=True).drop(columns='marker_rank')) if len(selected) else not expected.any())
    check('marker_summary_consistency',all(summary[k]==v for k,v in summarize(f,e,cfg).items()))
    template = pd.read_csv(root/'results/handoff/measured_feedback_template.csv')
    check('marker_no_invented_response',template.empty and {'protein_marker','protein_value','protein_unit',
          'response_metric','response_value','response_unit','matched_reference_id'}<=set(template) and
          not summary['protein_response_measured'] and not summary['oxaliplatin_resensitization_measured'])


if __name__=='__main__':
    main()
