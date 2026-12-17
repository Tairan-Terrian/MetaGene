"""Two post-ranking proxies. Neither estimates a double-perturbation response."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from oxa_sl_evidence import drug_screens

ROOT = Path(__file__).resolve().parents[1]
REF = 'data/reference/response'
OUT = 'results/response'
SCREENS = ['rko', 'sw038', 'sw050']
ARMS = ['metabolic', 'chromatin']
CONTROL = 'SLC43A1'


def read_gene(path):
    return pd.read_csv(path).set_index('gene', verify_integrity=True)


def correlations(expr, kd, genes, cfg):
    """Exclude the entire target panel and both markers before comparing the two studies."""
    data = expr.join(kd.drop(columns=['entrez_id']), how='inner', validate='one_to_one')
    data = data.loc[~data.index.isin(set(genes) | set(cfg['exclude']))]
    data = data.dropna(subset=['gse76092', 'gse42387']).sort_index()
    if len(data) < cfg['min_landmarks']:
        raise ValueError('Insufficient common non-target landmarks')
    if data[['gse76092','gse42387']].nunique().min() < 2:
        raise ValueError('Constant resistance contrast')
    out = pd.DataFrame(index=pd.Index(genes, name='gene'))
    for source in ['gse76092','gse42387']:
        out['inverse_'+source] = np.nan
        for g in out.index.intersection(data.columns):
            if data[g].notna().all() and data[g].nunique() > 1:
                out.at[g,'inverse_'+source] = -spearmanr(data[source], data[g]).statistic
    out['inverse_min'] = out[['inverse_gse76092','inverse_gse42387']].min(axis=1, skipna=False)
    out['inverse_status'] = np.select(
        [out.inverse_min.isna(), out.inverse_min.ge(cfg['min_inverse_rho']), out.inverse_min.gt(0)],
        ['unavailable','supported','weak_inverse'], default='not_consistent')
    return out, data[['gse76092','gse76092_q','gse42387']]


def drug_evidence(inputs, genes, cfg):
    screen = drug_screens(inputs, list(genes)+[CONTROL], cfg)
    control = screen.loc[CONTROL, [s+'_lfc' for s in SCREENS]].astype(float).to_dict()
    if not all(v > 0 for v in control.values()):
        raise ValueError('SLC43A1 KO must enrich under drug in the reference screens')
    data = screen.loc[genes].copy()
    for kind in ['vitro','vivo']:
        ref = read_gene(inputs/f'hct8_or_{kind}.csv')
        if (ref.cs > 0).any() or ref.loc['CDK1','cs'] >= 0:
            raise ValueError('Unexpected HCT8-OR negative selection table')
        data = data.join(ref.add_prefix('hct8_'+kind+'_'))
        data['hct8_'+kind+'_fraction'] = data['hct8_'+kind+'_rank']/len(ref)
    data = data.join(read_gene(inputs/'hct116.csv').add_prefix('hct116_'))
    data['screen_usable'] = ~data.screen_status.isin(['baseline_depleted','incomplete'])
    # Each dose must support depletion: the least favourable signed change bounds the proxy.
    raw = data[[s+'_lfc' for s in SCREENS]]
    data['drug_min'] = (-raw.max(axis=1, skipna=False)).where(data.screen_usable)
    data['hct8_min'] = -data[['hct8_vitro_cs','hct8_vivo_cs']].max(axis=1, skipna=False)
    return data, control


def pairs_with_proxies(annotations, evidence, cfg):
    cols = ['pair_key', 'delivery_rank', 'metabolic_gene', 'chromatin_gene', 'single_effect_tier',
            'in_top500','in_top30','marker_rank','SERPINE1_n','ERCC1_n']
    pairs = annotations[cols].copy()
    for arm in ARMS:
        names = pairs[arm+'_gene']
        for field in ['inverse_status','inverse_min','screen_status','drug_min',
                      'hct8_vitro_cs','hct8_vivo_cs','hct8_min']:
            pairs[arm+'_'+field] = names.map(evidence[field])
    def both(field):
        return pairs[[a+'_'+field for a in ARMS]]
    for out, field in [('inverse_proxy','inverse_min'),('oxa_proxy','drug_min'),
                       ('hct8_or_proxy','hct8_min')]:
        pairs[out] = both(field).min(axis=1, skipna=False)
    pairs['inverse_supported'] = pairs.inverse_proxy.ge(cfg['min_inverse_rho'])
    pairs['inverse_direction'] = pairs.inverse_proxy.gt(0)
    statuses = both('screen_status')
    pairs['oxa_status'] = np.select(
        [statuses.eq('baseline_depleted').any(axis=1), statuses.eq('incomplete').any(axis=1),
         statuses.eq('depleted').all(axis=1), statuses.eq('discordant').any(axis=1),
         statuses.eq('enriched').any(axis=1), statuses.eq('depleted').any(axis=1)],
        ['baseline_review','incomplete','both_depleted','discordant','enrichment_risk',
         'one_depleted'], default='inconclusive')
    pairs['oxa_supported'] = pairs.oxa_status.eq('both_depleted')
    pairs['hct8_both_contexts'] = pairs.hct8_or_proxy.ge(cfg['drug_lfc'])
    pairs['joint_priority'] = (pairs.inverse_supported & pairs.oxa_supported &
                               pairs.hct8_both_contexts & pairs.marker_rank.notna())
    pairs['pair_outcome'] = 'unmeasured'
    return pairs


def summarize(p):
    return {key:int(v) for key,v in dict(
        pairs=len(p), inverse_evaluable=p.inverse_proxy.count(),
        inverse_direction=p.inverse_direction.sum(), inverse_supported=p.inverse_supported.sum(),
        oxa_evaluable=p.oxa_proxy.count(), oxa_supported=p.oxa_supported.sum(),
        oxa_baseline_review=p.oxa_status.eq('baseline_review').sum(),
        oxa_incomplete=p.oxa_status.eq('incomplete').sum(),
        hct8_vitro=p[['metabolic_hct8_vitro_cs','chromatin_hct8_vitro_cs']].dropna().shape[0],
        hct8_vivo=p[['metabolic_hct8_vivo_cs','chromatin_hct8_vivo_cs']].dropna().shape[0],
        hct8_complete=p.hct8_or_proxy.count(), hct8_both_contexts=p.hct8_both_contexts.sum(),
        both_evaluable=p[['inverse_proxy','oxa_proxy']].dropna().shape[0],
        joint_priority=p.joint_priority.sum()).items()}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fingerprint(root):
    source = [root / 'configs/response.json', root / 'scripts/screen_sl_response.py',
              root / 'scripts/oxa_sl_evidence.py',root/'results/markers/pair_annotations.csv']
    return {str(p.relative_to(root)): digest(p) for p in sorted(source+list((root/REF).glob('*')))}


def evaluate(root):
    cfg = json.loads((root/'configs/response.json').read_text())
    inputs = root / REF
    annotation = pd.read_csv(root/'results/markers/pair_annotations.csv')
    genes = sorted(set(annotation.metabolic_gene) | set(annotation.chromatin_gene))
    inv, ref = correlations(read_gene(inputs/'ht29_resistance.csv'),read_gene(inputs/'ht29_kd.csv'),genes,cfg)
    drug, control = drug_evidence(inputs, genes, cfg)
    evidence = inv.join(drug)
    pairs = pairs_with_proxies(annotation, evidence, cfg)
    short = pairs.dropna(subset=['marker_rank']).sort_values('marker_rank')
    out = root / OUT
    out.mkdir(parents=True, exist_ok=True)
    ref.to_csv(out/'landmarks.csv')
    evidence.to_csv(out/'gene_evidence.csv')
    pairs.to_csv(out/'pair_proxies.csv', index=False)
    short.to_csv(out/'marker_review.csv', index=False)
    sensitivity = []
    for cutoff in cfg['sensitivity_lfc']:
        alt = {**cfg,'drug_lfc':cutoff}
        alt_drug = drug if cutoff == cfg['drug_lfc'] else drug_evidence(inputs, genes, alt)[0]
        alt_pairs = pairs_with_proxies(annotation, inv.join(alt_drug), alt)
        sensitivity.append(dict(drug_lfc=cutoff, singles_depleted=int(alt_drug.screen_status.eq('depleted').sum()),
                                **summarize(alt_pairs)))
    pd.DataFrame(sensitivity).to_csv(out/'threshold_sensitivity.csv',index=False)
    summary = dict(version=json.loads((root/'configs/experiment_sl.json').read_text())['version'],
                   genes=len(genes), ht29_kd=int(inv.inverse_min.count()), landmarks=len(ref),
                   reference_rho=float(spearmanr(ref.gse76092,ref.gse42387).statistic),
                   inverse_genes=inv.index[inv.inverse_status.eq('supported')].tolist(),
                   drug_genes=drug.index[drug.screen_status.eq('depleted')].tolist(),
                   drug_status=drug.screen_status.value_counts().to_dict(),
                   drug_usable=int(drug.screen_usable.sum()),
                   hct8_vitro=int(drug.hct8_vitro_cs.count()), hct8_vivo=int(drug.hct8_vivo_cs.count()),
                   slc43a1_enrichment=control, all=summarize(pairs), top500=summarize(pairs[pairs.in_top500]),
                   top30=summarize(pairs[pairs.in_top30]), markers=summarize(short),
                   measured_double_perturbations=0, affects_ranking=False, config=cfg,
                   hashes=fingerprint(root))
    (out/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['hashes','config']}))


def audit_response(root, check):
    out = root/OUT
    summary = json.loads((out/'summary.json').read_text())
    cfg = json.loads((root/'configs/response.json').read_text())
    check('response_inputs_and_code', summary['hashes']==fingerprint(root) and summary['config']==cfg)
    ann = pd.read_csv(root/'results/markers/pair_annotations.csv')
    genes = sorted(set(ann.metabolic_gene)|set(ann.chromatin_gene))
    e = read_gene(out/'gene_evidence.csv')
    p = pd.read_csv(out/'pair_proxies.csv')
    landmarks = read_gene(out/'landmarks.csv')
    check('response_gene_coverage', sorted(e.index)==genes)
    check('exclude_targets_markers_from_signature',
          len(landmarks)>=cfg['min_landmarks'] and not set(landmarks.index)&set(genes+cfg['exclude']))
    check('response_order_preserved', ann.pair_key.equals(p.pair_key) and ann.delivery_rank.equals(p.delivery_rank))
    check('no_pair_measurements_imputed', p.pair_outcome.eq('unmeasured').all())
    check('no_inverse_proxy_with_missing_arm', p.inverse_proxy.isna().equals(
        p[['metabolic_inverse_min','chromatin_inverse_min']].isna().any(axis=1)))
    check('drug_growth_confound_excluded', p.oxa_status.isin(['baseline_review','incomplete']).equals(p.oxa_proxy.isna()))
    check('truncated_hct8_tables_not_zero_filled', p.hct8_or_proxy.isna().equals(
        p[[a+'_hct8_'+k+'_cs' for a in ARMS for k in ['vitro','vivo']]].isna().any(axis=1)))
    check('drug_direction_reference', all(x>0 for x in summary['slc43a1_enrichment'].values()))
    expected = pairs_with_proxies(ann, e, cfg)
    check('response_summary_matches_rows', summarize(p)==summary['all'])
    check('response_proxy_values_and_gates', all(
        np.allclose(p[c],expected[c],equal_nan=True) if pd.api.types.is_numeric_dtype(p[c])
        else p[c].equals(expected[c]) for c in expected))
    short = pd.read_csv(out/'marker_review.csv')
    check('response_marker_review_matches', short.pair_key.tolist()==p.sort_values('marker_rank').dropna(
        subset=['marker_rank']).pair_key.tolist() and summary['markers']==summarize(short))


if __name__ == '__main__':
    evaluate(ROOT)
