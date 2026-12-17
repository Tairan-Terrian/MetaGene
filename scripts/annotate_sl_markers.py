"""Annotate candidate tables with gene-level protein correlations after ranking."""
from pathlib import Path
import csv
import json
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr, rankdata

ROOT = Path(__file__).resolve().parents[1]
REF = 'data/reference/markers'
CFG = 'configs/resistance_markers.json'
FIELDS = ['protein_marker', 'marker_evidence']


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
        return n, np.nan, np.nan
    rho, _ = spearmanr(values.iloc[:, 0], values.iloc[:, 1], alternative='two-sided')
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
    return n, rho, (count + 1) / (config['permutations'] + 1)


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



def evidence_for(root, config, genes):
    ref = root / REF
    ids = pd.read_csv(ref/'identifiers.csv', index_col='gene')
    markers = [config['primary'], config['secondary']]
    if not set(genes + markers) <= set(ids.index):
        raise ValueError('Missing candidate or marker identifier')
    rows = []
    for marker in markers:
        spec = config['markers'][marker]
        matrix = load_matrix(ref, spec, ids)
        if not matrix[marker].notna().any():
            raise ValueError(f'No protein data for {marker}')
        for gene in genes:
            n, rho, p = association(matrix[gene], matrix[marker], config)
            rows.append(dict(marker=marker, protein=spec['protein'], gene=gene,
                             n=n, rho=rho, p=p))
    return adjust(pd.DataFrame(rows), config)


def annotate(genes, lookup):
    hits, details, missing = [], [], []
    for protein, tests in lookup.items():
        related = False
        for g in genes:
            status = tests[g]
            if status == 'not_evaluable':
                missing.append(f'{g}–{protein}')
            elif status in ('positive', 'inverse'):
                related = True
                direction = '正相关' if status == 'positive' else '负相关'
                details.append(f'{g} 与 {protein} {direction}')
        if related:
            hits.append(protein)
    label = ' / '.join(hits) or ('不可评估' if len(missing) == len(genes)*len(lookup)
                               else '未达标（部分缺测）' if missing else '未达标')
    if missing:
        details.append('不可评估 ' + '、'.join(missing))
    return label, '。'.join(details) or '未发现达标关联'


def mapping(evidence, core):
    lookup = {name: dict(zip(group.gene, group.status))
              for name, group in evidence.groupby('protein', sort=False)}
    return {r['pair_key']: annotate((r['metabolic_gene'], r['chromatin_gene']), lookup)
            for r in core}


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def tables():
    for name in ('core_candidates', 'top500', 'top30', 'priority8', 'single_compatible_candidates',
                 'single_evidence_missing_candidates', 'strong_single_synergy_extension'):
        yield f'candidates/{name}.csv', f'candidates/{name}.csv'
    yield 'candidates/first_round_representatives.csv', 'handoff/first_round_representatives.csv'
    yield 'handoff/500_pair_targets.csv', 'handoff/500_pair_targets.csv'


def write_annotated(path, labels):
    # Use strings throughout so all published predictions retain their original precision.
    with path.open(newline='') as f:
        reader = csv.DictReader(f)
        fields = [k for k in reader.fieldnames if k not in FIELDS]
        i = fields.index('chromatin_gene') + 1
        data = list(reader)
    tmp = path.with_suffix('.part')
    with tmp.open('w', newline='') as f:
        writer = csv.DictWriter(f, fields[:i] + FIELDS + fields[i:], lineterminator='\n')
        writer.writeheader()
        for row in data:
            row.update(zip(FIELDS, labels[row['pair_key']]))
            writer.writerow(row)
    tmp.replace(path)


def audit_markers(root, check):
    out = root / 'results'
    cfg = json.loads((root / CFG).read_text())
    ev = pd.read_csv(out/'markers/gene_marker_evidence.csv', float_precision='round_trip')
    core = read(out/'candidates/core_candidates.csv')
    genes = set(g for r in core for g in (r['metabolic_gene'], r['chromatin_gene']))
    expected = {(g, m) for g in genes for m in cfg['markers']}
    check('unique_gene_marker_tests', len(ev) == len(expected) and
          set(zip(ev.gene, ev.marker)) == expected)
    check('no_small_sample_calls', ev.loc[ev.n.lt(cfg['min_complete_samples']), 'p'].isna().all())
    adjusted = adjust(ev.copy(), cfg)
    check('marker_bh_and_status', np.allclose(adjusted.q, ev.q, equal_nan=True) and
          adjusted.status.equals(ev.status) and adjusted.protein_pass.equals(ev.protein_pass))
    labels = mapping(ev, core)
    for src, dst in tables():
        check('annotations_' + Path(dst).stem, (out/dst).read_bytes() == (out/'sl'/src).read_bytes()
              and all(tuple(r[k] for k in FIELDS) == labels[r['pair_key']] for r in read(out/dst)))
    top = read(out/'candidates/top500.csv')
    handoff = read(out/'handoff/500_pair_targets.csv')
    check('annotated_handoff_order', [r['pair_key'] for r in top] == [r['pair_key'] for r in handoff])


def main():
    from reproduce import fixed_inputs
    launch = ROOT/'reproduction_launch.json'
    if launch.exists():
        expected = json.loads(launch.read_text())['fingerprint']['inputs']
        actual, _ = fixed_inputs(allow_modified=True)
        if actual != expected:
            raise ValueError('Inputs changed after reproduction started')
    else:
        fixed_inputs()
    out = ROOT/'results'
    cfg = json.loads((ROOT/CFG).read_text())
    core = read(out/'sl/candidates/core_candidates.csv')
    genes = sorted({g for r in core for g in (r['metabolic_gene'], r['chromatin_gene'])})
    evidence = evidence_for(ROOT, cfg, genes)
    labels = mapping(evidence, core)
    (out/'markers').mkdir(exist_ok=True)
    evidence.to_csv(out/'markers/gene_marker_evidence.csv', index=False)
    for src, dst in tables():
        write_annotated(out/'sl'/src, labels)
        (out/dst).write_bytes((out/'sl'/src).read_bytes())
    path = out/'sl/candidates/data_dictionary.csv'
    definitions = ['至少一侧靶蛋白与 PAI-1 或 ERCC1 的肿瘤蛋白丰度相关。缺测单列，未达标不等于没有关联。',
                   '达标靶点及样本间相关方向。不能推断干预后的蛋白变化或药敏。']
    data = [r for r in read(path) if r['field'] not in FIELDS]
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, ['field','definition_zh'], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
        for key, meaning in zip(FIELDS, definitions):
            writer.writerow(dict(field=key, definition_zh=meaning))
    (out/'candidates/data_dictionary.csv').write_bytes(path.read_bytes())
    print(evidence[evidence.protein_pass].to_string(index=False))
    for name in ('top500','top30','priority8'):
        print(name, pd.read_csv(out/f'candidates/{name}.csv').protein_marker.value_counts().to_dict())


if __name__ == '__main__':
    main()
