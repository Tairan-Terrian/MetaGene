"""Annotate candidate tables with gene-level protein correlations after ranking."""
from pathlib import Path
import csv
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr, rankdata

ROOT = Path(__file__).resolve().parents[1]
REF = 'data/reference/markers'
CFG = 'configs/resistance_markers.json'
FIELDS = ['protein_marker']
REPLACED_FIELDS = {'protein_marker', 'marker_evidence'}
DIRECTION = {'negative_correlation': '负相关', 'positive_correlation': '正相关'}
LINK_FIELDS = ['top30_rank', 'top500_rank', 'metabolic_gene', 'chromatin_gene',
               'protein_marker', 'representative_rank']
REP_PATH = 'candidates/first_round_representatives.csv'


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
    linked = frame.q.lt(config['max_bh_q_exclusive']) & frame.rho.abs().ge(config['min_abs_spearman'])
    frame['status'] = np.select([~tested, linked & frame.rho.lt(0), linked],
                                ['limited_data', 'negative_correlation', 'positive_correlation'],
                                default='estimated')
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
    """One distinct marker name per protein in the configured order."""
    return ' / '.join(protein for protein, tests in lookup.items()
                      if any(tests[g] in DIRECTION for g in genes)) or '—'


def select_representatives(short, evidence):
    """Pick up to three marked, single-compatible Top30 pairs without reranking."""
    pool = sorted((r for r in short if r['protein_marker'] != '—'
                   and int(r['single_effect_tier']) == 0 and float(r['pred_dlfc']) < 0),
                  key=lambda r: int(r['top30_rank']))
    related = {e['gene'] for e in evidence if e['status'] in DIRECTION}

    def priority(group):
        genes = {r[k] for r in group for k in ('metabolic_gene', 'chromatin_gene')}
        return (-len(genes & related), -len(genes),
                tuple(int(r['top30_rank']) for r in group))

    best = min(combinations(pool, min(3, len(pool))), key=priority)
    return [dict(representative_rank=str(i), **r) for i, r in enumerate(best, 1)]


def marker_links(short, representatives):
    ranks = {r['pair_key']: r['representative_rank'] for r in representatives}
    for row in short:
        if row['protein_marker'] != '—':
            yield {**{k: row[k] for k in LINK_FIELDS[:-1]},
                   'representative_rank': ranks.get(row['pair_key'], '')}


def write_rows(path, fields, rows):
    tmp = path.with_suffix('.part')
    with tmp.open('w', newline='') as f:
        writer = csv.DictWriter(f, fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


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
    yield 'handoff/500_pair_targets.csv', 'handoff/500_pair_targets.csv'
    yield 'handoff/1000_slot_capacity_draft.csv', 'handoff/1000_slot_capacity_draft.csv'


def write_annotated(path, labels):
    # Use strings throughout so all published predictions retain their original precision.
    with path.open(newline='') as f:
        reader = csv.DictReader(f)
        fields = [k for k in reader.fieldnames if k not in REPLACED_FIELDS]
        anchor = 'chromatin_gene' if 'chromatin_gene' in fields else 'pair_key'
        i = fields.index(anchor) + 1
        data = list(reader)
    for row in data:
        row.pop('marker_evidence', None)
        row['protein_marker'] = labels[row['pair_key']] if row['pair_key'] else ''
    write_rows(path, fields[:i] + FIELDS + fields[i:], data)


def publish_annotations(out, evidence):
    """Refresh the handoff from the saved ranking and gene-level statistics."""
    core = read(out/'sl/candidates/core_candidates.csv')
    labels = mapping(evidence, core)
    for src, dst in tables():
        write_annotated(out/'sl'/src, labels)
        (out/dst).write_bytes((out/'sl'/src).read_bytes())

    short = read(out/'candidates/top30.csv')
    genes = read(out/'markers/gene_marker_evidence.csv')
    reps = select_representatives(short, genes)
    write_rows(out/'sl'/REP_PATH, ['representative_rank', *short[0]], reps)
    (out/'handoff/first_round_representatives.csv').write_bytes((out/'sl'/REP_PATH).read_bytes())
    write_rows(out/'markers/top30_marker_links.csv', LINK_FIELDS, marker_links(short, reps))
    path = out/'sl/delivery_review.json'
    review = json.loads(path.read_text())
    review.update(representatives=len(reps), representative_pairs=[r['pair_key'] for r in reps],
                  representative_source='Top30 with protein association, tier 0 and predicted dLFC < 0',
                  representative_order='Maximize distinct associated targets, then distinct genes, then prefer earlier Top30 ranks')
    path.write_text(json.dumps(review, ensure_ascii=False, indent=2)+'\n')
    path = out/'sl/candidates/data_dictionary.csv'
    definitions = {
        'protein_marker': '一对组合只占一行。标志物填 PAI-1、ERCC1 或 PAI-1 / ERCC1。同一标志物只记一次。— 表示当前无标注，数据覆盖和方向见 gene_marker_evidence.csv。容量预留行留空。',
        'representative_rank': '在 Top30 的带标注组合中选择，优先覆盖不同关联靶点和不同基因，再按 Top30 原序号排列。此序号独立于 Priority8。'}
    data = [r for r in read(path) if r['field'] not in REPLACED_FIELDS | set(definitions)]
    data.extend(dict(field=k, definition_zh=v) for k,v in definitions.items())
    write_rows(path, ['field','definition_zh'], data)
    (out/'candidates/data_dictionary.csv').write_bytes(path.read_bytes())
    from write_sl_documents import write_cards
    write_cards(out.parent, short, genes, reps)
    return review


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
          adjusted.status.equals(ev.status))
    labels = mapping(ev, core)
    for src, dst in tables():
        with (out/dst).open(newline='') as f:
            header = next(csv.reader(f))
        check('annotations_' + Path(dst).stem, (out/dst).read_bytes() == (out/'sl'/src).read_bytes()
              and header.count('protein_marker') == 1 and 'marker_evidence' not in header
              and all(r['protein_marker'] == (labels[r['pair_key']] if r['pair_key'] else '') for r in read(out/dst)))
    short = read(out/'candidates/top30.csv')
    reps = read(out/'handoff/first_round_representatives.csv')
    check('representative_mirror', (out/'sl'/REP_PATH).read_bytes() ==
          (out/'handoff/first_round_representatives.csv').read_bytes())
    check('representative_selection', reps == select_representatives(short, ev.to_dict('records')))
    check('marked_representatives', len(reps) <= 3 and all(
        r['protein_marker'] == labels[r['pair_key']] != '—' and int(r['single_effect_tier']) == 0
        and float(r['pred_dlfc']) < 0 for r in reps))
    review = json.loads((out/'sl/delivery_review.json').read_text())
    check('representative_review', len(reps) == review['representatives'] and
          [r['pair_key'] for r in reps] == review['representative_pairs'])
    links = read(out/'markers/top30_marker_links.csv')
    check('top30_marker_summary', links == list(marker_links(short, reps)))
    check('one_row_per_marked_pair', len(links) == len({r['top30_rank'] for r in links}))
    top = read(out/'candidates/top500.csv')
    handoff = read(out/'handoff/500_pair_targets.csv')
    check('single_marker_column', all(
        'marker_evidence' not in r and r['protein_marker'] in {'PAI-1','ERCC1','PAI-1 / ERCC1','—'}
        for r in [*core, *short, *reps, *links, *top, *handoff]))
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
    (out/'markers').mkdir(exist_ok=True)
    evidence.to_csv(out/'markers/gene_marker_evidence.csv', index=False)
    review = publish_annotations(out, evidence)
    print('Representatives', review['representative_pairs'])
    print(evidence[evidence.status.isin(DIRECTION)].to_string(index=False))
    for name in ('top500','top30','priority8'):
        print(name, pd.read_csv(out/f'candidates/{name}.csv').protein_marker.value_counts().to_dict())


if __name__ == '__main__':
    main()
