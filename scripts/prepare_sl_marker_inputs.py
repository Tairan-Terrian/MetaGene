"""Extract marker context from the full repository. No fitted predictions used."""
from pathlib import Path
import hashlib
import json
import gzip
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/reference/markers'


def main():
    cfg = json.loads((ROOT / 'configs/resistance_markers.json').read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    sources = {}

    def read(relative, **options):
        path = ROOT / relative
        sources[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
        return pd.read_csv(path, low_memory=False, **options)

    base = read('data/reference/candidate_annotations.csv')
    markers = list(cfg['markers'])
    genes = sorted(set(base.gene_a) | set(base.gene_b) | set(markers))
    ids = read('data/annotations/gene_annotations.csv', index_col='gene').loc[genes, ['entrez_id', 'ensembl_gene_id']]
    ids['entrez_id'] = ids.entrez_id.astype(int)
    assert not ids.isna().any().any() and all(ids[c].is_unique for c in ids)
    ids.to_csv(OUT / 'identifiers.csv')
    expr = read('results/drug_evidence/disease_evidence.csv', index_col='gene')
    expr.loc[markers, [c for c in expr if c.startswith('GSE299428_')]].to_csv(OUT / 'gse299428.csv')
    paths = read('data/annotations/pathway_membership.csv')
    sizes = read('data/annotations/pathways.csv')
    relevant = paths.loc[paths.gene.isin(markers), 'pathway_id']
    paths = paths[paths.gene.isin(genes) & paths.pathway_id.isin(relevant)]
    paths.merge(sizes, on=['pathway_id', 'pathway_name'], validate='many_to_one').sort_values(
        ['pathway_id', 'gene']).to_csv(OUT / 'reactome.csv', index=False)
    edges = []
    for cell, name in [('HCT116', '5.5K'), ('293T', '10K')]:
        network = read(f'data/evidence/sources/BioPlex_{cell}_Network_{name}_Dec_2019.tsv', sep='\t')
        for m in markers:
            mid = ids.loc[m, 'entrez_id']
            for a, b in [('GeneA','GeneB'), ('GeneB','GeneA')]:
                for partner, score in network.loc[network[a].eq(mid), [b, 'pInt']].values:
                    edges.append([cell, m, int(partner), score])
    pd.DataFrame(edges, columns=['cell','marker','partner_entrez','pInt']).to_csv(OUT / 'bioplex.csv', index=False)
    for spec in cfg['markers'].values():
        path = OUT / spec['matrix']
        raw = gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != spec['raw_sha256']:
            raise ValueError(f'Unexpected proteomics source: {path}')
        sources[spec['url']] = spec['raw_sha256']
    (OUT / 'sources.json').write_text(json.dumps(sources, indent=2) + '\n')
    path = ROOT / 'data/reference/input_manifest.json'
    manifest = json.loads(path.read_text())
    manifest['version'] = json.loads((ROOT / 'configs/experiment_sl.json').read_text())['version']
    manifest['scope'] = 'Fixed training inputs, protein markers and downstream response evidence. No fitted parameters.'
    files = [r for r in manifest['files'] if not r['path'].startswith('data/reference/markers/')]
    for name in ['identifiers.csv','reactome.csv','gse299428.csv','bioplex.csv','sources.json',
                 *[s['matrix'] for s in cfg['markers'].values()]]:
        p = OUT / name
        files.append({'path': p.relative_to(ROOT).as_posix(), 'bytes': p.stat().st_size,
                      'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                      'role': 'Post-training resistance marker evidence only'})
    manifest.update(files=files, total_bytes=sum(x['bytes'] for x in files))
    path.write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
