"""Optional rebuild of small, fixed joint-expression inputs from verified scPerturb files."""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import gzip
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = 'https://zenodo.org/records/13350497/files/'
RECORDS = {
    'norman': ('NormanWeissman2019_filtered.h5ad','c870e6967d91c017d9da827bab183cd6'),
    'wessels': ('WesselsSatija2023.h5ad','6897bfdcda928a678208fecf4eeb282e')}
GO = 'https://current.geneontology.org/annotations/goa_human.gaf.gz'


def hashfile(p, name='sha256'):
    h = hashlib.new(name)
    with p.open('rb') as stream:
        for block in iter(lambda: stream.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def aggregate(path, mapping, allowed):
    import anndata
    a = anndata.read_h5ad(path)
    genes = pd.Series([mapping.get(s,s) for s in a.var_names])
    keep = genes.isin(allowed) & ~genes.duplicated(keep=False)
    idx = np.flatnonzero(keep)
    # Library sizes include the full count matrix. No double outcomes select the panel.
    counts = a.X
    if counts.data.min() < 0 or not np.equal(counts.data, np.rint(counts.data)).all():
        raise ValueError('Expected unlogged counts')
    depth = np.ravel(counts.sum(axis=1, dtype=np.float64))
    signals = counts[:,idx].tocsr().astype(np.float64)
    signals = signals.multiply(1e4 / np.maximum(depth,1)[:,None]).tocsr()
    signals.data = np.log1p(signals.data)
    keys = []
    for label in a.obs.perturbation.astype(str):
        targets = [] if label=='control' else [mapping.get(g,g) for g in label.split('_')]
        if len(targets)>2 or len(targets)!=len(set(targets)):
            raise ValueError(label)
        keys.append('|'.join(sorted(targets)) or 'control')
    tags = pd.Series(keys)
    if not np.array_equal(a.obs.nperts.to_numpy(dtype=int), tags.map(
            lambda k:0 if k=='control' else k.count('|')+1).to_numpy()):
        raise ValueError('Perturbation identity/count mismatch')
    valid = (depth>0) & (tags!='')
    sizes = tags[valid].value_counts().sort_index()
    frame = pd.DataFrame([np.ravel(signals[np.flatnonzero(valid & tags.eq(k))].mean(axis=0))
                          for k in sizes.index], index=sizes.index, columns=genes[keep].tolist())
    control = signals[np.flatnonzero(valid & tags.eq('control'))]
    detect = pd.Series(np.ravel((control>0).mean(axis=0)),index=frame.columns)
    return frame, sizes, detect, int(valid.sum())


def prior_edges(targets, src, project, mapping):
    from collections import defaultdict
    sets = {k:defaultdict(set) for k in ['go','reactome','bioplex']}
    with gzip.open(src/'goa_human.gaf.gz','rt') as f:
        for line in f:
            if line.startswith('!'):
                continue
            row = line.rstrip().split('\t')
            g = mapping.get(row[2],row[2])
            if g in targets and 'NOT' not in row[3].split('|') and row[8] in ('P','F'):
                sets['go'][g].add(row[4])
    react = pd.read_csv(project/'data/annotations/pathway_membership.csv')
    for g,p in react[['gene','pathway_id']].itertuples(index=False):
        if g in targets:
            sets['reactome'][g].add(p)
    for network in sorted((project/'data/evidence/sources').glob('BioPlex_*_Network_*Dec_2019.tsv')):
        df = pd.read_csv(network,sep='\t',usecols=['SymbolA','SymbolB','pInt'])
        for a,b in df.loc[df.pInt.ge(.9),['SymbolA','SymbolB']].itertuples(index=False):
            a,b = mapping.get(a,a),mapping.get(b,b)
            for i,j in [(a,b),(b,a)]:
                if i in targets and pd.notna(j):
                    sets['bioplex'][i].add(j)
    rows = []
    for kind,prior in sets.items():
        for i,j in itertools.combinations(sorted(targets),2):
            x,y = prior[i],prior[j]
            value = len(x & y)/max(1,len(x | y))
            if kind=='bioplex' and j in x:
                value = 1.
            if value:
                rows.append((kind,i,j,value))
    if set(r[0] for r in rows)!=set(sets):
        raise ValueError('Incomplete functional priors')
    return pd.DataFrame(rows,columns=['relation','a','b','similarity'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sources', type=Path)
    p.add_argument('--project',type=Path,default=ROOT)
    args = p.parse_args()
    cfg = json.loads((ROOT/'configs/joint.json').read_text())
    ref = ROOT/'data/reference'
    dest = ref/'joint'
    dest.mkdir(parents=True,exist_ok=True)
    targets = set(pd.read_csv(ref/'markers/identifiers.csv').gene)
    kd = pd.read_csv(ref/'response/ht29_kd.csv',index_col='gene').drop(columns='entrez_id')
    resistance = pd.read_csv(ref/'response/ht29_resistance.csv',index_col='gene')
    panel = set(resistance.dropna(subset=['gse76092','gse42387']).index)&set(kd.index)
    mapping = pd.read_csv(args.project/'data/annotations/symbol_mapping.csv').set_index('source_symbol').gene.to_dict()
    data, summary = {},{}
    for study,(name,md5) in RECORDS.items():
        path = args.sources/name
        if hashfile(path,'md5')!=md5:
            raise ValueError('scPerturb v1.4 checksum mismatch: '+name)
        frame, sizes, detect, cells = aggregate(path, mapping, panel)
        singles = [g for g in frame.index if g!='control' and '|' not in g and sizes[g]>=cfg['min_cells']]
        doubles = [g for g in frame.index if '|' in g and sizes[g]>=cfg['min_cells']
                   and set(g.split('|'))<=set(singles)]
        targets.update(singles)
        data[study]=(frame.loc[['control',*singles,*doubles]], sizes, detect)
        summary[study] = dict(source=BASE+name,md5=md5,sha256=hashfile(path),cells=cells,
                              controls=int(sizes['control']),singles=len(singles),pairs=len(doubles),
                              conditions_before_filter=len(frame))
        print(study,summary[study],flush=True)
    panel=sorted(panel.difference(targets).intersection(
        *(set(d[d>=cfg['min_control_detection']].index) for _,_,d in data.values())))
    if len(panel)<100:
        raise ValueError('Insufficient aligned landmarks')
    for study,(frame,sizes,detect) in data.items():
        f=frame[panel].copy()
        f.insert(0,'cells',sizes.loc[f.index])
        f.rename_axis('condition').to_csv(dest/(study+'.csv'),float_format='%.10g')
    pd.DataFrame({s:d[panel] for s,(_,_,d) in data.items()}).rename_axis('gene').to_csv(
        dest/'control_detection.csv',float_format='%.10g')
    edges=prior_edges(targets,args.sources,args.project,mapping)
    edges.to_csv(dest/'priors.csv',index=False,float_format='%.10g')
    project_sources=[args.project/'data/annotations/pathway_membership.csv',
                     args.project/'data/annotations/symbol_mapping.csv',
                     *sorted((args.project/'data/evidence/sources').glob('BioPlex_*_Network_*Dec_2019.tsv'))]
    summary['priors']={str(q.relative_to(args.project)):hashfile(q) for q in project_sources}
    summary.update(go_url=GO,go_sha256=hashfile(args.sources/'goa_human.gaf.gz'), panel=len(panel),
                   min_cells=cfg['min_cells'],min_control_detection=cfg['min_control_detection'])
    (dest/'sources.json').write_text(json.dumps(summary,indent=2)+'\n')
    m=ref/'input_manifest.json'
    manifest=json.loads(m.read_text())
    files=[r for r in manifest['files'] if not r['path'].startswith('data/reference/joint/')]
    for q in sorted(dest.glob('*.*')):
        files.append(dict(path=str(q.relative_to(ROOT)),bytes=q.stat().st_size,sha256=hashfile(q),
                          role='Joint transcription benchmark and transfer only'))
    manifest.update(files=files,total_bytes=sum(r['bytes'] for r in files),
                    version=json.loads((ROOT/'configs/experiment_sl.json').read_text())['version'],
                    scope='Frozen SL, marker, response and joint-transcription inputs. No trained weights.')
    m.write_text(json.dumps(manifest,indent=2)+'\n')
    print('Common panel',len(panel),'Prior edges',edges.relation.value_counts().to_dict())


if __name__=='__main__':
    main()
