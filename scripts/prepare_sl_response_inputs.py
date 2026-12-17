"""Optional rebuild of fixed response inputs from GEO, iLINCS and two published CS tables."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REL = Path('data/reference/response')
BOOK = 'ADVS-10-2301088-s002.xls'
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'
GSE = 'GSE92742_Broad_LINCS_'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sources', type=Path)
    p.add_argument('--project', type=Path, default=ROOT, help='Full project with upstream processing tables')
    args = p.parse_args()
    dest = ROOT / REL
    dest.mkdir(parents=True, exist_ok=True)
    sources = {}
    outputs = []

    def source(name, remote=None):
        path = (args.sources if remote else args.project) / name
        sources[name] = dict(sha256=sha(path), source=remote or name)
        return path

    def write(name, data):
        outputs.append(dest / name)
        data.to_csv(dest / name, index=False)

    for cell in ['RKO', 'SW620']:
        name = f'GSE294894_{cell}_oxaliplatin_KO.count.txt.gz'
        shutil.copyfile(source(name, GEO+'GSE294nnn/GSE294894/suppl/'+name), dest/name)
        outputs.append(dest/name)

    url = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC10477855.1/'+BOOK
    book = source(BOOK, url)
    # Use only the two gene-level negative screen tables. No patient data.
    for label, sheet in [('vitro', 'Table S1'), ('vivo', 'Table S2')]:
        df = pd.read_excel(book, sheet_name=sheet, header=1, engine='xlrd', keep_default_na=False)
        if df.columns.tolist() != ['Rank', 'Gene symbol', 'CRISPR score']:
            raise ValueError(f'Unexpected headers: {sheet}')
        df.columns = ['rank', 'gene', 'cs']
        if not (df.gene.is_unique and df.cs.le(0).all() and df.cs.is_monotonic_increasing
                and df['rank'].tolist() == list(range(1, len(df)+1))):
            raise ValueError(f'Expected a negative selection table: {sheet}')
        write(f'hct8_or_{label}.csv', df)

    ids = pd.read_csv(source('data/reference/markers/identifiers.csv'), index_col='gene')
    targets = ids.index.difference(['SERPINE1', 'ERCC1'])
    annotation = pd.read_csv(source('data/annotations/gene_annotations.csv'), usecols=['gene','entrez_id'])
    gene = annotation.dropna().set_index('entrez_id', verify_integrity=True).gene
    url = GEO+'GSE92nnn/GSE92742/suppl/'
    sig = pd.read_csv(source(GSE+'sig_info.txt.gz', url+GSE+'sig_info.txt.gz'), sep='\t',
                      usecols=['sig_id','pert_id','pert_type','cell_id','pert_time'])
    sig = sig.query("cell_id == 'HT29' and pert_type == 'trt_sh.cgs' and pert_time == 96").copy()
    sig['gene'] = pd.to_numeric(sig.pert_id.str.removeprefix('CGS001-'), errors='coerce').map(gene)
    expected = sig.loc[sig.gene.isin(targets)].set_index('gene', verify_integrity=True)
    landmarks = pd.read_csv(source(GSE+'gene_info.txt.gz',url+GSE+'gene_info.txt.gz'), sep='\t')
    ids_lm = sorted(landmarks.loc[landmarks.pr_is_lm.eq(1),'pr_gene_id'])
    meta = json.loads(source('ilincs.json', 'https://www.ilincs.org/api/SignatureMeta').read_text())
    if len(meta) != len(expected) or {r['compound'] for r in meta} != set(expected.index):
        raise ValueError('HT29 target coverage differs across iLINCS and GEO')
    signals = pd.DataFrame({'gene': gene.loc[ids_lm]}, index=ids_lm)
    for record in meta:
        g, sid = record['compound'], record['signatureid']
        if (expected.at[g, 'sig_id'] != record['lincsSigID'] or
                expected.at[g, 'pert_id'] != 'CGS001-'+str(ids.loc[g,'entrez_id'])):
            raise ValueError('Perturbation identifier mismatch for '+g)
        frame = pd.read_csv(source(sid+'.tsv', 'https://www.ilincs.org/api/SignatureMeta/'+sid),
                            sep='\t', index_col='ID_geneid')
        if not (frame.signatureID.eq(sid).all() and sorted(frame.index) == ids_lm
                and frame.Value_LogDiffExp.notna().all()):
            raise ValueError('Invalid landmark signature '+sid)
        signals[g] = frame.Value_LogDiffExp
    write('ht29_kd.csv', signals.rename_axis('entrez_id').reset_index())
    resistance = pd.read_csv(source('results/disease/resistant_vs_parental_untreated_gene_effects.csv'),
                             usecols=['gene','log2fc','padj_bh']).set_index('gene', verify_integrity=True)
    col = 'GSE42387_HT29_OX_vs_PAR_log2fc'
    holdout = pd.read_csv(source('results/drug_evidence/disease_evidence.csv'),
                          usecols=['gene', col]).set_index('gene', verify_integrity=True)
    expr = resistance.reindex(signals.gene).join(holdout).rename(
        columns={'log2fc':'gse76092','padj_bh':'gse76092_q',col:'gse42387'})
    write('ht29_resistance.csv', expr.reset_index())
    hct = pd.read_csv(source('results/drug_evidence/GSE254136_gene_effects.csv'))
    write('hct116.csv', hct.loc[hct.gene.isin(targets), ['gene','screen_log2fc','n_usable_guides',
                                                          'treated_replicate_depletion_fraction']])
    outputs.append(dest/'sources.json')
    outputs[-1].write_text(json.dumps(dict(sources=sources, signatures=meta), indent=2, sort_keys=True)+'\n')
    path = ROOT / 'data/reference/input_manifest.json'
    manifest = json.loads(path.read_text())
    manifest['version'] = json.loads((ROOT/'configs/experiment_sl.json').read_text())['version']
    manifest['scope'] = 'Fixed training inputs, protein markers and downstream response evidence. No fitted parameters.'
    files = [r for r in manifest['files'] if not r['path'].startswith(REL.as_posix()+'/')]
    for path_out in outputs:
        files.append(dict(path=path_out.relative_to(ROOT).as_posix(), bytes=path_out.stat().st_size,
                          sha256=sha(path_out), role='Post-training response analyses only'))
    manifest.update(files=files, total_bytes=sum(r['bytes'] for r in files))
    path.write_text(json.dumps(manifest, indent=2)+'\n')
    print(f'{len(files)} frozen inputs, {len(meta)} HT29 knockdowns')


if __name__ == '__main__':
    main()
