"""Render the marker section from the measured associations and actual shortlist."""
import csv
import json


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def marker_text(root, table):
    path = root / 'results/markers'
    summary = json.loads((path/'summary.json').read_text())
    cfg = summary['policy']
    top, selected = summary['top500'], summary['shortlist']
    genes = read(path/'gene_marker_evidence.csv')
    bg = read(path/'resistance_rna.csv')
    pairs = read(path/'pair_annotations.csv')
    chosen = read(path/'marker_shortlist.csv')
    review = read(path/'marker_review.csv')
    n_missing = sum(r['single_effect_tier']=='1' for r in review)
    n_strong = sum(r['single_effect_tier']=='2' for r in review)
    def pair(r):
        return r['metabolic_gene']+' × '+r['chromatin_gene']
    note = (f"Top500中有**{top['associated']}对**至少一侧的蛋白丰度与标志物相关。"
            f"其中{top['SERPINE1']}对关联PAI-1，{top['ERCC1']}对关联ERCC1，两者重叠{top['both']}对。"
            f"结合单基因条件和协同方向后，**{len(chosen)}对**进入标志物短名单"
            f"（PAI-1关联{selected['SERPINE1']}对，ERCC1关联{selected['ERCC1']}对）。")
    names = '、'.join(pair(r) for r in chosen[:3])
    examples = f"排在前面的组合为 **{names}**。" if names else "本轮无符合条件的配对。"
    if chosen and selected['ERCC1']==0 and top['ERCC1']:
        aux = [r for r in review if int(r['ERCC1_n'])>0]
        missing = sum(r['single_effect_tier']=='1' for r in aux)
        strong = sum(r['single_effect_tier']=='2' for r in aux)
        note += f"ERCC1相关的{len(aux)}对中，{missing}对单基因测量不完整，{strong}对出现强单基因耗竭。"
    controls = [r for r in genes if r['protein_pass']=='True']
    proteins = table(['读数','关联基因','共同定量样本','Spearman ρ','置换检验 BH q'],
        [[r['protein'],r['gene'],r['n'],f"{float(r['rho']):+.3f}",f"{float(r['q']):.4g}"] for r in controls])
    data = table(['标志物','细胞背景','耐药组相对亲本','RNA log₂FC','校正 P','上调达标'],
        [[r['marker'],r['cell'],r['contrast'].split('_')[0],f"{float(r['rna_log2fc']):+.3f}",
          f"{float(r['padj']):.3g}",'是' if r['up_pass']=='True' else '否'] for r in bg])
    shortlist = table(['标志物序位','组合','协同交付序位','预测 dLFC','PAI-1关联侧','ERCC1关联侧'],
        [[r['marker_rank'],pair(r),r['delivery_rank'],f"{float(r['pred_dlfc']):.3f}",
          r['SERPINE1_arms'] or '—',r['ERCC1_arms'] or '—'] for r in chosen[:5]])
    coverage = {m:next(r for r in genes if r['marker']==m) for m in cfg['markers']}
    hccs = next((r for r in genes if r['marker']=='SERPINE1' and r['gene']=='HCCS'), None)
    boundary = ''
    if hccs and hccs['q'] and float(hccs['q_asymptotic']) < cfg['max_bh_q_exclusive'] <= float(hccs['q']):
        boundary = (f"HCCS与PAI-1的渐近检验q为{float(hccs['q_asymptotic']):.4f}，"
                    f"置换检验q为{float(hccs['q']):.4f}，处于阈值附近。本次按置换结果未纳入该关联。")
    both = [r for r in review if r['protein_link']=='both']
    detail = ''
    if both:
        detail = f"其中{pair(both[0])}同时关联两种标志物，因{both[0]['single_effect_status']}进入待复核表。"
    overlap = sum(r['in_top30']=='True' for r in chosen)
    evidence_count = sum(float(r['target_resistance_association_count'])>0 for r in chosen)
    expression_note = (f"有{evidence_count}对的候选基因本身达到目标耐药背景RNA差异阈值。"
                       if evidence_count else "入围配对的候选基因自身均未达到目标耐药背景RNA差异阈值。")
    if not chosen:
        expression_note = ''
    section = f"""### 6.1 奥沙利铂耐药蛋白标志物关联筛选

{note}其中{overlap}对同时位于多样化Top30。标志物分析在模型训练和主排序完成后运行，不改变协同预测或分数。

**为什么选这两个读数？** [Wong等的结直肠癌耐药研究](https://doi.org/10.1038/s41419-025-07855-y)将SERPINE1编码的PAI-1与奥沙利铂耐药及TGF-β信号联系起来。[HCT116/OXA研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC7851510/)提供了ERCC1参与耐药的证据。PAI-1为主读数，ERCC1为辅助读数。两种蛋白均作为观察指标，候选仍然由代谢酶和组蛋白修饰酶配对。

**蛋白关联证据。** 在[CPTAC-COAD肿瘤TMT表](https://linkedomics.org/cptac-colon/)中，PAI-1有{coverage['SERPINE1']['n_marker']}/{coverage['SERPINE1']['n_total']}份有效定量。该表缺少ERCC1，改用[CPTAC泛癌COAD肿瘤蛋白表](https://www.linkedomics.org/data_download/CPTAC-pancan-COAD/)，有效定量为{coverage['ERCC1']['n_marker']}/{coverage['ERCC1']['n_total']}份。两表样本重叠，分别分析，不合并样本量。肿瘤组织成分和非随机缺测均可能影响相关性。

以候选基因为单位，在每项至少{cfg['min_complete_samples']}份共同定量、两侧均有变异时计算Spearman相关。{len(genes)}项中有{summary['tested']}项可检验，其余保留缺测。对每项做{cfg['permutations']:,}次双侧置换检验，按两种标志物全部有效检验统一做Benjamini–Hochberg校正。探索性门槛为 |ρ| ≥ {cfg['min_abs_spearman']:.2f} 且 q < {cfg['max_bh_q_exclusive']}。q值仅对应单个基因与标志物的蛋白关联。{boundary}

{proteins}

[逐基因证据](markers/gene_marker_evidence.csv)另列Reactome中2至{cfg['max_pathway_size']}基因的共通路、BioPlex共复合体记录和渐近检验结果，仅供解释。多个组合可共享同一条基因证据。关联组合数不能视作独立阳性数。

**如何从关联证据得到短名单？** 仅保留Top500中至少一臂通过蛋白关联筛选、预测dLFC<0且单基因分层为0的配对。先按PAI-1关联臂数降序，再按ERCC1关联臂数降序，最后沿用交付顺序。没有用标志物的RNA差异或通路重叠替代蛋白关联。

{shortlist}

查看[全部入围组合](markers/marker_shortlist.csv)、[待复核表](markers/marker_review.csv)和[全部{len(pairs)}对的标注](markers/pair_annotations.csv)。{len(review)}对有关联但未入围，其中{n_missing}对单基因测量不完整，{n_strong}对存在强单基因耗竭。{detail}{expression_note}

**耐药模型背景。** 下表汇总[GSE299428](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299428)四种耐药背景与各自亲本的比较。MD和HD按原研究分组分别报告。沿用项目表达阈值，关注上调方向，要求log₂FC ≥ {cfg['rna_min_up_log2fc']:g}且校正P < {cfg['rna_max_padj_exclusive']}。这些结果只表示干预前RNA差异。

{data}

**怎样判断耐药逆转？** 先在合作方的耐药株和匹配亲本中确认蛋白基线。肿瘤样本的负相关不能推出抑制某个基因后PAI-1会下降。[其他细胞背景的研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5363768/)还观察到降低HDAC1或HDAC2后PAI-1升高，含这些基因的配对已加方向提示。需要比较组合干预前后的蛋白读数和奥沙利铂敏感性，结合未给药条件、单基因及对照区分组合本身的生长抑制。现有数据没有测量这些配对干预后的蛋白变化或药敏恢复。"""
    return note, examples, section, {r['pair_key']:r for r in pairs}
