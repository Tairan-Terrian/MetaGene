"""Render observed evidence separately from pair-level hypotheses using only compact files."""
import csv
import json

STATUS = {'baseline_review':'无药时已有明显耗竭，需复核', 'incomplete':'可用数据不足',
          'both_depleted':'两基因分别敲除时均出现跨条件耗竭', 'discordant':'给药条件间方向冲突',
          'one_depleted':'仅一侧通过耗竭筛选', 'enrichment_risk':'存在富集方向风险',
          'inconclusive':'未达到一致耗竭标准'}


def value(x):
    return f'{float(x):.3f}' if x != '' else '缺测'


def describe(row):
    inv = row['inverse_proxy']
    unavailable = [row[a+'_gene'] for a in ['metabolic','chromatin'] if not row[a+'_inverse_min']]
    if unavailable:
        text = '、'.join(unavailable)+' 缺少可用的 HT29 敲低表达谱，无法评价转录逆转。'
    else:
        label = '达到探索阈值' if row['inverse_supported']=='True' else '未达探索阈值'
        text = f"转录逆转代理分数为 {value(inv)}，{label}。"
    return text + f"奥沙利铂筛选中，{STATUS[row['oxa_status']]}。"


def response_text(root, table):
    out = root/'results/response'
    summary = json.loads((out/'summary.json').read_text())
    cfg = summary['config']
    def read(name):
        with (out/name).open(encoding='utf8',newline='') as f:
            return list(csv.DictReader(f))
    pairs = read('pair_proxies.csv')
    genes = {r['gene']:r for r in read('gene_evidence.csv')}
    thresholds = read('threshold_sensitivity.csv')
    full, short = summary['all'],summary['markers']
    def name(r):
        return r['metabolic_gene']+' × '+r['chromatin_gene']
    drug_hits = [r for r in pairs if r['oxa_supported']=='True']
    hits = '、'.join(name(r) for r in drug_hits[:5]) or '无'
    hct = [r for r in pairs if r['hct8_both_contexts']=='True' and r['marker_rank']]
    note = (f"在 {full['pairs']} 对候选中，{full['inverse_evaluable']} 对有两侧单基因敲低表达谱，"
            f"{full['inverse_direction']} 对的两个单敲表达谱与两份耐药特征均呈负相关，"
            f"{full['inverse_supported']} 对达到逆转强度门槛。排查无药生长效应后，"
            f"{full['oxa_evaluable']} 对可评估奥沙利铂增敏线索，{full['oxa_supported']} 对的两个基因分别敲除时均呈一致耗竭（{hits}）。"
            f"标志物短名单 {short['pairs']} 对中，{short['both_evaluable']} 对能同时计算两项代理分数，"
            f"{short['joint_priority']} 对通过全部条件。**没有候选的双基因干预后药敏实测，无法据此确认耐药逆转。**")
    coverage = table(['候选范围','总数','可评估转录逆转','四项均反向','达逆转阈值',
                      '可评估给药效应','两侧均耗竭','两项均可评估','耐药株两表均覆盖'],
        [[label]+[summary[key][k] for k in ('pairs','inverse_evaluable','inverse_direction',
            'inverse_supported','oxa_evaluable','oxa_supported','both_evaluable','hct8_complete')]
         for key,label in [('all','全部'),('top500','Top500'),('top30','Top30'),('markers','标志物短名单')]])
    examples = sorted((r for r in pairs if r['marker_rank']), key=lambda r:float(r['marker_rank']))[:3]
    examples = list({r['pair_key']:r for r in drug_hits[:3]+hct[:2]+examples}.values())
    rows = table(['组合','交付名次','标志物名次','逆转分数','增敏分数','给药筛选','HCT8-OR 分数'],
        [[name(r),r['delivery_rank'],str(int(float(r['marker_rank']))) if r['marker_rank'] else '未入围',
          value(r['inverse_proxy']),value(r['oxa_proxy']) if r['oxa_proxy'] else '不评分',
          STATUS[r['oxa_status']],value(r['hct8_or_proxy'])] for r in examples])
    selected = list(dict.fromkeys(r[a+'_gene'] for r in examples for a in ['metabolic','chromatin']))
    detail = table(['单基因','HT29 −ρ①','HT29 −ρ②','RKO','SW620 低','SW620 高','HCT8-OR 体外','HCT8-OR 体内'],
                   [[g]+[value(genes[g][c]) for c in ['inverse_gse76092','inverse_gse42387','rko_lfc',
                    'sw038_lfc','sw050_lfc','hct8_vitro_cs','hct8_vivo_cs']] for g in selected])
    sensitivity = table(['耗竭阈值绝对值','跨条件耗竭基因','两侧均耗竭配对','耐药株两表四项均达标配对'],
                        [[r['drug_lfc'],r['singles_depleted'],r['oxa_supported'],r['hct8_both_contexts']]
                         for r in thresholds])
    best = max((float(r['inverse_proxy']) for r in pairs if r['inverse_proxy']),default=None)
    best_text = f'{best:.3f}' if best is not None else '缺测'
    issues = []
    for r in drug_hits[:3]:
        issues.append(f"**{name(r)}** 的证据限于单基因。{describe(r)}"
                      f"标志物短名单{'已收录' if r['marker_rank'] else '未收录'}，" +
                      (f"HCT8-OR 的保守分数为 {value(r['hct8_or_proxy'])}。" if r['hct8_or_proxy']
                       else "HCT8-OR 的两张表未完全覆盖这两个靶点。"))
    for r in hct[:2]:
        issues.append(f"**{name(r)}** 在 HCT8-OR 的体内和体外负向表中，两侧都达到探索阈值。{describe(r)}"
                      "该线索可单独讨论，不能据此确认组合增敏。")
    discussion = '\n\n'.join(issues)
    section = f"""### 6.2 耐药表型逆转预测的转录证据

{note}

{coverage}

**如何读这两项分析？** 每个基因在相应研究中单独接受干预。我们按证据较弱的一侧判断该配对是否值得验证，不把单敲效应相加。该规则不能识别仅双敲才出现的效应，也无法排除双敲拮抗。候选共享基因，表中计数相互关联。代理分数越大，方向越有利，缺失时留空。各门槛是探索性筛选规则，没有使用双敲标签训练或校准。两项分析均不进入协同模型训练、模型选择或主排序。

**耐药参照。** ① [GSE76092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76092) 取未给药 HTOXAR3 相对 HT29 的 limma log₂FC。② [GSE42387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42387) 取独立构建的 HT29 奥沙利铂耐药株相对亲本的平均表达差。每项各 3 对 3。排除全部候选靶点及两种标志物后，剩余 [共同测量的 {summary['landmarks']} 个基因](response/landmarks.csv)。两份参照的 Spearman ρ 为 {summary['reference_rho']:.3f}，跨研究一致性有限。

**干预方向。** [iLINCS](https://www.ilincs.org/help/signatureLibraries/LINCS-consensus-%28CGS%29-gene-knockdown-signatures) 提供 HT29 96 h 单基因 shRNA 敲低共识谱，在 [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) 核对靶点 Entrez 编号。{summary['genes']} 个候选基因中 {summary['ht29_kd']} 个有数据。逐基因分别计算敲低表达谱与两份耐药参照的负 Spearman 相关。两基因、两研究四个值的最小值为 inverse_proxy。大于 0 表示四项均呈反向变化，达到 {cfg['min_inverse_rho']:.2f} 才标为支持，最高分为 {best_text}。普通 HT29 中的敲低方向未必适用于耐药细胞。该分数仅衡量转录趋势，不能量化药敏恢复或 PAI-1 蛋白变化。

### 6.3 奥沙利铂增敏预测的单基因证据

**给药与同期对照。** [GSE294894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294894) 的 RKO、SW620 单敲筛选分别比较第 20 天给药与同期未给药计数。SW620 两个剂量共享对照，不作为两次重复。每个条件只有一份计数样本。逐条向导计算加 1 后的 log₂ 比值并减去非靶向对照中位数，随后对基因内向导取中位数。负值对应给药下耗竭。方向质控基因 SLC43A1 在三个条件下均富集，与[原研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC12190762/)相符。

先按 T0 计数 ≥ {cfg['min_control_count']} 评价无药 T20 相对 T0 的生长变化，任一细胞系中位数 ≤ {cfg['baseline_floor']:g} 时暂停增敏判定。给药分析另要求未给药 T20 计数 ≥ {cfg['min_control_count']}，每项至少 {cfg['min_guides']} 条可用向导。{full['oxa_baseline_review']} 对因无药耗竭需复核，另 {full['oxa_incomplete']} 对资料不足。对可评估配对，oxa_proxy 取两侧三个条件共六个校正 log₂ 比值取负后的最小值。两侧每个条件均须达到 {cfg['drug_lfc']:g}，且至少 {cfg['guide_fraction']:.0%} 的向导呈耗竭方向。仅分数达到阈值仍需核对向导比例。单基因合格数为 {len(summary['drug_genes'])}。

**耐药背景复核。** [HCT8-OR 研究的补充表 S1、S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10477855/) 分别报告耐药细胞体外和体内给药相对载体的单敲 CRISPR 分数。两张表只收录负向筛选结果，分别覆盖 {summary['hct8_vitro']} 和 {summary['hct8_vivo']} 个候选基因。未列出时方向未知。hct8_or_proxy 要求两侧在两表均有记录，取四个原分数取负后的最小值。另列 [GSE254136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254136) 的 HCT116 单敲结果供参考，因只有一个 PBS 对照，不参与判定。不同细胞系和研究的数值分别报告。

**联合条件。** 标志物短名单中的配对须同时通过转录逆转、跨条件给药耗竭，且 HCT8-OR 四项均达到 {cfg['drug_lfc']:g}。不可评估和未达阈值均不入选，二者的原因分列于[配对表](response/pair_proxies.csv)和[标志物逐对复核](response/marker_review.csv)。

{rows}

{discussion}

下表的 HT29 两列为 Spearman 相关系数的相反数，正值表示逆转方向，给药各列保留原始效应方向，负值表示耗竭。未通过无药生长审查的原始数值仅用于追溯。完整数据见[单基因表](response/gene_evidence.csv)。

{detail}

**阈值敏感性。** 保持向导一致性和生长审查不变，仅调整给药效应绝对值与 HCT8-OR 门槛。[逐项结果](response/threshold_sensitivity.csv)

{sensitivity}

现有数据缺少同一耐药株与亲本背景中对照、两种单扰动和双扰动的完整药物反应，无法估计组合额外增敏量、IC50 变化或逆转概率。需要把组合自身的基础生长影响、干预后蛋白变化与给药带来的额外效应分开验证。"""
    return note,section,{r['pair_key']:r for r in pairs}
