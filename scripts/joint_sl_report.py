"""Render the joint-transcription analysis using only archived summary records."""
import csv
import json


def joint_text(root,table):
    out=root/'results/joint'
    s=json.loads((out/'summary.json').read_text())
    cfg=s['config']
    def read(name):
        with (out/name).open() as f:
            return list(csv.DictReader(f))
    stats=read('metrics.csv')
    rows=read('ht29_pairs.csv')
    positive=[r for r in rows if r['marker_rank'] and r['all_directions']=='True']
    names='、'.join(r['metabolic_gene']+' × '+r['chromatin_gene'] for r in positive) or '无'
    w,n=s['studies']['wessels'],s['studies']['norman']
    h,m=s['ht29'],s['markers']
    models={'additive':'线性加和','gears_like':'GEARS 类','metagene':'MetaGene 多关系图',
            'scaled_sum':'校正对照 · 缩放','affine_sum':'校正对照 · 缩放和偏移'}
    lookup={(r['source'],r['study'],r['model']):r for r in stats}
    def comparison(external):
        rows=[]
        for source in ['wessels','norman']:
            dest=({'wessels':'norman','norman':'wessels'}[source] if external else source)
            for model,title in models.items():
                r=lookup[source,dest,model]
                label=(source.title()+' → '+dest.title()) if external else dest.title()
                rows.append([label,title,r['pairs'],f"{float(r['rmse']):.5f}",f"{float(r['pearson']):.3f}",
                             '参照' if model=='additive' else f"{float(r['improvement_pct']):+.1f}%"])
        return table(['训练 → 评估' if external else '研究','方法','组合数','平均 RMSE ↓','平均相关 ↑','相对加和的误差降幅'],rows)
    main=('gears_like','metagene')
    sources=('wessels','norman')
    within=sum(float(lookup[a,a,k]['improvement_pct'])>0 for a in sources for k in main)
    cross=sum(float(lookup[a,b,k]['improvement_pct'])>0 for a in sources for b in sources if a!=b for k in main)
    note=(f"两项公开研究共提供 {w['pairs']+n['pairs']} 对实测双基因转录谱。两种图模型与线性加和比较，"
          f"在同研究内的 4 项比较中有 {within} 项误差下降，跨研究的 4 项比较中有 {cross} 项下降。"
          f"本项目 {h['total']} 对中有 {h['covered']} 对具备两个靶点的 HT29 单基因敲低数据。"
          f"其中 {h['all_directions']} 对在三种模型和两份耐药参照下都呈反向趋势，"
          f"{h['all_at_threshold']} 对在所有比较中达到 {cfg['direction_threshold']:.2f} 的探索阈值，"
          f"{h['direction_and_gain']} 对同时满足方向一致且优于较强单基因。"
          "**模型预测的是表达变化，无法判定双基因干预能否恢复奥沙利铂药敏。**")
    def result_string(a,b):
        best=min(models,key=lambda k:float(lookup[a,b,k]['rmse']))
        return f"{a.title()} 迁到 {b.title()} 时，{models[best]}的平均误差最低"
    def model_record(k):
        covered=[r for r in rows if r['joint_covered']=='True']
        directions=[r for r in covered if float(r[k+'_min'])>0]
        return [models[k],len(directions),sum(float(r[k+'_gain_vs_single'])>0 for r in directions),
                f"{max((float(r[k+'_min']) for r in covered),default=0):.3f}"]
    by_model=table(['模型','均为反向趋势','还优于较强单基因','最高保守分数'],
                   [model_record(k) for k in ('additive',*main)])
    selected=[r for r in rows if r['all_directions']=='True']
    growth=sum(r['oxa_status']=='baseline_review' for r in selected)
    drug=sum(r['oxa_status']=='both_depleted' for r in selected)
    limits=('这些配对未给药时也有明显耗竭，需要排查基础生长影响。'
            if positive and all(r['oxa_status']=='baseline_review' for r in positive) else '')
    marker_table=table(['短名单名次','组合','加和','GEARS 类','MetaGene','各模型均反向','各模型均反向且优于单基因'],
        [[int(float(r['marker_rank'])),r['metabolic_gene']+' × '+r['chromatin_gene'],
          *[f"{float(r[k+'_min']):.3f}" for k in list(models)[:3]],
          '是' if r['all_directions']=='True' else '否','是' if r['direction_and_gain']=='True' else '否']
         for r in read('marker_review.csv') if r['joint_covered']=='True'])
    section=f"""### 6.4 双基因联合扰动的转录预测与验证

{note}

**第一步，检验能否从两份单基因表达谱预测真实双扰动。** [Wessels 等的 THP-1 Cas13d 敲低研究](https://www.nature.com/articles/s41592-022-01705-x)有 {w['cells']:,} 个细胞，{w['controls']:,} 个对照、{w['singles']} 个单靶点和 {w['pairs']} 个双靶组合。[Norman 等的 K562 CRISPRa 激活研究](https://pubmed.ncbi.nlm.nih.gov/31395745/)有 {n['cells']:,} 个细胞，{n['controls']:,} 个对照、{n['singles']} 个单靶点和 {n['pairs']} 个双靶组合。两项研究都没有覆盖本项目的目标配对，也没有相应给药终点。分析采用 [scPerturb v1.4](https://zenodo.org/records/13350497) 的计数和干预标签，实际组合数取决于过滤规则。

每个细胞按完整文库归一到 10,000 后取自然对数 log1p。按无序干预条件求均值，减去本研究对照均值，得到表达变化 Δ。保留至少 {cfg['min_cells']} 个细胞、两侧都有对应单扰动的组合。读出限于 HT29 与两项研究共享且两项对照中检出率均不低于 {cfg['min_control_detection']:.0%} 的基因，剔除全部干预靶点、项目靶点及 SERPINE1、ERCC1，保留 {s['panel_size']} 个基因。选取读出时不使用测试组合差异。

| 主模型 | 用于预测的证据 | 如何得到双基因表达变化 |
|---|---|---|
| 线性加和 | 同背景实测单扰动 | ΔA + ΔB，无需双扰动训练 |
| GEARS 类简化模型 | GO 功能相似图和按单扰动建立的读出相关图 | 图传播、对称求和和非线性解码，在加和基础上学习修正量 |
| MetaGene 多关系图 | GO、Reactome、BioPlex 和单扰动谱相似性 | 复用项目门控图编码器，合并两侧特征的和、绝对差与乘积，学习修正量 |

GEARS 类模型借鉴[原论文](https://www.nature.com/articles/s41587-023-01905-6)的图结构，采用项目自己的表达输入与残差解码器，未运行官方实现。两个图模型均使用真实双扰动训练。为检验误差下降能否用简单校正解释，另用训练折拟合两项对照，一项仅调整加和的整体幅度，另一项再允许每个读出基因有固定偏移。

**同研究内的未见配对测试。** 所有单扰动可见。每个无序组合只在一个测试折出现，{cfg['folds']} 折轮换，其中一折测试、一折验证，其余用于训练。图模型按验证集误差早停，并平均 {len(cfg['seeds'])} 个固定种子的预测。评价单位为组合。RMSE 是各组合在共同读出上的均方根误差再取平均，越低越好。相关为预测与实测表达变化的逐对 Pearson 相关再取平均。降幅以同一测试集的加和误差为分母，负数表示误差上升。

{comparison(False)}

**换研究后能否沿用？** 只用来源研究的双扰动训练，冻结权重，利用目标研究已知单扰动重建图和尺度。目标研究的双扰动仅用于评分。该实验同时改变细胞背景与干预方式，不能区分两者的影响。

{comparison(True)}

![双基因表达预测相对线性加和的误差变化](sl/figures/06_joint.png)

图中零线代表直接加和，正值表示误差下降。{result_string("wessels","norman")}。{result_string("norman","wessels")}。**仅凭同研究内的成绩，无法确认模型在 HT29 上的准确性。** 误差降低可能包含降噪、共同响应或平台效应，不能单独证明真实基因交互。详见[汇总指标](joint/metrics.csv)、[逐对误差](joint/pair_metrics.csv)、[折分配](joint/splits.csv)和[训练记录](joint/training.csv)。表中区间按配对重采样 {cfg['bootstrap']} 次，仅作探索性描述，共享基因和训练折会引入相关性。

### 6.5 HT29 联合干预的探索性外推

第 6.2 节要求两个单基因各自呈反向变化，此处直接比较模型预测的联合表达谱与耐药特征。两处使用的基因面板和判断条件均不同，计数不可相加。单敲不通过也可计算联合预测。两套外部研究分别训练的模型只接触 HT29 已知的单基因敲低数据。相对于有敲低谱的 HT29 靶点，Wessels 的重合靶点为 {', '.join(w['overlap']) or '无'}，Norman 为 {', '.join(n['overlap']) or '无'}。研究间的有限重叠和干预方式差异限制外推。

对每份预测分别计算与 [GSE76092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76092) 和 [GSE42387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42387) 耐药参照的负 Spearman 相关。下表每项取两份参照中的较低分，图模型再取两个训练来源中的较低分。正值仅表示表达趋势相反。比较较强单基因时，逐参照分别要求组合分数大于 A、B 两个单敲分数。各研究按单扰动矩阵的均方根独立缩放。HT29 的干预数据来自普通 HT29，模型没有在耐药细胞双扰动上训练。未将 iLINCS 标准化读数直接与耐药 log₂FC 相加。

| 范围 | 总数 | 可评估 | 所有方向一致 | 均达到 {cfg['direction_threshold']:.2f} | 方向一致且均优于较强单基因 |
|---|---|---|---|---|---|
| 全部 | {h['total']} | {h['covered']} | {h['all_directions']} | {h['all_at_threshold']} | {h['direction_and_gain']} |
| 标志物短名单 | {m['total']} | {m['covered']} | {m['all_directions']} | {m['all_at_threshold']} | {m['direction_and_gain']} |

{by_model}

在方向一致的 {h['all_directions']} 对中，{growth} 对因无药时已明显耗竭需要复核，{drug} 对同时满足第 6.3 节的两侧给药耗竭要求。以下仅展示有完整输入的标志物短名单配对。

{marker_table}

短名单中方向一致的配对为 **{names}**。{limits}方向一致不能单独作为增敏阳性依据。DGUOK × HDAC2 缺少 DGUOK 敲低表达谱，继续列为无法评价。缺少数据的 {h['total']-h['covered']} 对完整保留，未填零或降为阴性。详见[全部候选](joint/ht29_pairs.csv)和[标志物复核](joint/marker_review.csv)。

**药敏结论的边界。** [GSE294894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294894) 与 [HCT8-OR 筛选](https://pmc.ncbi.nlm.nih.gov/articles/PMC10477855/)提供单基因给药读数，不能校准这些配对的双基因药效。已有研究还观察到 [PKM2 敲低的药敏方向随细胞系变化](https://doi.org/10.1371/journal.pone.0123830)。本分析未改变协同排序，未计算双基因 IC50、药敏恢复百分比、干预后蛋白丰度或逆转概率。组合药敏仍需在匹配耐药与亲本背景下，通过单独和联合干预、给药和未给药的药物反应数据验证。"""
    return s,note,section
