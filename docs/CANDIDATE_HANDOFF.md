# 干实验交付说明：潜在合成致死基因组合

所属课题：**AI主动学习驱动的“代谢-表观遗传”跨维度合成致死聚焦筛选与奥沙利铂耐药逆转**。

本说明用于计算团队向医学院团队移交基因组合。计算团队交付排序候选、预测结果、生物学解释及结果回传接口；医学院团队衔接聚焦筛选和代表组合验证，评价协同效应及奥沙利铂敏感性变化。实测结果回传后用于模型评价和下一轮主动学习。

统一交付入口为[MetaGene GitHub仓库](https://github.com/Tairan-Terrian/MetaGene)，网页阅读无需运行模型。建议依次查看[README](../README.md)、[实验汇报](../results/MetaGene实验汇报.md)、[Top500](../results/candidates/top500.csv)／[Top30](../results/candidates/top30.csv)／[证据卡](../results/candidates/candidate_evidence_cards.md)，再按本说明使用[回传模板](../results/handoff/measured_feedback_template.csv)。完整数据、权重和运行记录按README中的Git LFS步骤获取。

## 本次交付

版本：sl_markers_basic_2026-12-17。[Top500](../results/candidates/top500.csv)中500/500对预测dLFC<0，范围-0.711至-0.310，即模型预测双干预产生低于单基因加性预期的适应性变化。每对提供分数、单基因条件、背景证据、功能来源及生物学解释。

首批讨论使用[Top30](../results/candidates/top30.csv)、[逐对证据卡](../results/candidates/candidate_evidence_cards.md)与[首轮代表组合](../results/handoff/first_round_representatives.csv)。

## 耐药相关蛋白标志物与首轮代表组合

Top30 中有 **5 对组合带标注，均关联 PAI-1**。

| Top30 序号 | 候选组合 | 耐药相关标志物 | 关联靶点 | 首轮代表序号 |
|---|---|---|---|---|
| 5 | PKM × HDAC1 | PAI-1 | HDAC1 | 1 |
| 15 | UMPS × KAT6A | PAI-1 | UMPS | 2 |
| 17 | NAMPT × HDAC1 | PAI-1 | HDAC1 | 3 |
| 19 | ADK × HDAC1 | PAI-1 | HDAC1 | — |
| 21 | UMPS × PHF8 | PAI-1 | UMPS | — |

从 Top30 中选取有蛋白标志物关联、两侧单基因测量完整且均无强耗竭、预测 dLFC < 0 的组合。最多选 3 对，优先覆盖更多不同的关联靶点，再覆盖更多不同的基因。条件相同时按 Top30 原序号择优。Priority8 按协同排序与多样性单独选取。

PKM × HDAC1 和 NAMPT × HDAC1 共用 HDAC1 的关联证据。UMPS × KAT6A 的 PAI-1 关联来自 UMPS，KAT6A 的蛋白数据有限。

[逐对关联表](../results/markers/top30_marker_links.csv)按 Top30 原序号列出有标注的组合。首轮代表序号对应[代表组合表](../results/handoff/first_round_representatives.csv)。

[带标注的组合表](../results/handoff/500_pair_targets.csv)保留 Top500 原顺序。候选表中每对组合只占一行。`protein_marker` 列汇总两个靶点关联的标志物，同名只记一次。横线（—）表示当前没有标注，不能据此判定组合无效。具体的相关方向、样本数和数据覆盖情况见靶点统计表。以 Top500 第 364 位的 PGK1 × HDAC1 为例，同一个单元格显示 `PAI-1 / ERCC1`。这对组合缺少部分单基因测量，保留在总表中。详见[靶点统计表](../results/markers/gene_marker_evidence.csv)。

负相关表示在不同肿瘤样本中，靶蛋白丰度越高，标志物丰度往往越低。这不能推断敲低靶点会降低标志物，也不能证明组合能逆转耐药。

## 字段与选择顺序

| 字段 | 含义 |
|---|---|
| protein_marker | PAI-1、ERCC1、PAI-1 / ERCC1 或 — |
| representative_rank | 代表组合在首轮清单中的序号 |
| pred_dlfc | 预测的加性残差；负值为协同抑制，越负额外效应越强 |
| synergy_probability | HT29 dLFC<−1强协同事件的校准分数 |
| delivery_rank | 综合单基因条件与协同分数的交付顺序 |
| synergy_rank | 纯分类模型分数顺序 |
| dlfc_pi90_lower / upper | 由校准残差得到的名义90%预测区间 |
| seed_score_sd / seed_dlfc_sd | 多次训练的优化随机性 |

完整说明见[字段字典](../results/candidates/data_dictionary.csv)。Top30在交付顺序上加入每个基因最多3次的多样性条件。

## 单基因分层与生物学讨论

Top500中190对两臂均未触发强单基因耗竭，272对需补充单基因测量，38对作为强单基因背景的协同抑制扩展。独立清单为[单基因初筛兼容](../results/candidates/single_compatible_candidates.csv)、[测量待补充](../results/candidates/single_evidence_missing_candidates.csv)和[强单基因扩展](../results/candidates/strong_single_synergy_extension.csv)。功能来源用于解释两臂各自的催化角色，背景数据用于讨论细胞模型的相关性。

本次交付为模型预测候选；合作方的双干预测量用于确认配对效应，匹配亲本与耐药背景用于评价耐药相关性。

## 容量安排与结果回传

[500配对靶点表](../results/handoff/500_pair_targets.csv)定义基因级对象；[1,000容量草案](../results/handoff/1000_slot_capacity_draft.csv)安排500个首设计、450个次设计和50个控制占位，guide设计由合作方衔接。

[回传模板](../results/handoff/measured_feedback_template.csv)记录配对键、两臂基因、细胞模型、亲本/耐药状态、药物条件、重复、单A/单B/双干预及对照LFC、标尺、质控和数据来源。未中心化LFC按每个重复计算`double − single_A − single_B + control`；已中心化数据的对照项为0。保留生物重复层级，用重复测量评价统计支持。

新数据首先用于评价本版预测，随后纳入下一轮学习。GitHub统一管理代码、配置、报告、图表、候选结果、数据、模型权重和运行记录；大文件使用Git LFS，交接直接使用仓库。
