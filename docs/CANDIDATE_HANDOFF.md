# 干实验交付说明：潜在合成致死基因组合

所属课题：**AI主动学习驱动的“代谢-表观遗传”跨维度合成致死聚焦筛选与奥沙利铂耐药逆转**。

本说明用于计算团队向医学院团队移交基因组合。计算团队交付排序候选、预测结果、生物学解释及结果回传接口；医学院团队衔接聚焦筛选和代表组合验证，评价协同效应及奥沙利铂敏感性变化。实测结果回传后用于模型评价和下一轮主动学习。

统一交付入口为[MetaGene GitHub仓库](https://github.com/Tairan-Terrian/MetaGene)，网页阅读无需运行模型。建议依次查看[README](../README.md)、[实验汇报](../results/MetaGene实验汇报.md)、[Top500](../results/candidates/top500.csv)／[Top30](../results/candidates/top30.csv)／[证据卡](../results/candidates/candidate_evidence_cards.md)，再按本说明使用[回传模板](../results/handoff/measured_feedback_template.csv)。完整数据、权重和运行记录按README中的Git LFS步骤获取。

## 本次交付

版本：sl_joint_2026-12-17。[Top500](../results/candidates/top500.csv)中500/500对预测dLFC<0，范围-0.686至-0.413，即模型预测双干预产生低于单基因加性预期的适应性变化。每对提供分数、单基因条件、背景证据、功能来源及生物学解释。

首批讨论使用[Top30](../results/candidates/top30.csv)、[逐对证据卡](../results/candidates/candidate_evidence_cards.md)与[3对代表组合](../results/handoff/first_round_representatives.csv)：UCK2 × KAT7、PKM × HDAC1、HK2 × KDM3B。

## 耐药标志物讨论

Top500中有**62对**至少一侧的蛋白丰度与标志物相关。其中49对关联PAI-1，14对关联ERCC1，两者重叠1对。结合单基因条件和协同方向后，**28对**进入标志物短名单（PAI-1关联28对，ERCC1关联0对）。ERCC1相关的14对中，13对单基因测量不完整，1对出现强单基因耗竭。 见[标志物短名单](../results/markers/marker_shortlist.csv)和[待复核表](../results/markers/marker_review.csv)。标志物筛选与协同排序用途不同。先看SERPINE1编码的PAI-1，再看ERCC1。首要核实蛋白基线与药敏变化，不能按组织相关系数推断干预方向。

在[全部配对标注](../results/markers/pair_annotations.csv)中，`marker_rank`仅对入围组合赋值。`*_arms`列出关联侧，`*_n`为关联侧数，`*_testable`为可检验侧数。`*_evidence`记录ρ、BH q和有效样本量，`direction_caution`提示方向风险。逐基因表中`not_evaluable`表示无法检验，`below_cutoff`表示可检验但未达阈值。配对的`none_passing`包括这两种情况。

## 如何判断组合是否值得进一步验证

在 550 对候选中，171 对有两侧单基因敲低表达谱，20 对的两个单敲表达谱与两份耐药特征均呈负相关，0 对达到逆转强度门槛。排查无药生长效应后，96 对可评估奥沙利铂增敏线索，1 对的两个基因分别敲除时均呈一致耗竭（DGUOK × HDAC2）。标志物短名单 28 对中，3 对能同时计算两项代理分数，0 对通过全部条件。**没有候选的双基因干预后药敏实测，无法据此确认耐药逆转。**

[短名单复核](../results/response/marker_review.csv)保留标志物顺序。[全部配对](../results/response/pair_proxies.csv)按原交付顺序列出。inverse_proxy 取两侧在两项 HT29 研究中四个负相关值的最小值。oxa_proxy 取两侧在三个给药条件下校正 log₂ 比值取负后的最小值。hct8_or_proxy 单列耐药背景负向筛选证据，缺项留空。三列均是单基因证据的保守汇总。

oxa_status 为 baseline_review 时，至少一个单敲在无药条件已明显耗竭。incomplete 表示覆盖不足，discordant 表示条件间方向冲突，both_depleted 表示两侧单独给药筛选均符合耗竭标准。joint_priority 仅标注符合全部条件的配对。未通过时先查原因，缺测不代表无效。pair_outcome 标为 unmeasured 表示尚无双基因药敏结果。详见[实验汇报](../results/MetaGene实验汇报.md)。

## 联合表达预测

两项公开研究共提供 289 对实测双基因转录谱。两种图模型与线性加和比较，在同研究内的 4 项比较中有 4 项误差下降，跨研究的 4 项比较中有 2 项下降。本项目 550 对中有 171 对具备两个靶点的 HT29 单基因敲低数据。其中 21 对在三种模型和两份耐药参照下都呈反向趋势，0 对在所有比较中达到 0.10 的探索阈值，0 对同时满足方向一致且优于较强单基因。**模型预测的是表达变化，无法判定双基因干预能否恢复奥沙利铂药敏。**

[联合预测表](../results/joint/ht29_pairs.csv)保留原交付顺序。[标志物复核表](../results/joint/marker_review.csv)按标志物名次排列。joint_covered 表示两个靶点均有 HT29 干预表达谱。各模型的 min 列取负相关分数中的最小值。all_directions 要求全部分数为正，direction_and_gain 还要求在每项比较中超过两个单基因。single_evidence_priority 沿用单基因证据的原判定，drug_reversal 标为 unmeasured。组合给药效应未实测。

## 字段与选择顺序

| 字段 | 含义 |
|---|---|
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

每个蛋白、干预组和重复单独记录。用 `matched_reference_id` 连接匹配参照，`perturbation` 标记组别，`protein_marker` 记录PAI-1或ERCC1。注明测量方法、样本类型、蛋白数值、单位和归一化方式，用 `response_metric`、`response_value`、`response_unit` 记录药敏终点。缺失值留空。区分未给药基础生长抑制和药物特异性增敏。

新数据首先用于评价本版预测，随后纳入下一轮学习。GitHub统一管理代码、配置、报告、图表、候选结果、数据、模型权重和运行记录；大文件使用Git LFS，交接直接使用仓库。
