# AI主动学习驱动的“代谢-表观遗传”跨维度合成致死聚焦筛选与奥沙利铂耐药逆转

本课题面向结直肠癌奥沙利铂耐药，围绕代谢重编程与表观遗传重塑之间的组合脆弱性，开展AI主动学习引导的跨通路合成致死聚焦筛选，并通过后续功能验证评价耐药逆转。

**MetaGene是本课题的干实验计算流程。** 计算团队负责整合公开数据、构建预测模型、评价主动学习策略，并交付排序后的**Top500代谢酶×组蛋白修饰酶潜在合成致死基因组合**及逐对解释。医学院团队承接聚焦筛选和代表组合验证，评价组合效应与奥沙利铂敏感性变化，并回传结果供模型更新。当前干实验版本：**sl_joint_2026-12-17**。

整体研究路径：**多源数据整合 → AI预测与主动学习 → 基因组合交付 → 聚焦筛选与耐药逆转验证 → 结果回传与模型更新**。

## 干实验主要结果

**Top500预测协同方向：500/500对的预测dLFC<0，范围为-0.686至-0.413，中位数-0.555。** 该结果表示模型预测的双干预效应低于两单基因效应的加性预期。

- 对38个代谢酶与15个直接组蛋白修饰酶形成的550对未测候选排序，输出Top500、Top30、Priority8及3对代表组合。
- 每对Top500提供预测dLFC、排序分数、单基因状态、背景证据、来源链接和一段生物学解释。
- 12轮回顾性主动学习中，上界策略在2,582条测量记录下平均发现13.67个强协同信号，同预算随机策略约4.67个，是随机策略的约2.93倍。
- 已有运行记录汇总292次模型拟合及149项完整性检查。

## 耐药蛋白标志物筛选

以 **SERPINE1 编码的 PAI-1 为主，ERCC1 为辅**。Top500中有**62对**至少一侧的蛋白丰度与标志物相关。其中49对关联PAI-1，14对关联ERCC1，两者重叠1对。结合单基因条件和协同方向后，**28对**进入标志物短名单（PAI-1关联28对，ERCC1关联0对）。ERCC1相关的14对中，13对单基因测量不完整，1对出现强单基因耗竭。

[标志物短名单](results/markers/marker_shortlist.csv)按两种蛋白各自关联的基因数及协同交付序位排列。排在前面的组合为 **UMPS × HDAC1、PKM × HDAC1、UMPS × KAT7**。PAI-1的关联基因有HDAC1、UMPS。ERCC1的关联基因有PGK1。多个组合共享同一基因的关联证据。仅有通路联系的组合不入围。单基因测量不完整或存在强单基因耗竭的关联组合见[待复核表](results/markers/marker_review.csv)。

蛋白关联来自CPTAC结肠癌组织，耐药背景差异来自GSE299428的RNA数据。两者都不能推断组合会降低PAI-1或恢复药敏。请先确认实际模型中的蛋白基线，再结合奥沙利铂反应评价耐药逆转。方法、方向风险和结果详见[实验汇报第6.1节](results/MetaGene实验汇报.md)。

## 单基因证据对耐药逆转和奥沙利铂增敏的支持

在 550 对候选中，171 对有两侧单基因敲低表达谱，20 对的两个单敲表达谱与两份耐药特征均呈负相关，0 对达到逆转强度门槛。排查无药生长效应后，96 对可评估奥沙利铂增敏线索，1 对的两个基因分别敲除时均呈一致耗竭（DGUOK × HDAC2）。标志物短名单 28 对中，3 对能同时计算两项代理分数，0 对通过全部条件。**没有候选的双基因干预后药敏实测，无法据此确认耐药逆转。**

转录分析检查单基因敲低后表达变化与两份 HT29 耐药特征是否相反。给药分析先排查基础生长影响，再比较奥沙利铂与同期无药条件，另查 HCT8-OR 耐药细胞筛选。组合取两侧中较弱的证据。各项分数独立于主排序，不能解释为双敲的逆转概率。详见[实验汇报第 6.2、6.3 节](results/MetaGene实验汇报.md)。

[标志物短名单逐对复核](results/response/marker_review.csv) · [全部配对](results/response/pair_proxies.csv) · [单基因证据](results/response/gene_evidence.csv) · [阈值敏感性](results/response/threshold_sensitivity.csv)

## 双基因联合干预预测

两项公开研究共提供 289 对实测双基因转录谱。两种图模型与线性加和比较，在同研究内的 4 项比较中有 4 项误差下降，跨研究的 4 项比较中有 2 项下降。本项目 550 对中有 171 对具备两个靶点的 HT29 单基因敲低数据。其中 21 对在三种模型和两份耐药参照下都呈反向趋势，0 对在所有比较中达到 0.10 的探索阈值，0 对同时满足方向一致且优于较强单基因。**模型预测的是表达变化，无法判定双基因干预能否恢复奥沙利铂药敏。**

![三模型与校正对照相对线性加和的误差变化](results/sl/figures/06_joint.png)

图中正值表示预测误差下降。详见[实验报告第 6.4 和 6.5 节](results/MetaGene实验汇报.md)、[同研究及跨研究对比](results/joint/metrics.csv)、[HT29 全部配对](results/joint/ht29_pairs.csv)和[标志物短名单联合预测](results/joint/marker_review.csv)。GEARS 类模型采用项目内的简化实现。两种图模型分别在 THP-1 和 K562 训练，向 HT29 的外推保留两个来源的结果，不参与协同排序。

## 阅读与交接入口

医学院直接访问[MetaGene GitHub仓库](https://github.com/Tairan-Terrian/MetaGene)即可阅读交付内容，无需运行模型。建议顺序：**本README → [实验汇报](results/MetaGene实验汇报.md) → [Top500](results/candidates/top500.csv)／[Top30](results/candidates/top30.csv)／[证据卡](results/candidates/candidate_evidence_cards.md) → [交接说明](docs/CANDIDATE_HANDOFF.md)／[回传模板](results/handoff/measured_feedback_template.csv)**。

| 文件 | 内容 |
|---|---|
| [实验汇报](results/MetaGene实验汇报.md) | 总课题目标与干实验阶段的方法、结果、候选及图表 |
| [标志物短名单](results/markers/marker_shortlist.csv) / [全部配对](results/markers/pair_annotations.csv) | 面向耐药机制讨论，标明关联基因、方向、协同交付名次和单基因条件 |
| [蛋白关联](results/markers/gene_marker_evidence.csv) / [耐药背景RNA](results/markers/resistance_rna.csv) | 有效样本量、相关系数、校正结果和不同耐药模型的表达差异 |
| [Top500](results/candidates/top500.csv) | 排序后的潜在合成致死／协同抑制候选及逐对解释 |
| [Top30](results/candidates/top30.csv) / [证据卡](results/candidates/candidate_evidence_cards.md) | 用于首批候选讨论的多样化短名单 |
| [协同筛选3对代表组合](results/handoff/first_round_representatives.csv) | UCK2 × KAT7、PKM × HDAC1、HK2 × KDM3B |
| [字段字典](results/candidates/data_dictionary.csv) | 分数、区间、单基因条件及来源字段 |
| [研究设计](docs/RESEARCH_DESIGN.md) / [交接说明](docs/CANDIDATE_HANDOFF.md) | 总课题路径、干实验八模块、团队分工与结果回传 |
| [审计记录](results/integrity_audit.json) | 标签、分割、对称性、排序等检查 |

## 如何读懂协同信号

中心化LFC下，`dLFC = LFC_AB − LFC_A − LFC_B`。**dLFC<0表示相对于加性预期的额外抑制，越负表示协同恶化越强。** 对原始未中心化数据，逐重复加回双对照基线。本项目以这一相对效应筛选候选，无须设定绝对致死水平。

模型的主分类头和分类评价使用**dLFC<−1的强协同事件**，连续回归头输出预测dLFC。Top500的预测均值处于−1与0之间，表示模型预测有协同抑制。`synergy_probability`对应前述强协同事件分数，`pred_dlfc`用于阅读预测协同方向与幅度，二者各有用途。

交付顺序综合单基因条件与协同分数。Top500中190对两臂均未触发强单基因耗竭，272对需补充单基因测量，38对作为强单基因背景下的协同抑制扩展；各类独立清单位于`results/candidates`。

## 研究与验证衔接

当前结果为HT29筛选数据上学习得到的模型预测。核心配对属于外推应用，主测试和校准分别有5个、3个强协同阳性；实际组合效应及HCT116-R/SW480-R中的表现通过合作方回传测量继续评价。详细数据覆盖与模型比较集中列在实验汇报中。

## 复现与存储

本GitHub仓库提供实现代码、配置、报告、图表、候选结果、原始与处理后数据、模型权重及逐次运行记录。网页可直接阅读报告和候选；完整克隆前安装Git和Git LFS：

```bash
git lfs install
git clone https://github.com/Tairan-Terrian/MetaGene.git
cd MetaGene
git lfs pull
```

在仓库根目录运行`python scripts/write_sl_documents.py`，可根据已有精简结果重新生成阅读文档；网页阅读无需运行任何程序。

数据、权重和运行记录随仓库提供，大文件由Git LFS管理；交接直接使用GitHub。设备自动选择、指定设备以及修改模型后的独立运行目录见[复现说明](docs/REPRODUCIBILITY.md)。安装[项目依赖](requirements.txt)后按该说明运行；参数见[冻结配置](configs/experiment_sl.json)，当前结果位于`results/sl`。
