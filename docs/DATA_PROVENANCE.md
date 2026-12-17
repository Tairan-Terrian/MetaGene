# 数据来源与固定输入

MetaGene将数据分为三层：**公开研究与数据库来源 → 固定的处理后输入 → 从头训练与结果生成**。当前`sl_joint_2026-12-17`的默认复现从第二层开始：仓库提供本版所用的小型输入快照，重新构建标签、划分数据、训练模型并生成评价、候选、蛋白关联、转录逆转、给药筛选和联合转录预测结果。无需预训练权重、原计算服务器或重新下载大型公共数据库。运行步骤见[复现说明](REPRODUCIBILITY.md)。

## 1. 随仓库提供的29个固定输入

以下文件共同固定基因范围、特征行顺序、网络、标签来源及候选证据。前9项用于建模及候选交付，随后7项用于标志物分析，再有8项用于转录逆转与给药筛选，最后5项用于联合转录预测。文件大小和SHA256见[输入清单](../data/reference/input_manifest.json)，实验参数另见[冻结配置](../configs/experiment_sl.json)。

| 文件 | 数据角色与用途 |
|---|---|
| [HT29_gene_lfc.csv](../data/pairs_sources/HT29_gene_lfc.csv) | 作者公布的基因级LFC矩阵导出表，保留三个生物重复；用于重建逐重复加性残差与监督标签 |
| [HT29_annotations.csv](../data/pairs_sources/HT29_annotations.csv) | 作者实验设计与基因对应表，提供组合、单基因对照、方向及锚点身份 |
| [symbol_mapping.csv](../data/annotations/symbol_mapping.csv) | 本版HGNC符号与别名映射，用于统一标签、设计和基因目录 |
| [model_genes.csv](../data/processed/model_genes.csv) | 固定898个基因及其行顺序；特征矩阵与网络节点均使用这一顺序 |
| [integrated_features.npz](../data/evidence/integrated_features.npz) | 898个基因的1,831维处理后特征，整合通路、功能标记、依赖、表达、通量与组蛋白峰信息及缺失标记；训练时按各分割拟合标准化参数 |
| [graphs.npz](../data/evidence/graphs.npz) | 映射到本版基因目录的独立网络；多图模型使用Reactome、STRING和BioPlex网络 |
| [external_pairs_model_domain.csv](../data/evidence/external/external_pairs_model_domain.csv) | In4mer与Dede研究中落入本模型基因范围的实测配对，供独立评价使用 |
| [genes_annotation.csv](../data/evidence/genes_annotation.csv) | 基因功能、催化证据及代谢酶／直接组蛋白修饰酶分类，确定候选对象范围并支持解释 |
| [candidate_annotations.csv](../data/reference/candidate_annotations.csv) | 候选配对的固定注释与背景证据，用于衔接新训练所得预测、候选排序和逐对解释 |
| [cptac_coad_tumor.cct](../data/reference/markers/cptac_coad_tumor.cct) | [CPTAC-COAD](https://linkedomics.org/cptac-colon/) 的 PNNL 肿瘤 TMT Unshared Log Ratio 表，以基因符号索引。PAI-1 在 97 份样本中有 70 份有效定量 |
| [cptac_pancan_coad.tsv.gz](../data/reference/markers/cptac_pancan_coad.tsv.gz) | [泛癌 COAD 蛋白矩阵](https://www.linkedomics.org/data_download/CPTAC-pancan-COAD/)按 Ensembl ID 去版本映射，ERCC1 有 27/97 份有效定量。文件仅做 gzip 压缩 |
| [identifiers.csv](../data/reference/markers/identifiers.csv) | 从 HGNC 注释提取候选与标志物的 Entrez、Ensembl 标识 |
| [gse299428.csv](../data/reference/markers/gse299428.csv) | 从 [PyDESeq2 结果](../results/drug_evidence/disease_evidence.csv)抽取两种标志物在 HCT116、SW480 的 MD、HD 相对亲本差异及校正 P 值 |
| [reactome.csv](../data/reference/markers/reactome.csv) | 全基因 Reactome 98 通路表中标志物及候选基因成员关系，保留全通路大小 |
| [bioplex.csv](../data/reference/markers/bioplex.csv) | HCT116、293T 两张原始网络中涉及标志物的全部共复合体记录 |
| [sources.json](../data/reference/markers/sources.json) | 标志物原始来源文件及未压缩蛋白矩阵 SHA256 |
| [ht29_kd.csv](../data/reference/response/ht29_kd.csv) | [iLINCS LIB_6](https://www.ilincs.org/help/signatureLibraries/LINCS-consensus-%28CGS%29-gene-knockdown-signatures) 的 HT29 96 h 单基因 shRNA 共识谱，保留 978 个实测 landmark 的 Value_LogDiffExp，数值为标准化差异。靶点及读出均按 Entrez 对齐，PKM2 对应 PKM（5315） |
| [ht29_resistance.csv](../data/reference/response/ht29_resistance.csv) | [GSE76092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76092) 未给药耐药株相对亲本的 limma 结果和 [GSE42387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42387) 奥沙利铂耐药 HT29 相对亲本的芯片差异，不选 SN-38 组 |
| [RKO KO](../data/reference/response/GSE294894_RKO_oxaliplatin_KO.count.txt.gz) | [GSE294894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294894) 原始计数 T0、T20、OXAL |
| [SW620 KO](../data/reference/response/GSE294894_SW620_oxaliplatin_KO.count.txt.gz) | 同研究 T0、T20、OXAL038、OXAL050，两个剂量分别计算 |
| [hct8_or_vitro.csv](../data/reference/response/hct8_or_vitro.csv) | [CDK1 与结直肠癌奥沙利铂耐药研究](https://doi.org/10.1002/advs.202301088) 表 S1，HCT8-OR 体外负向筛选，保留作者给出的排名、基因、CRISPR 分数 |
| [hct8_or_vivo.csv](../data/reference/response/hct8_or_vivo.csv) | [同文表 S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10477855/)，HCT8-OR 体内负向筛选。两表均不把未列基因当作零分，不引入临床样本表 |
| [hct116.csv](../data/reference/response/hct116.csv) | [GSE254136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254136) 中目标基因的单敲给药效果，仅作描述 |
| [response/sources.json](../data/reference/response/sources.json) | 来源文件校验值、iLINCS 共识谱编号和 [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) 签名编号 |
| [wessels.csv](../data/reference/joint/wessels.csv) | THP-1 Cas13d 抑制，Wessels 等，[GSE213957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957)，按条件聚合表达均值 |
| [norman.csv](../data/reference/joint/norman.csv) | K562 CRISPRa 激活，Norman 等，[GSE133344](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)，按条件聚合表达均值 |
| [control_detection.csv](../data/reference/joint/control_detection.csv) | 810 个共同读出在两项研究的对照细胞中的检出率 |
| [priors.csv](../data/reference/joint/priors.csv) | 人类 GO 注释、Reactome 通路和 BioPlex 互作邻域的目标基因相似性 |
| [joint/sources.json](../data/reference/joint/sources.json) | scPerturb 文件来源、原始校验值、筛选参数、保留数量与功能网络来源哈希 |

两张蛋白组表的样本重叠，逐标志物分析，不合并为独立队列。采用第一张表的PAI-1数据是因为其定量覆盖更高，ERCC1仅在第二张表中有记录。来源URL、原始SHA256和分析阈值见[配置](../configs/resistance_markers.json)。完整仓库可用 `python scripts/prepare_sl_marker_inputs.py` 从这两张矩阵和上游注释重新提取上下文并更新固定输入清单，默认训练直接读取已校验的29项输入。

`data/sl/ht29_labels.csv`由前两份HT29来源表结合符号映射重新生成；它是本次运行的产物。`integrated_features.npz`和`graphs.npz`是数据表示，模型参数则在每次训练中重新拟合。

## 2. 标签与基因范围的来源

HT29来源为[COLO1组合筛选研究（DOI：10.1038/s41467-025-67256-9）](https://doi.org/10.1038/s41467-025-67256-9)。作者公开的[基因LFC RDS](https://raw.githubusercontent.com/ibarrioh/DualGuide_COLO1/main/Analysis/ENCORE/input/colo1_plm_GEN.rds)和[设计注释RDS](https://raw.githubusercontent.com/ibarrioh/DualGuide_COLO1/main/Analysis/ENCORE/input/IDs_colo1.rds)分别导出为上述两份CSV。`prepare_pairs.py --convert-rds`保留数值矩阵、设计列名和R对象的列优先布局；`prepare_sl_labels.py`随后按重复和guide位置匹配单基因对照，并计算含共同对照校正的dLFC。

898基因目录来自既有公开组合数据的统一整理。Horlbeck数据采用[NAIAD的K562表](https://raw.githubusercontent.com/NeptuneBio/NAIAD/main/tutorials/data/horlbeck_k562_gamma.csv)与[Jurkat表](https://raw.githubusercontent.com/NeptuneBio/NAIAD/main/tutorials/data/horlbeck_jurkat_gamma.csv)，原始研究DOI为[10.1016/j.cell.2018.06.010](https://doi.org/10.1016/j.cell.2018.06.010)。Norman数据整理保留[gamma表](https://raw.githubusercontent.com/NeptuneBio/NAIAD/main/tutorials/data/norman_gamma.csv)和[GI表](https://raw.githubusercontent.com/NeptuneBio/NAIAD/main/tutorials/data/norman_gi.csv)的来源说明，原始研究DOI为[10.1126/science.aax4438](https://doi.org/10.1126/science.aax4438)。本版SL监督任务使用HT29标签；其他来源在基因目录构建与历史数据整理中的角色见[配对来源定义](../data/pairs_sources/source_definitions.json)。

## 3. 特征、网络与候选证据的来源

| 来源 | 本项目中的用途 | 公开入口与本地溯源记录 |
|---|---|---|
| HGNC、Reactome、EpiFactors | 统一基因符号、通路特征和代谢／表观遗传功能目录 | [HGNC完整表](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt)、[Reactome通路文件](https://reactome.org/download/current/ReactomePathways.gmt.zip)、[Reactome人类事件层级](https://reactome.org/ContentService/data/eventsHierarchy/9606)、[EpiFactors 2.1](https://epifactors.autosome.org/public_data/v2.1/EpiGenes_main.csv)；[注释来源清单](../data/annotations/source_manifest.json) |
| UniProt、GO与人工审定 | 审查催化功能，区分代谢酶、直接组蛋白修饰酶及其他调控因子 | [UniProt查询批次清单](../data/evidence/sources/uniprot_download_manifest.json)、[严格注释清单](../data/evidence/annotation_source_manifest.json)；EpiFactors论文DOI：[10.1093/nar/gkac989](https://doi.org/10.1093/nar/gkac989) |
| DepMap 24Q4 Public | 基因依赖及细胞背景特征 | DOI：[10.25452/figshare.plus.27993248.v1](https://doi.org/10.25452/figshare.plus.27993248.v1)；[GeneEffect文件](https://ndownloader.figshare.com/files/51064667)、[Model文件](https://ndownloader.figshare.com/files/51065297) |
| TCGA-COAD、GSE132465 | 肿瘤／正常组织表达与CRC单细胞表达摘要 | [UCSC Xena表达文件](https://tcga.xenahubs.net/download/TCGA.COAD.sampleMap/HiSeqV2.gz)、[GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465)；处理方式见[整合输入说明](../data/evidence/integrated_input_manifest.json) |
| STRING 12.5、BioPlex | 独立网络特征 | [STRING 12.5映射接口](https://version-12-5.string-db.org/api/tsv/get_string_ids)、[BioPlex HCT116网络](https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv)、[BioPlex 293T网络](https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv)；BioPlex论文DOI：[10.1016/j.cell.2021.04.011](https://doi.org/10.1016/j.cell.2021.04.011) |
| HCT116/OxR代谢模型 | 作者模型的通量可行范围，经生长归一化和基因映射后形成特征 | DOI：[10.3390/cancers13164130](https://doi.org/10.3390/cancers13164130)；[作者仓库固定提交](https://github.com/HAHerrmann/Hct116_DrugRes/tree/3ba911ee3b931e0909add599beba48bdca9f69a9) |
| GSE138654组蛋白图谱 | H3K4me3、H3K27ac、H3K27me3峰的基因级描述 | [GSE138654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138654)，样本GSM4115600–GSM4115605；与通量一起记录在[通量与表观组清单](../data/evidence/flux_epigenome_manifest.json) |
| HT29单基因辅助证据 | 候选单基因效应分层 | 作者公开的[control-scaled效应](https://raw.githubusercontent.com/ibarrioh/DualGuide_COLO1/main/Analysis/ENCORE/input/colo1_plm_scale.rds)与[SCORE单基因LFC](https://raw.githubusercontent.com/ibarrioh/DualGuide_COLO1/main/Analysis/ENCORE/input/SCORE_median_lfc.rds)；[处理说明](../data/evidence/feature_manifest.json) |
| 耐药表达及单基因药物筛选 | 候选背景证据与功能讨论 | GSE76092、GSE299428、GSE289766、GSE42387、GSE254136；[耐药分析来源](../results/disease/source_manifest.json)与[表达效应整理记录](../results/drug_evidence/source_manifest.json) |
| In4mer与Dede | 独立配对评价 | 论文DOI：[10.1038/s41467-024-47795-3](https://doi.org/10.1038/s41467-024-47795-3)、[10.1186/s13059-020-02173-2](https://doi.org/10.1186/s13059-020-02173-2)；[外部来源清单](../data/evidence/external/source_manifest.json)记录Figshare文件44435639、44435633及各来源的命中定义 |

DepMap、TCGA、单细胞、通量、组蛋白峰、hg19参考注释及STRING的25份获取记录集中在[公共输入获取清单](../data/evidence/requested_sources/acquisition_manifest.json)，包含文件名、URL、字节数、SHA256和获取时间。该清单用于追溯特征来源；默认复现读取29个固定输入。

## 4. 人工审定与版本选择

[代谢功能审定表](../data/evidence/metabolic_adjudication.csv)和[染色质功能审定表](../data/evidence/chromatin_adjudication.csv)随仓库保留。它们记录催化功能、分类理由及引用，是定义研究对象的可审查决策输入。`annotate_strict.py`结合这些表与公开注释生成`genes_annotation.csv`。

本版使用Reactome 98、EpiFactors 2.1、UniProt 2026_03及GO的2026-07-26记录。动态接口会继续更新：2026-11-05审查时，UniProt已返回2026_04，其首批内容与本版快照不同。因此，当前版本训练固定使用已处理的输入；研究者更新公共注释时，应建立新的数据版本并保存新的来源与哈希。

## 5. 研究者可以修改什么

- **比较模型与训练策略**：修改模型代码或实验配置，保留输入快照，重新训练并比较评价结果。具体运行与输出约定见[复现说明](REPRODUCIBILITY.md)。
- **修改候选对象或生物学解释**：先审查两份人工决策表及`genes_annotation.csv`，再更新候选注释。基因范围变化时，同步维护基因目录、特征行顺序和网络节点映射。
- **加入新实测组合**：保留单A、单B、双干预、对照、细胞背景和重复信息，按本版标签定义处理；先评价当前预测，再纳入新版本训练。
- **更新公共数据**：复用下列上游脚本与来源清单，保存下载校验值和处理参数，生成新输入快照后重新训练。

## 6. 上游处理脚本

| 脚本 | 对应处理环节 |
|---|---|
| `prepare_annotations.py` | HGNC符号映射、Reactome通路、EpiFactors目录 |
| `prepare_pairs.py`、`assemble_data.py` | 作者RDS转换、配对整理、基因域和基础通路表示 |
| `annotate_strict.py` | 结合公开注释和人工决策定义代谢酶与组蛋白修饰酶范围 |
| `prepare_features.py` | BioPlex网络与作者单基因辅助证据 |
| `acquire_requested_sources.py` | 获取DepMap、TCGA、单细胞、通量、组蛋白峰和STRING等公共输入 |
| `prepare_flux_epigenome.py`、`prepare_integrated_inputs.py` | 生成多组学基因摘要、整合特征和网络 |
| `prepare_disease.py`、`prepare_resistance.py` | 耐药背景表达与药物筛选证据 |
| `prepare_external.py` | 独立In4mer／Dede组合评价数据 |
| `fetch_sl_signatures.py`、`prepare_sl_response_inputs.py` | 可选的来源提取和校验。默认复现直接使用固定表 |
| `screen_sl_response.py`、`oxa_sl_evidence.py` | 单靶点转录逆转、用药效应及组合证据完整性分析 |
| `prepare_sl_joint.py`、`benchmark_sl_joint.py`、`joint_sl_models.py` | 聚合公开双基因转录数据，训练并验证联合表达预测，向 HT29 外推 |
| `prepare_sl_marker_inputs.py`、`screen_sl_markers.py` | 提取两种标志物的来源证据，计算蛋白丰度关联及分层短名单 |
| `prepare_sl_labels.py` | 从固定HT29来源表重建本版dLFC标签 |

这些脚本保留了各环节的处理方法。完整上游更新需要按来源准备文件、衔接处理顺序并选择注释版本；当前默认复现入口直接从固定输入开始，从头训练模型并重新生成本版结果。

## 重建转录和给药分析的固定输入

默认复现不需要联网查询 iLINCS 或读取原始补充工作簿。更新上游数据时，先在完整仓库安装可选依赖 `xlrd==2.0.2`。以下命令仅需两张 GEO 计数表、两份元数据、研究补充表和 iLINCS 单基因共识谱，不下载整个 LINCS 表达矩阵。重建会替换派生输入和清单，应在独立副本中执行。

```bash
set -euo pipefail
src=reproductions/response_sources
mkdir -p "$src"
for cell in RKO SW620; do
  f="GSE294894_${cell}_oxaliplatin_KO.count.txt.gz"
  curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294894/suppl/$f" -o "$src/$f"
done
for kind in gene sig; do
  f="GSE92742_Broad_LINCS_${kind}_info.txt.gz"
  curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/$f" -o "$src/$f"
done
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC10477855.1/ADVS-10-2301088-s002.xls -o "$src/ADVS-10-2301088-s002.xls"
tail -n +2 data/reference/markers/identifiers.csv | cut -d, -f1 | grep -vE '^(ERCC1|SERPINE1)$' | python scripts/fetch_sl_signatures.py | tar -xf - -C "$src"
python scripts/prepare_sl_response_inputs.py "$src"
python scripts/reproduce.py --check-only
```

iLINCS 的动态查询可能随数据库版本改变，保留固定快照及校验值可避免这种变动影响同版复现。GSE76092 和 GSE42387 采用仓库中的上游结果，给药与无药的直接对照取自 GSE294894。GSE76092 两细胞状态的给药剂量不同，未用于估计增敏。详见[阈值配置](../configs/response.json)与[实验报告](../results/MetaGene实验汇报.md)。

## 重建双基因转录谱和功能图

本版固定表按 [scPerturb v1.4](https://doi.org/10.5281/zenodo.13350497) 数据集和干预标签聚合。两份 H5AD 合计约 918 MB，默认复现无需下载。原始计数按细胞文库归一化，以 log1p 后的条件均值与对照作差。无序靶点对合并后要求单、双扰动均至少 15 个细胞。排除项目基因、两个标志物和任一来源的干预靶点，要求两份对照各至少 1% 检出。保留的读出无须在测试组合中表现差异。

功能先验按 [Gene Ontology 人类注释](https://geneontology.org/docs/download-go-annotations/)的生物过程和分子功能正向注释、Reactome 成员和 BioPlex 相互作用伙伴分别计算 Jaccard 相似度，BioPlex 直接互作取 1。所用 GOA 文件的 GOC 生成日期为 2026-05-21。[固定清单](../data/reference/joint/sources.json)记录原文件 SHA256。公开的 current 链接可能随版本变化，重建时请比较哈希。默认训练使用仓库内冻结的相似表。来源研究和目标背景的基因图均按自身已知单基因谱构建，双扰动真值不会用于建图。

以下为选做的上游重建步骤，会覆盖联合转录输入及固定输入清单。请在完整副本中执行。

```bash
set -euo pipefail
python -m pip install anndata==0.11.4
src=reproductions/joint_sources
mkdir -p "$src"
for f in WesselsSatija2023.h5ad NormanWeissman2019_filtered.h5ad; do
  curl -fsSL "https://zenodo.org/records/13350497/files/$f?download=1" -o "$src/$f"
done
curl -fsSL https://current.geneontology.org/annotations/goa_human.gaf.gz -o "$src/goa_human.gaf.gz"
python scripts/prepare_sl_joint.py "$src"
python scripts/reproduce.py --check-only
```

参考方法见 [GEARS](https://www.nature.com/articles/s41587-023-01905-6)、[加和基准研究](https://www.nature.com/articles/s41592-025-02772-6)及[校正和评价研究](https://www.nature.com/articles/s41587-026-03307-w)。项目内 GEARS 类网络为简化实现，读出面板、划分和指标与论文有差异，数值不能直接横向排名。
