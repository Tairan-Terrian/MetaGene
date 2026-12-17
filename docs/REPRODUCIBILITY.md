# 完整获取与复现

本仓库同时提供已完成的参考结果和生成这些结果的实现。原始数据快照、处理后输入、训练记录、模型权重、候选清单和报告均随仓库保存；大文件使用Git LFS。

## 获取项目

```bash
git lfs install
git clone https://github.com/Tairan-Terrian/MetaGene.git
cd MetaGene
git lfs pull
```

医学院可直接阅读[实验报告](../results/MetaGene实验汇报.md)、[Top500](../results/candidates/top500.csv)和[交接说明](CANDIDATE_HANDOFF.md)。研究者完整克隆后，可使用已有模型继续分析，也可在独立目录重新训练。

## 安装环境与核对输入

本版计算环境为Python 3.10.20、PyTorch 2.6.0+cu124、CUDA 12.4和两张RTX 3090。其余依赖固定在[复现依赖](../requirements-reproduce.txt)。新建环境后运行：

```bash
python -m pip install -r requirements-reproduce.txt
python scripts/reproduce.py --check-only
```

输入检查对照[29个固定输入的SHA256清单](../data/reference/input_manifest.json)。这些文件包含HT29标签源表、基因顺序、特征、网络、独立测试数据和候选静态注释，两种标志物的蛋白组和背景证据、转录逆转与给药筛选输入、双基因扰动基准和功能先验，合计约34.2 MB。固定输入不含预训练参数。数据角色、公开来源和人工审定记录见[数据溯源说明](DATA_PROVENANCE.md)。

## 单独复算标志物、给药筛选和联合表达预测

```bash
python -m unittest discover -s tests -v
python scripts/screen_sl_markers.py
python scripts/screen_sl_response.py
python scripts/benchmark_sl_joint.py
python scripts/audit_sl.py --device cpu
python scripts/make_sl_report.py
python scripts/finalize_sl_release.py
```

以上命令针对完整仓库中已完成的模型结果。保留协同模型和交付顺序，刷新 `results/markers/`、`results/response/` 和 `results/joint/`。联合转录预测使用 CPU 单线程重新拟合两种图模型，并覆盖该模块的结果。只想读取已有数据时，直接查看[实验报告](../results/MetaGene实验汇报.md)即可。审计同时检查模型输入、标志物阈值、所有候选与排序。修改[蛋白关联参数](../configs/resistance_markers.json)或[两项探索性分析的阈值](../configs/response.json)后，建议在独立目录运行。自定义分析与文档更新后可运行 `python scripts/finalize_sl_release.py` 重新生成结果清单。

## 从头训练当前版本

```bash
python scripts/reproduce.py --output-dir reproductions/sl_joint --devices cuda:0 cuda:1
```

只有一张GPU时使用`--devices cuda:0`；CPU使用`--devices cpu`。省略设备参数会自动选择最多两张CUDA卡，无CUDA时使用CPU。

该命令把代码、固定输入和配置复制到新目录，重新构建标签，然后依次执行基准训练、模型选择、最终集成训练、主动学习、候选交付、蛋白关联筛选、转录逆转和给药筛选、双基因转录模型比较与 HT29 外推、外部评价、完整性检查、图表与报告生成。参考配置对应66次基准拟合、10次最终拟合、156次主动学习拟合和60次联合转录图模型拟合，共292次。加和与两项简单校正对照不计入神经网络或树模型拟合数。

新目录从空训练缓存开始，不复制仓库中的模型权重或既有运行记录。产物位于：

- `reproductions/sl_joint/results/MetaGene实验汇报.md`
- `reproductions/sl_joint/results/candidates/`
- `reproductions/sl_joint/results/sl/`
- `reproductions/sl_joint/results/markers/marker_shortlist.csv`
- `reproductions/sl_joint/results/markers/gene_marker_evidence.csv`
- `reproductions/sl_joint/results/response/pair_proxies.csv`
- `reproductions/sl_joint/results/response/marker_review.csv`
- `reproductions/sl_joint/results/joint/metrics.csv` 与 `pair_metrics.csv`
- `reproductions/sl_joint/results/joint/ht29_pairs.csv` 与 `marker_review.csv`
- `reproductions/sl_joint/reproduction.log`

本项目用稠密矩阵乘法计算898个节点上的归一化图聚合，使用PyTorch确定性算法和固定置换种子。输入、分割、种子和依赖版本固定；运行结果保留实际设备及环境信息。不同GPU、CPU或数值库可能产生浮点差异，比较时同时检查候选顺序、指标和完整性审计。

中断后，在相同代码、输入和配置下恢复：

```bash
python scripts/reproduce.py --output-dir reproductions/sl_joint --devices cuda:0 cuda:1 --resume
```

## 修改模型或配置

修改`metagene/sl.py`及相关模型代码后，指定新的输出目录运行即可。配置实验可以复制并编辑[实验配置](../configs/experiment_sl.json)：

```bash
python scripts/reproduce.py --config configs/my_experiment.json --output-dir reproductions/my_experiment --devices cuda:0
```

若有意修改固定输入，增加`--allow-modified-inputs`，新运行会记录修改后的校验值。代码、输入或配置变化后，旧拟合缓存不会被自动复用。仓库中的参考报告和候选结果保持原样。

仅重新整理参考阅读文档可运行`python scripts/write_sl_documents.py`。完整原始数据与上游处理脚本也保留在仓库中，更新数据库版本时按数据溯源说明追踪输入变化。

## 核对双基因转录预测

[联合预测配置](../configs/joint.json)独立于协同模型。五折轮换，测试和验证各占一折。每项研究用三种固定种子训练两个图模型，按验证 RMSE 选择训练轮数。同一研究内按测试折汇总，迁移到其他研究和 HT29 时平均全部折与种子的预测。双扰动结果仅在来源研究的训练和验证折内用于拟合、选轮。目标研究已知的全部单扰动谱用于构图及尺度归一化。

- [划分表](../results/joint/splits.csv)的 test 行使每个配对恰好留出一次。训练进度见[训练表](../results/joint/training.csv)。
- [指标表](../results/joint/metrics.csv)中 held_pair 为同研究留出，other_study 为跨研究。source 是训练来源，study 是测试来源。gain 为加和误差减去当前误差，gain_vs_scaled 和 gain_vs_affine 分别相对两项简单对照。区间按配对重采样，仅供探索。residual_pearson 比较扣除加和后的预测与观测残差，零向量不定义相关。
- [联合转录模型权重](../results/joint/models.pt)是以 study.fold.model.seed 为键的 PyTorch state_dict 集合。可以用 `torch.load(path, map_location='cpu', weights_only=True)` 读取。以 `scripts/joint_sl_models.py` 的 JointExpression 和原配置构建模型。
- [表达谱](../results/joint/profiles.npz)用 `numpy.load(path, allow_pickle=False)` 读取。genes 是列顺序，研究名加 _keys 是行顺序。数组名格式为 来源__评估研究__模型。ht29__additive 和 ht29__来源_模型使用 ht29_keys 顺序。不同研究输出的表达单位不同，HT29 使用 iLINCS 标准化尺度，只比较方向。
- 调整 `min_cells` 或 `min_control_detection` 后，需要按[数据溯源说明](DATA_PROVENANCE.md)重新聚合。其他模型参数可在独立副本中修改并重新运行。比较两个版本时，检查每对预测和模型参数。权重文件内的运行耗时等元数据可能导致整个文件的校验值不同。
