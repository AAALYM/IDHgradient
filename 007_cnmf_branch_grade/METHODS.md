# 本次运行的复现说明

工作目录为 `C:\IDHgradient`。源数据、校正和未校正的 DDRTree 路径、原有根与拟时序沿用任务书和项目记录本。运行参数及开始时间在 `environment_*.json`，计算日志在本目录。发现和投射使用 [Kotliar 等原论文附带的官方 cNMF](https://github.com/dylkot/cNMF) v1.7.1。该包的分解后端为 scikit-learn CPU 坐标下降。当前机器有 RTX 4060 Ti，作者版本未提供相同后端的 CUDA 入口。

## 运行顺序

```powershell
# 安装到本次目录的独立 Python 虚拟环境，使用 environment_main.json 记录的版本。
# 先在当前项目的 007_cnmf_branch_grade 下准备好 .venv 及 pip。
.\007_cnmf_branch_grade\.venv\Scripts\python.exe -m pip install -r .\007_cnmf_branch_grade\requirements.txt

# 主扫描与两次独立抽样。workers 是并行的重复拟合数，底层 BLAS 为每拟合一线程。
.\007_cnmf_branch_grade\run_stage.ps1 main 8
.\007_cnmf_branch_grade\run_stage.ps1 repeat 6

# 选 K、投射、临床关联，再重新发现及匹配持出患者。
.\007_cnmf_branch_grade\run_stage.ps1 select
.\007_cnmf_branch_grade\run_stage.ps1 analysis
.\007_cnmf_branch_grade\run_stage.ps1 loo 8
.\007_cnmf_branch_grade\run_stage.ps1 recovery

# 用保存的结果生成中文报告。
.\007_cnmf_branch_grade\.venv\Scripts\python.exe .\007_cnmf_branch_grade\write_report.py
```

## 参数和方法来源

- 分支、患者上限、K 网格、主扫描 100 次、独立重复次数要求、每分支至少 30 或 20 细胞、前 30 或 50 基因来自 [执行任务书](../cnmf_branch_grade_codex_execution.md)。临床口径、按患者选 2,000 高变基因、每核一万计数加 log1p 用于选基因与独立评分、十分位分箱、BH FDR 0.05 和 GO 参考沿用 [轨迹分析实验记录本](../轨迹分析实验记录本.md)。
- 共识程序是各次非负分解的相似因子合并结果。400 轮上限和 2,000 个高变基因见原文方法。30 次复核重复、密度阈值 0.5、邻居比例 0.30、共识 K 均值聚类种子 1 来自官方示例、源码和默认值。抽样、重复分解和对照评分的种子从种子 1 派生或沿用，种子参数随程序保存。原版预处理将原始计数按基因标准差缩放进行发现，深度标准化 TPM 用于筛选参考、扩展基因谱和最终重拟合。此处使用原版提供的外部基因面板接口，将分层选出的基因交给 cNMF。稀疏、稠密存储计时采用同一官方求解器。 [原文](https://elifesciences.org/articles/43803) · [上游源码](https://github.com/dylkot/cNMF/blob/main/src/cnmf/cnmf.py)
- 发现配额采用 Hamilton 最大余数法，任务书要求保留稀有段，因此非空段至少分配一个名额。误差拐点评分用归一化误差对端点连线的距离，与轮廓分数和独立抽样匹配中位相似度按等权秩和合并，平分取轮廓较高者。程序匹配使用 SciPy 线性指派，在共有高变基因上最大化合计余弦相似度。余弦相似度越接近 1，两个基因权重形状越像。 [Hamilton 法](https://www.census.gov/history/www/reference/apportionment/methods_of_apportionment.html) · [拐点距离依据](https://www.cs.williams.edu/~jeannie/papers/kneedle-simplex11.pdf) · [线性指派](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.linear_sum_assignment.html)
- 独立表达分使用 Scanpy 原生函数及其对照基因默认值。程序占比为固定谱拟合后的细胞内相对用量，独立打分对程序间相加为 1 的限制较不敏感。 [高变基因](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.highly_variable_genes.html) · [独立打分](https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.score_genes.html)
- 患者为统计单位。组间比较的置信区间用 Welch 方法，配对差用配对 t 区间。原发复发分层保留各层 G2/G4 人数，枚举所有有效置换。各层效应的权重为 `n_G2*n_G4/(n_G2+n_G4)`，对应层固定效应模型中分级指示变量的残差平方和。配对及普通分级用 SciPy 精确置换。FDR 按问题家族分别计算。精确指枚举完可能标签，依旧需要相应可交换性假设。 [置换检验](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html) · [BH FDR](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html)
- 富集来源为 MSigDB 人类 2026.2.Hs 的 GO BP、Reactome、Hallmark、C1 染色体条带。CARE 作者 Supplementary Table 4 提供独立队列已发表 IDH 突变程序作名称对照，Tang 作者 Fig. 3 面板来自本队列。富集用 SciPy 超几何检验，以发现集中进入全基因谱的基因作背景。各库对所有程序和条目一并做 BH。 [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp) · [CARE](https://doi.org/10.1038/s41586-026-10612-6) · [Tang](https://doi.org/10.1016/j.ccell.2025.08.006) · [超几何](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html)

## 主要文件

- `cell_audit.csv`、`patient_audit.csv`、`patient_segment_audit.csv` 和 `grade_pr_counts.csv` 记录细胞和标本进入分析的方式。
- `fits/*/discovery_contribution.csv`、`gene_selection.csv` 和原版 cNMF 文件记录各次拟合的可复现中间数据。
- `results/all_cell_usage.csv.gz` 给出归一化用量，`all_cell_unclosed_usage.csv.gz` 给出相加归一化前系数。复投射使用 `program_gene_weights.csv` 的 TPM 权重、发现基因和 `projection_gene_scale.csv` 的尺度。
- `results/grade_associations.csv` 的效应方向为 G4 − G2，`paired_branches.csv` 的效应方向为 Leaf 102 − Leaf 70。两个文件中 usage 和 composition 以 0–1 比例保存，乘 100 转为百分点。独立表达分和相应效应保留打分尺度。
- `results/grade_fixed_spectra_LOO.csv` 保存固定谱逐一拿掉患者后的关联，`rediscovery_LOO_matches.csv` 和 `rediscovery_LOO_held_out_usage.csv` 保存每次重发现的谱匹配和被拿掉患者的投射。
