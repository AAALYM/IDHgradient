# 011 核心代码执行说明

## 代码与完成范围
这些脚本实现现有010结果复用、Grade-blind轨迹、患者级区域/程序汇总、同区域Grade对比和GAM、HPS/HTS探索性留一评分、edgeR表型相关基因、冻结候选signature、bulk投射、蛋白方向及配对关联、连续Cox和WGCNA候选hub。011 已按真实数据完成主要流程；每阶段实际状态见 `reports/phase1_final/analysis_status.tsv`，结果解释见 `reports/phase1_final/report_zh.md`。没有重新拟合已有 cNMF。共享参考上的留一权重仍是 transductive 探索分数，不是真正独立预测。

## 1. 现有输入与环境
使用原本已安装的009/007 Python/R。Python需 anndata, scanpy, scipy, pandas, numpy, networkx, matplotlib, harmony, palantir；R需 monocle3, mgcv, edgeR, limma, survival, WGCNA。检查解释器路径与库，不自动创建环境。不上传患者级原始表达矩阵或敏感临床资料。
CountsRoot 指向已有010_grade_multilineage/results，含 clinical.csv、各谱系 counts.h5ad 及 cnmf/usage.csv.gz、independent_scores.csv.gz、top50_genes.csv。原始 counts 必须为整数，临床患者唯一。先核验 WHO2021、IDH/1p19q、CDKN2A/B、PR_Status 与 CNV；当前脚本不自动判定临床亚型。primary 选项按显式 PR_Status 词表筛选，必须核对本地真实标签。all 为混合原发复发探索性，不等于正式主分析。

## 2. 第一阶段：实际计算
PowerShell（替换为已存在的真实路径）：
```powershell
$S = "011_grade_program_trajectory_prognosis"
$C = "D:/actual/IDHgradient/010_grade_multilineage/results"
$Py = "D:/actual/existing-env/Scripts/python.exe"
$R = "D:/actual/R/bin/Rscript.exe"
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope all -Section trajectory
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope all -Section features
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope all -Section phenotype
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope all -Section genes
# 同一已冻结轨迹参考的原发子集（先检查标签及亚型）
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope primary -Section features
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Scope primary -Section phenotype
```
结果：results/blind_v1/analysis_all/{features,integration,phenotype,genes}。轨迹逐算法查看 status.json；部分算法失败也会生成状态，不能仅检查 exit code。未排序保留在 occupancy 分母，HTS计算时只在可排序区域条件化，coverage<0.5不计算；HPS覆盖<0.8不计算。默认30个细胞/患者谱系、每个对比至少3位患者。HPS训练折内选标准化差异绝对值≥0.5且留一符号一致率≥0.8的程序（探索性阈值，预设非生存寻优）；HTS训练折平滑0.01/R。G2/G3/G4及原发复发均必须在报告中明确。高活性细胞比例为全参考90%分位的描述量，不用于LOPO。M3使用独占远端路径与共享/内部区；Palantir用软终末概率×共同bin；跨算法软Jaccard用于区域对照。区域分解只针对达到细胞及患者支持的区域，不宣称完整全谱系分解。

## 3. 分子signature与蛋白
```powershell
$A = "$S/results/blind_v1/analysis_all"
& $Py "$S/signatures.py" freeze --associations "$A/genes/phenotype_gene_association.tsv" --lineage Tumor --fit-id trajectory_adjusted --score HTS_M3 --model G2 --name Tumor_HTS --cohort discovery_scRNA --version v1 --out "$A/frozen_Tumor_HTS.tsv"
& $Py "$S/signatures.py" score --expression bulk_expression.tsv --signatures "$A/frozen_Tumor_HTS.tsv" --out "$A/bulk_scores"
& $Py "$S/protein_validate.py" --genes "$A/genes/phenotype_gene_association.tsv" --protein "010_grade_multilineage/reports/external_validation/pxd056311_grade_comparison.csv" --cohort PXD056311 --out "$A/protein"
& $Py "$S/candidate_evidence.py" --genes "$A/genes/phenotype_gene_association.tsv" --catalog "$A/features/program_catalog.tsv" --protein "$A/protein/proteome_validation.tsv" --out "$A/candidates"
```
freeze仅为探索性候选signature（排除top50定义基因，仍不消除共同RNA矩阵自证）。若基因不足，明确停止，不自动放宽。须在独立CARE或独立配对bulk/单细胞数据验证和冻结之后进入正式生存模型。score 输入 TSV：首列patient_id，其余唯一HGNC基因列；同一可比背景基因面板及已统一表达尺度。transfer子命令要求独立患者匹配的target表，仅报告相关性；未验证映射的HTS不能作为轨迹临床结论。protein_validate 可添加 --paired-abundance 与 --phenotypes；蛋白Grade方向支持不等于表型支持。

## 4. 生存与hub
准备独立TCGA/CGGA表（patient_id, grade, OS_time, OS_event, PFS_time/PFS_event如可用, 冻结HPS/HTS signature scores, Age及其他可用协变量）；确认都是初诊原发 IDHmut astrocytoma、Grade按WHO CNS5重编码或明确未知。时间单位一致、事件0/1、患者ID去重；同患者不得横跨发现和验证。不得用同一生存集挑基因并验证。
```powershell
& $R "$S/survival.R" TCGA_curated.tsv CGGA_curated.tsv "$A/survival" OS Tumor_HPS Tumor_HTS "Age,Sex"
& $R "$S/hub.R" independent_adjusted_expression.tsv independent_traits.tsv "$A/hub" Tumor_HTS 6
```
hub 的 power 6 仅为命令示例。实际分析先检查 `pickSoftThreshold` 诊断，再使用满足官方 R²=0.85 判据的最小功率；本次 TCGA 队列选择 power 12。expression 在独立队列完成 log2(RSEM+1) 与年龄/历史组织学 Grade 残差化，traits 首列 sample ID；至少50名患者是本项目探索性门槛。WGCNA 参数和 hub 判据复用已提交 `hub.R`。官方函数文档：[pickSoftThreshold](https://search.r-project.org/CRAN/refmans/WGCNA/html/pickSoftThreshold.html)。survival 当前实现完整病例、连续 Cox、PH 与表观 C-index；事件不足时停止年龄调整模型。时间依赖 AUC、校准、惩罚模型、M4 和自动临床整理尚未实现。独立队列 Cox 是效应复核，不能把其重新拟合 C-index 称为冻结性能。网络 hub 是相关候选，不是因果驱动。
candidate_evidence支持 --hubs 与 --gene-survival（需独立单基因Cox表，gene,HR,q,cohort），不把程序层HR分配给基因。

## 5. 检查
```powershell
& $Py -m compileall $S
& $Py "$S/test_scoring.py"
```
测试为合成数学单元测试，不产生临床结果。正式运行后提交轻量汇总、必要图片、输入版本/状态及中文报告。当前代码尚未通过本地全流程验收。
