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

## Monocle3 Fig. 5B / Fig. 5F 风格统一绘图
参考 Wu et al., [Integrative single-cell analysis reveals endothelial diversity in the vasa vasorum of human atherosclerosis](https://doi.org/10.1038/s42003-026-10095-1)，Fig. 5B（基因表达密度及拟时序轨迹）、Fig. 5F（基因表达随拟时序的三次样条曲线及95%置信区间）。参考图注确定主要设计，并非逐像素复刻。

**5B**：使用 Monocle3 实际拟合 UMAP、黑色 principal graph、根连通树终末边定向箭头，不强制两支、不旋转坐标。不可排序细胞灰色；Grade 和每个 cNMF usage 单独展示。密度以 log1p(CP10k) 表达为权重作 Gaussian KDE，基因内最大值归一化，不能解释为局部平均表达，也不用于跨基因绝对比较。组图上方两个代表基因密度，下方 pseudotime。009 的 monocle3.R 新增导出 monocle3_umap.csv 和 monocle3_node_coordinates.csv；011 的 R exchange 自动复制 monocle3_* 文件。若旧结果没有实际坐标，且有匹配的 CDS.rds，可运行 `Rscript 009_trajectory_robustness/export_monocle3_coordinates.R CDS.rds FIT_DIR`；否则新 Tag 拟合，严禁将 Scanpy umap.csv 作为 Monocle3 坐标。

**5F**：不需要 UMAP 坐标，复用旧 monocle3_cells.csv、edges/root 及 raw counts。逐基因绘制实际 Monocle3 拟时序（X轴）与平均 log1p(CP10k)（Y轴），多基因分面、彩色曲线和半透明95%点置信带。原文使用三次样条插值；本项目为避免细胞伪重复，改用固定三次回归样条与患者整簇 Bootstrap（默认500次）。各真实 root-to-leaf 路径分别绘图（共享主干纳入各路径）；all_finite 为混合路径的补充描述。每路径20共同bins，每患者bin≥5细胞、每患者≥3 bins、每bin≥3患者、总≥4患者及≥6 bins才拟合；患者等权，不在无支持区域外推。CI 不包含轨迹重拟合不确定性，不作因果或单调趋势结论。保留原始表达尺度，不做基因间Z-score。默认 cNMF 每程序前6个代表基因；可指定基因列表，未检测基因记录缺失，不生成虚假曲线。

```powershell
# 已有真实拟合：自动绘制5B+5F，几何缺失时仅5F
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag blind_v1 -Section plots
# 只画5F：用户自选基因（示例，不代表已验证候选）
& $Py "$S/plot_trajectory_fig5b.py" --fit "$S/results/blind_v1/Tumor/trajectory_adjusted" --counts-root $C --lineage Tumor --genes UBE2C TOP2A NUSAP1 BIRC5 CDK1 CCNB2 --kind 5f --out "$S/results/blind_v1/Tumor/trajectory_adjusted/fig5f_selected"
```
输出 `fig5_v1_both/` 或 `fig5_v1_5f/`：01_pseudotime、02_grade、03_usage_P*、05_fig5b_P*、06_fig5f_all_finite_P*、06_fig5f_leaf_*_P*、fig5f_curves.tsv、fig5f_patient_bins.tsv.gz、fig5f_status.tsv、plot_status.json。PNG 600 dpi、PDF/SVG（散点栅格化、文字和线条可编辑）。不覆盖既有结果；本次提交仅实现代码，真实数据与图需在现有本地环境验收。

## 新版：动态基因为主的研究流程
见 [DYNAMIC_GENES.md](DYNAMIC_GENES.md)。直接复用真实011拟合；先确认实际本地Tag，不假定示例blind_v1是实际目录。无需重跑cNMF、HPS或HTS。保留旧输出。
```powershell
& $Py -m compileall $S
& $Py "$S/test_dynamic.py"
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag $Tag -Scope all -Section dynamic
& "$S/run_011.ps1" -CountsRoot $C -Python $Py -Rscript $R -Tag $Tag -Scope primary -Section dynamic
# 候选必须来自实际shortlist；下面的 $Genes 由实际结果指定，不预设基因
& $Py "$S/gene_spline_derivative.py" --counts-root $C --fit "$S/results/$Tag/Tumor/trajectory_adjusted" --lineage Tumor --method M3 --genes $Genes --out "$S/results/$Tag/analysis_all/dynamic_genes/spline_selected"
```
输出位于 results/<tag>/analysis_<scope>/dynamic_genes，证据表在 evidence/。先检查dynamic_status.tsv及每个对比覆盖，再报告动态与Grade证据、候选及蛋白检测缺失。已有Fig5F支持自选实际候选。动态筛选不自动生成预后签名；在独立队列明确方向、验证迁移后再用既有signatures.py和survival.R。若旧Tag文件缺失，应恢复正确本地路径而非新建环境。当前新增代码尚未本地运行验收。
