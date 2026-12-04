# 010 · Grade-related trajectories and expression programs across lineages

执行阶段：主线探索性计算。009 的稳健性结果保留，不再作为本阶段的阻断条件。
目标：WHO2021 G2–G4 的细胞组成、各谱系轨迹状态、cNMF 程序和蛋白组变化；先完成结果，再深入严谨性。

## 输入与顺序
- 001_qc/merged_seurat.h5ad：原始全细胞计数 X，源 Cell_type；主队列排除 P1088，与 009 的17位患者一致。
- 002_single_cell/tumor_processed.h5ad：25,944 恶性候选原始 counts，沿用肿瘤截尾口径。非肿瘤用 001 源注释，不额外执行肿瘤特异截尾。
- 004-1_branch_proteomics/sample_manifest.tsv：WHO2021 Grade、PR_Status、Cohort_ID 对照。
- 008_proteome_cnmf 的35份蛋白组独立分解；复用冻结 Prot1–3，并分析蛋白自身的 Grade 关系。独立测量不等于独立患者；额外18份未配对标本和真正外部质谱单列。

运行入口（从仓库根目录，先使用相应已有隔离环境，Rscript 用009可用解释器）：
```powershell
python 010_grade_multilineage/prepare.py
python 010_grade_multilineage/trajectory.py --lineage Tumor --adjust
python 010_grade_multilineage/trajectory.py --lineage Myeloid --adjust
python 010_grade_multilineage/cnmf_lineage.py --lineage Tumor --workers 8
python 010_grade_multilineage/cnmf_lineage.py --lineage Myeloid --workers 8
python 010_grade_multilineage/grade_analysis.py
```
依次再跑 Oligodendrocytes、Lymphocyte、B_cells（稀少谱系可仅程序分析）。trajectory 用009 fit环境；cNMF 使用007环境；其余使用现有含 anndata/scanpy/scipy/pandas 的环境。每个结果目录不覆盖；出现错误记录并修复后重跑。按 METHODS 和 CODEX 完成未自动化的图、GSEA、跨组学匹配与外部验证。大矩阵写入本地 results，提交报告、汇总CSV和图至 reports。
当前分支已在本地矩阵上实际执行；运行状态、限制及汇总结果见 `reports/实验报告.md`。细胞级矩阵等大中间文件保留在本地 `results/`，GitHub只保存压缩汇总表、报告、可视化图和脚本。

## 主线扩展分支 grade-multilineage-mainline

新增实际入口，不等待009稳健性问题解决。建议先运行 Tumor/Myeloid：
```powershell
git fetch origin
git switch grade-multilineage-mainline
.\010_grade_multilineage\run_mainline.ps1 -Section prepare
.\010_grade_multilineage\run_mainline.ps1 -Section trajectory -Lineages Tumor,Myeloid
.\010_grade_multilineage\run_mainline.ps1 -Section cnmf -Lineages Tumor,Myeloid
.\010_grade_multilineage\run_mainline.ps1 -Section trajectory -Lineages Oligodendrocytes,Lymphocyte,B_cells
.\010_grade_multilineage\run_mainline.ps1 -Section cnmf -Lineages Oligodendrocytes,Lymphocyte,B_cells
.\010_grade_multilineage\run_mainline.ps1 -Section grade
.\010_grade_multilineage\run_mainline.ps1 -Section routes
.\010_grade_multilineage\run_mainline.ps1 -Section gam
.\010_grade_multilineage\run_mainline.ps1 -Section enrichment
.\010_grade_multilineage\run_mainline.ps1 -Section integration
.\010_grade_multilineage\run_mainline.ps1 -Section external
.\010_grade_multilineage\run_mainline.ps1 -Section plots
.\010_grade_multilineage\run_mainline.ps1 -Section archive
```
首次 checkout 可用 `git switch --track origin/grade-multilineage-mainline`。驱动默认复用009和007环境；若本地输入目录不在仓库根目录，使用 `-DataRoot` 指定，其他环境路径可用 `-FitPython`、`-CnmfPython`、`-Rscript`、`-FgseaRscript` 指定。fgsea 需可加载 fgsea 包的 R 环境。先确认008蛋白程序本地输出和GMT文件；前者缺失时单蛋白分析仍能运行，但程序分析会缺失。`results/`不提交，`archive`将精选患者级、通路级和程序级汇总表压缩归档到`reports/results/`。

新增 route_analysis.py：Monocle3远端路径、Palantir最大fate且概率≥0.7、已有Monocle2三段（如果拟时序列存在）；按患者计算丰度、路径内部程序和RNA Grade对比、公共bin伪bulk时间趋势。enrichment.py + fgsea_grade.R：独立蛋白和RNA排名、轨迹趋势GSEA、cNMF top50 ORA。integrate.py：RNA-蛋白Grade效应、NES方向、程序权重相关。cNMF 增加 matched-control score，低检测细胞不强制投射，报告覆盖率。

动态GAM使用 `mgcv` 对患者内共同bin程序趋势建模；图形和PXD外部验证也由本分支脚本生成。B细胞因批次内有效细胞过少未能拟合轨迹，保留程序与Grade结果，不用近似轨迹替代。各阶段脚本会记录或保留谱系级状态；驱动退出码不能替代检查实际输出。继续只在此分支提交，不合并main。
