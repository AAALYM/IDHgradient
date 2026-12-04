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
本次入口未经本地真实矩阵执行，不能视为结果。