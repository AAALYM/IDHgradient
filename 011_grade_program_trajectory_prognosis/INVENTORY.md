# 整理记录
基线：[grade-multilineage-mainline @ d2532c2](https://github.com/AAALYM/IDHgradient/tree/d2532c275719eb9479d20962dc25cfb8c9168319)。在新分支删除明显不服务当前主线的历史产物；历史版本和原分支完整保留，未重写Git历史。

保留：001/002 QC/身份、003/004核心轨迹及配对蛋白代码/记录（输入依赖与历史比较）、006最终外部验证、007/008核心结果和求解器、009正式稳健性报告与运行依赖、010全部主线汇总结果和图。010原轨迹的Grade2定根仅作探索；新分析必须独立重跑。旧记录可能仍指向已删除附件，以基线提交查阅。

已有可复用证据（非预后结论）：010 Tumor P6 G4−G2 +0.048, q=0.016；Myeloid P4 q=0.120；008 Prot3 G4升高 q=0.0014、Prot1下降 q=0.0099（010比较）；17配对程序相关均未过BH；全谱系患者RNA pseudobulk无基因过BH。G2/G3/G4 8/3/6，原发复发混杂；009历史轨迹稳健性结果保留，不因本次精简消失。011 尚未实跑。

## 新分支删除清单（46 个文件）
- `004-2_branch_genes/branch_25d_preview/CCS_branch_expression_25d.png`
- `004-2_branch_genes/branch_25d_preview/GRM5_branch_expression_25d.png`
- `004-2_branch_genes/branch_25d_preview/NLGN1_branch_curves_25d_preview.png`
- `004-2_branch_genes/branch_25d_preview/NLGN1_fixed_xy_curves_25d_preview.png`
- `004-2_branch_genes/branch_25d_preview/branch_expression_25d_frozen_v1.png`
- `004-2_branch_genes/branch_25d_preview/branch_expression_25d_preview.png`
- `004-2_branch_genes/branch_25d_preview/export_ccs_grm5_heights.R`
- `004-2_branch_genes/branch_25d_preview/export_tree.R`
- `004-2_branch_genes/branch_25d_preview/export_tree_vertices.R`
- `004-2_branch_genes/branch_25d_preview/render_ccs_grm5_25d.py`
- `004-2_branch_genes/branch_25d_preview/render_curve_preview.py`
- `004-2_branch_genes/branch_25d_preview/render_fixed_xy_curves.py`
- `004-2_branch_genes/branch_25d_preview/render_preview.py`
- `004-2_branch_genes/branch_25d_preview/render_preview_frozen_v1.py`
- `005_tcga_ccs_survival/CCS_TCGA_KM.png`
- `005_tcga_ccs_survival/download.py`
- `005_tcga_ccs_survival/plot_km.R`
- `005_tcga_ccs_survival/prepare.py`
- `006_external_validation/care_monocle_author_full_uncorrected/ccs.pseudotime.png`
- `006_external_validation/care_monocle_author_full_uncorrected/ccs_gam/CCS_derivative.png`
- `006_external_validation/care_monocle_labelled_pilot/ddrtree_grade_before_after.png`
- `006_external_validation/care_monocle_labelled_pilot/patient_adjusted.Pseudotime.png`
- `006_external_validation/care_monocle_labelled_pilot/patient_adjusted.State.png`
- `006_external_validation/care_monocle_labelled_pilot/patient_adjusted.grade.png`
- `006_external_validation/care_monocle_labelled_pilot/patient_adjusted.patient.png`
- `006_external_validation/care_monocle_labelled_pilot/uncorrected.Pseudotime.png`
- `006_external_validation/care_monocle_labelled_pilot/uncorrected.State.png`
- `006_external_validation/care_monocle_labelled_pilot/uncorrected.grade.png`
- `006_external_validation/care_monocle_labelled_pilot/uncorrected.patient.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.Pseudotime.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.State.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.grade.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.patient.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.rooted.grade_annotated.png`
- `006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.rooted.png`
- `006_external_validation/fit_care_ccs_gam.R`
- `006_external_validation/plot_care_uncorrected_ccs.py`
- `009_trajectory_robustness/reports/smoke/alignment002_held_marker_trends.png`
- `009_trajectory_robustness/reports/smoke/alignment005_held_marker_trends.png`
- `009_trajectory_robustness/reports/smoke/capital_alignment.png`
- `009_trajectory_robustness/reports/smoke/controls.csv`
- `009_trajectory_robustness/reports/smoke/cross_algorithm_paths.csv`
- `009_trajectory_robustness/reports/smoke/paths.csv`
- `009_trajectory_robustness/reports/smoke/status.json`
- `009_trajectory_robustness/reports/smoke/terminal_path_candidates.csv`
- `cnmf_branch_grade_codex_execution.md`
