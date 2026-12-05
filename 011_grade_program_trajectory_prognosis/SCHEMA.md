# 输入输出数据契约
所有表需明确 patient_id / sample_id / lineage / grade / PR_Status / source，基因用唯一 HGNC/Ensembl 映射，cell_id 保证唯一且跨表严格对齐。NA 表示不可测，0 表示观测值为零。每个结果注明 input_version、train_fold、method、seed、n_patients、coverage（适用时）、P、FDR。
| 结果文件（011/reports） | 必要列 |
|---|---|
| cohort_audit.tsv | patient_id,sample_id,IDH,1p19q,grade_histology,grade_who2021,CDKN2AB,PR_Status,include,reason |
| program_catalog.tsv | lineage,program_id,identity_activity,top_genes,fit_version,stability |
| patient_program_features.tsv | patient_id,lineage,program_id,mean_usage,independent_score,high_fraction,n_cells,coverage |
| program_grade.tsv | lineage,program_id,contrast,effect,ci_low,ci_high,p,q,n_low,n_high,preference |
| trajectory_fit_status.tsv | lineage,method,adjustment,root_rule,root_cell,root_panel,coverage,status |
| patient_trajectory_occupancy.tsv | patient_id,lineage,method,fit_id,region_id,occupancy,n_cells,coverage |
| program_region_enrichment.tsv | lineage,method,region_id,program_id,effect,p,q,n_patients |
| phenotype_scores.tsv | patient_id,grade,lineage,fold,HPS,HTS_M3,HTS_Palantir,coverage,training_scope |
| phenotype_gene_association.tsv | lineage,gene,score,model,effect,se,p,q,definition_gene,n_patients |
| frozen_signatures.tsv | signature,gene,direction,weight,scale_rule,training_cohort,version |
| signature_transfer.tsv | cohort,signature,target,n_patients,coverage,rho,mae,status |
| proteome_validation.tsv | cohort,gene_or_program,contrast,effect,ci_low,ci_high,p,q,coverage,validation_type |
| survival_models.tsv | cohort,grade_scope,endpoint,model,term,n,events,HR,CI_low,CI_high,p,q,PH_p,C_index |
| candidate_evidence.tsv | gene,lineage,program,weight_rank,trajectory_support,phenotype_effect,protein_support,prognostic_support,kME,hub_status,priority |

本地逐细胞数据与大矩阵留在 011/results，仓库提交轻量患者汇总、必要图和可复现脚本。模型、训练折及版本另保存 JSON；未完成的表不创建伪结果。

## 当前实现补充
见 RUNBOOK：clinical.tsv、pseudobulk/{lineage}.tsv.gz（患者×原始基因计数）、trajectory_grade.tsv、patient_region_program.tsv、regional_grade_decomposition.tsv、cross_algorithm/*.tsv、fold_models.json、gene_model_status.tsv、survival_status.tsv、frozen_validation_performance.tsv。当前实际文件按 results/<tag>/analysis_<scope>/ 子目录保存，不自动上传。逐步补齐目标schema中的临床审核、输入版本、真实独立验证列；缺失字段不可伪造。

## 新动态基因模块
- dynamic_gene_tests.tsv.gz：lineage, method, fit_id, route, contrast, test_family, gene, effect, p, q, ci_low, ci_high, direction_consistency, n_patients。
- dynamic_grade_preference.tsv：同前六个路径键（不含gene），occupancy_grade_effect, occupancy_grade_p, occupancy_grade_q, n_low,n_high。
- dynamic_grade_expression.tsv.gz：lineage,method,fit_id,route,window,gene,grade_effect,grade_p,grade_q,n_low,n_high。
- dynamic_status.tsv：各路径/分支对的支持与不可估计状态；dynamic_occupancy.tsv.gz：patient_id,phase,occupancy及路径键。
- dynamic_gene_evidence.tsv.gz：保留动态检验键，Grade支持、cNMF归属、蛋白检测/方向、tier、跨算法支持；dynamic_gene_shortlist.tsv为谱系×基因汇总。
- gene_spline_derivatives.tsv.gz：gene,route,method,pseudotime,mean,lower,upper,derivative,derivative_lower,derivative_upper,direction,n_patients,n_boot。
