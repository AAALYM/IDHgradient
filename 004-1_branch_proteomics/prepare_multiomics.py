from pathlib import Path

import pandas as pd

out = Path(__file__).resolve().parent
root = out.parent
clinical = pd.read_excel(root / "CGGA_IDH_A_Clinical_Information.xlsx", sheet_name="Table S1")
proteins = pd.read_csv(root / "CGGA_IDH_A_Proteomics_MS_Abundance_20250915.txt", sep="\t")
bulk = pd.read_csv(root / "CGGA_IDH_A_RNAseq_RSEM_20250915.txt", sep="\t")
cells = pd.read_csv(root / "003_trajectory/cell_trajectory.csv")
cells["Cohort_ID"] = "CGGA_" + cells["orig.ident"]
by_sample = cells.groupby("Cohort_ID", sort=False)
# 直接按原始样本编号连接。保留两份 Grade 及原始临床字段。
matched = by_sample.agg(
    trajectory_sample=("orig.ident", "first"),
    trajectory_patient=("patient", "first"),
    trajectory_grade=("Grade", "first"),
    trajectory_cells=("cell", "size"),
    cnv_supported=("malignancy_002", lambda x: x.eq("malignant_CNV_supported").sum()),
    monocle_median=("monocle_pseudotime", "median"),
    palantir_median=("palantir_pseudotime", "median"),
)
manifest = clinical.merge(matched, left_on="Cohort_ID", right_index=True,
                          how="outer", validate="one_to_one")
protein_counts = proteins.drop(columns=["Protein.Group", "Genes"]).count()
rna_counts = bulk.drop(columns="Gene").count()
manifest["protein_quantified_groups"] = manifest.Cohort_ID.map(protein_counts).astype("Int64")
manifest["bulk_rna_quantified_genes"] = manifest.Cohort_ID.map(rna_counts).astype("Int64")
manifest["trajectory_cohort_status"] = "outside_003"
manifest.loc[manifest.Cohort_ID.eq("CGGA_P1088"), "trajectory_cohort_status"] = "P1088_excluded_in_001"
manifest.loc[manifest.trajectory_cells.notna(), "trajectory_cohort_status"] = "in_003"
manifest.to_csv(out / "sample_manifest.tsv", sep="\t", index=False)
common = manifest.loc[(manifest.trajectory_cohort_status == "in_003") &
                      manifest.protein_quantified_groups.notna() &
                      manifest.bulk_rna_quantified_genes.notna(), "Cohort_ID"].tolist()
aligned = proteins[["Protein.Group", "Genes", *common]]
aligned.to_csv(out / "proteomics_003_aligned.tsv", sep="\t", index=False, na_rep="NA")
bulk[["Gene", *common]].to_csv(out / "bulk_rna_003_aligned.tsv", sep="\t",
                            index=False, na_rep="NA")
# 标记一对一映射，多个基因或多个蛋白组均保留用于后续审阅。
mapping = proteins[["Protein.Group", "Genes"]].copy()
mapping["single_gene"] = mapping.Genes.str.fullmatch(r"[A-Za-z0-9_.-]+", na=False)
gene_groups = mapping.loc[mapping.single_gene, "Genes"].value_counts()
mapping["groups_per_single_gene"] = mapping.Genes.where(mapping.single_gene).map(gene_groups).astype("Int64")
mapping["mapping_status"] = "ambiguous_or_missing"
mapping.loc[mapping.single_gene & mapping.groups_per_single_gene.gt(1), "mapping_status"] = "multiple_protein_groups"
mapping.loc[mapping.single_gene & mapping.groups_per_single_gene.eq(1), "mapping_status"] = "one_gene_one_group"
mapping["n_quantified_003"] = aligned[common].notna().sum(axis=1)
mapping.to_csv(out / "protein_gene_map.tsv", sep="\t", index=False)
print("Common samples:", len(common), "of", len(matched))
print(manifest[manifest.trajectory_cohort_status.eq("in_003")].groupby(["PR_Status","Grade_2021"]).size())
print("Missing fraction in overlap:", aligned[common].isna().to_numpy().mean())
print(mapping.groupby("mapping_status").agg(groups=("Genes","size"),complete=("n_quantified_003",lambda x:x.eq(len(common)).sum())))
print("Measured groups by sample:",aligned[common].count().min(), aligned[common].count().max())
