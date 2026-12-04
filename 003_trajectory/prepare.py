from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

out = Path(__file__).resolve().parent
source = ad.read_h5ad(out.parent / "002_single_cell/tumor_processed.h5ad")
qc = pd.read_csv(out.parent / "001_qc/cell_qc.csv", index_col="cell")
obs = source.obs[["Grade", "patient", "orig.ident", "malignancy_002"]].join(
    qc[["total_counts", "n_genes_by_counts", "pct_counts_mt"]]
)
counts = source.layers["counts"]
adata = ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=source.var_names))
del source
# 以完整文库计数归一化，重新建图。R 用稀疏矩阵的转置表示读取计数。
for name, array, dtype in [("p", counts.indptr, "<i4"), ("i", counts.indices, "<i4"),
                            ("x", counts.data, "<f8")]:
    array.astype(dtype, copy=False).tofile(out / f"counts.{name}.bin")
pd.Series(adata.var_names).to_csv(out / "genes.tsv", index=False, header=False)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="orig.ident")
sc.pp.pca(adata)
sc.pp.neighbors(adata)
sc.tl.leiden(adata, flavor="igraph", n_iterations=2)
sc.tl.umap(adata)

# Tang 等图 3 的公开状态标记面板，在定根前固定。
panels = {
    "NPC_like": ["RND3", "CCND2", "STMN2"],
    "AC_like": ["APOE", "CRYAB", "CLU"],
    "MES_like": ["VIM", "S100A10", "IGFBP2", "CD74"],
    "OC_like": ["OLIG1", "POLR2F", "DLL3"],
    "cycling": ["TYMS", "PCNA", "TOP2A", "UBE2C"],
}
panel_rows = []
for name, genes in panels.items():
    present = [g for g in genes if g in adata.var_names]
    sc.tl.score_genes(adata, present, score_name=name)
    panel_rows.extend((name, g, g in present) for g in genes)
pd.DataFrame(panel_rows, columns=["program", "gene", "present"]).to_csv(out / "state_markers.csv", index=False)
adata.obs.to_csv(out / "cells.csv", index_label="cell")
pd.Series(adata.var_names[adata.var.highly_variable]).to_csv(out / "hvg.tsv", index=False, header=False)
pd.DataFrame(adata.obsm["X_pca"], index=adata.obs_names).to_csv(out / "pca.csv")
pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names, columns=["UMAP1","UMAP2"]).to_csv(out / "umap.csv")
grade = adata.obs.Grade.value_counts().rename("cells").to_frame()
grade["fraction"] = grade.cells / adata.n_obs
grade.to_csv(out / "grade_baseline.csv")
pd.crosstab(adata.obs.patient, adata.obs.Grade).to_csv(out / "grade_by_patient.csv")
print(f"Prepared {adata.n_obs} cells and {adata.var.highly_variable.sum()} shared genes", flush=True)
