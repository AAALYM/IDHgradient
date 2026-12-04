from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

out = Path(__file__).resolve().parent
qc = pd.read_csv(out.parent / "cell_qc.csv", index_col="cell")
source = ad.read_h5ad(out.parent / "merged_seurat.h5ad", backed="r")
sample_obs = source.obs.loc[source.obs["patient"].ne("P1088")]
print(f"Scanpy {version('scanpy')} | {len(sample_obs)} cells", flush=True)
results = []
for sample, obs in sample_obs.groupby("orig.ident", observed=True):
    # 用每个样本的完整原始计数模拟双细胞，沿用 Scanpy 默认先验和自动阈值。
    rows = source.obs_names.get_indexer(obs.index)
    sample_data = ad.AnnData(X=source.X[rows, :], obs=obs.copy(), var=source.var.copy())
    print(f"{sample}: start ({sample_data.n_obs})", flush=True)
    sc.pp.scrublet(sample_data, use_approx_neighbors=False)
    scored = qc.loc[obs.index, ["orig.ident", "patient", "Cell_type", "total_counts"]].copy()
    scored["doublet_score"] = sample_data.obs["doublet_score"]
    threshold = sample_data.uns["scrublet"].get("threshold", np.nan)
    scored["threshold"] = threshold
    # 自动阈值失败时保留分数，并把判定留空。
    scored["predicted_doublet"] = (
        sample_data.obs["predicted_doublet"].astype("boolean")
        if np.isfinite(threshold) else pd.NA
    )
    print(f"{sample}: threshold={threshold}, doublets={scored.predicted_doublet.sum()}", flush=True)
    results.append(scored)
    del sample_data
source.file.close()

cells = pd.concat(results)
# 沿用前一轮评估的 10,000 UMI 分界，仅用于比较两组。
cells["umi_group"] = np.where(cells.total_counts.gt(10000), ">10000", "<=10000")
cells.to_csv(out / "cell_doublet_scores.csv", index_label="cell")

for label, columns in (("cohort", ["umi_group"]),
                       ("sample", ["orig.ident", "umi_group"]),
                       ("cell_type", ["Cell_type", "umi_group"])):
    summary = cells.groupby(columns).agg(
        cells=("doublet_score", "size"),
        classified=("predicted_doublet", "count"),
        predicted_doublets=("predicted_doublet", "sum"),
    )
    summary["predicted_doublet_fraction"] = summary.predicted_doublets / summary.classified
    summary.to_csv(out / f"{label}_doublet_summary.csv")
    print(summary.to_string(), flush=True)
