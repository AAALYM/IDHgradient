from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.sparse import csr_matrix

out = Path(__file__).resolve().parent
obs = pd.read_csv(out / "obs.csv", index_col=0)
# 患者映射来自源标签中的共同前缀，保留原样本标签。
obs["patient"] = obs["orig.ident"].str.replace(r"\.\d+$", "", regex=True)
var = pd.DataFrame(index=(out / "genes.txt").read_text().splitlines())

def read_layer(layer):
    # R 的基因 × 细胞 CSC 数组对应细胞 × 基因 CSR。
    return csr_matrix(
        (np.memmap(out / f"{layer}.x.bin", dtype="<f8", mode="r"),
         np.memmap(out / f"{layer}.i.bin", dtype="<i4", mode="r"),
         np.memmap(out / f"{layer}.p.bin", dtype="<i4", mode="r")),
        shape=(len(obs), len(var)),
    )

path = out / "merged_seurat.h5ad"
adata = ad.AnnData(X=read_layer("counts"), obs=obs, var=var)
adata.layers["rna_normalized"] = read_layer("data")
for key in ("pca", "harmony", "umap"):
    adata.obsm[f"X_{key}"] = pd.read_csv(out / f"{key}.csv", index_col=0).loc[obs.index].to_numpy()
adata.write_h5ad(path)
del adata
print("H5AD written", flush=True)

# 只从已写出的 H5AD 读取原始计数，计算每细胞的 QC。
backed = ad.read_h5ad(path, backed="r")
qc = ad.AnnData(X=backed.X.to_memory(), obs=backed.obs.copy(), var=backed.var.copy())
backed.file.close()
qc.var["mt"] = qc.var_names.str.startswith("MT-")
metrics, _ = sc.pp.calculate_qc_metrics(
    qc, qc_vars=["mt"], percent_top=None, log1p=False,
)
obs = qc.obs.join(metrics)
del qc
obs.to_csv(out / "cell_qc.csv", index_label="cell")
obs[["orig.ident", "patient"]].drop_duplicates().to_csv(out / "sample_patient.csv", index=False)
group = obs.groupby("patient", sort=True)
summary = group.agg(
    cells=("total_counts", "size"),
    samples=("orig.ident", "nunique"),
    total_umi=("total_counts", "sum"),
    umi_mean=("total_counts", "mean"),
    umi_median=("total_counts", "median"),
    genes_median=("n_genes_by_counts", "median"),
    mt_pct_median=("pct_counts_mt", "median"),
)
summary["cell_fraction"] = summary["cells"] / len(obs)
quartiles = group["total_counts"].quantile([0.25, 0.75]).unstack()
summary = summary.join(quartiles.rename(columns={0.25: "umi_q1", 0.75: "umi_q3"}))
summary.to_csv(out / "patient_qc.csv")
types = pd.crosstab(obs["patient"], obs["Cell_type"])
fractions = types.div(summary["cells"], axis=0)
types.to_csv(out / "patient_cell_type_counts.csv")
fractions.to_csv(out / "patient_cell_type_fractions.csv")

# 对每个患者用细胞级观测画小提琴，用条形图显示每个患者的单个细胞总数。
order = summary.sort_values("cells", ascending=False).index
fig, axes = plt.subplots(3, 1, figsize=(14, 10), sharex=True, layout="constrained")
for ax, column, label in zip(
    axes, ["total_counts", "n_genes_by_counts", "pct_counts_mt"],
    ["UMI per cell", "Detected genes per cell", "Mitochondrial UMI (%)"],
):
    sns.violinplot(obs, x="patient", y=column, order=order, cut=0, inner="quart", ax=ax)
    ax.set(ylabel=label, xlabel="")
axes[-1].tick_params(axis="x", labelrotation=45)
axes[-1].set_xlabel("Patient")
fig.savefig(out / "patient_qc_violins.png", dpi=180)
plt.close(fig)

fig, axes = plt.subplots(2, 1, figsize=(14, 8), sharex=True, layout="constrained")
summary.loc[order, "cells"].plot.bar(ax=axes[0], ylabel="Cells", color="#426A85")
fractions.loc[order].plot.bar(stacked=True, ax=axes[1], ylabel="Cell fraction", rot=45)
axes[1].legend(title="Cell type", bbox_to_anchor=(1, 1), loc="upper left")
fig.savefig(out / "patient_cell_distribution.png", dpi=180)
plt.close(fig)
print(summary.to_string(), flush=True)

