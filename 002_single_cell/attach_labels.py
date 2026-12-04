from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

out = Path(__file__).resolve().parent
path = out / "tumor_processed.h5ad"
adata = ad.read_h5ad(path)
calls = pd.read_csv(out / "cell_malignancy.csv", index_col="cell")
columns = ["cnv_burden", "cnv_cutoff", "malignancy_002"]
adata.obs = adata.obs.drop(columns=columns, errors="ignore").join(calls[columns])
if adata.obs.malignancy_002.isna().any():
    raise RuntimeError("A retained tumor candidate is missing its CNV result")
adata.obs["malignancy_002"] = adata.obs.malignancy_002.astype("category")
adata.uns["malignancy_002"] = {
    "method": "infercnvpy, within orig.ident, same-sample non-tumor reference annotations",
    "rule": "Original tumor annotation plus CNV squared sum above reference median + 3 SD",
}
sc.pl.umap(adata, color=["malignancy_002", "orig.ident", "leiden"], show=False)
plt.gcf().savefig(out / "umap_malignancy.png", dpi=160, bbox_inches="tight")
plt.close("all")
# 原文用于识别大类的标记仅作复核，避免单基因直接决定恶性。
markers = [g for g in ["PTPRZ1", "BCAN", "SOX2", "CSF1R", "MAG", "CD3D", "CD79A", "NKG7"]
           if g in adata.var_names]
plot = sc.pl.dotplot(adata, markers, groupby="malignancy_002", return_fig=True)
plot.savefig(out / "marker_review.png", dpi=160)
temp = out / "tumor_processed.pending.h5ad"
adata.write_h5ad(temp)
temp.replace(path)
print(adata.obs.malignancy_002.value_counts().to_string(), flush=True)
