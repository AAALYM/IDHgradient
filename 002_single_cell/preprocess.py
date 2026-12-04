from pathlib import Path

import anndata as ad
import scanpy as sc

out = Path(__file__).resolve().parent
source = out.parent / "001_qc/umi_2z/tumor_no_P1088_umi_2z.h5ad"
adata = ad.read_h5ad(source)
# 新建 002 的表达表示，保留原始 counts；从过滤后的队列重新建图。
adata.layers["counts"] = adata.X.copy()
del adata.layers["rna_normalized"]
adata.obsm.clear()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="orig.ident")
sc.pp.pca(adata)
sc.pp.neighbors(adata)
sc.tl.leiden(adata, flavor="igraph", n_iterations=2)
sc.tl.umap(adata)
adata.write_h5ad(out / "tumor_processed.h5ad")
print(adata, flush=True)
