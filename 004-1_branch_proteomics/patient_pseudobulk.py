from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

out = Path(__file__).resolve().parent
meta = pd.read_csv(out/"branch_cell_inputs.csv", index_col="cell")
panel = pd.read_csv(out/"branch_gene_panel.csv").set_index("Genes")
genes = panel.index
sce = ad.read_h5ad(out.parent/"002_single_cell/tumor_processed.h5ad",backed="r")
x = sce.layers["counts"][:,sce.var_names.get_indexer(genes)]
sce.file.close()
meta = meta.loc[sce.obs_names]
# 计数按患者与分支聚合；用真实总 UMI 计算 CPM，并报告两条分支都存在的患者。
records=[]
for scope, eligible in [("all",meta),("CNV_supported",meta[meta.malignancy_002.eq("malignant_CNV_supported")])]:
    for patient, b in eligible.groupby("patient"):
        a6 = b.index[b.branch_class.eq("state6")]
        a7 = b.index[b.branch_class.eq("state7")]
        if not (len(a6) and len(a7)):
            continue
        v6=np.asarray(x[meta.index.get_indexer(a6)].sum(axis=0)).ravel()
        v7=np.asarray(x[meta.index.get_indexer(a7)].sum(axis=0)).ravel()
        c6=v6/b.loc[a6,"total_counts"].sum()*1e6
        c7=v7/b.loc[a7,"total_counts"].sum()*1e6
        records.append(pd.DataFrame({"gene":genes,"patient":patient,"scope":scope,
                  "state6_cells":len(a6),"state7_cells":len(a7),"state6_cpm":c6,"state7_cpm":c7,
                  "state6_minus_state7_cpm":c6-c7}))
pd.concat(records).to_csv(out/"branch_patient_pseudobulk.csv",index=False)
