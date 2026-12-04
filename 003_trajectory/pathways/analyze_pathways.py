from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import rankdata

out = Path(__file__).resolve().parent
base = out.parent
traj = pd.read_csv(base/"cell_trajectory.csv", index_col="cell")
adata = ad.read_h5ad(base.parent/"002_single_cell/tumor_processed.h5ad", backed="r")
symbols = adata.var_names.to_numpy()
methods = ["monocle_pseudotime", "palantir_pseudotime"]
scores = {}
for scope, cohort in [("all", traj), ("CNV_supported", traj[traj.malignancy_002.eq("malignant_CNV_supported")])]:
    by_method = {method:{} for method in methods}
    for patient, s in cohort.groupby("patient"):
        ids = adata.obs_names.get_indexer(s.index)
        order = np.argsort(ids)
        s = s.iloc[order]
        # 以同患者数据估计表达与拟时序秩的偏相关。正值代表随拟时序增高。
        x = adata.X[ids[order], :].astype(np.float64)
        logdepth = np.log1p(s.total_counts.to_numpy())
        design = np.column_stack([np.ones(len(s)), logdepth])
        q, _ = np.linalg.qr(design)
        nuisance = (x.T @ q).T
        sd = np.sqrt(np.maximum(np.asarray(x.power(2).sum(axis=0)).ravel() -
                                (nuisance**2).sum(axis=0), 0))
        nonconstant = sd > np.sqrt(np.finfo(float).eps) * np.maximum(
            np.sqrt(np.asarray(x.power(2).sum(axis=0)).ravel()), 1)
        for method in methods:
            r = rankdata(s[method])
            r = r - q @ (q.T @ r)
            denom = sd * np.linalg.norm(r)
            value = np.divide(np.asarray(x.T @ r).ravel(), denom,
                              out=np.zeros(len(symbols)), where=nonconstant & (denom > 0))
            by_method[method][patient] = np.clip(value, -1, 1)
    for method, groups in by_method.items():
        scores[scope, method] = pd.DataFrame(groups, index=symbols)
adata.file.close()

# 所有比较共用基因背景。患者内恒定基因无可估计效应，保留零关联。
universe = np.logical_or.reduce([(values != 0).any(axis=1).to_numpy() for values in scores.values()])
ranks = {}
for (scope, method), frame in scores.items():
    frame = frame.loc[universe]
    ranks[f"{scope}_{method}"] = frame.mean(axis=1)
    if scope == "all":
        frame.to_csv(out/f"{method}_per_patient.csv", index_label="gene")
pd.DataFrame(ranks).to_csv(out/"patient_equal_gene_ranks.csv", index_label="gene")
