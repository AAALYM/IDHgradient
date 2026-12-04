import subprocess
import sys
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import palantir
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

out = Path(__file__).resolve().parent
temp = out / ".tmp" / "harmony"
temp.mkdir(parents=True, exist_ok=True)
cells = pd.read_csv(out / "cells.csv", index_col=0)
pca = pd.read_csv(out / "pca.csv", index_col=0).loc[cells.index]
# 校正患者变量。Grade 本身与患者关联，校正版只作敏感性对照。
correction = harmonypy.run_harmony(pca.to_numpy(), cells, "patient")
corrected = np.asarray(correction.Z_corr)
if corrected.shape != pca.shape:
    corrected = corrected.T
obs = cells.copy()
a = ad.AnnData(corrected, obs=obs)
sc.pp.neighbors(a, use_rep="X")
sc.tl.leiden(a, flavor="igraph", n_iterations=2)
obs["leiden"] = a.obs.leiden.astype(str)
obs.to_csv(temp / "cells.csv")
dm = palantir.utils.run_diffusion_maps(pd.DataFrame(corrected, index=obs.index))
palantir.utils.determine_multiscale_space(dm).to_csv(temp / "diffusion_space.csv")
subprocess.run([sys.executable, str(out/"run_palantir.py"), str(temp)], check=True)
primary = pd.read_csv(out/"palantir_cells.csv", index_col="cell")
corrected_result = pd.read_csv(temp/"palantir_cells.csv", index_col="cell")
comparison = []
for analysis, path, metadata in [("uncorrected",out,cells), ("Harmony",temp,obs)]:
    root = pd.read_csv(path/"palantir_root.csv").iloc[0]
    root_group = metadata[metadata.leiden.astype(str).eq(str(root.group))]
    patient_counts = root_group.patient.value_counts()
    row = pd.read_csv(path/"palantir_root_ranks.csv").iloc[0]
    prob = pd.read_csv(path/"palantir_fate_probabilities.csv", index_col="cell")
    row = {"analysis":analysis, "root_group":root.group, "root_cell":root.cell,
           "root_patient":root.patient, "root_count":len(root_group),
           "root_patients":len(patient_counts), "dominant_patient":patient_counts.index[0],
           "dominant_patient_fraction":patient_counts.iloc[0]/len(root_group),
           "grade2_enrichment":row.enrichment, "inferred_fates":prob.shape[1],
           "root_among_fates":root.cell in prob.columns}
    comparison.append(row)
table = pd.DataFrame(comparison)
table["pseudotime_rank_vs_primary"] = [1, primary.palantir_pseudotime.corr(
    corrected_result.palantir_pseudotime, method="spearman")]
table["expression_cluster_ARI_vs_primary"] = [1, adjusted_rand_score(cells.leiden,obs.leiden)]
table.to_csv(out/"harmony_sensitivity_summary.csv",index=False)
print(table.to_string(index=False),flush=True)
# 仅保留对照汇总和复现脚本。
for filename in ("cells.csv","diffusion_space.csv","palantir_root_ranks.csv","palantir_root.csv",
                 "palantir_cells.csv","palantir_fate_probabilities.csv"):
    (temp/filename).unlink()
temp.rmdir()
