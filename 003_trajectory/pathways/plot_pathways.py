from pathlib import Path
from textwrap import fill

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.stats import zscore

out = Path(__file__).resolve().parent
base = out.parent
trajectory = pd.read_csv(base/"cell_trajectory.csv", index_col="cell")
selected = pd.read_csv(out/"figure_pathways.csv").set_index("Term")
source = ad.read_h5ad(base.parent/"002_single_cell/tumor_processed.h5ad", backed="r")
seen = set(pd.read_csv(out/"patient_equal_gene_ranks.csv", usecols=["gene"]).gene)
genes = pd.Index(sorted(seen & set(source.var_names)))
# 一次性转为按列稀疏存储，复用评分背景和归一化表达。
x = source.X.to_memory().tocsc()[:, source.var_names.get_indexer(genes)]
obs = source.obs.join(trajectory[["monocle_pseudotime","palantir_pseudotime","total_counts"]])
source.file.close()
data = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))
print(f"Scoring {len(selected)} pathway panels on {data.n_obs} cells", flush=True)
for file in ["go_bp.gmt","kegg_human.gmt"]:
    for line in (out/file).read_text(encoding="utf-8").splitlines():
        term, _, *genes = line.split("\t")
        if term in selected.index:
            sc.tl.score_genes(data, [gene for gene in dict.fromkeys(genes) if gene in seen],
                              score_name=term)
            print(term, flush=True)
obs = data.obs
del data
methods = {"Monocle 2":"monocle_pseudotime", "Palantir":"palantir_pseudotime"}
rows = []
for scope, cohort in [("All tumor candidates",obs),
                       ("CNV-supported",obs[obs.malignancy_002.eq("malignant_CNV_supported")])]:
    for patient, block in cohort.groupby("patient", observed=True):
        z = block[selected.index].to_numpy()
        # 去掉患者内 log(UMI) 线性关联后标准化通路分数。
        q, _ = np.linalg.qr(np.column_stack([np.ones(len(block)), np.log1p(block.total_counts)]))
        values = pd.DataFrame(zscore(z-q@(q.T@z),axis=0),
                               index=block.index, columns=selected.index)
        for name, time in methods.items():
            # 用患者内拟时序分位顺序分箱，患者各自贡献一条轨迹。
            bins = pd.qcut(block[time], 10, labels=False, duplicates="drop")
            med = values.groupby(bins).median()
            med["decile"] = med.index + 1
            rows.append(med.melt(id_vars=["decile"], var_name="Term", value_name="score")
                        .assign(patient=patient, scope=scope, method=name))
curves = pd.concat(rows,ignore_index=True)
curves.to_csv(out/"pathway_patient_deciles.csv",index=False)
colors={"Monocle 2":"#135b75","Palantir":"#a74325"}
terms=list(selected.index)
fig, axes = plt.subplots((len(terms)+1)//2,2,figsize=(11,2.7*((len(terms)+1)//2)),squeeze=False,layout="constrained")
for ax, term in zip(axes.flat, terms):
    part = curves[curves.Term.eq(term)]
    for (method,scope), group in part.groupby(["method","scope"]):
        q=group.groupby("decile").score.quantile([.25,.5,.75]).unstack()
        ax.plot(q.index,q[.5],color=colors[method],linestyle="-" if scope=="All tumor candidates" else "--",
                label=f"{method} / {scope}")
        if scope=="All tumor candidates":
            ax.fill_between(q.index,q[.25],q[.75],color=colors[method],alpha=.12)
    ax.axhline(0,color="0.8",linewidth=.6)
    ax.set(title=fill(selected.at[term,"display"],48),xlabel="Within-patient pseudotime decile",ylabel="Pathway score (z)")
for ax in list(axes.flat)[len(terms):]:
    ax.set_axis_off()
handles, labels = axes.flat[0].get_legend_handles_labels()
fig.legend(handles,labels,loc="outside upper center",ncol=2,frameon=False)
fig.savefig(out/"pathway_pseudotime_curves.png",dpi=170)
plt.close(fig)

s = pd.read_csv(out/"patient_pathway_stability.csv")
s = s[s.assessment.eq("held_out_patient") & s.Term.isin(terms)].copy()
ts = s.pivot(index=["Term","method"],columns="patient",values="ES")
ts = ts.reindex(pd.MultiIndex.from_product([terms,["monocle_pseudotime","palantir_pseudotime"]]))
ts.index = [f"{selected.at[term,'display']} | {'Monocle 2' if method.startswith('monocle') else 'Palantir'}"
            for term,method in ts.index]
fig, ax = plt.subplots(figsize=(13, .45*len(ts)+2),layout="constrained")
sns.heatmap(ts,cmap="vlag",center=0,ax=ax,cbar_kws={"label":"Patient-specific GSEA ES"})
ax.set(xlabel="Patient",ylabel="")
fig.savefig(out/"pathway_cross_patient_heatmap.png",dpi=170)
plt.close(fig)



