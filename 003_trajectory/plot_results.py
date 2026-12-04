from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

out = Path(__file__).resolve().parent
data = pd.read_csv(out / "cells.csv", index_col=0, dtype={"leiden":str})
data = data.join(pd.read_csv(out / "umap.csv", index_col=0))
pal = pd.read_csv(out / "palantir_cells.csv", index_col="cell")
probs = pd.read_csv(out / "palantir_fate_probabilities.csv", index_col="cell")
data = data.join(pal)
data["Palantir_fate"] = probs.idxmax(axis=1)
mono_path = out / "monocle_cells.csv"
if mono_path.exists():
    data = data.join(pd.read_csv(mono_path, index_col="cell").rename(
        columns={"Pseudotime":"monocle_pseudotime", "State":"Monocle_state"}))
methods = {name.removesuffix("_pseudotime"):name for name in data if name.endswith("_pseudotime")}
markers = ["NPC_like", "OC_like", "AC_like", "MES_like", "cycling"]
technical = ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
root = pd.read_csv(out / "palantir_root.csv").iloc[0]
terminal_names = {cell:f"Fate {i}" + (" (root)" if cell == root.cell else "")
                  for i, cell in enumerate(probs.columns, start=1)}
palette = "viridis"

def embedding(ax, values, title, point=None):
    order = np.argsort(values.to_numpy())
    xy = data[["UMAP1", "UMAP2"]].to_numpy()
    artist = ax.scatter(*xy[order].T, c=values.iloc[order], cmap=palette, s=3, linewidth=0)
    if point in data.index:
        ax.scatter(*data.loc[point,["UMAP1","UMAP2"]], color="black", s=40, marker="x")
    ax.set(title=title, xticks=[], yticks=[], aspect="equal")
    plt.colorbar(artist, ax=ax, shrink=.75)

fig, axes = plt.subplots(1, len(methods)+1, figsize=(5*(len(methods)+1), 4), layout="constrained")
for ax, (name, col) in zip(axes, methods.items()):
    early = root.cell if name=="palantir" else pd.read_csv(out/"monocle_root.csv").iloc[0].cell
    embedding(ax, data[col], f"{name.capitalize()} pseudotime", early)
embedding(axes[-1], data.palantir_entropy, "Palantir differentiation potential")
fig.savefig(out/"pseudotime_umap.png", dpi=160)
plt.close(fig)

fig, axes = plt.subplots(len(probs.columns), 1, figsize=(6, 4*len(probs.columns)), squeeze=False, layout="constrained")
for ax, name in zip(axes[:,0], probs):
    embedding(ax, probs[name].reindex(data.index), terminal_names[name], name)
fig.savefig(out/"palantir_fate_probability.png", dpi=150)
plt.close(fig)

# 在每种方法和分支内以拟时序十分位汇总状态分数，并保留 CNV 支持子集对照。
trend_rows = []
corr_rows = []
for method, time in methods.items():
    branch = "Palantir_fate" if method=="palantir" else "Monocle_state"
    for scope, cohort in [("all", data), ("CNV_supported", data[data.malignancy_002.eq("malignant_CNV_supported")])]:
        for name, block in cohort.groupby(branch):
            if block[time].nunique() < 2:
                continue
            bins = pd.qcut(block[time], q=10, duplicates="drop")
            med = block.groupby(bins, observed=True)[[time]+markers].median().reset_index(drop=True)
            trend_rows.append(med.rename(columns={time:"pseudotime"}).assign(
                method=method, branch=terminal_names.get(name,name), scope=scope))
        for patient, block in cohort.groupby("patient"):
            measures = [col for col in [*markers,*technical,*methods.values()] if col != time]
            correlations = block[[time]+measures].corr(method="spearman")[time].drop(time)
            corr_rows.extend((method,scope,patient,len(block),key,value) for key,value in correlations.items())
    composition = pd.crosstab(data[branch], data.patient)
    composition.to_csv(out/f"{method}_branch_patient.csv")
    cnv = pd.crosstab(data[branch], data.malignancy_002)
    cnv.to_csv(out/f"{method}_branch_cnv.csv")
    fig, axes = plt.subplots(2,1,figsize=(10,7),layout="constrained")
    for ax, t, caption in zip(axes,[composition,cnv],["Patient","CNV label"]):
        t = t.rename(index=terminal_names)
        t.div(t.sum(axis=1),axis=0).plot.bar(stacked=True,ax=ax,rot=0,
                                              color=sns.color_palette("husl", len(t.columns)))
        ax.set(ylabel="Cell fraction", title=caption)
        ax.legend(bbox_to_anchor=(1,1),loc="upper left",ncol=2 if caption=="Patient" else 1)
    fig.savefig(out/f"{method}_branch_composition.png",dpi=160)
    plt.close(fig)
trends = pd.concat(trend_rows)
trends.to_csv(out/"state_trends.csv",index=False)
pd.DataFrame(corr_rows,columns=["method","scope","patient","cells","metric","spearman"]).to_csv(
    out/"pseudotime_patient_associations.csv",index=False)
for method, part in trends.groupby("method"):
    long = part.melt(id_vars=["pseudotime","branch","scope"],value_vars=markers,
                     var_name="State marker panel",value_name="Score")
    grid = sns.relplot(data=long,x="pseudotime",y="Score",hue="branch",style="scope",
                      col="State marker panel",col_wrap=3,kind="line",
                      facet_kws={"sharey":False},height=3.1)
    grid.savefig(out/f"{method}_state_trends.png",dpi=160)
    plt.close(grid.figure)

# 用 Palantir 每个终末概率作为权重，概括相应的表达程序。
scores = probs.T @ data.loc[probs.index,markers]
scores = scores.div(probs.sum(axis=0),axis=0).rename(index=terminal_names)
scores.to_csv(out/"palantir_terminal_marker_scores.csv")
fig, ax = plt.subplots(figsize=(7,4),layout="constrained")
sns.heatmap(scores,cmap="vlag",center=0,annot=True,fmt=".2f",ax=ax)
fig.savefig(out/"palantir_terminal_marker_scores.png",dpi=160)
plt.close(fig)
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), layout="constrained")
for ax, column in zip(axes, ["Grade", "patient", "malignancy_002"]):
    palette = sns.color_palette("husl", n_colors=data[column].nunique())
    for color, (label, block) in zip(palette, data.groupby(column)):
        ax.scatter(block.UMAP1, block.UMAP2, s=2, linewidth=0, label=label, color=color)
    ax.set(title=column, xticks=[], yticks=[], aspect="equal")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), markerscale=3, fontsize="small")
fig.savefig(out/"trajectory_context_umap.png",dpi=160)
plt.close(fig)
if "Monocle_state" in data:
    m = pd.read_csv(out/"monocle_root.csv").iloc[0]
    a = data.Monocle_state.eq(m.root_state)
    b = data.leiden.eq(str(root.group))
    overlap = pd.DataFrame([{"monocle_state":m.root_state, "palantir_group":root.group,
                             "monocle_cells":a.sum(), "palantir_cells":b.sum(),
                             "intersection":(a & b).sum(),
                             "jaccard":(a & b).sum()/(a | b).sum()}])
    overlap.to_csv(out/"root_overlap.csv",index=False)
    states = pd.read_csv(out/"monocle_root_ranks.csv").state
    node_scores = data.loc[data.Monocle_state.isin(states)].groupby("Monocle_state")[markers].median()
    node_scores.to_csv(out/"monocle_terminal_marker_scores.csv")
    fig, ax = plt.subplots(figsize=(7,4),layout="constrained")
    sns.heatmap(node_scores,cmap="vlag",center=0,annot=True,fmt=".2f",ax=ax)
    fig.savefig(out/"monocle_terminal_marker_scores.png",dpi=160)
    plt.close(fig)
data.to_csv(out/"cell_trajectory.csv",index_label="cell")
print(scores.to_string(),flush=True)


