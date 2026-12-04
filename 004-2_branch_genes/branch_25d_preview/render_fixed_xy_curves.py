"""NLGN1 preview with fixed DDRTree geometry and fixed sample anchors."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import statsmodels.api as sm

# Recover the original background and the native vertex-to-cell mapping.
out = Path(__file__).resolve().parent
project = out.parents[1]
traj = project / "003_2_trajectory"
cells = pd.read_csv(traj / "monocle_cells.csv").merge(
    pd.read_csv(traj / "monocle_path_segments.csv")[["cell","patient","vertex","TrajectoryPath"]],
    on="cell"
)
vertices = pd.read_csv(out / "tree_vertices.csv").set_index("vertex")
edges = pd.read_csv(out / "tree_edge_ids.csv")
graph = nx.from_pandas_edgelist(edges,"source","target")
root_cell = pd.read_csv(traj / "monocle_root.csv").cell.iloc[0]
root = cells.set_index("cell").loc[root_cell,"vertex"]
fork = pd.read_csv(out.parent / "early_window.csv").iloc[0]
palette = {"Shared trunk":"#64748b","Leaf 70":"#126a71","Leaf 102":"#b65332"}
gene = "NLGN1"

# Preserve the preview's original patient x-y anchors and fit only the heights.
samples = pd.read_csv(traj / "protein_branch_sample_support.csv").set_index("Cohort_ID")
proteins = pd.read_csv(project / "004-1_branch_proteomics/proteomics_003_aligned.tsv",
                       sep="\t").set_index("Protein.Group")
periphery = cells.loc[cells.TrajectoryPath.ne("Shared trunk")]
anchors = []
for sample, row in samples.iterrows():
    pool = periphery.loc[periphery.patient.eq(row.trajectory_patient)]
    xy = pool[["DDRTree1","DDRTree2"]]
    nearest = (xy - xy.median()).pow(2).sum(axis=1).idxmin()
    abundance = proteins.loc["Q8N2Q7",sample]
    if pd.notna(abundance) and abundance > 0:
        anchors.append({**pool.loc[nearest].to_dict(),"fraction":1-row.leaf102_fraction,
                        "log2_protein":np.log2(abundance)})
anchors = pd.DataFrame(anchors)
design = sm.add_constant(anchors.fraction)
anchors["fitted"] = sm.OLS(anchors.log2_protein,design).fit().predict(design)
stat = pd.read_csv(traj / "protein_branch_associations.csv").set_index("gene").loc[gene]

# Draw identical x-y trees and Grade annotations underneath both fitted layers.
fig = plt.figure(figsize=(13,6.6))
axes = [fig.add_subplot(1,2,i,projection="3d") for i in (1,2)]
rna_floor = 0
protein_floor = np.floor(anchors.log2_protein.min()) - 1
for ax, floor in zip(axes,[rna_floor,protein_floor]):
    for edge in edges.itertuples(index=False):
        xy = vertices.loc[[edge.source,edge.target]]
        ax.plot(xy.x,xy.y,[floor,floor],color="#475569",lw=1)
    for branch, group in cells.groupby("TrajectoryPath"):
        ax.scatter(group.DDRTree1,group.DDRTree2,np.full(len(group),floor),
                   color=palette[branch],s=1,alpha=.08,depthshade=False)
    for x,y,tag,branch in [
        (-4.0,-10.4,"Grade 2-enriched trunk\nGrade 2: 51.26%","Shared trunk"),
        (3.1,-1.7,"Grade 3 label-enriched\nGrade 3: 26.51%","Leaf 70"),
        (-9.4,-.2,"R4-enriched branch\nR4: 49.16%","Leaf 102"),
    ]:
        ax.text(x,y,floor,tag,color=palette[branch],ha="center",fontsize=8,zorder=20,
                bbox=dict(facecolor="white",edgecolor="none",alpha=.9,pad=2))
    ax.set(xlabel="DDRTree 1",ylabel="DDRTree 2",
           xlim=(cells.DDRTree1.min(),cells.DDRTree1.max()),
           ylim=(cells.DDRTree2.min(),cells.DDRTree2.max()))
    ax.view_init(elev=34,azim=-68)
    ax.set_box_aspect((1,1,.62))
    ax.grid(False)

# Evaluate tradeSeq heights at the median observed time of each native vertex.
# Unoccupied vertices take a time interpolated between their occupied neighbors.
rna = pd.read_csv(out.parent / "tradeseq_smoothers.csv").query("gene == @gene")
vertex_time = cells.groupby("vertex").Pseudotime.median()
for lineage,leaf in enumerate([70,102],start=1):
    path = nx.shortest_path(graph,root,leaf)
    xy = vertices.loc[path].to_numpy()
    distance = np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
    fit = rna.loc[rna.lineage.eq(lineage)].sort_values("time")
    times = vertex_time.reindex(path).to_numpy(copy=True)
    times[0],times[-1] = fit.time.min(),fit.time.max()
    split = path.index(int(fork.fork_vertex))
    times[split] = fork.fork_pseudotime
    known = np.isfinite(times)
    times = np.interp(distance,distance[known],times[known])
    heights = np.interp(times,fit.time,fit.yhat)
    color = palette[f"Leaf {leaf}"]
    axes[0].plot(*xy[:split+1].T,heights[:split+1],color=color,lw=3,ls="--")
    axes[0].plot(*xy[split:].T,heights[split:],color=color,lw=3)
axes[0].set(title="RNA | tradeSeq fit at fixed tree vertices",zlabel="Fitted RNA abundance",
            zlim=(rna_floor,rna.yhat.max()*1.08))

# Join fitted heights in anchor order within each branch, without relocating
# samples or drawing a connection across the two branches.
for branch, group in anchors.groupby("TrajectoryPath"):
    group = group.sort_values("Pseudotime")
    axes[1].plot(group.DDRTree1,group.DDRTree2,group.fitted,color=palette[branch],lw=3)
axes[1].set(title="Protein | fitted at fixed sample anchors",zlabel="log2 tissue protein",
            zlim=(protein_floor,np.ceil(anchors.log2_protein.max())))
fig.suptitle("NLGN1 | Fixed x-y coordinates, fitted expression heights",fontsize=16,fontweight="bold")
fig.text(.5,.063,
         f"Protein heights fitted from Leaf 70 fraction (n = {len(anchors)}, Spearman rho = {-stat.rho:.3f}, raw p = {stat.p:.4f}).",
         ha="center",fontsize=10)
fig.text(.5,.032,"Protein lines connect fitted values at the original sample anchors within each branch.",
         ha="center",fontsize=10)
fig.subplots_adjust(left=.025,right=.96,bottom=.14,top=.87,wspace=.04)
fig.savefig(out / "NLGN1_fixed_xy_curves_25d_preview.png",dpi=160,bbox_inches="tight")
