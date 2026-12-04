"""Render real CCS and GRM5 heights using the frozen v1 2.5D layout."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# Read the native 003-2 tree, observed cell coordinates, and matched abundances.
out = Path(__file__).resolve().parent
root = out.parents[1]
trajectory = root / "003_2_trajectory"
tree = pd.read_csv(out / "tree_edges.csv")
cells = pd.read_csv(trajectory / "monocle_cells.csv").merge(
    pd.read_csv(trajectory / "monocle_path_segments.csv")[["cell","patient","TrajectoryPath"]],
    on="cell",
).merge(pd.read_csv(out / "ccs_grm5_rna_heights.csv"), on="cell")
matches = pd.read_csv(trajectory / "protein_branch_sample_support.csv").set_index("Cohort_ID")
protein = pd.read_csv(root / "004-1_branch_proteomics/proteomics_003_aligned.tsv",
                      sep="\t").set_index("Protein.Group")
stats = pd.read_csv(trajectory / "protein_branch_associations.csv").set_index("gene")
palette = {"Shared trunk":"#64748b","Leaf 70":"#126a71","Leaf 102":"#b65332"}
labels = ["Grade 2-enriched trunk","Grade 3 label-enriched branch","R4-enriched branch"]
plane_labels = [
    (-4.0,-10.4,"Grade 2-enriched trunk\nGrade 2: 51.26%","Shared trunk"),
    (3.1,-1.7,"Grade 3 label-enriched\nGrade 3: 26.51%","Leaf 70"),
    (-9.4,-.2,"R4-enriched branch\nR4: 49.16%","Leaf 102"),
]

# Reproduce the frozen sample anchor rule and keep one anchor per sample.
periphery = cells.loc[cells.TrajectoryPath.ne("Shared trunk")]
anchors = []
for sample, patient in matches.trajectory_patient.items():
    xy = periphery.loc[periphery.patient.eq(patient),["DDRTree1","DDRTree2"]]
    pos = (xy - xy.median()).pow(2).sum(axis=1).idxmin()
    anchors.append({"sample":sample,**xy.loc[pos].to_dict()})
anchors = pd.DataFrame(anchors).set_index("sample")

for gene in ["CCS","GRM5"]:
    # Map observed RNA values and the previously analyzed log2 protein values to z.
    stat = stats.loc[gene]
    abundance = protein.loc[stat.protein_group,anchors.index]
    samples = anchors.assign(z=np.log2(abundance.where(abundance.gt(0)))).dropna(subset=["z"])
    protein_floor = min(0,np.floor(samples.z.min()))
    fig = plt.figure(figsize=(13,6.6))
    axes = [fig.add_subplot(1,2,i,projection="3d") for i in (1,2)]
    for ax, floor in zip(axes,[0,protein_floor]):
        for e in tree.itertuples(index=False):
            ax.plot([e.x,e.xend],[e.y,e.yend],[floor,floor],color="#475569",lw=1)
        for branch, group in cells.groupby("TrajectoryPath"):
            ax.scatter(group.DDRTree1,group.DDRTree2,np.full(len(group),floor),
                       color=palette[branch],s=1,alpha=.08,depthshade=False)
        for x,y,label,branch in plane_labels:
            ax.text(x,y,floor,label,color=palette[branch],fontsize=9,ha="center",
                    va="center",fontweight="bold",zorder=20,
                    bbox={"facecolor":"white","edgecolor":"none","alpha":.88,"pad":2})
        ax.set(xlabel="DDRTree 1",ylabel="DDRTree 2")
        ax.view_init(elev=34,azim=-68)
        ax.set_box_aspect((1,1,.62))
        ax.grid(False)

    # Cells with zero RNA are already visible in the background at z = 0.
    positive = cells.loc[cells[gene].gt(0)]
    for branch, group in positive.groupby("TrajectoryPath"):
        axes[0].scatter(group.DDRTree1,group.DDRTree2,group[gene],
                        color=palette[branch],s=3,alpha=.35,depthshade=False)
    axes[0].set_title("RNA | one point per cell",fontweight="bold",pad=0)
    axes[0].set_zlabel("ln(1 + size-factor-normalized UMI)")
    axes[0].set_zlim(0,cells[gene].max()*1.08)

    # Display measured bulk protein heights as purple points with vertical guides.
    for x,y,z in samples.itertuples(index=False,name=None):
        axes[1].plot([x,x],[y,y],[protein_floor,z],color="#7545a0",alpha=.55,lw=1)
    axes[1].scatter(samples.DDRTree1,samples.DDRTree2,samples.z,
                    color="#7545a0",edgecolors="white",s=43,depthshade=False)
    axes[1].set_title(f"Protein | one point per sample (n = {len(samples)})",fontweight="bold",pad=0)
    axes[1].set_zlabel("log2 tissue protein abundance")
    axes[1].set_zlim(protein_floor,np.ceil(samples.z.max()))

    # Use the previous association test; the x-y anchors are display positions.
    fig.suptitle(f"{gene} | RNA and protein on the corrected DDRTree",
                 fontsize=16,fontweight="bold",y=.98)
    fig.text(.5,.085,f"Protein vs. Leaf 70 fraction: Spearman rho = {-stat.rho:+.3f}, raw permutation p = {stat.p:.4f}",
             ha="center",fontsize=10)
    handles = [Line2D([],[],marker="o",linestyle="",color=color,label=label)
               for color,label in zip(palette.values(),labels)]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.015),ncol=len(handles),frameon=False)
    fig.subplots_adjust(left=.025,right=.96,bottom=.14,top=.86,wspace=.04)
    fig.savefig(out / f"{gene}_branch_expression_25d.png",dpi=160,bbox_inches="tight")
    plt.close(fig)
