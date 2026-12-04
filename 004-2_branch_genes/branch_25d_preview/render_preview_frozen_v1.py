"""Illustration on the actual DDRTree geometry, with synthetic heights."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# Use the same corrected tree and x-y limits in both panels.
out = Path(__file__).resolve().parent
root = out.parents[1]
tree = pd.read_csv(out / "tree_edges.csv")
directory = root / "003_2_trajectory"
cells = pd.read_csv(directory / "monocle_cells.csv").merge(
    pd.read_csv(directory / "monocle_path_segments.csv")[["cell", "patient", "TrajectoryPath"]],
    on="cell",
)
matched = pd.read_csv(directory / "protein_branch_sample_support.csv")
rng = np.random.default_rng(8)  # Reuse the project seed; heights are illustration only.
palette = {"Shared trunk": "#64748b", "Leaf 70": "#126a71", "Leaf 102": "#b65332"}
labels = ["Grade 2-enriched trunk", "Grade 3 label-enriched branch", "R4-enriched branch"]

# Thin only the preview points for a readable schematic.
points = cells.iloc[::int(np.ceil(np.sqrt(len(cells))))].copy()
points["height"] = rng.uniform(0, 1, size=len(points))
fig = plt.figure(figsize=(13, 6.6))
axes = [fig.add_subplot(1, 2, i, projection="3d") for i in (1, 2)]
for ax in axes:
    for edge in tree.itertuples(index=False):
        ax.plot([edge.x, edge.xend], [edge.y, edge.yend], [0, 0],
                color="#475569", lw=1.0)
    for branch, group in cells.groupby("TrajectoryPath"):
        ax.scatter(group.DDRTree1, group.DDRTree2, np.zeros(len(group)),
                   color=palette[branch], s=1, alpha=.08, depthshade=False)
    ax.set(xlabel="DDRTree 1", ylabel="DDRTree 2", zlim=(0, 1))
    ax.set_zticks([])
    ax.view_init(elev=34, azim=-68)
    ax.set_box_aspect((1, 1, .62))
    ax.grid(False)

# Label each trajectory segment directly on the x-y plane. Offsets are for label
# placement only; the tree and expression coordinates are unchanged.
plane_labels = [
    (-4.0, -10.4, "Grade 2-enriched trunk\nGrade 2: 51.26%", "Shared trunk"),
    (3.1, -1.7, "Grade 3 label-enriched\nGrade 3: 26.51%", "Leaf 70"),
    (-9.4, -.2, "R4-enriched branch\nR4: 49.16%", "Leaf 102"),
]
for ax in axes:
    for x, y, label, branch in plane_labels:
        ax.text(x, y, 0, label, color=palette[branch], fontsize=9,
                ha="center", va="center", fontweight="bold", zorder=20,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": .88, "pad": 2})

# RNA: each marker rises above its own observed cell coordinates.
for branch, group in points.groupby("TrajectoryPath"):
    axes[0].scatter(group.DDRTree1, group.DDRTree2, group.height,
                    color=palette[branch], s=13, alpha=.85, depthshade=False)
axes[0].set_title("RNA | one point per cell", fontweight="bold", pad=0)
axes[0].set_zlabel("Cell expression")

# Protein: place each matched sample once. Snap its median peripheral-cell
# coordinates to the closest actual cell from that same patient.
periphery = cells.loc[cells.TrajectoryPath.ne("Shared trunk")]
anchors = []
for patient in matched.trajectory_patient:
    patient_cells = periphery.loc[periphery.patient.eq(patient)]
    xy = patient_cells[["DDRTree1", "DDRTree2"]]
    nearest = (xy - xy.median()).pow(2).sum(axis=1).idxmin()
    anchors.append(patient_cells.loc[nearest, ["DDRTree1", "DDRTree2"]])
anchors = pd.DataFrame(anchors)
heights = rng.uniform(0, 1, size=len(anchors))
for (x, y), height in zip(anchors.itertuples(index=False, name=None), heights):
    axes[1].plot([x, x], [y, y], [0, height], color="#7545a0", alpha=.55, lw=1)
axes[1].scatter(anchors.DDRTree1, anchors.DDRTree2, heights,
                color="#7545a0", edgecolors="white", s=43, depthshade=False)
axes[1].set_title(f"Protein | one point per sample (n = {len(anchors)})", fontweight="bold", pad=0)
axes[1].set_zlabel("Tissue protein abundance")

# Keep the legend and the synthetic-data label outside the plot panels.
handles = [Line2D([], [], marker="o", linestyle="", color=c, label=label)
           for c, label in zip(palette.values(), labels)]
fig.suptitle("2.5D layout preview | real DDRTree, synthetic expression heights",
             fontsize=16, fontweight="bold", y=.98)
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5,.015), ncol=len(handles), frameon=False)
fig.subplots_adjust(left=.025, right=.96, bottom=.105, top=.86, wspace=.04)
fig.savefig(out / "branch_expression_25d_preview.png", dpi=160, bbox_inches="tight")
