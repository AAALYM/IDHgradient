"""Show each patient's cells in the saved expression coordinates of a cohort tree."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# Select the saved model and its native principal tree, keeping each plot separate.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--patient-adjusted", action="store_true")
adjusted = parser.parse_args().patient_adjusted
uncorrected_out = Path(__file__).resolve().parent
if adjusted:
    OUT = uncorrected_out.parents[1] / "003_2_trajectory" / "patient_distributions"
    tree_dir = OUT
    assignment_file = OUT.parent / "monocle_path_segments.csv"
    model_label = "patient-adjusted"
else:
    OUT = uncorrected_out
    tree_dir = OUT / "reference"
    assignment_file = tree_dir / "cells.csv"
    model_label = "uncorrected"

# Read the fitted cell coordinates and the corresponding principal tree.
coordinates = pd.read_csv(OUT.parent / "monocle_cells.csv").set_index("cell")
assignment = pd.read_csv(assignment_file).set_index("cell")
cells = coordinates.join(assignment[["patient"]], how="inner")
vertices = pd.read_csv(tree_dir / "vertices.csv").set_index("vertex")
edges = pd.read_csv(tree_dir / "edges.csv")
tree = np.stack([vertices.loc[edges[column], ["x", "y"]].to_numpy()
                 for column in ["source", "target"]], axis=1)
junction_id = vertices.index[vertices.degree.gt(2)].item() if adjusted else 20
junction = vertices.loc[junction_id, ["x", "y"]]
patients = list(cells.groupby("patient", sort=True))

# Derive a single view from the full cell and tree coordinates and use it in every panel.
extent = np.vstack([cells[["DDRTree1", "DDRTree2"]].to_numpy(), vertices[["x", "y"]]])
low, high = extent.min(axis=0), extent.max(axis=0)
padding = (high - low) * 0.045
limits = np.stack([low - padding, high + padding], axis=1)

# Draw the full cohort and each patient as small multiples, all at the same scale.
columns = 4
rows = int(np.ceil((len(patients) + 2) / columns))
fig, axes = plt.subplots(rows, columns, figsize=(14, 13), facecolor="#F4F7F7")
fig.subplots_adjust(left=0.035, right=0.985, bottom=0.045, top=0.905, wspace=0.13, hspace=0.32)
panels = [("Full cohort", cells), *patients]
for ax, (patient, group) in zip(axes.flat, panels):
    ax.set_facecolor("white")
    ax.scatter(group.DDRTree1, group.DDRTree2, s=8 if patient != "Full cohort" else 4,
               color="#007E83", alpha=0.68 if patient != "Full cohort" else 0.18,
               linewidths=0, zorder=1)
    ax.add_collection(LineCollection(tree, colors="#52656D", linewidths=1.05, alpha=0.8, zorder=2))
    ax.scatter(*junction, s=51, facecolors="none", edgecolors="#CC6119", linewidths=1.6, zorder=3)
    ax.set(xlim=limits[0], ylim=limits[1], xticks=[], yticks=[])
    ax.set_aspect("equal", adjustable="box")
    for spine in ax.spines.values():
        spine.set_color("#D4DEDF")
    panel_title = "Cohort" if patient == "Full cohort" else patient
    ax.set_title(panel_title, loc="left", fontsize=12, fontweight="bold", color="#142E36")
    ax.set_title(f"{len(group):,} cells", loc="right", fontsize=9, color="#4B636B")

# Keep the legend outside the cell panels so the marker and tree stay visible.
for ax in axes.flat[len(panels):]:
    ax.axis("off")
legend = [
    Line2D([], [], marker="o", linestyle="none", color="#007E83", label="Cells in this panel"),
    Line2D([], [], color="#52656D", label=f"{model_label.capitalize()} cohort tree"),
    Line2D([], [], marker="o", linestyle="none", markerfacecolor="none",
           markeredgecolor="#CC6119", markeredgewidth=1.6, label=f"J{junction_id} branch point"),
]
fig.text(0.038, 0.966, f"Patient cells on the {model_label} CGGA tree",
         fontsize=24, fontweight="bold", color="#142E36")
fig.text(0.039, 0.939, "Original DDRTree cell coordinates · Identical view in every panel",
         fontsize=11, color="#4B636B")
axes.flat[len(panels)].legend(handles=legend, loc="center left", frameon=False, fontsize=10)
filename = "patient_cells_on_adjusted_tree.png" if adjusted else "patient_cells_on_uncorrected_tree.png"
fig.savefig(OUT / filename, dpi=190, facecolor=fig.get_facecolor())
