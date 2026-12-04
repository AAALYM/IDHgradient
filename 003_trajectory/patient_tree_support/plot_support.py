"""Draw the 003-1 reference topology with patient-level support denominators."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

OUT = Path(__file__).resolve().parent
segments = pd.read_csv(OUT / "reference_segments.csv")
junctions = pd.read_csv(OUT / "junctions_summary.csv")
links = pd.read_csv(OUT / "links_summary.csv")
tree = nx.from_pandas_edgelist(segments, "vertex_a", "vertex_b", "segment")

# Use a schematic tree layout so branch labels have room. Orient the drawing
# from the saved 003-1 tip solely to arrange it, with no arrows or time axis.
root_cell = pd.read_csv(OUT.parent / "monocle_root.csv").at[0, "cell"]
root = pd.read_csv(OUT / "reference/cells.csv").set_index("cell").at[root_cell, "vertex"]
walk = nx.dfs_tree(tree, source=root, sort_neighbors=sorted)
depth = nx.single_source_shortest_path_length(walk, root)
positions = {}
tips = [node for node in walk if walk.out_degree(node) == 0]
for position, tip in enumerate(tips):
    positions[tip] = (depth[tip], -position)
for node in reversed(list(walk)):
    children = list(walk.successors(node))
    if children:
        positions[node] = (depth[node], sum(positions[x][1] for x in children) / len(children))

# Draw the saved connectivity and identify the reference segments.
fig, (ax, table_ax) = plt.subplots(1, 2, figsize=(13, 6), width_ratios=(1.05, 1.20),
                                   layout="constrained")
for a, b, data in walk.to_undirected().edges(data=True):
    xa, ya = positions[a]
    xb, yb = positions[b]
    ax.plot([xa, xb], [ya, yb], color="#91A3A7", linewidth=2.6, zorder=1)
    ax.text((xa + xb) / 2, (ya + yb) / 2, tree[a][b]["segment"], ha="center", va="center",
            color="#28464E", bbox=dict(facecolor="white", edgecolor="none", pad=2))
primary = junctions.loc[junctions.policy.eq("plurality")].set_index("junction")
for vertex, (x, y) in positions.items():
    label = f"J{vertex}"
    if label in primary.index:
        values = primary.loc[label]
        ax.scatter(x, y, color="#007F76", s=45, zorder=3)
        ax.annotate(f"{label}  {values.supported:g}/{values.evaluable_patients:g}",
                    (x, y), xytext=(0, 11), textcoords="offset points", ha="center",
                    weight="bold", fontsize=9, color="#075E57",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1))
    else:
        ax.scatter(x, y, color="#243E46", s=27, zorder=3)
        ax.annotate(f"Tip {vertex}", (x, y), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=9,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1))
ax.set_title("Original uncorrected CGGA topology", loc="left", fontweight="bold")
ax.text(0, 0.03, "Junction labels show full-fork support / evaluable patients.",
        transform=ax.transAxes, fontsize=9, color="#4A5B5F")
ax.set(xlim=(-0.6, max(depth.values()) + 0.6),
       ylim=(-len(tips) + 0.05, 0.7))
ax.axis("off")

# Show two-arm support alongside coverage and the stricter mapping sensitivity.
links = links.pivot(index=["junction", "arm_a", "arm_b"], columns="policy",
                    values=["supported", "evaluable_patients", "covered_patients"])
rows = []
for (junction, a, b), row in links.iterrows():
    rows.append([junction, f"{a} + {b}",
        f'{row["supported", "plurality"]:g}/{row["evaluable_patients", "plurality"]:g}',
        f'{row["supported", "majority"]:g}/{row["evaluable_patients", "majority"]:g}',
        f'{row["covered_patients", "plurality"]:g}'])
table_ax.axis("off")
table_ax.set_title("Local connection support by patient", loc="left", fontweight="bold")
table = table_ax.table(cellText=rows,
    colLabels=["Junction", "Segments", "Top label", "Majority", "Covered"],
    colWidths=[0.16, 0.19, 0.22, 0.22, 0.17],
    cellLoc="center", bbox=[0, 0.15, 1, 0.80])
table.auto_set_font_size(False)
table.set_fontsize(9)
for (row, col), cell in table.get_celld().items():
    cell.set_edgecolor("white")
    cell.set_facecolor("#164952" if row == 0 else "#EDF5F4" if row % 2 else "#F6F9F9")
    if row == 0:
        cell.get_text().set_color("white")
        cell.get_text().set_weight("bold")
table_ax.text(0, 0.07, "Top label and majority: supported / evaluable patients.\n"
              "Covered: patients with cells observed on both segments.",
              transform=table_ax.transAxes, fontsize=9, color="#4A5B5F", va="center")
fig.savefig(OUT / "uncorrected_tree_patient_support.png", dpi=190, facecolor="white")
