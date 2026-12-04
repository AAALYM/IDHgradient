"""Plot the J20 reference arms and their projections onto patient trees."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from matplotlib.patches import Wedge
import networkx as nx
import pandas as pd

OUT = Path(__file__).resolve().parent
FONT = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
COLORS = {"S1": "#057C78", "S2": "#C76A21", "S3": "#6552A7"}
PATIENTS = {
    "P704": "有两处分岔，三组细胞主要集中于同一侧",
    "P711": "三组两两连接均可见，未汇于同一个分岔点",
    "P633": "S1 只有 1 个细胞，三臂对应难以判定",
}


# Recover the reference regions from the original graph and exported segments.
def read_graph(directory):
    return nx.from_pandas_edgelist(pd.read_csv(directory / "edges.csv"), "source", "target")


reference = read_graph(OUT / "reference")
segments = pd.read_csv(OUT / "reference_segments.csv").set_index("segment")
region = {}
for label in COLORS:
    a, b = segments.loc[label, ["vertex_a", "vertex_b"]]
    for vertex in nx.shortest_path(reference, a, b):
        if reference.degree(vertex) <= 2:
            region[vertex] = label
cell_labels = pd.read_csv(OUT / "reference/cells.csv").set_index("cell").vertex.map(region)


# Place a small pie on each native patient-tree vertex with relevant cells.
# Slice proportions are exact; the minimum display size keeps singleton cells visible.
def vertex_pie(ax, x, y, counts):
    total = counts.sum()
    radius = min(8, 1.8 + 0.49 * total**0.5)
    drawing = DrawingArea(2 * radius, 2 * radius, clip=False)
    angle = 90
    for arm, count in counts.items():
        if count:
            next_angle = angle + 360 * count / total
            drawing.add_artist(Wedge((radius, radius), radius, angle, next_angle,
                                     facecolor=COLORS[arm], edgecolor="white", linewidth=0.35))
            angle = next_angle
    ax.add_artist(AnnotationBbox(drawing, (x, y), frameon=False, pad=0, zorder=3))


fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.1), facecolor="white")
fig.subplots_adjust(left=0.045, right=0.97, top=0.83, bottom=0.14, hspace=0.53, wspace=0.17)
fig.text(0.045, 0.955, "参考树的 J20 三臂，在各患者独立树上落在哪里？",
         fontproperties=FONT, fontsize=24, fontweight="bold", color="#162D35")
fig.text(0.045, 0.905, "用同一细胞的条形码对齐参考树和患者树。每幅患者图采用该患者的原始拟合坐标。",
         fontproperties=FONT, fontsize=11, color="#435A62")

# Draw only the three local reference paths as a schematic, with their endpoints.
ax = axes.flat[0]
ax.set_title("全队列未校正参考树 · J20 局部示意", loc="left", pad=15,
             fontproperties=FONT, fontsize=15, fontweight="bold")
center = (0, 0)
for arm, end, label, alignment in [
    ("S1", (0.95, 0.63), "朝 J119", "left"),
    ("S2", (-0.98, 0.0), "朝 J106", "right"),
    ("S3", (0.95, -0.63), "朝末端 51", "left"),
]:
    x, y = end
    ax.plot([center[0], x], [center[1], y], color=COLORS[arm], lw=4, solid_capstyle="round")
    ax.text(x * 0.57, y * 0.57 + 0.10, arm, ha="center", fontsize=11, color=COLORS[arm],
            fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.text(x + (0.07 if x > 0 else -0.07), y, label, ha=alignment, va="center",
            fontproperties=FONT, fontsize=10, color="#435A62")
ax.scatter(*center, s=105, facecolor="white", edgecolor="#162D35", linewidth=1.5, zorder=4)
ax.text(0, 0.18, "J20", ha="center", fontsize=11, fontweight="bold", color="#162D35")
ax.set(xlim=(-1.58, 1.65), ylim=(-0.99, 0.97))
ax.axis("off")

# Show the actual patient graphs and the full color mixture at each occupied vertex.
for ax, (patient, caption) in zip(axes.flat[1:], PATIENTS.items()):
    directory = OUT / patient
    tree = read_graph(directory)
    coords = pd.read_csv(directory / "vertices.csv").set_index("vertex")
    cells = pd.read_csv(directory / "cells.csv").set_index("cell")
    counts = pd.crosstab(cells.vertex, cell_labels.reindex(cells.index)).reindex(
        columns=COLORS, fill_value=0
    )
    points = {i: (row.x, row.y) for i, row in coords.iterrows()}
    ax.add_collection(LineCollection([(points[a], points[b]) for a, b in tree.edges],
                                     colors="#A7B4B8", linewidths=1.4, zorder=1))
    for vertex, row in counts.iterrows():
        vertex_pie(ax, *points[vertex], row)
    fork_coords = coords.loc[[vertex for vertex, degree in tree.degree if degree > 2]]
    ax.scatter(fork_coords.x, fork_coords.y, s=94, edgecolor="#162D35", facecolor="none",
               linewidth=1.0, zorder=4)
    amounts = "  ·  ".join(f"{arm} {int(n):,}" for arm, n in counts.sum().items())
    ax.set_title(f"{patient}  |  {amounts}", loc="left", pad=16, fontsize=15,
                 fontweight="bold", color="#162D35")
    ax.text(0, 1.0, caption, transform=ax.transAxes, fontproperties=FONT, fontsize=10,
            color="#435A62", va="top")
    x_span, y_span = coords.x.max() - coords.x.min(), coords.y.max() - coords.y.min()
    ax.set(xlim=(coords.x.min() - 0.09*x_span, coords.x.max() + 0.09*x_span),
           ylim=(coords.y.min() - 0.10*y_span, coords.y.max() + 0.27*y_span), aspect="equal")
    ax.set_anchor("N")
    ax.axis("off")

# Keep a shared legend outside all panels.
handles = [Line2D([], [], marker="o", linestyle="none", color=color, label=arm, markersize=7)
           for arm, color in COLORS.items()]
handles.append(Line2D([], [], marker="o", linestyle="none", color="#162D35",
                      markerfacecolor="none", label="患者树分岔点", markersize=7))
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.04, 0.064),
           ncol=len(handles), frameon=False, prop=FONT)
fig.text(0.045, 0.043, "圆饼是投影到同一树顶点的细胞构成。灰线是拟合树的边，圆饼大小仅作展示。",
         fontproperties=FONT, color="#435A62", fontsize=10)
fig.savefig(OUT / "j20_patient_tree_projection.png", dpi=200, facecolor="white")
