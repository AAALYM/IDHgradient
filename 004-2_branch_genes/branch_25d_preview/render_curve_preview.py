"""Draw a new NLGN1 curve preview using existing RNA and protein results."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import statsmodels.api as sm

# Load the original corrected tree and identify its root and terminal arms.
out = Path(__file__).resolve().parent
base = out.parents[1]
traj = base / "003_2_trajectory"
edges = pd.read_csv(out / "tree_edges.csv")
cells = pd.read_csv(traj / "monocle_cells.csv")
root_id = pd.read_csv(traj / "monocle_root.csv").cell.iloc[0]
root_xy = cells.set_index("cell").loc[root_id, ["DDRTree1", "DDRTree2"]].to_numpy(float)
graph = nx.Graph()
for e in edges.itertuples(index=False):
    graph.add_edge((e.x, e.y), (e.xend, e.yend))
tips = [node for node, degree in graph.degree if degree == 1]
root = min(tips, key=lambda node: np.linalg.norm(root_xy - node))
left, right = sorted(node for node in tips if node != root)
fork = next(node for node, degree in graph.degree if degree > 2)

# Parameterize a display path by cumulative arc length.
def path_xy(start, end, fraction):
    xy = np.asarray(nx.shortest_path(graph, start, end))
    distance = np.r_[0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    return np.column_stack([np.interp(fraction * distance[-1], distance, v) for v in xy.T])

# Use the existing tradeSeq smooths and the observed fork pseudotime.
gene = "NLGN1"
rna = pd.read_csv(out.parent / "tradeseq_smoothers.csv").query("gene == @gene")
fork_time = pd.read_csv(out.parent / "early_window.csv").fork_pseudotime.iloc[0]
palette = {"trunk": "#64748b", "grade3": "#126a71", "r4": "#b65332", "protein": "#7545a0"}
fig = plt.figure(figsize=(13, 6.6))
axes = [fig.add_subplot(1, 2, i, projection="3d") for i in (1, 2)]

# Fit a descriptive straight line to the patient-level log2 abundances.
# Composition runs from the R4 tip (0% Leaf 70) to the Grade 3 tip (100%).
samples = pd.read_csv(traj / "protein_branch_sample_support.csv").set_index("Cohort_ID")
protein = pd.read_csv(base / "004-1_branch_proteomics/proteomics_003_aligned.tsv",
                      sep="\t").set_index("Protein.Group")
p = pd.DataFrame({"fraction": 1 - samples.leaf102_fraction,
                  "abundance": protein.loc["Q8N2Q7", samples.index]}).dropna()
p = p.loc[p.abundance.gt(0)].assign(log2=lambda d: np.log2(d.abundance))
model = sm.OLS(p.log2, sm.add_constant(p.fraction)).fit()
fraction = np.sort(p.fraction.to_numpy())
fitted = model.predict(sm.add_constant(fraction))
display_xy = path_xy(left, right, fraction)
stat = pd.read_csv(traj / "protein_branch_associations.csv").set_index("gene").loc[gene]

# Put the corrected tree at the bottom of each panel, below the expression curves.
floors = [0, np.floor(p.log2.min()) - 1]
for ax, floor in zip(axes, floors):
    for start, end, color in [(root, fork, "trunk"), (fork, right, "grade3"), (fork, left, "r4")]:
        nodes = np.asarray(nx.shortest_path(graph, start, end))
        ax.plot(*nodes.T, np.full(len(nodes), floor), color=palette[color], lw=2.5, alpha=.8)
    for x, y, name, col in [
        (-4.0, -10.4, "Grade 2-enriched trunk\nGrade 2: 51.26%", "trunk"),
        (3.1, -1.7, "Grade 3 label-enriched\nGrade 3: 26.51%", "grade3"),
        (-9.4, -.2, "R4-enriched branch\nR4: 49.16%", "r4"),
    ]:
        ax.text(x, y, floor, name, color=palette[col], ha="center", fontsize=8, zorder=20,
                bbox=dict(facecolor="white", edgecolor="none", alpha=.9, pad=2))
    ax.set(xlabel="DDRTree 1", ylabel="DDRTree 2",
           xlim=(cells.DDRTree1.min(), cells.DDRTree1.max()),
           ylim=(cells.DDRTree2.min(), cells.DDRTree2.max()))
    ax.view_init(elev=34, azim=-68)
    ax.set_box_aspect((1, 1, .62))
    ax.grid(False)

# Draw one RNA curve for each fitted lineage, using a dashed line on the trunk.
for lineage, tip, color in [(1, right, "grade3"), (2, left, "r4")]:
    fit = rna.loc[rna.lineage.eq(lineage)].sort_values("time")
    for start, end, source, target, style in [
        (fit.time.min(), fork_time, root, fork, "--"),
        (fork_time, fit.time.max(), fork, tip, "-"),
    ]:
        time = np.unique(np.r_[start, fit.time.between(start,end).pipe(lambda keep: fit.loc[keep,"time"]), end])
        xy = path_xy(source, target, (time - start) / (end - start))
        axes[0].plot(*xy.T, np.interp(time, fit.time, fit.yhat), color=palette[color], lw=3, ls=style)
axes[0].set(title="RNA | tradeSeq fitted curves", zlabel="Fitted RNA abundance", zlim=(0, rna.yhat.max()*1.08))

# Protein line represents fitted tissue abundance versus composition, not pseudotime.
axes[1].plot(*display_xy.T, fitted, color=palette["protein"], lw=3)
axes[1].set(title="Protein | patient-level composition fit", zlabel="log2 tissue protein",
            zlim=(floors[1], np.ceil(p.log2.max())))
fig.suptitle("NLGN1 | Expression curves on the corrected DDRTree", fontsize=16, fontweight="bold")
fig.text(.5,.055,
         f"Protein fit uses Leaf 70 fraction (n = {len(p)}, Spearman rho = {-stat.rho:.3f}, raw p = {stat.p:.4f}).",
         ha="center",fontsize=10)
fig.text(.5,.025,"RNA time is mapped along each tree arm. Protein x-y positions encode sample composition.",
         ha="center",fontsize=10)
fig.subplots_adjust(left=.025,right=.96,bottom=.13,top=.87,wspace=.04)
fig.savefig(out / "NLGN1_branch_curves_25d_preview.png",dpi=160,bbox_inches="tight")
