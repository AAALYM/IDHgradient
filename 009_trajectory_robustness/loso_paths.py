"""Compare independently learned Monocle 3 paths on cells shared by a LOSO fold."""
import argparse
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

# Exploratory within-path thresholds approved in METHODS.md.
JACCARD = 0.6
RHO = 0.6


def rooted_paths(fit):
    """Return only the finite, rooted component and its occupied terminal routes."""
    cells = pd.read_csv(fit / "monocle3_cells.csv", index_col="cell", dtype={"node": str})
    edges = pd.read_csv(fit / "monocle3_edges.csv", dtype=str)
    root = pd.read_csv(fit / "monocle3_root.csv", dtype=str).iloc[0].node
    tree = nx.from_pandas_edgelist(edges, "from", "to")
    tree.add_node(root)
    component = tree.subgraph(nx.node_connected_component(tree, root))
    if not nx.is_tree(component):
        raise ValueError("Rooted Monocle 3 component is not a tree")

    cells = cells.loc[np.isfinite(cells.pseudotime)]
    paths = {}
    for leaf in sorted(set(component) - {root}):
        if component.degree(leaf) != 1 or not cells.node.eq(leaf).any():
            continue
        nodes = nx.shortest_path(component, root, leaf)
        # Exclude shared trunk nodes when measuring terminal branch identity.
        split = max(
            (i for i, node in enumerate(nodes[:-1]) if component.degree(node) - (i > 0) > 1),
            default=-1,
        )
        paths[leaf] = set(cells.index[cells.node.isin(nodes[split + 1:])])
    return cells, paths


def compare(pooled, fold):
    """Match distal routes one-to-one on shared nuclei and score within-route ranks."""
    base_cells, base_paths = pooled
    fold_cells, fold_paths = rooted_paths(fold)
    shared = set(base_cells.index.intersection(fold_cells.index))
    left = {node: cells & shared for node, cells in base_paths.items()}
    right = {node: cells & shared for node, cells in fold_paths.items()}
    if not left or not right:
        raise ValueError("No occupied rooted terminal routes in pooled or LOSO fit")
    scores = np.zeros((len(left), len(right)))
    for i, a in enumerate(left.values()):
        for j, b in enumerate(right.values()):
            scores[i, j] = len(a & b) / len(a | b) if a | b else 0

    matches = dict(zip(*linear_sum_assignment(scores, maximize=True)))
    rows = []
    for i, (base_leaf, a) in enumerate(left.items()):
        if i not in matches or scores[i, matches[i]] == 0:
            rows.append(dict(base_leaf=base_leaf, status="unmatched", pooled_cells=len(a)))
            continue
        j = matches[i]
        fold_leaf = list(right)[j]
        b = right[fold_leaf]
        members = sorted(a & b)
        # A rank correlation requires variation in both methods.
        x = base_cells.loc[members, "pseudotime"]
        y = fold_cells.loc[members, "pseudotime"]
        rho = spearmanr(x, y).statistic if x.nunique() > 1 and y.nunique() > 1 else np.nan
        rows.append(dict(
            base_leaf=base_leaf, fold_leaf=fold_leaf, status="matched",
            shared_cells=len(shared), matched_cells=len(members), pooled_cells=len(a), fold_cells=len(b),
            jaccard=scores[i, j], rho=rho, retained=scores[i, j] >= JACCARD and rho >= RHO,
        ))
    return rows


def run(pooled, folds, output):
    # Each deleted-patient fit contributes its own row even when it failed.
    baseline = rooted_paths(pooled)
    results = []
    for fold in sorted(folds.glob("loso_*")):
        try:
            results.extend({"fold": fold.name, **row} for row in compare(baseline, fold))
        except (OSError, ValueError, KeyError) as error:
            results.extend(
                {"fold": fold.name, "base_leaf": leaf, "status": "not_evaluable", "reason": str(error)}
                for leaf in baseline[1]
            )
    if not results:
        raise ValueError(f"No LOSO fit folders under {folds}")
    pd.DataFrame(results).to_csv(output, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pooled", type=Path)
    parser.add_argument("folds", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.pooled, args.folds, args.output)
