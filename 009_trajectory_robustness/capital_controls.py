"""Re-run official CAPITAL alignment after rerooting or permuting whole node profiles."""
import argparse
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from capital_align import build, compare
from path_support import evaluate_pair

# Use the exploratory replicate seeds listed in METHODS.md.
SEEDS = range(1, 11)


def controls(a, group, tree, seed):
    """Keep the undirected topology and perturb one input tree at a time."""
    rng = np.random.default_rng(seed)
    original_root = next(node for node, degree in tree.in_degree if degree == 0)
    nodes = sorted(tree.nodes)
    alternatives = [node for node in nodes if node != original_root]
    alternate_root = str(rng.choice(alternatives))
    yield "alternate_root", a, nx.bfs_tree(tree.to_undirected(), alternate_root), alternate_root

    # Relabel whole cell groups together. This permutes node expression and held-out
    # scores without replacing cells, averaging clusters, or editing graph edges.
    shuffled = a.copy()
    assignment = dict(zip(nodes, rng.permutation(nodes)))
    shuffled.obs[group] = shuffled.obs[group].cat.rename_categories(assignment)
    yield "permuted_node_profiles", shuffled, tree, original_root


def run(source_a, source_b, output):
    """Save per-pair null outcomes for patient-level calibration."""
    a, ga, ta = build(source_a, "native")
    b, gb, tb = build(source_b, "native")
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for seed in SEEDS:
        for control, shuffled, tree, root in controls(b, gb, tb, seed):
            dest = output / f"{control}_{seed}"
            dest.mkdir()
            row = {"seed": seed, "control": control, "root_b": root}
            try:
                row.update(compare(a, ga, ta, shuffled, gb, tree, dest, dtw=False, plot=False))
                candidates = evaluate_pair(dest)
                for field in ("terminal_supported", "direction_supported"):
                    row[field] = int(candidates[field].sum()) if not candidates.empty else 0
            except (ValueError, KeyError, RuntimeError) as error:
                row.update(status="error", error=str(error))
            rows.append(row)
            pd.DataFrame(rows).to_csv(output / "controls.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("patient_a", type=Path)
    parser.add_argument("patient_b", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.patient_a, args.patient_b, args.output)
