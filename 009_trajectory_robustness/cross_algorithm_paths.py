"""Pair occupied Monocle 3 endpoints with distinct Palantir terminal fate basins."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from loso_paths import JACCARD, rooted_paths


def rank_correlation(data, x, y):
    """Return missing when a within-patient rank correlation is undefined."""
    values = data[[x, y]].dropna()
    if values[x].nunique() < 2 or values[y].nunique() < 2:
        return np.nan
    return spearmanr(values[x], values[y]).statistic


def compare(fit, endpoint_only=False):
    # Use only finite Monocle 3 cells and remove Palantir ties without a cutoff.
    m3, routes = rooted_paths(fit)
    palantir = pd.read_csv(fit / "palantir_cells.csv", index_col="cell")
    probabilities = pd.read_csv(fit / "palantir_fates.csv", index_col="cell")
    input_cells = pd.read_csv(fit / "cells.csv", index_col="cell")
    root = pd.read_csv(fit / "monocle3_root.csv", dtype=str).iloc[0].cell
    if root in probabilities:
        probabilities = probabilities.drop(columns=root)
    if probabilities.empty:
        raise ValueError("No non-root Palantir terminals")
    shared = m3.index.intersection(palantir.index).intersection(probabilities.index)
    probabilities = probabilities.loc[shared]
    maximum = probabilities.max(axis=1)
    unique = probabilities.eq(maximum, axis=0).sum(axis=1).eq(1) & maximum.gt(0)
    fate = probabilities.loc[unique].idxmax(axis=1)
    valid = set(fate.index)
    merged = m3.pseudotime.rename("m3").to_frame().join(
        palantir.pseudotime.rename("palantir")
    ).join(input_cells[["patient", "original_umi"]])

    # Check true Palantir terminals on exclusive Monocle 3 distal routes. The
    # exact leaf-node option distinguishes vertex coincidence from branch membership.
    anchors = {
        terminal: m3.at[terminal, "node"]
        for terminal in probabilities.columns if terminal in m3.index
    }
    rows = []
    for leaf, route in routes.items():
        candidates = [
            terminal for terminal, node in anchors.items()
            if (node == leaf if endpoint_only else terminal in route)
        ]
        if len(candidates) != 1:
            rows.append({"leaf": leaf, "status": "no_unique_terminal_anchor", "anchors": len(candidates)})
            continue
        terminal = candidates[0]
        path = route & valid
        basin = set(fate.index[fate.eq(terminal)])
        overlap = path & basin
        jaccard = len(overlap) / len(path | basin) if path | basin else np.nan
        if not overlap or jaccard < JACCARD:
            rows.append({"leaf": leaf, "status": "low_overlap", "jaccard": jaccard})
            continue

        # Treat patients as separate units within each matched distal branch.
        for patient, data in merged.loc[sorted(overlap)].groupby("patient"):
            rows.append({
                "leaf": leaf, "patient": patient, "status": "paired_path",
                "jaccard": jaccard, "cells": len(data),
                "m3_palantir_rho": rank_correlation(data, "m3", "palantir"),
                "m3_umi_rho": rank_correlation(data, "m3", "original_umi"),
                "palantir_umi_rho": rank_correlation(data, "palantir", "original_umi"),
            })
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--endpoint-only", action="store_true")
    arguments = parser.parse_args()
    results = []
    for directory in arguments.fits:
        try:
            rows = compare(directory, endpoint_only=arguments.endpoint_only) or [
                {"status": "no_occupied_terminal_routes"}
            ]
        except (OSError, ValueError, KeyError) as error:
            rows = [{"status": "not_evaluable", "reason": str(error)}]
        results.extend({"fit": directory.name, "endpoint_only": arguments.endpoint_only, **row} for row in rows)
    pd.DataFrame(results).to_csv(arguments.output, index=False)
