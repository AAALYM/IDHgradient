"""Fit a same-specimen, exact-nUMI negative control using the 002 reference labels."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import traceback

import anndata as ad
from anndata.io import read_elem, sparse_dataset
import h5py
import numpy as np
import pandas as pd

from loso_paths import rooted_paths
from path_support import called_state
from run import ROOT, fit, save_status

REF = "reference_nonmalignant"


def match(seed):
    # Source 001 provides raw nUMI and patient assignment. Source 002
    # identifies candidates and the original same-specimen reference cells.
    qc = pd.read_csv(
        ROOT/"001_qc/cell_qc.csv", index_col="cell",
        usecols=["cell", "patient", "orig.ident", "total_counts"],
    )
    labels = pd.read_csv(
        ROOT/"002_single_cell/cell_malignancy.csv", index_col="cell",
        usecols=["cell", "malignancy_002"],
    )
    data = qc.join(labels, how="inner").rename(columns={"total_counts": "umi"})
    data = data.loc[data.umi.gt(0)]
    rng = np.random.default_rng(seed)
    rows = []
    for (patient, specimen, depth), group in data.groupby(["patient", "orig.ident", "umi"], sort=True):
        tumor = group.index[group.malignancy_002.ne(REF)]
        reference = group.index[group.malignancy_002.eq(REF)]
        pairs = min(len(tumor), len(reference))
        if pairs:
            picked_tumor = rng.choice(tumor.to_numpy(), size=pairs, replace=False)
            picked_ref = rng.choice(reference.to_numpy(), size=pairs, replace=False)
            rows.extend(zip(picked_tumor, picked_ref, [patient]*pairs, [specimen]*pairs, [depth]*pairs))
    matches = pd.DataFrame(rows, columns=["tumor", "reference", "patient", "orig.ident", "umi"])
    summary = data.assign(arm=np.where(data.malignancy_002.eq(REF), "reference", "tumor")).groupby(
        ["patient", "arm"]
    ).size().unstack(fill_value=0)
    summary["pairs"] = matches.groupby("patient").size().reindex(summary.index, fill_value=0)
    return matches, summary


def matched_matrix(matches, arm):
    # Read only the selected rows of the original raw sparse counts.
    with h5py.File(ROOT/"001_qc/merged_seurat.h5ad", "r") as source:
        names = read_elem(source["obs"]).index
        genes = read_elem(source["var"]).index
        positions = names.get_indexer(matches[arm])
        if (positions < 0).any():
            raise ValueError("A matched cell is absent in the source counts")
        x = sparse_dataset(source["X"])[positions, :]
    obs = matches.set_index(arm)[["patient", "orig.ident", "umi"]].copy()
    obs.index = pd.Index(obs.index.to_numpy(dtype=object), dtype=object)
    obs["Grade"] = "blinded"
    obs["malignancy_002"] = arm
    obs["n_gene"] = x.getnnz(axis=1)
    var = pd.DataFrame(index=pd.Index(genes.to_numpy(dtype=object), dtype=object))
    return ad.AnnData(x, obs=obs, var=var)


def endpoint_profiles(directory, arm):
    # Compare the two arms through their own occupied terminal nodes, using
    # equal weight per contributing patient regardless of terminal cell count.
    try:
        cells, routes = rooted_paths(directory)
        meta = pd.read_csv(directory/"cells.csv", index_col="cell")
    except (OSError, ValueError, KeyError) as error:
        return [{"arm": arm, "status": "not_evaluable", "reason": str(error)}]
    held = [column for column in meta if column.startswith("held_")]
    rows = []
    for leaf in routes:
        terminal = meta.loc[cells.index[cells.node.eq(leaf)], ["patient", *held]]
        profile = terminal.groupby("patient")[held].mean().mean()
        rows.append({
            "arm": arm, "leaf": leaf, "identity": called_state(profile),
            "cells": len(terminal), "patients": terminal.patient.nunique(), **profile.to_dict(),
        })
    return rows or [{"arm": arm, "status": "no_occupied_terminal_routes"}]


def run(baseline, output, match_only):
    # Use the baseline configuration, with independent fits for the two arms.
    parameters = json.loads((baseline/"parameters.json").read_text(encoding="utf-8"))
    matches, counts = match(parameters["seed"])
    output.mkdir(parents=True, exist_ok=False)
    counts.to_csv(output/"matched_patient_counts.csv")
    matches.to_csv(output/"matched_cells_local.csv", index=False)
    if not match_only:
        profiles = []
        for arm in ("tumor", "reference"):
            try:
                fit(matched_matrix(matches, arm), SimpleNamespace(**parameters), output/arm)
            except Exception:
                (output/arm).mkdir(exist_ok=True)
                save_status(output/arm/"status.json", status="error", traceback=traceback.format_exc())
            save_status(output/arm/"parameters.json", **parameters)
            profiles.extend(endpoint_profiles(output/arm, arm))
        pd.DataFrame(profiles).to_csv(output/"matched_terminal_profiles.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline_fit", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--match-only", action="store_true")
    args = parser.parse_args()
    run(args.baseline_fit, args.output, args.match_only)
