"""Summarize native Monocle ordering against the CARE author cell states."""

import sys
from pathlib import Path

import pandas as pd


# CARE's released malignant metadata assigns the expression states independently
# of the new DDRTree. Join by specimen and original 10x barcode.
run = Path(sys.argv[1])
source = Path(__file__).resolve().parent / "results" / "care_author_cell_annotations.csv"
annotations = pd.read_csv(source, usecols=["care_id", "barcode", "author_state"])
annotations["cell"] = annotations["care_id"] + "_" + annotations["barcode"]

# Summarize by original specimens and by Monocle State, keeping donors visible.
for file in sorted(run.glob("*.cells.csv")):
    prefix = file.name.removesuffix(".cells.csv")
    ordering = pd.read_csv(file).merge(
        annotations[["cell", "author_state"]], on="cell", how="left", validate="one_to_one"
    )
    per_sample = ordering.groupby(["patient", "orig.ident", "grade"], as_index=False).agg(
        nuclei=("cell", "size"), pseudotime_median=("Pseudotime", "median")
    )
    per_state = (
        ordering.groupby(["State", "patient", "grade", "author_state"], dropna=False)
        .size().rename("nuclei").reset_index()
    )
    per_sample.to_csv(run / f"{prefix}.sample_summary.csv", index=False)
    per_state.to_csv(run / f"{prefix}.state_composition.csv", index=False)
    print(prefix, flush=True)
    print(per_sample.to_string(index=False), flush=True)
