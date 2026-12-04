"""Describe grade, donor and author state by rooted DDRTree segment."""

import sys
from pathlib import Path

import pandas as pd


# Join original CARE cell states by specimen and 10x barcode.
run = Path(sys.argv[1])
version = sys.argv[2] if len(sys.argv) > 2 else "patient_adjusted"
project = Path(__file__).resolve().parent
prefix = run / f"{version}.rooted"
cells = pd.read_csv(f"{prefix}.cells.csv")
author = pd.read_csv(
    project / "results/care_author_cell_annotations.csv",
    usecols=["care_id", "barcode", "author_state"],
)
author["cell"] = author["care_id"] + "_" + author["barcode"]
cells = cells.merge(author[["cell", "author_state"]], on="cell", validate="one_to_one")

# Cell composition and direct fitted pseudotime summaries are descriptive.
groups = cells.groupby("Segment")
summary = groups["Pseudotime"].agg(n="size", minimum="min", median="median", maximum="max")
for category in ("grade", "patient", "orig.ident", "author_state"):
    counts = pd.crosstab(cells["Segment"], cells[category]).add_prefix(f"{category}_")
    summary = summary.join(counts)
summary.to_csv(f"{prefix}.segments.csv")
print(summary.to_string())
