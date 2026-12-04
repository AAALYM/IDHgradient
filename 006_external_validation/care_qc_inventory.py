"""Summarize the CARE publication's basic nuclei QC across downloaded samples."""

import csv
import gzip
from pathlib import Path

import numpy as np
from scipy.io import mmread


# CARE Methods, doi:10.1038/s41586-026-10612-6, gives these expression QC bounds.
# The authors apply DoubletFinder separately; this inventory counts expression QC.
base = Path(__file__).resolve().parent
source = base / "data" / "care"
results = base / "results"
with (results / "care_astrocytoma_samples.csv").open(encoding="utf-8-sig", newline="") as handle:
    samples = {row["gsm"]: row for row in csv.DictReader(handle)}

# Process each separately so raw matrices never accumulate in memory.
rows = []
for file in sorted(source.glob("*_matrix.mtx.gz")):
    accession = file.name.split("_", 1)[0]
    if accession not in samples:
        continue
    prefix = file.name.removesuffix("_matrix.mtx.gz")
    features = source / f"{prefix}_features.tsv.gz"
    if not features.exists():
        continue
    with gzip.open(features, "rt", encoding="utf-8") as handle:
        mitochondrial = np.array([line.split("\t")[1].startswith("MT-") for line in handle])
    with gzip.open(file, "rb") as handle:
        counts = mmread(handle).tocsc()
    counts.eliminate_zeros()
    genes = counts.getnnz(axis=0)
    totals = np.asarray(counts.sum(axis=0)).ravel()
    mt = np.asarray(counts[mitochondrial].sum(axis=0)).ravel()
    keep = (genes >= 1000) & (genes <= 10000) & (mt <= 0.05 * totals)
    sample = samples[accession]
    rows.append({
        "gsm": accession,
        "care_id": sample["care_id"],
        "patient_id": sample["patient_id"],
        "grade": sample["grade"],
        "matrix_nuclei": counts.shape[1],
        "expression_qc_nuclei": int(keep.sum()),
        "paper_final_all_nuclei": sample["rna_cell_number"],
        "paper_final_malignant_nuclei": sample["rna_malignant_cell_number"],
    })
    print(prefix, rows[-1]["expression_qc_nuclei"], flush=True)

with (results / "care_monocle_expression_qc_inventory.csv").open(
    "w", encoding="utf-8-sig", newline=""
) as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
