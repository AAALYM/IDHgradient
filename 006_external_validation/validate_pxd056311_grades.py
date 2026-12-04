"""Compare frozen candidate proteins by WHO 2021 grade in PXD056311."""

import csv
import io
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
from zipfile import ZipFile

import openpyxl
from scipy.stats import false_discovery_control, kruskal, spearmanr


# Use Supplementary Data 1 for WHO diagnosis and Figure 2A for tumor and patient
# mapping. Figure S2E provides the measured, unsmoothed protein abundances.
here = Path(__file__).resolve().parent
data = here / "data" / "pxd056311"
clinical = openpyxl.load_workbook(data / "41467_2024_54352_MOESM2_ESM.xlsx", read_only=True)
rows = iter(clinical.worksheets[0].values)
header = next(rows)
grades = {}
for values in rows:
    record = dict(zip(header, values))
    diagnosis = record["WHO_2021"]
    if diagnosis in {"Astrocytoma,2", "Astrocytoma,3", "Astrocytoma,4"} and record["IDH"] == "+":
        grades[record["EP_tube_ID"]] = int(diagnosis.rsplit(",", 1)[1])
clinical.close()

with ZipFile(data / "41467_2024_54352_MOESM11_ESM.zip") as source:
    figure = openpyxl.load_workbook(
        io.BytesIO(source.read("Source data/Figure2.xlsx")), read_only=True, data_only=True
    )
    rows = iter(figure["Figure2A annotation_TN"].values)
    next(rows)
    tumor_samples = {}
    for _, specimen, patient, tissue in rows:
        if specimen and patient in grades and tissue == "Tumor":
            batch, sample = specimen.split("_")
            tumor_samples[(int(batch[1:]), int(sample))] = patient
    figure.close()

candidate_file = (
    here.parent / "004-2_branch_genes" / "trajectory_rna_protein_filter" /
    "rna_protein_candidates.csv"
)
with candidate_file.open(encoding="utf-8-sig", newline="") as handle:
    candidates = {row["gene"]: row["protein_group"] for row in csv.DictReader(handle)}

figure = openpyxl.load_workbook(data / "FigureS2.xlsx", read_only=True, data_only=True)
rows = iter(figure["FigureS2E"].values)
header = next(rows)
columns = {gene: header.index(accession) for gene, accession in candidates.items()}

# Average repeated analyses of the same tumor punch first, then average punches
# within a patient. Keep author blanks missing throughout both aggregations.
by_punch = defaultdict(list)
for row in rows:
    sample, _, batch = row[:3]
    if not isinstance(sample, (int, float)) or not isinstance(batch, str):
        continue
    key = (int(batch[1:]), int(sample))
    if key not in tumor_samples:
        continue
    for gene, index in columns.items():
        abundance = row[index]
        if isinstance(abundance, (int, float)):
            by_punch[key, gene].append(abundance)
figure.close()

by_patient = defaultdict(list)
for (key, gene), abundances in by_punch.items():
    by_patient[tumor_samples[key], gene].append(mean(abundances))
measurements = []
for patient, grade in grades.items():
    for gene, accession in candidates.items():
        values = by_patient.get((patient, gene), [])
        measurements.append({
            "patient": patient,
            "grade": grade,
            "gene": gene,
            "uniprot": accession,
            "valid_tumor_punches": len(values),
            "mean_author_abundance": mean(values) if values else None,
        })

# Use Kruskal-Wallis to compare grade groups at the patient level. Follow
# SciPy's documented minimum of five observed measurements per group.
# Report Spearman rho as an effect estimate for direction across ordered grades.
results = []
for gene in candidates:
    groups = {2: [], 3: [], 4: []}
    for row in measurements:
        value = row["mean_author_abundance"]
        if row["gene"] == gene and value is not None:
            groups[row["grade"]].append(value)
    result = {"gene": gene, "uniprot": candidates[gene]}
    for grade, values in groups.items():
        result[f"n_grade{grade}"] = len(values)
        result[f"median_grade{grade}"] = median(values) if values else None
    values = [value for group in groups.values() for value in group]
    labels = [grade for grade, group in groups.items() for _ in group]
    result["spearman_rho"] = spearmanr(labels, values).statistic
    result["kruskal_p"] = kruskal(*groups.values()).pvalue if all(len(g) >= 5 for g in groups.values()) else None
    results.append(result)

p_values = [row["kruskal_p"] if row["kruskal_p"] is not None else 1.0 for row in results]
for row, fdr in zip(results, false_discovery_control(p_values)):
    row["bh_fdr"] = fdr if row["kruskal_p"] is not None else None
    print(row)

for filename, data_rows in (
    ("pxd056311_candidate_patient_abundance.csv", measurements),
    ("pxd056311_grade_comparison.csv", results),
):
    with (here / "results" / filename).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(data_rows[0]))
        writer.writeheader()
        writer.writerows(data_rows)
