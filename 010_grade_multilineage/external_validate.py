"""Validate the independent core proteome against the local PXD056311 and PXD024427 panels."""
from __future__ import annotations

import csv
import gzip
import io
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
from zipfile import ZipFile

import openpyxl
import pandas as pd
from scipy.stats import false_discovery_control, kruskal, mannwhitneyu, spearmanr

from prepare import ROOT, OUT

HERE = Path(__file__).resolve().parent
DEST = HERE / "reports" / "external_validation"
PXDS = ROOT / "006_external_validation" / "data"


def write_csv(path: Path, rows: list[dict], compressed: bool = False) -> None:
    """Write a stable CSV table, preserving missing measurements as blank fields."""
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if compressed else open
    with opener(path, "wt", encoding="utf-8-sig", newline="") as handle:
        if rows:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def core_proteins() -> list[dict[str, str]]:
    """Use every unambiguous measured core protein, without filtering by RNA results."""
    source = ROOT / "CGGA_IDH_A_Proteomics_MS_Abundance_20250915.txt"
    raw = pd.read_csv(source, sep="\t", usecols=["Protein.Group", "Genes"], dtype=str)
    rows = []
    accession_counts: dict[str, int] = defaultdict(int)
    for item in raw.itertuples(index=False, name=None):
        group, genes = (str(x).strip() for x in item)
        accessions = group.split(";")
        symbols = genes.split(";")
        if len(accessions) == 1 and len(symbols) == 1 and accessions[0] and symbols[0]:
            rows.append({"protein_group": group, "accession": accessions[0], "gene": symbols[0]})
            accession_counts[accessions[0]] += 1
    if len({row["protein_group"] for row in rows}) != len(rows):
        raise ValueError("Core Protein.Group identifiers must be unique")
    return [row for row in rows if accession_counts[row["accession"]] == 1]


def grade_stats(groups: dict[int, list[float]], feature: dict, min_per_grade: int = 5) -> dict:
    """Summarize patient-level grade values and use the specified rank-based tests."""
    values = [x for grade in (2, 3, 4) for x in groups[grade]]
    labels = [grade for grade in (2, 3, 4) for _ in groups[grade]]
    result = dict(feature)
    for grade in (2, 3, 4):
        result[f"n_g{grade}"] = len(groups[grade])
        result[f"median_g{grade}"] = median(groups[grade]) if groups[grade] else None
    if len(groups[2]) >= min_per_grade and len(groups[4]) >= min_per_grade:
        result["g4_minus_g2"] = mean(groups[4]) - mean(groups[2])
        result["p_g4_g2"] = mannwhitneyu(groups[4], groups[2], alternative="two-sided", method="auto").pvalue
    else:
        result["g4_minus_g2"] = None
        result["p_g4_g2"] = None
    rho = spearmanr(labels, values) if len(values) >= 4 and len(set(labels)) > 1 and len(set(values)) > 1 else None
    result["rho_grade"] = rho.statistic if rho is not None else None
    if all(len(groups[k]) >= min_per_grade for k in (2, 3, 4)):
        result["p_kw"] = kruskal(*(groups[k] for k in (2, 3, 4))).pvalue if len(set(values)) > 1 else 1.0
    else:
        result["p_kw"] = None
    return result


def apply_bh(rows: list[dict], key: str) -> None:
    """Adjust each planned external protein family while retaining untestable rows."""
    p_values = [row[key] if row[key] is not None else 1.0 for row in rows]
    adjusted = false_discovery_control(p_values, method="bh")
    for row, value in zip(rows, adjusted):
        row[key + "_bh"] = float(value) if row[key] is not None else None


def validate_pxd056311(proteins: list[dict[str, str]]) -> tuple[list[dict], list[dict], dict]:
    """Average technical runs within punches and then punches within each patient."""
    data = PXDS / "pxd056311"
    clinical = openpyxl.load_workbook(data / "41467_2024_54352_MOESM2_ESM.xlsx", read_only=True, data_only=True)
    rows = iter(clinical.worksheets[0].values)
    header = next(rows)
    grades = {}
    for values in rows:
        record = dict(zip(header, values))
        diagnosis = record["WHO_2021"]
        if diagnosis in {"Astrocytoma,2", "Astrocytoma,3", "Astrocytoma,4"} and record["IDH"] == "+":
            grades[record["EP_tube_ID"]] = int(diagnosis.rsplit(",", 1)[1])
    clinical.close()

    # Recover the published tumor-punch to patient crosswalk from source data.
    with ZipFile(data / "41467_2024_54352_MOESM11_ESM.zip") as source:
        workbook = openpyxl.load_workbook(
            io.BytesIO(source.read("Source data/Figure2.xlsx")), read_only=True, data_only=True
        )
        rows = iter(workbook["Figure2A annotation_TN"].values)
        next(rows)
        tumor_samples = {}
        for _, specimen, patient, tissue in rows:
            if specimen and patient in grades and tissue == "Tumor":
                batch, sample = specimen.split("_")
                tumor_samples[(int(batch[1:]), int(sample))] = patient
        workbook.close()

    # Only uniquely measured accession columns are mapped to the independent core assay.
    workbook = openpyxl.load_workbook(data / "FigureS2.xlsx", read_only=True, data_only=True)
    rows = iter(workbook["FigureS2E"].values)
    header = next(rows)
    columns = {str(value): i for i, value in enumerate(header) if value is not None}
    measured = [p for p in proteins if p["accession"] in columns]
    by_punch: dict[tuple[tuple[int, int], str], list[float]] = defaultdict(list)
    for row in rows:
        sample, _, batch = row[:3]
        if not isinstance(sample, (int, float)) or not isinstance(batch, str):
            continue
        key = (int(batch[1:]), int(sample))
        if key not in tumor_samples:
            continue
        for protein in measured:
            value = row[columns[protein["accession"]]]
            if isinstance(value, (int, float)) and math.isfinite(value):
                by_punch[(key, protein["protein_group"])].append(float(value))
    workbook.close()

    by_patient: dict[tuple[str, str], list[float]] = defaultdict(list)
    for (punch, protein), values in by_punch.items():
        by_patient[(tumor_samples[punch], protein)].append(mean(values))

    measurements = []
    summary = []
    for protein in measured:
        groups = {grade: [] for grade in (2, 3, 4)}
        for patient, grade in grades.items():
            values = by_patient.get((patient, protein["protein_group"]), [])
            abundance = mean(values) if values else None
            if abundance is not None:
                groups[grade].append(abundance)
            measurements.append({**protein, "patient": patient, "grade": grade,
                                 "n_tumor_punches": len(values), "mean_log2_abundance": abundance})
        summary.append(grade_stats(groups, protein))
    apply_bh(summary, "p_g4_g2")
    apply_bh(summary, "p_kw")
    roster = {grade: len({patient for patient, value in grades.items() if value == grade}) for grade in (2, 3, 4)}
    return measurements, summary, {"measured_proteins": len(measured), "patients_by_grade": roster,
                                   "patients_with_tumor_punches": len(set(tumor_samples.values()))}


def validate_pxd024427(proteins: list[dict[str, str]]) -> tuple[list[dict], list[dict], dict]:
    """Compare raw author MaxLFQ values for Grade 3 and 4 IDH-mutant astrocytoma."""
    data = PXDS / "pxd024427"
    clinical = openpyxl.load_workbook(data / "mmc2.xlsx", read_only=True, data_only=True)
    rows = iter(clinical["sample overview"].values)
    header = next(rows)
    samples = {}
    for values in rows:
        record = dict(zip(header, values))
        if record["WHO diagnosis \n/ origin of ctrl tissue"] == "Astrocytoma, IDH-mutant":
            grade_text = str(record["WHO grade"]).strip()
            grade = {"WHO 3": 3, "WHO 4": 4}.get(grade_text)
            if grade is not None:
                samples[str(record["sample"])] = grade
    clinical.close()

    # Read the raw MaxLFQ table and retain only exact, unique accession matches.
    workbook = openpyxl.load_workbook(data / "mmc3.xlsx", read_only=True, data_only=True)
    rows = iter(workbook["raw and meta data"].values)
    next(rows)
    header = next(rows)
    measured = [p for p in proteins]
    accessions = {p["accession"]: p for p in measured}
    matched = set()
    groups: dict[str, dict[int, list[float]]] = {
        p["protein_group"]: {3: [], 4: []} for p in measured
    }
    measurements = []
    for values in rows:
        record = dict(zip(header, values))
        accession_list = str(record.get("Majority protein IDs", "")).split(";")
        accession = accession_list[0] if len(accession_list) == 1 else ""
        protein = accessions.get(accession)
        if protein is None:
            continue
        if any(record.get(flag) == "+" for flag in ("Reverse", "Potential contaminant", "Only identified by site")):
            continue
        if protein["protein_group"] in matched:
            raise ValueError(f"Ambiguous PXD024427 protein quantitation: {protein['protein_group']}")
        matched.add(protein["protein_group"])
        for sample, grade in samples.items():
            value = record.get("LFQ intensity_" + sample)
            abundance = math.log2(value) if isinstance(value, (int, float)) and value > 0 else None
            if abundance is not None:
                groups[protein["protein_group"]][grade].append(abundance)
            measurements.append({**protein, "sample": sample, "grade": grade, "log2_lfq": abundance})
    workbook.close()

    summary = []
    for protein in proteins:
        block = groups[protein["protein_group"]]
        result = {"protein_group": protein["protein_group"], "accession": protein["accession"],
                  "gene": protein["gene"], "n_g3": len(block[3]), "n_g4": len(block[4]),
                  "median_g3": median(block[3]) if block[3] else None,
                  "median_g4": median(block[4]) if block[4] else None,
                  "g4_minus_g3": mean(block[4]) - mean(block[3]) if block[3] and block[4] else None,
                  "p_g4_g3": None}
        # SciPy auto uses the exact method for small groups and the asymptotic method otherwise.
        if min(len(block[3]), len(block[4])) >= 2:
            result["p_g4_g3"] = mannwhitneyu(block[4], block[3], alternative="two-sided", method="auto").pvalue
        summary.append(result)
    apply_bh(summary, "p_g4_g3")
    roster = {grade: sum(value == grade for value in samples.values()) for grade in (3, 4)}
    return measurements, summary, {"measured_proteins": len(matched), "patients_by_grade": roster}


def main() -> None:
    """Run two independent validations and write compact results under reports."""
    DEST.mkdir(parents=True, exist_ok=True)
    proteins = core_proteins()
    px1_measurements, px1_summary, px1_meta = validate_pxd056311(proteins)
    px2_measurements, px2_summary, px2_meta = validate_pxd024427(proteins)
    write_csv(DEST / "pxd056311_patient_abundance.csv.gz", px1_measurements, compressed=True)
    write_csv(DEST / "pxd056311_grade_comparison.csv", px1_summary)
    write_csv(DEST / "pxd024427_sample_abundance.csv.gz", px2_measurements, compressed=True)
    write_csv(DEST / "pxd024427_grade_comparison.csv", px2_summary)
    write_csv(DEST / "external_validation_summary.csv", [
        {"dataset": "PXD056311", **px1_meta},
        {"dataset": "PXD024427", **px2_meta},
    ])


if __name__ == "__main__":
    main()
