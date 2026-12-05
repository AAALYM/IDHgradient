"""Prepare matched frozen-signature scores and TCGA-LGG clinical outcomes.

All signature scoring delegates to the existing signatures.py implementation.
The public TCGA RSEM matrix is mapped to unique gene symbols, and discovery
and validation samples use the same shared gene background for rank scoring.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from runtime_paths import PROJECT_ROOT, REPO_ROOT
from signatures import score as score_with_core


LINEAGE_NAMES = {"Tumor", "Myeloid", "Oligodendrocytes"}


def load_signatures(path: Path) -> pd.DataFrame:
    # Combine the already frozen G2 signatures without changing their genes or weights.
    files = sorted(path.glob("*.tsv"))
    if not files:
        raise FileNotFoundError(f"No frozen signature tables found in {path}")
    return pd.concat([pd.read_csv(file, sep="\t") for file in files], ignore_index=True)


def load_tcga_expression(path: Path) -> tuple[pd.DataFrame, int, int]:
    # Read cBioPortal RSEM data and preserve only unambiguous HGNC symbols.
    raw = pd.read_csv(path, sep="\t", low_memory=False)
    symbol = raw["Hugo_Symbol"].astype("string").str.strip()
    valid = symbol.notna() & symbol.ne("") & ~symbol.str.lower().isin(["na", "nan", "null"])
    counts = symbol[valid].value_counts()
    unique_symbols = counts.index[counts.eq(1)]
    mapped = raw.loc[valid & symbol.isin(unique_symbols)].copy()
    mapped["Hugo_Symbol"] = symbol[valid & symbol.isin(unique_symbols)].astype(str).to_numpy()
    sample_columns = [column for column in raw.columns if column.startswith("TCGA-")]
    if not sample_columns:
        raise ValueError("TCGA sample columns were not found in the RSEM file")
    expression = mapped.set_index("Hugo_Symbol")[sample_columns].apply(
        pd.to_numeric, errors="raise"
    )
    expression = expression.T
    if not expression.index.is_unique or not expression.columns.is_unique:
        raise ValueError("Unique patient/sample and HGNC symbol mapping failed")
    return expression, int(len(raw)), int(len(counts) - len(unique_symbols))


def read_discovery_expression(path: Path) -> pd.DataFrame:
    # Existing 011 pseudobulk has one patient per row and HGNC symbols by column.
    frame = pd.read_csv(path, sep="\t", compression="gzip", index_col="patient_id")
    if not frame.index.is_unique or not frame.columns.is_unique:
        raise ValueError(f"Discovery pseudobulk IDs are not unique: {path}")
    return frame.apply(pd.to_numeric, errors="raise")


def score_frame(
    expression: pd.DataFrame,
    signatures: pd.DataFrame,
    out: Path,
    min_coverage: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    # Use the frozen core rank-based signed scoring method and its coverage guard.
    expression_path = out.parent / f"{out.name}_expression.tsv"
    signature_path = out.parent / f"{out.name}_signatures.tsv"
    expression_path.parent.mkdir(parents=True, exist_ok=True)
    expression.rename_axis("patient_id").to_csv(expression_path, sep="\t")
    signatures.to_csv(signature_path, sep="\t", index=False)
    args = SimpleNamespace(
        expression=expression_path,
        signatures=signature_path,
        out=out,
        min_coverage=min_coverage,
    )
    score_with_core(args)
    score = pd.read_csv(out / "signature_scores.tsv", sep="\t", index_col="patient_id")
    coverage = pd.read_csv(out / "signature_coverage.tsv", sep="\t")
    return score, coverage


def load_cbio_clinical(path: Path) -> pd.DataFrame:
    # Convert cBioPortal's long clinical records into one row per patient.
    records = json.loads(path.read_text(encoding="utf-8"))
    table = pd.DataFrame(records)
    table = table[table.clinicalAttributeId.isin(["AGE", "SEX", "OS_MONTHS", "OS_STATUS", "PFS_MONTHS", "PFS_STATUS", "SUBTYPE"])]
    wide = table.pivot(index="patientId", columns="clinicalAttributeId", values="value")
    return wide.reset_index(names="patientId")


def load_gdc_grade(path: Path) -> pd.DataFrame:
    # Retain grade only when all diagnosis records for the case agree.
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    rows = []
    for case in payload["data"]["hits"]:
        grades = sorted(
            {
                diagnosis.get("tumor_grade")
                for diagnosis in case.get("diagnoses", [])
                if diagnosis.get("tumor_grade")
            }
        )
        grade = grades[0] if len(grades) == 1 else "ambiguous_or_missing"
        rows.append(dict(patient_id=case["submitter_id"], grade_histology=grade))
    frame = pd.DataFrame(rows)
    if frame.patient_id.duplicated().any():
        raise ValueError("GDC returned duplicate TCGA case submitter IDs")
    return frame


def main() -> None:
    # Resolve project inputs and the already committed 011 analysis outputs.
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--tcga-rsem",
        type=Path,
        default=REPO_ROOT
        / "011_grade_program_trajectory_prognosis"
        / "results"
        / "phase2_external"
        / "TCGA_LGG"
        / "data_mrna_seq_v2_rsem.txt",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT
        / "011_grade_program_trajectory_prognosis"
        / "results"
        / "phase2_external"
        / "TCGA_LGG",
    )
    parser.add_argument("--min-coverage", type=float, default=0.8)
    args = parser.parse_args()
    module = REPO_ROOT / "011_grade_program_trajectory_prognosis"
    all_results = module / "results" / "phase1_corrected" / "analysis_all"
    signatures = load_signatures(all_results / "signatures")

    # Build one shared, uniquely mapped gene background for both cohorts.
    tcga_expression, raw_gene_rows, duplicate_symbol_count = load_tcga_expression(
        args.tcga_rsem
    )
    discovery_frames = {
        lineage: read_discovery_expression(
            all_results / "features" / "pseudobulk" / f"{lineage}.tsv.gz"
        )
        for lineage in LINEAGE_NAMES
    }
    shared_symbols = set(tcga_expression.columns)
    for frame in discovery_frames.values():
        shared_symbols.intersection_update(frame.columns)
    shared_symbols = sorted(shared_symbols)
    if not shared_symbols:
        raise ValueError("No shared gene-symbol background between discovery and TCGA")
    tcga_expression = tcga_expression[shared_symbols]

    # Score each discovery lineage and TCGA bulk using the same frozen signatures.
    discovery_scores = []
    coverage_rows = []
    for lineage, expression in discovery_frames.items():
        subset = signatures[
            signatures.signature.astype(str).str.startswith(f"{lineage}_")
        ].copy()
        if subset.empty:
            continue
        scores, coverage = score_frame(
            expression[shared_symbols],
            subset,
            args.out / "discovery_scores" / lineage,
            args.min_coverage,
        )
        discovery_scores.append(scores)
        coverage.insert(0, "cohort", "CARE_discovery_pseudobulk")
        coverage_rows.append(coverage)
    discovery = pd.concat(discovery_scores, axis=1, join="outer")
    if discovery.columns.duplicated().any():
        raise ValueError("Duplicate signature names across lineage score outputs")
    tcga_scores, tcga_coverage = score_frame(
        tcga_expression,
        signatures,
        args.out / "tcga_signature_scores",
        args.min_coverage,
    )
    tcga_coverage.insert(0, "cohort", "TCGA_LGG_IDHmut_non_codel")
    coverage_rows.append(tcga_coverage)

    # Curate one primary-tumor, IDH-mutant non-codel TCGA sample per patient.
    local_cohort = pd.read_csv(PROJECT_ROOT / "005_tcga_ccs_survival" / "cohort.csv")
    local_cohort = local_cohort[
        local_cohort.study.eq("LGG")
        & local_cohort.idh.eq("Mutant")
        & local_cohort.sampleId.astype(str).str.endswith("-01")
    ].copy()
    cbio = load_cbio_clinical(PROJECT_ROOT / "005_tcga_ccs_survival" / "lgg_clinical.json")
    # Use the existing local outcome columns and add only baseline covariates.
    cbio = cbio[["patientId", "AGE", "SEX", "SUBTYPE"]]
    grade = load_gdc_grade(args.out / "gdc_lgg_cases.json")
    patients = local_cohort.merge(cbio, on="patientId", how="left", validate="many_to_one")
    patients = patients.merge(
        grade,
        left_on="patientId",
        right_on="patient_id",
        how="left",
        validate="many_to_one",
        suffixes=("", "_gdc"),
    )
    patients["grade"] = patients.grade_histology.map(
        {"G2": 2, "G3": 3, "G4": 4}
    )
    patients["OS_time"] = pd.to_numeric(patients.OS_MONTHS, errors="coerce")
    patients["OS_event"] = pd.to_numeric(
        patients.OS_STATUS.astype(str).str.split(":").str[0], errors="coerce"
    )
    patients["Age"] = pd.to_numeric(patients.AGE, errors="coerce")
    patients["sample_type"] = patients.sampleId.astype(str).str[-2:]
    patients = patients[
        patients.SUBTYPE.eq("LGG_IDHmut-non-codel")
        & patients.grade.isin([2, 3])
        & patients.sampleId.isin(tcga_scores.index)
        & patients.OS_time.gt(0)
        & patients.OS_event.isin([0, 1])
    ].copy()
    if patients.patientId.duplicated().any():
        raise ValueError("More than one primary tumor sample remains per TCGA patient")
    patients = patients.merge(
        tcga_scores,
        left_on="sampleId",
        right_index=True,
        how="left",
        validate="one_to_one",
    )
    score_columns = list(tcga_scores.columns)
    # The GDC join key duplicates the local patient ID; retain one final field.
    patients.drop(columns=["patient_id"], inplace=True)
    patients.rename(columns={"patientId": "patient_id", "sampleId": "sample_id"}, inplace=True)
    clinical_columns = [
        "patient_id",
        "sample_id",
        "grade",
        "grade_histology",
        "SUBTYPE",
        "Age",
        "SEX",
        "OS_time",
        "OS_event",
        "study",
        *score_columns,
    ]
    tcga_survival = patients[clinical_columns].sort_values("patient_id")
    tcga_survival.to_csv(args.out / "tcga_survival.tsv", sep="\t", index=False, na_rep="NA")
    discovery.rename_axis("patient_id").to_csv(
        args.out / "discovery_signature_scores.tsv", sep="\t", na_rep="NA"
    )
    pd.concat(coverage_rows, ignore_index=True).to_csv(
        args.out / "signature_coverage.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [
            dict(
                cohort="TCGA-LGG",
                n_expression_gene_rows=raw_gene_rows,
                n_duplicate_or_ambiguous_symbols_excluded=duplicate_symbol_count,
                n_shared_unique_gene_background=len(shared_symbols),
                n_primary_IDHmut_non_codel_with_OS=len(tcga_survival),
                n_grade2=int(tcga_survival.grade.eq(2).sum()),
                n_grade3=int(tcga_survival.grade.eq(3).sum()),
                OS_events=int(tcga_survival.OS_event.sum()),
                OS_status_source="cBioPortal_OS_STATUS",
                grade_source="GDC_diagnoses.tumor_grade_legacy_histology",
                expression_source="cBioPortal_DataHub_TCGA_LGG_RSEM_v2",
                gene_mapping="unique_Hugo_Symbol_only; ambiguous symbols excluded",
                hash_status="not_computed_at_user_request",
            )
        ]
    ).to_csv(args.out / "tcga_cohort_audit.tsv", sep="\t", index=False)


if __name__ == "__main__":
    # Prepare real-data validation scores and clinical records only.
    main()
