"""Audit the real 010 discovery inputs reused by the 011 workflow.

This script records paths and shapes without calculating file hashes. It also
checks patient/cell mappings and count/usage correspondence needed for reuse.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


# Use the workstation-pinned project and repository paths.
from runtime_paths import PROJECT_ROOT, REPO_ROOT


LINEAGES = ("Tumor", "Myeloid", "Oligodendrocytes", "Lymphocyte", "B_cells")


def shape_text(frame: pd.DataFrame) -> str:
    # Keep manifest dimensions easy to read without storing data contents.
    return f"{frame.shape[0]}x{frame.shape[1]}"


def main() -> None:
    # Resolve actual source and result locations from the pinned checkout.
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT
        / "011_grade_program_trajectory_prognosis"
        / "reports"
        / "phase1_final",
    )
    args = parser.parse_args()
    source = REPO_ROOT / "010_grade_multilineage" / "results"
    result = (
        REPO_ROOT
        / "011_grade_program_trajectory_prognosis"
        / "results"
        / "phase1_corrected"
        / "analysis_all"
    )
    args.out.mkdir(parents=True, exist_ok=True)

    # Load the discovery roster and CARE clinical workbook for direct mapping.
    clinical_path = source / "clinical.csv"
    clinical = pd.read_csv(clinical_path, dtype={"trajectory_patient": str})
    workbook_path = PROJECT_ROOT / "CGGA_IDH_A_Clinical_Information.xlsx"
    workbook = pd.read_excel(workbook_path, sheet_name="Table S1")
    workbook = workbook.set_index("Cohort_ID", drop=False)
    clinical["sample_id"] = "CGGA_" + clinical.trajectory_patient
    clinical["cohort_row_found"] = clinical.sample_id.isin(workbook.index)

    # Map only labels present in the source workbook; never infer missing values.
    mapped = clinical.sample_id.map(workbook.Grade_2021)
    clinical["grade_who2021"] = mapped
    clinical["grade_histology"] = clinical.sample_id.map(workbook.Grade_2016)
    clinical["IDH"] = clinical.sample_id.map(workbook.Genomics_Subtype).map(
        lambda x: "IDH-mutant" if isinstance(x, str) and x.startswith("IDHmut") else x
    )
    clinical["1p19q"] = clinical.sample_id.map(workbook.Genomics_Subtype).map(
        lambda x: "non-codeleted" if isinstance(x, str) and "noncodel" in x else (
            "codeleted" if isinstance(x, str) and "codel" in x else "unknown"
        )
    )
    clinical["CDKN2AB"] = "not_available_in_linked_clinical_fields"
    clinical["include"] = clinical.cohort_row_found & clinical.grade.isin([2, 3, 4])
    clinical["reason"] = np.where(
        clinical.include,
        "present_in_010_discovery_roster_and_grade_available",
        "missing_clinical_mapping_or_grade",
    )

    # Add per-patient lineage and malignant-CNV support without reclassifying cells.
    lineage = pd.read_csv(result / "features" / "lineage_patient_counts.tsv", sep="\t")
    malignancy_path = PROJECT_ROOT / "002_single_cell" / "sample_malignancy.csv"
    malignancy = pd.read_csv(malignancy_path, dtype={"orig.ident": str})
    malignancy = malignancy.rename(columns={"orig.ident": "trajectory_patient"})
    audit = clinical.merge(
        malignancy[
            [
                "trajectory_patient",
                "malignant_CNV_supported",
                "reference_nonmalignant",
                "tumor_candidate_CNV_uncertain",
            ]
        ],
        how="left",
        on="trajectory_patient",
        validate="one_to_one",
    )
    audit = audit.merge(
        lineage.pivot(index="patient_id", columns="lineage", values="n_cells")
        .add_prefix("n_cells_"),
        how="left",
        left_on="trajectory_patient",
        right_index=True,
        validate="one_to_one",
    )
    audit = audit[
        [
            "trajectory_patient",
            "sample_id",
            "IDH",
            "1p19q",
            "grade_histology",
            "grade_who2021",
            "CDKN2AB",
            "PR_Status",
            "include",
            "reason",
            "malignant_CNV_supported",
            "reference_nonmalignant",
            "tumor_candidate_CNV_uncertain",
            *[f"n_cells_{lineage}" for lineage in LINEAGES],
        ]
    ]
    audit.to_csv(args.out / "cohort_audit.tsv", sep="\t", index=False, na_rep="NA")

    # Compare each existing 010 count object with its existing cNMF usage matrix.
    manifest_rows = []
    cnmf_rows = []
    input_specs = [
        (clinical_path, "010_patient_clinical_roster", shape_text(clinical)),
        (workbook_path, "CARE_clinical_source", shape_text(workbook)),
        (malignancy_path, "002_sample_CNV_support_summary", shape_text(malignancy)),
    ]
    for path, role, shape in input_specs:
        manifest_rows.append(
            dict(
                path=str(path),
                role=role,
                shape=shape,
                hash_status="not_computed_at_user_request",
                status="readable" if path.exists() else "missing",
            )
        )

    for lineage_name in LINEAGES:
        # Load source counts and usage only to verify their observed dimensions.
        h5ad_path = source / lineage_name / "counts.h5ad"
        usage_path = source / lineage_name / "cnmf" / "usage.csv.gz"
        counts = ad.read_h5ad(h5ad_path, backed="r")
        usage = pd.read_csv(usage_path, index_col=0)
        shared = counts.obs_names.intersection(usage.index)
        # Materialize one lineage at a time so integer validation stays sparse.
        matrix = counts.X.to_memory() if hasattr(counts.X, "to_memory") else counts.X
        values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix).ravel()
        integer_counts = bool(np.all(np.isclose(values, np.rint(values))))
        cnmf_rows.append(
            dict(
                lineage=lineage_name,
                n_cells=int(counts.n_obs),
                n_genes=int(counts.n_vars),
                n_patients=int(counts.obs["patient"].nunique()),
                n_usage_cells=int(usage.shape[0]),
                n_programs=int(usage.shape[1]),
                matched_cell_ids=int(len(shared)),
                usage_match_fraction=float(len(shared) / counts.n_obs),
                unique_cell_ids=bool(counts.obs_names.is_unique and usage.index.is_unique),
                integer_raw_counts=integer_counts,
                cnmf_refit="no_reused_010_outputs",
            )
        )
        counts_shape = f"{counts.n_obs}x{counts.n_vars}"
        usage_shape = f"{usage.shape[0]}x{usage.shape[1]}"
        for path, role, shape in [
            (h5ad_path, f"{lineage_name}_raw_counts", counts_shape),
            (usage_path, f"{lineage_name}_cNMF_usage", usage_shape),
        ]:
            manifest_rows.append(
                dict(
                    path=str(path),
                    role=role,
                    shape=shape,
                    hash_status="not_computed_at_user_request",
                    status="readable",
                )
            )
        counts.file.close()

    pd.DataFrame(manifest_rows).to_csv(
        args.out / "inputs_manifest.tsv", sep="\t", index=False
    )
    pd.DataFrame(cnmf_rows).to_csv(
        args.out / "cnmf_reuse_audit.tsv", sep="\t", index=False
    )

    # Record the observed inclusion and clinical distributions for the report.
    summary_rows = []
    for field in ["grade", "grade_who2021", "PR_Status", "IDH", "1p19q"]:
        for value, count in clinical[field].fillna("missing").value_counts().items():
            summary_rows.append(dict(variable=field, value=value, n=int(count)))
    pd.DataFrame(summary_rows).to_csv(
        args.out / "cohort_distribution.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    # Execute the audit using existing files; do not create or hash source inputs.
    main()
