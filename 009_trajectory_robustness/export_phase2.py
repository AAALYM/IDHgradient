"""Collect finished sensitivity and CARE summaries without per-cell records."""
import argparse
from pathlib import Path

import pandas as pd


def retention_summary(table, group):
    # Explicit failures and unmatched routes stay in the denominator of attempts.
    table = table.copy()
    table["matched"] = table.status.eq("matched")
    table["evaluable"] = table.status.isin(["matched", "unmatched"])
    retained = table.get("retained", pd.Series(False, index=table.index))
    table["retained"] = retained.eq(True)
    return table.groupby(group, dropna=False).agg(
        attempted_routes=("status", "size"),
        evaluable_routes=("evaluable", "sum"),
        matched_routes=("matched", "sum"),
        retained_routes=("retained", "sum"),
        retained_fraction=("retained", "mean"),
    ).reset_index()


def stage_table(source, target):
    # Remove stock Python exception strings carrying full local paths.
    table = pd.read_csv(source)
    table = table.drop(columns="traceback", errors="ignore")
    if "reason" in table:
        table["reason"] = table.reason.replace(
            r"^\[Errno 2\].*", "required fit output unavailable", regex=True
        )
    table.to_csv(target, index=False)
    return table


def export(results, output, include_care=True):
    output.mkdir(parents=True, exist_ok=True)

    # Two views of LOSO: same-cell overlap and genuinely excluded-reference alignment.
    loso = results/"loso_adjusted"
    by_fold = stage_table(loso/"shared_cell_paths.csv", output/"loso_shared_cell_paths.csv")
    retention_summary(by_fold, "fold").to_csv(output/"loso_by_patient.csv", index=False)
    stage_table(
        results/"baseline/capital_loso_loso_adjusted_native/loso_reference_alignment.csv",
        output/"loso_excluded_reference_alignment.csv",
    )

    # Keep cap/seed-level effects and non-evaluability.
    for adjustment in ("raw", "adjusted"):
        name = f"cap_{adjustment}_path_retention.csv"
        cap = stage_table(results/name, output/name)
        retention_summary(cap, ["cap", "seed"]).to_csv(output/f"cap_{adjustment}_by_seed.csv", index=False)

    # Fixed-depth arms are evaluated on the same cells.
    for tag in ("depth_control", "depth_thinned"):
        stage_table(
            results/tag/"pooled/pooled/retention.csv", output/f"{tag}_eligible_patients.csv"
        )
    stage_table(results/"depth_thinned/path_retention.csv", output/"depth_paired_paths.csv")
    stage_table(results/"cnv_supported/other_path_retention.csv", output/"cnv_root_hvg_paths.csv")
    stage_table(
        results/"exact_depth_reference/matched_patient_counts.csv", output/"exact_depth_reference_counts.csv"
    )
    stage_table(
        results/"exact_depth_reference/matched_terminal_profiles.csv", output/"exact_depth_terminal_profiles.csv"
    )

    # Grade export has only groups and is available before external validation.
    for name in ("grade_tests.csv", "grade_descriptive.csv"):
        stage_table(results/"grade_postfreeze"/name, output/name)

    if not include_care:
        return

    # CARE contributions are summarized once per patient.
    care = results/"care/summary"
    for name in ("care_specimen_fits.csv", "care_repeated_specimen_pairs.csv", "care_patient_support.csv"):
        stage_table(care/name, output/name)
    stage_table(
        care/"frozen_reference/care_reference_patients.csv", output/"care_frozen_reference_patients.csv"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--discovery-only", action="store_true")
    args = parser.parse_args()
    export(args.results, args.report, include_care=not args.discovery_only)
