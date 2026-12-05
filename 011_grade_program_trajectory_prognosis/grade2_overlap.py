"""Describe Grade 2 scores against observed Grade 3/4 score ranges.

The workflow design defines a Grade 2 high-grade-like feature by overlap with
the observed Grade 3/4 reference distribution. This script reports continuous
scores and range overlap only; it does not force a binary prognosis label.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from runtime_paths import REPO_ROOT


def add_scope(path: Path, scope: str) -> pd.DataFrame:
    # Read scores produced by the existing 011 core, without recomputing weights.
    frame = pd.read_csv(path, sep="\t", na_values=["NA", ""])
    frame["scope"] = scope
    return frame


def summarize_scope(frame: pd.DataFrame) -> pd.DataFrame:
    # Compare each held-out Grade 2 patient with the observed out-of-fold G3/G4 range.
    outputs = []
    for (lineage, fit_id), block in frame.groupby(["lineage", "fit_id"], dropna=False):
        if fit_id == "unavailable":
            continue
        g2 = block[block.grade.eq(2)]
        reference = block[block.grade.isin([3, 4])]
        if g2.empty or reference.empty:
            continue
        for hts_column in ("HTS_M3", "HTS_Palantir"):
            for _, patient in g2.iterrows():
                high = dict(
                    hps_low=np.nan,
                    hps_high=np.nan,
                    hps_percentile=np.nan,
                    hps_within_g34_range=pd.NA,
                )
                hts = dict(
                    hts_low=np.nan,
                    hts_high=np.nan,
                    hts_percentile=np.nan,
                    hts_within_g34_range=pd.NA,
                )
                hps_ref = reference.HPS.dropna()
                hts_ref = reference[hts_column].dropna()
                if pd.notna(patient.HPS) and len(hps_ref):
                    high.update(
                        hps_low=float(hps_ref.min()),
                        hps_high=float(hps_ref.max()),
                        hps_percentile=float((hps_ref < patient.HPS).mean()),
                        hps_within_g34_range=bool(
                            hps_ref.min() <= patient.HPS <= hps_ref.max()
                        ),
                    )
                if pd.notna(patient[hts_column]) and len(hts_ref):
                    hts.update(
                        hts_low=float(hts_ref.min()),
                        hts_high=float(hts_ref.max()),
                        hts_percentile=float((hts_ref < patient[hts_column]).mean()),
                        hts_within_g34_range=bool(
                            hts_ref.min() <= patient[hts_column] <= hts_ref.max()
                        ),
                    )
                outputs.append(
                    dict(
                        scope=patient.scope,
                        patient_id=patient.patient_id,
                        lineage=lineage,
                        fit_id=fit_id,
                        hts_method=hts_column.removeprefix("HTS_"),
                        n_g2=len(g2),
                        n_g34=len(reference),
                        HPS=float(patient.HPS) if pd.notna(patient.HPS) else np.nan,
                        HTS=float(patient[hts_column])
                        if pd.notna(patient[hts_column])
                        else np.nan,
                        **high,
                        **hts,
                        training_scope=patient.training_scope,
                        interpretation="observed_range_overlap_only_transductive",
                    )
                )
    return pd.DataFrame(outputs)


def main() -> None:
    # Keep all-sample and primary-only descriptions separate.
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT
        / "011_grade_program_trajectory_prognosis"
        / "reports"
        / "phase1_final"
        / "grade2_highgrade_overlap.tsv",
    )
    args = parser.parse_args()
    root = REPO_ROOT / "011_grade_program_trajectory_prognosis" / "results" / "phase1_corrected"
    all_scores = add_scope(
        root / "analysis_all" / "phenotype" / "phenotype_scores.tsv", "all"
    )
    primary_scores = add_scope(
        root / "analysis_primary" / "phenotype" / "phenotype_scores.tsv", "primary"
    )
    result = pd.concat(
        [summarize_scope(all_scores), summarize_scope(primary_scores)],
        ignore_index=True,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out, sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    # Write descriptive overlap evidence from real, already-computed patient scores.
    main()
