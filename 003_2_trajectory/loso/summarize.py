"""Compare the patient-deletion fits on cells shared with the reference tree."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parent
WEIGHTINGS = ("cell_weighted", "patient_weighted")


# Match unlabeled terminal arms by maximum total Jaccard overlap.
# Branch overlap follows the trajectory comparison in PMC11798574. SciPy's
# linear_sum_assignment solves the one-to-one matching exactly.
# Report zero overlap for any reference arm left without a match.
def match_arms(reference, fold):
    ref_arms = sorted(set(reference[reference.str.startswith("Tip ")]))
    fold_arms = sorted(set(fold[fold.str.startswith("Tip ")]))
    contingency = pd.crosstab(reference, fold)
    shared = contingency.reindex(index=ref_arms, columns=fold_arms, fill_value=0)
    union = (
        reference.value_counts().reindex(ref_arms).to_numpy()[:, None]
        + fold.value_counts().reindex(fold_arms).to_numpy()[None, :]
        - shared.to_numpy()
    )
    similarity = shared.to_numpy() / union
    rows, cols = linear_sum_assignment(similarity, maximize=True)
    pairs = {ref_arms[i]: fold_arms[j] for i, j in zip(rows, cols)
             if similarity[i, j] > 0}
    return pairs, contingency


def jaccard(a, b):
    union = (a | b).sum()
    return (a & b).sum() / union if union else np.nan


def path_set(directory, mode):
    return pd.read_csv(directory / f"{mode}_cells.csv").set_index("cell")


def root_record(directory, mode):
    return pd.read_csv(directory / f"{mode}_root.csv").iloc[0]


# Name reference arms by their dominant published 003-2 tree segment.
published = pd.read_csv(PROJECT / "monocle_path_segments.csv").set_index("cell")
published_time = pd.read_csv(PROJECT / "monocle_cells.csv").set_index("cell")["Pseudotime"]
ref_path = OUT / "reference"
ref = pd.read_csv(ref_path / "unrooted.csv").set_index("cell")
ref_roots = {mode: root_record(ref_path, mode) for mode in WEIGHTINGS}
ref_times = {mode: path_set(ref_path, mode) for mode in WEIGHTINGS}
arm_names = pd.crosstab(ref.arm, published.TrajectoryPath).idxmax(axis=1).to_dict()
programs = ["OC_like", "AC_like", "MES_like"]
program_scores = pd.read_csv(
    PROJECT.parent / "003_trajectory" / "cells.csv", usecols=["cell", *programs]
).set_index("cell")
baseline = ref_times["cell_weighted"]
calibration = pd.DataFrame([{
    "published_root": pd.read_csv(PROJECT / "monocle_root.csv").at[0, "cell"],
    "reordered_root": ref_roots["cell_weighted"].cell,
    "same_segment_fraction": baseline.segment.eq(published.TrajectoryPath).mean(),
    "pseudotime_spearman": baseline.pseudotime.corr(published_time, method="spearman"),
    "maximum_time_difference": baseline.pseudotime.sub(published_time).abs().max(),
}])
calibration.to_csv(OUT / "reference_order_comparison.csv", index=False)

# Replay the full fit using the faster backend and compare its scientific
# outputs to the saved 003-2 reference before interpreting deletion fits.
refit_path = OUT / "reference_refit"
if (refit_path / "patient_weighted_root.csv").exists():
    refit = pd.read_csv(refit_path / "unrooted.csv").set_index("cell").loc[ref.index]
    refit_baseline = path_set(refit_path, "cell_weighted").loc[baseline.index]
    pd.DataFrame([{
        "arm_ari": adjusted_rand_score(ref.arm, refit.arm),
        "same_cell_weighted_root": root_record(refit_path, "cell_weighted").cell
        == ref_roots["cell_weighted"].cell,
        "same_patient_weighted_root": root_record(refit_path, "patient_weighted").cell
        == ref_roots["patient_weighted"].cell,
        "same_segment_fraction": refit_baseline.segment.eq(baseline.segment).mean(),
        "pseudotime_spearman": refit_baseline.pseudotime.corr(
            baseline.pseudotime, method="spearman"),
    }]).to_csv(OUT / "reference_refit_comparison.csv", index=False)

# Compare trees first, then report each rooting rule on its own and against 003-2.
fold_rows, arm_rows, root_rows, time_rows, overlap_rows, patient_arm_rows = [], [], [], [], [], []
program_rows = []
arm_comparisons = pd.Series(0, index=ref.index)
same_arm_counts = pd.Series(0, index=ref.index)
for held_out in sorted(ref.patient.unique()):
    directory = OUT / held_out
    if not (directory / "patient_weighted_root.csv").exists():
        continue
    fold = pd.read_csv(directory / "unrooted.csv").set_index("cell")
    topology = pd.read_csv(directory / "topology.csv").iloc[0].to_dict()
    log = (OUT / f"{held_out}.log").read_text(encoding="utf-8", errors="replace")
    initialization_warning = "Quick-TRANSfer stage steps exceeded maximum" in log
    common = ref.loc[fold.index]
    pairs, table = match_arms(common.arm, fold.arm)
    inverse = {value: key for key, value in pairs.items()}
    arm_comparisons.loc[common.index] += 1
    same_arm_counts.loc[common.index] += fold.arm.map(inverse).eq(common.arm)
    table = table.rename_axis(index="reference_arm", columns="fold_arm")
    for key, n in table.stack().items():
        overlap_rows.append(dict(held_out=held_out, reference_arm=key[0], fold_arm=key[1], cells=n))
    fold_rows.append(dict(
        held_out=held_out, held_out_cells=int(ref.patient.eq(held_out).sum()),
        arm_ari=adjusted_rand_score(common.arm, fold.arm),
        initialization_warning=initialization_warning, **topology,
    ))
    for ref_arm in sorted(set(ref.arm[ref.arm.str.startswith("Tip ")])):
        fold_arm = pairs.get(ref_arm)
        a, b = common.arm.eq(ref_arm), fold.arm.eq(fold_arm)
        arm_rows.append(dict(
            held_out=held_out, reference_arm=ref_arm, published_segment=arm_names[ref_arm],
            fold_arm=fold_arm, jaccard=jaccard(a, b), common_reference_cells=int(a.sum()),
            fold_cells=int(b.sum()), overlap_cells=int((a & b).sum()),
        ))
        for patient, observations in common.groupby("patient"):
            ids = observations.index
            patient_arm_rows.append(dict(
                held_out=held_out, retained_patient=patient, reference_arm=ref_arm,
                published_segment=arm_names[ref_arm], reference_cells=int(a.loc[ids].sum()),
                fold_cells=int(b.loc[ids].sum()), jaccard=jaccard(a.loc[ids], b.loc[ids]),
            ))

    # Reuse the 003-2 marker scores as a descriptive biological check.
    # Each paired patient contributes one median difference between matched arms.
    label_by_fold_arm = {fold_arm: arm_names[ref_arm] for ref_arm, fold_arm in pairs.items()}
    labeled = fold.arm.map(label_by_fold_arm)
    branch_names = ("Leaf 70", "Leaf 102")
    if set(branch_names).issubset(labeled.unique()):
        medians = program_scores.loc[fold.index].groupby([fold.patient, labeled]).median()
        differences = medians.xs("Leaf 102", level="arm") - medians.xs("Leaf 70", level="arm")
        for gene_program in programs:
            delta = differences[gene_program].dropna()
            program_rows.append(dict(
                held_out=held_out, program=gene_program, paired_patients=len(delta),
                median_leaf102_minus_leaf70=delta.median(),
                leaf102_higher=int(delta.gt(0).sum()), leaf70_higher=int(delta.lt(0).sum()),
            ))

    for mode in WEIGHTINGS:
        root = root_record(directory, mode)
        match = inverse.get(root.arm)
        study_root = ref_roots[mode].arm
        fold_time = path_set(directory, mode).pseudotime
        ranks = pd.read_csv(directory / "root_ranks.csv")[mode].sort_values(ascending=False)
        root_rows.append(dict(
            held_out=held_out, weighting=mode, root_cell=root.cell, root_patient=root.patient,
            root_grade=root.grade, root_cell_published_segment=published.at[root.cell, "TrajectoryPath"],
            fold_arm=root.arm, matched_reference_arm=match,
            matched_published_segment=arm_names.get(match), same_arm_as_own_reference=match == study_root,
            same_arm_as_published=match == ref_roots["cell_weighted"].arm,
            enrichment=ranks.iloc[0],
            enrichment_gap=ranks.iloc[0] - ranks.iloc[1] if len(ranks) > 1 else np.nan,
        ))
        for patient, observations in common.groupby("patient"):
            ids = observations.index
            time_rows.append(dict(
                held_out=held_out, weighting=mode, retained_patient=patient, cells=len(ids),
                spearman_vs_same_weighting=fold_time.loc[ids].corr(
                    ref_times[mode].pseudotime.loc[ids], method="spearman"),
                spearman_vs_published=fold_time.loc[ids].corr(
                    published_time.loc[ids], method="spearman"),
            ))

# Hubert and Arabie's ARI (10.1007/BF01908075) compares the partition of all
# shared cells, including cells assigned to a fork or to an internal segment.
for name, records in {
    "fold_topology": fold_rows, "arm_matches": arm_rows, "roots": root_rows,
    "patient_pseudotime": time_rows, "arm_overlap": overlap_rows,
    "patient_arm_matches": patient_arm_rows, "fold_program_scores": program_rows,
}.items():
    pd.DataFrame(records).to_csv(OUT / f"{name}.csv", index=False)

if time_rows:
    times = pd.DataFrame(time_rows)
    columns = ["spearman_vs_same_weighting", "spearman_vs_published"]
    summary = times.groupby(["held_out", "weighting"])[columns].agg(["median", "min", "count"])
    summary.columns = ["_".join(column) for column in summary.columns]
    summary.reset_index().to_csv(OUT / "fold_pseudotime_summary.csv", index=False)

    # Each cell contributes only to rounds where its patient remained in the fit.
    arm_support = pd.DataFrame({
        "segment": ref.arm.map(arm_names),
        "eligible_folds": arm_comparisons,
        "retained_fraction": same_arm_counts / arm_comparisons.replace(0, np.nan),
    }).loc[ref.arm.str.startswith("Tip ")]
    by_arm = arm_support.groupby("segment").retained_fraction
    by_arm.agg(cells="count", median_retained_fraction="median",
               always_same_fraction=lambda x: x.dropna().eq(1).mean()).to_csv(
        OUT / "arm_cell_retention_summary.csv")
print(f"Summarized {len(fold_rows)} of {ref.patient.nunique()} patient deletions.")
print(calibration.to_string(index=False))
