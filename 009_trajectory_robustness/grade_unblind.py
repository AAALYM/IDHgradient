"""Test frozen patient support against WHO grade after trajectory estimation."""
import argparse
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent


def recurrence_permutation(frame):
    # Stage 007's exact recurrence-stratified test: exchange grade labels
    # only within recurrence strata, with the same overlap weights.
    distributions, effects, weights = [], [], []
    for _, group in frame.groupby("PR_Status"):
        values = group.value.to_numpy()
        high = group.Grade_2021.eq("G4").to_numpy()
        n_high, n_low = high.sum(), (~high).sum()
        if not n_high or not n_low:
            continue
        sums = np.array([values[list(index)].sum() for index in combinations(range(len(values)), n_high)])
        distributions.append(sums/n_high - (values.sum() - sums)/n_low)
        effects.append(values[high].mean() - values[~high].mean())
        weights.append(n_high*n_low/len(values))
    if not weights:
        return np.nan, np.nan, 0
    observed = np.average(effects, weights=weights)
    null = np.average(np.array(list(product(*distributions))), axis=1, weights=weights)
    p_value = np.mean((np.abs(null) >= abs(observed)) | np.isclose(np.abs(null), abs(observed)))
    return observed, p_value, len(weights)


def run(support_path, output):
    # Read the existing confirmed patient crosswalk only after fixing path support.
    clinical = pd.read_csv(
        ROOT/"007_cnmf_branch_grade/patient_audit.csv",
        usecols=["trajectory_patient", "Grade_2021", "PR_Status"],
    ).rename(columns={"trajectory_patient": "patient"})
    support = pd.read_csv(support_path)
    data = support.merge(clinical, on="patient", how="left", validate="one_to_one")
    data = data.loc[data.evaluable_partners.gt(0)]
    output.mkdir(parents=True, exist_ok=True)
    summaries, results = [], []
    for metric in ("terminal_supported", "direction_supported"):
        data["value"] = data[metric + "_partners"]/data.evaluable_partners
        for grade, grade_data in data.groupby("Grade_2021"):
            summaries.append({
                "metric": metric, "grade": grade, "patients": len(grade_data),
                "mean": grade_data.value.mean(), "median": grade_data.value.median(),
            })
        # The small G3 group contributes descriptive rows only.
        tested = data.loc[data.Grade_2021.isin(["G2", "G4"])]
        low = tested.loc[tested.Grade_2021.eq("G2"), "value"].to_numpy()
        high = tested.loc[tested.Grade_2021.eq("G4"), "value"].to_numpy()
        row = {"metric": metric, "n_g2": len(low), "n_g4": len(high)}
        if min(len(low), len(high)) > 1:
            effect = lambda a, b: np.mean(a) - np.mean(b)
            permutation = stats.permutation_test((high, low), effect, n_resamples=np.inf)
            row.update(g4_minus_g2=permutation.statistic, p_value=permutation.pvalue)
        observed, recurrence_p, strata = recurrence_permutation(tested)
        row.update(recurrence_effect=observed, recurrence_p=recurrence_p, overlapping_strata=strata)
        results.append(row)
    tests = pd.DataFrame(results)
    for field in ("p_value", "recurrence_p"):
        if field in tests and tests[field].notna().any():
            present = tests[field].notna()
            tests.loc[present, field + "_bh"] = stats.false_discovery_control(tests.loc[present, field])
    tests.to_csv(output/"grade_tests.csv", index=False)
    pd.DataFrame(summaries).to_csv(output/"grade_descriptive.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frozen_patient_support", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.frozen_patient_support, args.output)
