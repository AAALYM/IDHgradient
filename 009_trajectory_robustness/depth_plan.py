"""Derive and record a fixed thinning target from the cohort audit."""
import argparse
import json
import math
from pathlib import Path

import pandas as pd


def fixed_depth(audit):
    # Use the lowest patient-level Q10 from the predeclared audit quantiles.
    # Flooring to an integer maintains approximately 90% eligibility at that depth.
    table = pd.read_csv(audit)
    patients = table.loc[table.group.eq("patient"), ["patient", "umi_q10"]].dropna()
    if patients.empty or patients.patient.duplicated().any():
        raise ValueError("Need one nonmissing nUMI Q10 per patient")
    minimum = float(patients.umi_q10.min())
    if minimum < 1:
        raise ValueError("No positive common depth under the Q10 eligibility rule")
    return {
        "depth": math.floor(minimum),
        "rule": "floor of the minimum observed patient-level nUMI Q10",
        "minimum_q10": minimum,
        "patients": len(patients),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    arguments = parser.parse_args()
    decision = fixed_depth(arguments.audit)
    arguments.output.write_text(json.dumps(decision, indent=2), encoding="utf-8")
    print(decision["depth"])
