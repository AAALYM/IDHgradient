"""Report CARE specimen fits and repeated-specimen agreement once per patient."""
import argparse
import json
from pathlib import Path

import pandas as pd

from capital_align import IneligibleTree, build, care_patients, compare
from path_support import evaluate_pair


def discovery_reference(tag, output, reference):
    # Fit the reference in CGGA before running this function. Each CARE fit
    # is aligned to that frozen tree independently; the reference is read once.
    frozen = build(reference, "native")
    specimens = tag / "care"
    mapping = care_patients(specimens)
    reference_output = output / "frozen_reference"
    reference_output.mkdir(parents=True, exist_ok=False)
    rows = []
    for specimen, patient in mapping.items():
        dest = reference_output / specimen
        dest.mkdir()
        row = {"patient": patient, "specimen": specimen}
        try:
            row.update(compare(*frozen, *build(specimens / specimen, "native"), dest, dtw=False, plot=False))
            candidates = evaluate_pair(dest)
            for field in ("terminal_supported", "direction_supported"):
                row[field] = int(candidates[field].sum()) if not candidates.empty else 0
        except (OSError, IneligibleTree, ValueError, KeyError, RuntimeError) as error:
            row.update(status="not_evaluable", reason=str(error))
        rows.append(row)
        pd.DataFrame(rows).to_csv(reference_output / "care_reference_specimens.csv", index=False)

    # Both a specimen count and a patient count are needed when samples repeat.
    table = pd.DataFrame(rows)
    patients = []
    for patient, group in table.groupby("patient"):
        valid = group.loc[group.status.eq("ok")]
        row = {"patient": patient, "specimens": len(group), "evaluable_specimens": len(valid)}
        for field in ("terminal_supported", "direction_supported"):
            row[field + "_specimens"] = int(valid[field].gt(0).sum()) if len(valid) else None
        patients.append(row)
    pd.DataFrame(patients).to_csv(reference_output / "care_reference_patients.csv", index=False)


def summarize(tag, output):
    # Specimens stay independent and are linked only through the confirmed
    # patient map. No CGGA observations are pooled with CARE.
    specimens = tag / "care"
    mapping = care_patients(specimens)
    fit_rows = []
    for specimen, patient in mapping.items():
        status = json.loads((specimens / specimen / "status.json").read_text(encoding="utf-8"))
        fit_rows.append({
            "specimen": specimen, "patient": patient,
            "status": status["status"], "monocle3": status.get("monocle3"),
            "palantir": status.get("palantir"), "cells": status.get("n", status.get("cells")),
        })

    # Count repeated specimens within a patient, preserving unevaluable pairs.
    pairs = tag / "capital_native"
    pair_rows = []
    for pair in sorted(pairs.glob("*__*")):
        left, right = pair.name.split("__", 1)
        patient = mapping[left]
        if patient != mapping[right]:
            raise ValueError("Found a nonrepeated CARE pair in the repeatability analysis")
        row = {"patient": patient, "specimen_a": left, "specimen_b": right, "evaluable": False}
        if (pair / "paths.csv").exists():
            candidates = evaluate_pair(pair)
            row["evaluable"] = True
            for field in ("terminal_supported", "direction_supported"):
                row[field] = int(candidates[field].sum()) if not candidates.empty else 0
        pair_rows.append(row)

    output.mkdir(parents=True, exist_ok=True)
    fits = pd.DataFrame(fit_rows)
    pairs = pd.DataFrame(pair_rows)
    fits.to_csv(output / "care_specimen_fits.csv", index=False)
    pairs.to_csv(output / "care_repeated_specimen_pairs.csv", index=False)
    patient_rows = []
    for patient, group in fits.groupby("patient"):
        row = {"patient": patient, "specimens": len(group), "fit_complete": int(group.status.eq("fit_complete").sum())}
        if not pairs.empty:
            own = pairs.loc[pairs.patient.eq(patient)]
            row.update(attempted_pairs=len(own), evaluable_pairs=int(own.evaluable.sum()))
            for field in ("terminal_supported", "direction_supported"):
                if field in own:
                    row[field + "_pairs"] = int(own[field].gt(0).sum()) if own.evaluable.any() else None
        patient_rows.append(row)
    pd.DataFrame(patient_rows).to_csv(output / "care_patient_support.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("care_tag", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    summarize(args.care_tag, args.output)
    if args.reference:
        discovery_reference(args.care_tag, args.output, args.reference)
