"""Summarize CAPITAL candidates at the patient level using METHODS.md criteria."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


# These exploratory criteria are specified in METHODS.md.
TERMINAL_COSINE = 0.8
DIRECTION_AGREEMENT = 0.8
IDENTITY_MARKERS = ["held_OPC", "held_AC", "held_MES", "held_NPC"]


def called_state(marker_means):
    """Use the dominant held-out panel, preserving ties as unresolved."""
    scores = marker_means.reindex(IDENTITY_MARKERS).dropna()
    if scores.empty or (scores == scores.max()).sum() != 1:
        return None
    return scores.idxmax().removeprefix("held_")


def evaluate_pair(pair_dir):
    """Require occupied matched leaves and compare complete held-out profiles."""
    paths = pd.read_csv(pair_dir / "paths.csv")
    trends = pd.read_csv(pair_dir / "held_marker_node_trends.csv")
    records = []
    for path in paths.itertuples():
        if not path.paired_leaf or not path.both_end_occupied:
            continue
        matched = [
            index for index, (left, right) in enumerate(
                zip(path.path_a.split(";"), path.path_b.split(";"))
            )
            if left != "#" and right != "#"
        ]
        summary = {
            "alignment": path.alignment,
            "end_a": path.end_a,
            "end_b": path.end_b,
            "gap_fraction": 1 - path.coverage,
            "terminal_cosine": getattr(path, "held_marker_cosine", np.nan),
            "matched_nodes": len(matched),
            "end_cells_a": path.end_cells_a,
            "end_cells_b": path.end_cells_b,
        }
        profile = trends.loc[trends.alignment == path.alignment].pivot(
            index="position", columns=["side", "marker"], values="mean"
        )
        left = profile["a"].loc[matched]
        right = profile["b"].loc[matched]
        summary["state_a"] = called_state(left.iloc[-1])
        summary["state_b"] = called_state(right.iloc[-1])
        # Keep each independent panel's terminal value and root-to-end change
        # so a dominant AC label does not imply IFN or candidate-gene agreement.
        for side, values in (("a", left), ("b", right)):
            for marker, value in values.iloc[-1].items():
                summary[f"{marker}_terminal_{side}"] = value
                if len(matched) > 1:
                    summary[f"{marker}_change_{side}"] = value - values.iloc[0][marker]
        if len(matched) > 1:
            delta_a = left.iloc[-1] - left.iloc[0]
            delta_b = right.iloc[-1] - right.iloc[0]
            eligible = delta_a.notna() & delta_b.notna() & delta_a.ne(0) & delta_b.ne(0)
            summary["direction_markers"] = int(eligible.sum())
            if eligible.any():
                summary["direction_agreement"] = (
                    np.sign(delta_a[eligible]) == np.sign(delta_b[eligible])
                ).mean()
            # Describe the intermediate matched nodes as well as endpoint changes.
            changing = left.nunique().gt(1) & right.nunique().gt(1)
            if changing.any():
                summary["node_trend_rho_median"] = left.loc[:, changing].corrwith(
                    right.loc[:, changing], method="spearman"
                ).median()
        records.append(summary)
    result = pd.DataFrame(records)
    if result.empty:
        return result

    # Multiple partners for either endpoint make that match ambiguous.
    unique = ~result.end_a.duplicated(keep=False) & ~result.end_b.duplicated(keep=False)
    result["unambiguous"] = unique
    identity = result.state_a.notna() & result.state_a.eq(result.state_b)
    result["terminal_supported"] = unique & identity & result.terminal_cosine.ge(TERMINAL_COSINE)
    direction = result.get("direction_agreement", pd.Series(np.nan, index=result.index))
    result["direction_supported"] = result.terminal_supported & direction.ge(DIRECTION_AGREEMENT)
    return result


def summarize(pair_root, output):
    """Count partners for each patient; failed fits remain explicitly unevaluable."""
    path_tables = []
    pair_rows = []
    for pair_dir in sorted(pair_root.glob("*__*")):
        patient_a, patient_b = pair_dir.name.split("__", 1)
        evaluable = (pair_dir / "paths.csv").exists()
        row = {"patient_a": patient_a, "patient_b": patient_b, "evaluable": evaluable}
        if evaluable:
            matches = evaluate_pair(pair_dir)
            for column in ("terminal_supported", "direction_supported"):
                row[column] = int(matches[column].sum()) if not matches.empty else 0
            if not matches.empty:
                path_tables.append(matches.assign(patient_a=patient_a, patient_b=patient_b))
        pair_rows.append(row)
    pairs = pd.DataFrame(pair_rows)
    if pairs.empty:
        raise ValueError(f"No patient pairs in {pair_root}")
    output.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(output / "pair_path_support.csv", index=False)
    if path_tables:
        paths = pd.concat(path_tables, ignore_index=True)
        paths.to_csv(output / "terminal_path_candidates.csv", index=False)
        supported = paths.loc[paths.terminal_supported]
        if not supported.empty:
            summarize_identities(pairs, supported, output)
    patient_rows = []
    for patient in sorted(set(pairs.patient_a) | set(pairs.patient_b)):
        own = pairs.loc[pairs.patient_a.eq(patient) | pairs.patient_b.eq(patient)]
        usable = own.loc[own.evaluable]
        row = {"patient": patient, "attempted_partners": len(own), "evaluable_partners": len(usable)}
        for column in ("terminal_supported", "direction_supported"):
            row[column + "_partners"] = int(usable[column].gt(0).sum()) if len(usable) else np.nan
        patient_rows.append(row)
    pd.DataFrame(patient_rows).to_csv(output / "patient_path_support.csv", index=False)

    # Recompute rates after deleting each patient and every pair involving them.
    # The sampling unit is a patient, so the rate gives each patient equal weight.
    leave_one = []
    for excluded in [None, *sorted(set(pairs.patient_a) | set(pairs.patient_b))]:
        eligible = pairs.loc[pairs.evaluable & pairs.patient_a.ne(excluded) & pairs.patient_b.ne(excluded)]
        reversed_pairs = eligible.rename(columns={"patient_a": "patient_b", "patient_b": "patient_a"})
        patient_pairs = pd.concat([eligible, reversed_pairs], ignore_index=True)
        row = {"excluded": excluded or "none", "evaluable_patients": patient_pairs.patient_a.nunique()}
        for column in ("terminal_supported", "direction_supported"):
            row[column + "_rate"] = (
                patient_pairs[column].gt(0).groupby(patient_pairs.patient_a).mean().mean()
                if len(patient_pairs) else np.nan
            )
        leave_one.append(row)
    pd.DataFrame(leave_one).to_csv(output / "patient_leave_one_support.csv", index=False)


def summarize_identities(pairs, supported, output):
    # Count each partner only once for each endpoint identity and direction.
    left = supported.rename(columns={"patient_a": "patient", "patient_b": "partner", "end_a": "leaf"})
    right = supported.rename(columns={"patient_b": "patient", "patient_a": "partner", "end_b": "leaf"})
    fields = ["patient", "partner", "leaf", "state_a", "direction_supported"]
    identities = pd.concat([left[fields], right[fields]], ignore_index=True)
    identities = identities.rename(columns={"state_a": "identity"})
    totals = pd.concat([
        pairs.loc[pairs.evaluable, "patient_a"], pairs.loc[pairs.evaluable, "patient_b"]
    ]).value_counts()
    rows = []
    for (patient, identity), matches in identities.groupby(["patient", "identity"]):
        rows.append({
            "patient": patient, "identity": identity,
            "evaluable_partners": int(totals.loc[patient]),
            "supporting_partners": matches.partner.nunique(),
            "direction_supporting_partners": matches.loc[matches.direction_supported, "partner"].nunique(),
            "patient_terminal_nodes": matches.leaf.nunique(),
        })
    pd.DataFrame(rows).to_csv(output / "patient_terminal_identities.csv", index=False)

    # Check whether both prior endpoint families are present in one pair of
    # connected trees. This is a candidate bifurcation, not a topology constraint.
    two_families = []
    for (a, b), matches in supported.groupby(["patient_a", "patient_b"]):
        states = set(matches.state_a)
        directional_states = set(matches.loc[matches.direction_supported, "state_a"])
        two_families.append({
            "patient_a": a, "patient_b": b,
            "opc_and_ac_mes": "OPC" in states and bool({"AC", "MES"} & states),
            "opc_and_ac_mes_directional": (
                "OPC" in directional_states and bool({"AC", "MES"} & directional_states)
            ),
        })
    pd.DataFrame(two_families).to_csv(output / "two_family_pair_candidates.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=Path)
    parser.add_argument("output", type=Path)
    arguments = parser.parse_args()
    summarize(arguments.pairs, arguments.output)
