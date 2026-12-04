"""Score patient support for connections on the saved uncorrected CGGA tree.

The comparison uses exact connected components and bipartite matching in
NetworkX. Reference labels come from the same cells in the two fitted trees.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path

import networkx as nx
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
EMPTY = ""
TIE = "unresolved"


def read_tree(directory):
    edges = pd.read_csv(directory / "edges.csv")
    return nx.from_pandas_edgelist(edges, "source", "target")


# A reference segment is the maximal path between two terminal/branch vertices.
reference = read_tree(OUT / "reference")
forks = sorted(node for node, degree in reference.degree if degree > 2)
boundaries = {node for node, degree in reference.degree if degree != 2}
compact = nx.Graph()
regions = {node: f"J{node}" for node in forks}
segments = {}
for start in sorted(boundaries):
    for neighbor in sorted(reference[start]):
        path = [start, neighbor]
        while path[-1] not in boundaries:
            path.append(next(node for node in reference[path[-1]] if node != path[-2]))
        end = path[-1]
        if start >= end:
            continue
        label = f"S{len(segments) + 1}"
        segments[label] = path
        compact.add_edge(start, end, segment=label)
        for node in path:
            if node not in forks:
                regions[node] = label
incident_segments = {
    fork: sorted(data["segment"] for data in compact[fork].values()) for fork in forks
}
reference_cells = pd.read_csv(OUT / "reference/cells.csv").set_index("cell")
reference_cells["region"] = reference_cells.vertex.map(regions)
segment_table = pd.DataFrame([
    dict(segment=label, vertex_a=path[0], vertex_b=path[-1],
         cells=int(reference_cells.region.eq(label).sum()),
         patients=reference_cells.loc[reference_cells.region.eq(label), "patient"].nunique())
    for label, path in segments.items()
])
segment_table.to_csv(OUT / "reference_segments.csv", index=False)


def assign_labels(projected, nodes, strict):
    """Label a vertex by the most frequent reference region among its cells."""
    counts = pd.crosstab(projected.vertex, projected.region)
    labels = dict.fromkeys(nodes, EMPTY)
    for node, row in counts.iterrows():
        highest = row.max()
        winners = row.index[row.eq(highest)]
        labels[node] = winners[0] if len(winners) == 1 and (
            not strict or highest > row.sum() - highest
        ) else TIE
    return labels


def pair_status(tree, labels, observed, junction, left, right):
    """Require distinct patient vertices joined without crossing a third region."""
    if not {left, right}.issubset(observed):
        return "missing_arm"
    if not {left, right}.issubset(labels.values()):
        return "unresolved_mapping"
    # If resolving a tied vertex could restore the link, keep the outcome
    # uncertain rather than making it evidence for a different connection.
    for allow_ties in (False, True):
        allowed = {left, right, junction, EMPTY}
        if allow_ties:
            allowed.add(TIE)
        subgraph = tree.subgraph(node for node, label in labels.items() if label in allowed)
        if any({left, right}.issubset({labels[node] for node in component})
               for component in nx.connected_components(subgraph)):
            return "unresolved_mapping" if allow_ties else "supported"
    return "different_connection"


def supports_fork(tree, labels, arms, transit):
    """Match each reference arm to a separate limb of a patient junction."""
    for center, degree in tree.degree:
        if degree < len(arms) or labels[center] not in transit.union(arms):
            continue
        # The unique path from the center to each arm cannot cross another arm.
        branches = nx.Graph()
        branches.add_nodes_from(arms, bipartite=0)
        for arm in arms:
            allowed = transit | {arm}
            subgraph = tree.subgraph(node for node, label in labels.items()
                                     if node != center and label in allowed)
            for neighbor in tree[center]:
                if neighbor in subgraph and any(
                    labels[node] == arm for node in nx.node_connected_component(subgraph, neighbor)
                ):
                    branches.add_edge(arm, neighbor)
        matching = nx.algorithms.bipartite.maximum_matching(branches, top_nodes=arms)
        if set(arms).issubset(matching):
            return True
    return False


def fork_status(tree, labels, observed, junction, arms):
    if not set(arms).issubset(observed):
        return "missing_arm"
    if not set(arms).issubset(labels.values()):
        return "unresolved_mapping"
    if supports_fork(tree, labels, arms, {junction, EMPTY}):
        return "supported"
    if supports_fork(tree, labels, arms, {junction, EMPTY, TIE}):
        return "unresolved_mapping"
    return "different_connection"


# Each patient contributes one vote per connection, conditional on coverage.
# Strict majority is a sensitivity analysis of the vertex-label assignment.
pair_rows, fork_rows, patient_rows = [], [], []
manifest = pd.read_csv(ROOT / "004-1_branch_proteomics/sample_manifest.tsv", sep="\t")
manifest = manifest.dropna(subset=["trajectory_sample"]).set_index("trajectory_sample")
for patient, observed in reference_cells.groupby("patient", sort=True):
    directory = OUT / patient
    fit_file = directory / "fit.csv"
    if not fit_file.exists():
        continue
    fit = pd.read_csv(fit_file).iloc[0]
    converged = bool(fit.converged)
    pair_results, fork_results = Counter(), Counter()
    sample_ids = sorted(observed["sample"].unique())
    if converged:
        tree = read_tree(directory)
        local = pd.read_csv(directory / "cells.csv").set_index("cell")
        local["region"] = observed.region
        counts = local.region.value_counts()
    else:
        counts = observed.region.value_counts()
    for strict in (False, True):
        mode = "majority" if strict else "plurality"
        labels = assign_labels(local, tree.nodes, strict) if converged else {}
        available = set(counts.index)
        for fork, arms in incident_segments.items():
            junction = f"J{fork}"
            fork_result = (fork_status(tree, labels, available, junction, arms)
                           if converged else "fit_unavailable")
            fork_rows.append(dict(patient=patient, policy=mode, junction=junction,
                arms=";".join(arms), covered_arms=sum(arm in available for arm in arms),
                covered=set(arms).issubset(available), status=fork_result))
            if not strict:
                fork_results[fork_result] += 1
            for left, right in combinations(arms, 2):
                result = (pair_status(tree, labels, available, junction, left, right)
                          if converged else "fit_unavailable")
                pair_rows.append(dict(patient=patient, policy=mode, junction=junction,
                    arm_a=left, arm_b=right, cells_a=int(counts.get(left, 0)),
                    cells_b=int(counts.get(right, 0)), covered={left, right}.issubset(available),
                    status=result))
                if not strict:
                    pair_results[result] += 1
    for sample, cells in observed.groupby("sample", sort=True):
        clinical = manifest.loc[sample] if sample in manifest.index else pd.Series(dtype=object)
        patient_rows.append(dict(patient=patient, sample=sample,
            cohort_id=clinical.get("Cohort_ID", ""), grade_original=";".join(sorted(cells.grade.unique())),
            who_grade_2021=clinical.get("Grade_2021", ""), sampling=clinical.get("PR_Status", ""),
            sample_cells=len(cells), patient_cells=len(observed),
            cnv_supported=int(cells.malignancy.eq("malignant_CNV_supported").sum()),
            fit_converged=converged, patient_tree_forks=fit.forks, patient_tree_leaves=fit.leaves,
            patient_tree_iterations=fit.iterations, fit_warning=fit.warnings, fit_error=fit.error,
            links_both_arms_present=sum(
                {a, b}.issubset(counts.index) for arms in incident_segments.values()
                for a, b in combinations(arms, 2)),
            links_evaluable=pair_results["supported"] + pair_results["different_connection"],
            links_supported=pair_results["supported"],
            forks_all_arms_present=sum(set(arms).issubset(counts.index)
                                        for arms in incident_segments.values()),
            forks_evaluable=fork_results["supported"] + fork_results["different_connection"],
            forks_supported=fork_results["supported"]))


# Preserve denominators and ambiguous matches in the detailed and summary tables.
def summarize(rows, keys, stem):
    detail = pd.DataFrame(rows)
    detail.to_csv(OUT / f"{stem}_by_patient.csv", index=False)
    status = ["supported", "different_connection", "unresolved_mapping", "missing_arm", "fit_unavailable"]
    result = detail.groupby([*keys, "status"]).size().unstack(fill_value=0).reindex(
        columns=status, fill_value=0
    ).reset_index()
    result["evaluable_patients"] = result.supported + result.different_connection
    covered = detail.groupby(keys).covered.sum().rename("covered_patients").reset_index()
    result = result.merge(covered, on=keys, validate="one_to_one")
    result["support_fraction"] = result.supported / result.evaluable_patients.replace(0, float("nan"))
    result.to_csv(OUT / f"{stem}_summary.csv", index=False)
    return result


pairs = summarize(pair_rows, ["policy", "junction", "arm_a", "arm_b"], "links")
junctions = summarize(fork_rows, ["policy", "junction", "arms"], "junctions")
patients = pd.DataFrame(patient_rows)
patients.to_csv(OUT / "participating_patient_samples.csv", index=False)
print(junctions.to_string(index=False))
print(patients[["patient", "sample", "sample_cells", "fit_converged"]].to_string(index=False))
