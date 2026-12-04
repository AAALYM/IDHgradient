"""Export Git-ready first-stage summaries without barcodes or clinical records."""
import argparse
import json
from pathlib import Path
import shutil

import pandas as pd


def run(results, output):
    baseline = results/"baseline"
    adjusted = results/"adjusted"
    output.mkdir(parents=True, exist_ok=True)

    # Public QC tables contain depth and cohort-code summaries only.
    audit = pd.read_csv(baseline/"audit.csv")
    audit = audit.loc[audit.group.isin(["patient", "patient+malignancy_002"])].drop(columns="Grade")
    audit.to_csv(output/"cohort_qc.csv", index=False)
    quota = audit.loc[audit.group.eq("patient"), "patient"].nunique()
    pooled = []
    for tag, root in (("unadjusted", baseline), ("adjusted", adjusted)):
        summary = pd.read_csv(root/"run_summary.csv")
        # Raw exception strings can include per-cell identifiers or full paths.
        published = summary.drop(columns=["traceback", "root_patient"], errors="ignore")
        for algorithm in ("monocle3", "palantir"):
            if algorithm in published:
                published[algorithm] = published[algorithm].map(
                    lambda value: value if pd.isna(value) or "returned non-zero exit status" not in str(value)
                    else "R subprocess error; see experiment report"
                )
        published.to_csv(output/f"{tag}_fits.csv", index=False)
        pooled_fit = published.loc[published.scope.eq("pooled")].iloc[0]
        fields = ["n", "m3_partitions", "m3_finite_cells", "m3_occupied_rooted_leaves",
                  "palantir_nonroot_terminals", "palantir_path_components"]
        pooled.append({"tag": tag, **{name: pooled_fit.get(name) for name in fields}})
        source = root/"pooled/pooled/monocle3_pseudotime.png"
        if source.exists():
            shutil.copyfile(source, output/f"monocle3_{tag}.png")
    pd.DataFrame(pooled).to_csv(output/"pooled_summary.csv", index=False)

    # Retain all pair attempts and patient-level denominators for each tree mode.
    counts = {}
    for tree in ("native", "m3", "euclidean"):
        directory = output/tree
        directory.mkdir(exist_ok=True)
        pairs = pd.read_csv(baseline/f"capital_{tree}/latest_batch_summary.csv")
        if len(pairs) != quota*(quota-1)//2:
            raise ValueError(f"Incomplete {tree} pair roster")
        pairs.drop(columns="traceback", errors="ignore").to_csv(directory/"capital_pairs.csv", index=False)
        counts[tree] = pairs.status.value_counts().to_dict()
        for report in (baseline/f"path_support_{tree}").glob("*.csv"):
            shutil.copyfile(report, directory/report.name)
        for extension in ("csv", "png"):
            matrix = baseline/f"capital_{tree}_paired_leaf_counts.{extension}"
            if matrix.exists():
                shutil.copyfile(matrix, directory/matrix.name)

    # The representative DTW result contains matrices locally. Export only
    # its graph, node-mean trends, alignment table and stage statuses.
    for pair in (baseline/"capital_native_dtw").glob("*__*"):
        directory = output/pair.name
        directory.mkdir(exist_ok=True)
        safe_files = ["paths.csv", "nodes.csv", "held_marker_node_trends.csv", "capital_alignment.png"]
        for name in safe_files:
            if (pair/name).exists():
                shutil.copyfile(pair/name, directory/name)
        for figure in pair.glob("*_held_marker_trends.png"):
            shutil.copyfile(figure, directory/figure.name)
        info = json.loads((pair/"status.json").read_text())
        info.pop("traceback", None)
        (directory/"status.json").write_text(json.dumps(info, indent=2), encoding="utf-8")

    for root, name in ((baseline, "individual"), (adjusted, "adjusted_pooled")):
        paths = pd.read_csv(root/"within_patient_paths.csv")
        # A missing-file message is made portable and contains no local path.
        if "reason" in paths:
            paths["reason"] = paths.reason.replace(r"^\[Errno 2\].*", "required algorithm output unavailable", regex=True)
        paths.to_csv(output/f"{name}_cross_algorithm_paths.csv", index=False)
    (output/"pair_counts.json").write_text(json.dumps(counts, indent=2), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.results, args.output)
