"""Quantify route retention in depth, root, CNV and patient-cap sensitivity fits."""
import argparse
import json
from pathlib import Path

import pandas as pd

from loso_paths import compare, rooted_paths


def parameters(fit):
    return json.loads((fit / "parameters.json").read_text(encoding="utf-8"))


def run(reference, fits, output, paired_depth):
    # Compare only runs with the same patient adjustment setting.
    baseline = rooted_paths(reference)
    reference_parameters = parameters(reference)
    rows = []
    for fit in fits:
        metadata = {}
        try:
            variant = parameters(fit)
            keep = ["cap", "depth", "no_thin", "seed", "cnv_only", "hvg", "alternate_root"]
            metadata = {key: variant.get(key) for key in keep}
            if reference_parameters["adjust"] != variant["adjust"]:
                raise ValueError("Reference and sensitivity fit use different patient adjustment settings")
            if paired_depth:
                # Both runs must contain exactly the same eligible cells and depth.
                # Monocle 3 may give finite pseudotime to different subsets.
                reference_cells = pd.read_csv(reference / "cells.csv", usecols=["cell"]).cell
                fit_cells = pd.read_csv(fit / "cells.csv", usecols=["cell"]).cell
                if set(reference_cells) != set(fit_cells):
                    raise ValueError("Thinned and unthinned controls contain different cells")
                if variant["depth"] != reference_parameters["depth"] or not reference_parameters["no_thin"]:
                    raise ValueError("The reference must be the unthinned run at the same target depth")
            rows.extend({"tag": fit.parents[1].name, **metadata, **row} for row in compare(baseline, fit))
        except (OSError, KeyError, ValueError) as error:
            rows.extend({
                "tag": fit.parents[1].name, **metadata, "base_leaf": leaf,
                "status": "not_evaluable", "reason": str(error)
            } for leaf in baseline[1])
    pd.DataFrame(rows).to_csv(output, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("fits", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--paired-depth", action="store_true")
    args = parser.parse_args()
    run(args.reference, args.fits, args.output, args.paired_depth)
