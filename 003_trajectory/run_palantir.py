from pathlib import Path
import sys

import numpy as np
import palantir
import pandas as pd

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
cells = pd.read_csv(out / "cells.csv", index_col=0, dtype={"leiden": str})
ms = pd.read_csv(out / "diffusion_space.csv", index_col=0).loc[cells.index]
# 使用 Palantir 同样的扩散坐标极值边界，先确定可定根的表达群。
boundary = sorted(set(ms.idxmin()).union(ms.idxmax()))
grade2 = cells.Grade.isin(["P2", "R2"])
baseline = grade2.mean()
weights = 1 / cells.patient.map(cells.patient.value_counts())
rows = []
for group in sorted(cells.loc[boundary, "leiden"].unique()):
    mask = cells.leiden.eq(group)
    row = {
        "group": group, "cells": int(mask.sum()), "grade2_cells": int((grade2 & mask).sum()),
        "grade2_patients": cells.loc[grade2 & mask, "patient"].nunique(),
        "enrichment": grade2[mask].mean() / baseline,
        "equal_patient": np.average(grade2[mask], weights=weights[mask]) / np.average(grade2, weights=weights),
        "P2_only": cells.Grade[mask].eq("P2").mean() / cells.Grade.eq("P2").mean(),
    }
    for patient in ("P660", "P736"):
        keep = cells.patient.ne(patient)
        row[f"without_{patient}"] = grade2[mask & keep].mean() / grade2[keep].mean()
    rows.append(row)
ranks = pd.DataFrame(rows).sort_values(["enrichment", "cells", "group"], ascending=[False, False, True])
ranks.to_csv(out / "palantir_root_ranks.csv", index=False)
best = ranks.iloc[0].group
eligible = [cell for cell in boundary if cells.at[cell, "leiden"] == best]
# 在获选表达群的边缘细胞中选择最靠近该群中心者。
scaled = (ms - ms.min()) / (ms.max() - ms.min())
centroid = scaled[cells.leiden.eq(best)].mean()
early = scaled.loc[eligible].sub(centroid).pow(2).sum(axis=1).idxmin()
pd.DataFrame([{"group": best, "cell": early, "patient": cells.at[early, "patient"],
               "grade": cells.at[early, "Grade"]}]).to_csv(out / "palantir_root.csv", index=False)
print(f"Palantir root {early}, expression group {best}", flush=True)
# 固定已选出的边缘细胞为起点，终末状态由 Palantir 推断。
result = palantir.core.run_palantir(ms, early, n_jobs=4, use_early_cell_as_start=True)
pd.DataFrame({"palantir_pseudotime":result.pseudotime, "palantir_entropy":result.entropy}).to_csv(
    out / "palantir_cells.csv", index_label="cell")
result.branch_probs.to_csv(out / "palantir_fate_probabilities.csv", index_label="cell")
print(f"Palantir finished: {len(result.pseudotime)} cells, {result.branch_probs.shape[1]} terminal states", flush=True)

