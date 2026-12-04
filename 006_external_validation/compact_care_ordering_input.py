"""Keep the frozen ordering genes and full-library UMI totals for Monocle log DDRTree."""

import csv
import shutil
import sys
from itertools import groupby
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix


# Monocle 2 normalize_expr_data subsets to the ordering genes before log
# normalization. Its default size factors use whole-library UMI totals.
source, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
genes = (source / "genes.tsv").read_text(encoding="utf-8").splitlines()
hvg = set((source / "hvg.tsv").read_text(encoding="utf-8").splitlines())
ordering = [i for i, gene in enumerate(genes) if gene in hvg]
(out / "genes.tsv").write_text("".join(f"{genes[i]}\n" for i in ordering), encoding="utf-8")
shutil.copyfile(source / "hvg.tsv", out / "hvg.tsv")
indptr = np.memmap(source / "counts.p.bin", dtype="<i4", mode="r")
indices = np.memmap(source / "counts.i.bin", dtype="<i4", mode="r")
values = np.memmap(source / "counts.x.bin", dtype="<f8", mode="r")

# Materialize one original specimen at a time. Sparse slices preserve counts
# and ordering. The output keeps all original nuclei with exact UMI totals.
with (
    (source / "cells.csv").open(encoding="utf-8", newline="") as cell_file,
    (out / "cells.csv").open("w", encoding="utf-8", newline="") as output_cells,
    (out / "counts.p.bin").open("wb") as p,
    (out / "counts.i.bin").open("wb") as i,
    (out / "counts.x.bin").open("wb") as x,
):
    reader = csv.DictReader(cell_file)
    writer = csv.DictWriter(output_cells, fieldnames=reader.fieldnames + ["full_umi"])
    writer.writeheader()
    start = total_nonzero = 0
    np.array([0], dtype="<i4").tofile(p)
    for _, rows in groupby(reader, key=lambda row: row["orig.ident"]):
        sample = list(rows)
        end = start + len(sample)
        first, last = indptr[start], indptr[end]
        counts = csr_matrix(
            (values[first:last], indices[first:last], indptr[start:end + 1] - first),
            shape=(len(sample), len(genes)),
        )
        for row, total in zip(sample, np.asarray(counts.sum(axis=1)).ravel()):
            writer.writerow({**row, "full_umi": int(total)})
        retained = counts[:, ordering]
        np.asarray(retained.indptr[1:] + total_nonzero, dtype="<i4").tofile(p)
        retained.indices.astype("<i4", copy=False).tofile(i)
        retained.data.tofile(x)
        total_nonzero += retained.nnz
        start = end
print(f"{start} nuclei, {len(ordering)} frozen ordering genes", flush=True)
