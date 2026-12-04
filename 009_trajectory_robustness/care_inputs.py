"""Read the CARE author-labelled counts from stage 006, one specimen at a time."""
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def specimens(source):
    # Stage 006 writes CSR arrays as little-endian int32 pointers/indices and float64 counts.
    meta = pd.read_csv(source / "cells.csv", index_col="cell", dtype=str)
    genes = pd.read_csv(source / "genes.tsv", header=None, dtype=str)[0]
    pointers = np.memmap(source / "counts.p.bin", dtype="<i4", mode="r")
    indices = np.memmap(source / "counts.i.bin", dtype="<i4", mode="r")
    counts = np.memmap(source / "counts.x.bin", dtype="<f8", mode="r")
    matrix = sparse.csr_matrix((counts, indices, pointers), shape=(len(meta), len(genes)))

    # Preserve patient membership for repeated specimen comparisons and keep grade blinded.
    for specimen, positions in meta.groupby("orig.ident", sort=False).indices.items():
        obs = meta.iloc[positions][["patient", "orig.ident"]].copy()
        if obs.patient.nunique() != 1:
            raise ValueError(f"CARE specimen maps to multiple patients: {specimen}")
        obs["Grade"] = "blinded"
        obs["malignancy_002"] = "CARE_author_malignant"
        x = matrix[positions]
        obs["umi"] = np.asarray(x.sum(axis=1)).ravel()
        obs["n_gene"] = x.getnnz(axis=1)
        # AnnData requires a string or unnamed index when saving gene metadata.
        gene_index = pd.Index(genes.to_numpy(), name="gene")
        yield specimen, ad.AnnData(x, obs=obs, var=pd.DataFrame(index=gene_index))
