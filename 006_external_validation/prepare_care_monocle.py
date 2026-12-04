"""Prepare CARE matrices for the native Monocle 2 fit."""

import argparse
import gzip
from pathlib import Path

import anndata as ad
import numba
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread


# CARE's Methods supply basic QC. 003 defines the ordering-gene pipeline:
# Scanpy total-count normalization, log1p, and sample-stratified 2,000 HVGs.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--patients", nargs="+")
input_type = parser.add_mutually_exclusive_group(required=True)
input_type.add_argument("--basic-qc-only", action="store_true")
input_type.add_argument("--labels", type=Path, help="CSV of retained nuclei with gsm and barcode columns")
args = parser.parse_args()
base = Path(__file__).resolve().parent
source = base / "data" / "care"
samples = pd.read_csv(base / "results" / "care_astrocytoma_samples.csv")
if args.patients:
    samples = samples.loc[samples.patient_id.isin(args.patients)]
retained = None
if args.labels:
    labels = pd.read_csv(args.labels, usecols=["gsm", "barcode"], dtype=str)
    retained = labels.groupby("gsm")["barcode"].agg(set)

# Read one 10x library at a time and retain raw UMI counts. For labelled input,
# the supplied label table defines inclusion and carries its own QC provenance.
libraries = []
for row in samples.itertuples(index=False):
    matrix, = source.glob(f"{row.gsm}_*matrix.*")
    if matrix.suffix == ".h5":
        lib = sc.read_10x_h5(matrix)
        counts = lib.X.tocsr()
        names = lib.var_names.rename(None)
        barcodes = pd.Series(lib.obs_names)
    else:
        prefix = matrix.name.removesuffix("_matrix.mtx.gz")
        features = pd.read_csv(source / f"{prefix}_features.tsv.gz", sep="\t", header=None)
        barcodes = pd.read_csv(source / f"{prefix}_barcodes.tsv.gz", sep="\t", header=None)[0]
        with gzip.open(matrix, "rb") as handle:
            counts = mmread(handle).transpose().tocsr()
        names = pd.Index(features[1]).rename(None)
    counts.eliminate_zeros()
    if retained is None:
        totals = np.asarray(counts.sum(axis=1)).ravel()
        mt = np.asarray(counts[:, names.str.startswith("MT-")].sum(axis=1)).ravel()
        genes = counts.getnnz(axis=1)
        keep = (genes >= 1000) & (genes <= 10000) & (mt <= 0.05 * totals)
    else:
        keep = barcodes.isin(retained.get(row.gsm, set())).to_numpy()
    if not keep.any():
        continue
    obs = pd.DataFrame(
        {"patient": row.patient_id, "grade": row.grade, "orig.ident": row.care_id},
        index=pd.Index(row.care_id + "_" + barcodes[keep], name="cell"),
    )
    lib = ad.AnnData(counts[keep], obs=obs, var=pd.DataFrame(index=names))
    lib.var_names_make_unique()
    libraries.append(lib)

# Export the CSR arrays as the transposed CSC arrays consumed by Monocle.
adata = ad.concat(libraries, join="inner")
del libraries
args.output.mkdir(parents=True, exist_ok=True)
matrix = adata.X
for name, array, dtype in [
    ("p", matrix.indptr, "<i4"), ("i", matrix.indices, "<i4"), ("x", matrix.data, "<f8")
]:
    array.astype(dtype, copy=False).tofile(args.output / f"counts.{name}.bin")
pd.Series(adata.var_names).to_csv(args.output / "genes.tsv", index=False, header=False)
adata.obs.to_csv(args.output / "cells.csv", index_label="cell")

# Use the analysis notebook's ordering-gene selection before the native R fit.
if numba.config.DISABLE_JIT:
    # The installed Scanpy sparse normalization kernel requires JIT. Its
    # official dense path implements the same total-count normalization.
    adata.X = adata.X.astype(np.float32).toarray()
sc.pp.normalize_total(adata, target_sum=1e4)
if not sparse.issparse(adata.X):
    adata.X = sparse.csr_matrix(adata.X)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="orig.ident")
pd.Series(adata.var_names[adata.var.highly_variable]).to_csv(
    args.output / "hvg.tsv", index=False, header=False
)
print(adata.obs.groupby(["patient", "grade"], observed=True).size().to_string())
