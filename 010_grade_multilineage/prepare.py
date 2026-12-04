"""Prepare all lineages without overwriting previous analyses."""
from pathlib import Path
import re
import os
import h5py
import anndata as ad
import pandas as pd
import numpy as np
from scipy import sparse
from anndata._io.specs import IOSpec, _REGISTRY

HERE=Path(__file__).resolve().parent
# Allow a nested Git checkout to read the user's existing data without copying it.
ROOT=Path(os.environ.get("IDHGRADIENT_DATA_ROOT",HERE.parent)).resolve()
OUT=HERE/"results"
LINEAGES={"Tumor":"Tumor_cells","Myeloid":"Myeloid_cells","Oligodendrocytes":"Oligodendrocytes","Lymphocyte":"Lymphocyte","B_cells":"B_cells"}

# AnnData 0.11 cannot decode the standard null node used for uns/log1p/base in these H5AD files.
_NULL_SPEC=IOSpec("null","0.1.0")
if not _REGISTRY.has_read(_NULL_SPEC,h5py.Dataset):
    _REGISTRY.register_read(h5py.Dataset,_NULL_SPEC)(lambda elem,**kwargs: None)
# Permit AnnData 0.11 to serialize nullable string columns in patient metadata.
ad.settings.allow_write_nullable_strings=True

def grade(x):
    s=str(x).strip().upper()
    m=re.fullmatch(r"(?:GRADE\s*|G\s*)?([234])(?:\.0)?",s)
    return int(m[1]) if m else {"II":2,"III":3,"IV":4,"GRADE II":2,"GRADE III":3,"GRADE IV":4}.get(s,np.nan)

def clinical():
    d=pd.read_csv(ROOT/"004-1_branch_proteomics/sample_manifest.tsv",sep="\t")
    assert d.Cohort_ID.is_unique
    d["grade"]=d.Grade_2021.map(grade)
    return d

def counts(a, layer=None):
    x=sparse.csr_matrix(a.layers[layer] if layer else a.X)
    if not np.isfinite(x.data).all() or (x.data<0).any() or not np.allclose(x.data,np.round(x.data),rtol=0,atol=1e-6):
        raise ValueError("Expected raw integer counts")
    return x

def main():
    OUT.mkdir(exist_ok=True)
    c=clinical().dropna(subset=["trajectory_patient"]).set_index("trajectory_patient")
    assert c.index.is_unique and c.grade.notna().all()
    source=ad.read_h5ad(ROOT/"001_qc/merged_seurat.h5ad")
    tumor=ad.read_h5ad(ROOT/"002_single_cell/tumor_processed.h5ad")
    src=source.obs.loc[source.obs.patient.isin(c.index)]
    # Resolve case/space/underscore variants only; never infer biological labels.
    norm=lambda x: re.sub(r"[ _-]","",str(x)).lower()
    labels={norm(x):x for x in src.Cell_type.unique()}
    print("Source labels:",labels)
    rows=[]
    for name,label in LINEAGES.items():
        if name=="Tumor":
            a=tumor
            x=counts(a,"counts")
        else:
            key=norm(label)
            if key not in labels:
                raise ValueError("Verify lineage mapping: "+label)
            a=source[src.index[src.Cell_type.eq(labels[key])]].copy()
            x=counts(a)
        obs=a.obs[["patient","orig.ident"]].copy()
        obs=obs.join(c[["grade","PR_Status","Cohort_ID","trajectory_sample"]],on="patient",validate="many_to_one")
        assert obs["orig.ident"].eq(obs.trajectory_sample).all(), "Sample mapping mismatch"
        assert obs.grade.notna().all()
        obs["umi"]=np.asarray(x.sum(1)).ravel()
        obs["n_gene"]=np.asarray((x>0).sum(1)).ravel()
        keep=obs.umi.gt(0)
        obj=ad.AnnData(x[keep.to_numpy()],obs=obs.loc[keep].copy(),var=pd.DataFrame(index=a.var_names.astype(str)))
        obj.var.index.name="gene"
        d=OUT/name
        d.mkdir(exist_ok=True)
        dest=d/"counts.h5ad"
        if dest.exists(): raise FileExistsError(dest)
        obj.write_h5ad(dest)
        obj.obs.groupby(["patient","grade","PR_Status"],observed=True).size().rename("n").reset_index().assign(lineage=name).to_csv(d/"patient_counts.csv",index=False)
        rows.append(pd.read_csv(d/"patient_counts.csv"))
    pd.concat(rows,ignore_index=True).to_csv(OUT/"patient_lineage_counts.csv",index=False)
    c[["grade","PR_Status","Cohort_ID"]].to_csv(OUT/"clinical.csv",index_label="trajectory_patient")
if __name__=="__main__":
    main()
