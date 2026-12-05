"""Shared patient-level utilities. No simulated data in production entry points."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE=Path(__file__).resolve().parent
LINEAGES=["Tumor","Myeloid","Oligodendrocytes","Lymphocyte","B_cells"]

def read_index(path,index):
    x=pd.read_csv(path,index_col=index)
    x.index=x.index.astype(str)
    if not x.index.is_unique: raise ValueError(f"Duplicate identifiers: {path}")
    return x

def clinical(root,scope="all"):
    x=read_index(root/"clinical.csv","trajectory_patient")
    x["grade"]=pd.to_numeric(x.grade,errors="raise")
    if not x.grade.isin([2,3,4]).all(): raise ValueError("Unexpected grade")
    if scope=="primary":
        # Explicit allow-list; inspect local clinical labels before extending.
        x=x[x.PR_Status.astype(str).str.strip().str.lower().isin(["primary","p","primary tumor","primary tumour","newly diagnosed","原发"])]
        if x.empty: raise ValueError("No recognized primary cases; audit PR_Status")
    return x

def bh(p):
    p=np.asarray(p,float); out=np.full(len(p),np.nan)
    k=np.flatnonzero(np.isfinite(p))
    if len(k):
        k=k[np.argsort(p[k])]
        out[k]=np.minimum(1,np.minimum.accumulate((p[k]*len(k)/np.arange(1,len(k)+1))[::-1])[::-1])
    return out

def compare(x,y,seed=42,nboot=1000,min_n=3):
    x=np.asarray(x,float); y=np.asarray(y,float)
    x=x[np.isfinite(x)]; y=y[np.isfinite(y)]
    d=dict(n_low=len(x),n_high=len(y),effect=np.nan,ci_low=np.nan,ci_high=np.nan,p=np.nan)
    if min(len(x),len(y))<min_n:return d
    d["effect"]=y.mean()-x.mean()
    rng=np.random.default_rng(seed)
    b=rng.choice(y,(nboot,len(y)),replace=True).mean(1)-rng.choice(x,(nboot,len(x)),replace=True).mean(1)
    d["ci_low"],d["ci_high"]=np.quantile(b,[.025,.975])
    d["p"]=stats.mannwhitneyu(y,x,alternative="two-sided").pvalue
    return d

def write(x,out,name,index=False):
    out.mkdir(parents=True,exist_ok=True)
    x.to_csv(out/name,sep="\t",index=index,na_rep="NA")

def grade_table(matrix,meta,seed=42):
    rows=[]
    g=meta.grade.reindex(matrix.index)
    for col in matrix:
        z=matrix[col]
        for label,lo,hi in [("G34-G2",[2],[3,4]),("G4-G2",[2],[4]),("G3-G2",[2],[3]),("G4-G3",[3],[4])]:
            rec=compare(z[g.isin(lo)],z[g.isin(hi)],seed=seed)
            rows.append(dict(feature=col,contrast=label,**rec))
        ok=z.notna()&g.notna()
        s=stats.spearmanr(g[ok],z[ok]) if ok.sum()>=4 and z[ok].nunique()>1 and g[ok].nunique()>1 else None
        rows.append(dict(feature=col,contrast="grade_spearman",effect=s.statistic if s else np.nan,p=s.pvalue if s else np.nan,n_low=np.nan,n_high=np.nan))
    d=pd.DataFrame(rows)
    if not d.empty:
        d["q"]=d.groupby("contrast").p.transform(bh)
        d["preference"]=np.where(d.q.lt(.05),np.where(d.effect.gt(0),"higher","lower"),"exploratory")
    return d
