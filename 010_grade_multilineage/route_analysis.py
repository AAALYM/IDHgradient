"""Exploratory within-route Grade effects and continuous RNA/program trends."""
import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse, stats
from grade_analysis import grade_table, bh
from prepare import ROOT, OUT, LINEAGES
sys.path.insert(0,str(ROOT/"009_trajectory_robustness"))
from loso_paths import rooted_paths

def summarize_route(a, meta, route, ids, pt, features, dest, min_cells):
    ids=pd.Index(ids).intersection(a.obs_names)
    if not len(ids):return
    obs=a.obs.loc[ids,["patient","grade"]].copy()
    obs["pt"]=pt.reindex(ids)
    obs=obs.loc[np.isfinite(obs.pt)]
    if obs.empty:return
    obs["route"]=route
    # Same pooled path and common bin boundaries, not patient-specific ranks.
    lo,hi=obs.pt.min(),obs.pt.max()
    if hi<=lo:return
    obs["bin"]=pd.cut(obs.pt,np.linspace(lo,hi,11),labels=False,include_lowest=True)
    counts=obs.groupby("patient",observed=True).size()
    eligible=counts[counts>=min_cells].index
    prog=features.reindex(obs.index)
    joined=obs.join(prog)
    if len(prog.columns):
        means=joined.groupby("patient",observed=True)[prog.columns.tolist()].mean().reindex(eligible)
        grade_table(means,meta,route+"_program").to_csv(dest/(route+"_program_grade.csv"),index=False)
        groups=joined.groupby(["patient","grade","bin"],observed=True)
        groups[prog.columns.tolist()].mean().join(groups.size().rename("n")).reset_index().to_csv(dest/(route+"_program_bins.csv"),index=False)
    # Patient x common time bin pseudobulk, retaining full library denominator.
    codes,groups=pd.MultiIndex.from_frame(obs[["patient","bin"]]).factorize(sort=True)
    n=np.bincount(codes)
    mat=sparse.csr_matrix((np.ones(len(codes)),(codes,np.arange(len(codes)))),shape=(len(groups),len(codes)))
    pb=(mat@a[obs.index].X).toarray()
    total=pb.sum(1)
    valid=(n>=5)&(total>0)
    if valid.sum()<3:return
    keep=(pb[valid]>0).sum(0)>=3
    genes=a.var_names[keep]
    y=np.log2(1+1e6*pb[valid][:,keep]/total[valid,None])
    group=pd.DataFrame(list(groups[valid]),columns=["patient","bin"])
    effects=[]
    for patient, g in group.groupby("patient"):
        ix=g.index.to_numpy()
        if len(ix)<3 or g.bin.nunique()<3:continue
        # Rank correlation across common bins for each patient.
        xx=stats.rankdata(g.bin.to_numpy())
        yy=stats.rankdata(y[ix],axis=0)
        xx=xx-xx.mean();yy=yy-yy.mean(0)
        denom=np.sqrt((xx**2).sum()*(yy**2).sum(0))
        effects.append(np.divide(xx@yy,denom,out=np.full(len(genes),np.nan),where=denom>0))
    if effects:
        effect=pd.DataFrame(np.array(effects),columns=genes)
        rows=pd.DataFrame({"gene":genes,"n_patients":effect.notna().sum().to_numpy(),
            "rho_median":effect.median().to_numpy(),"rho_mean":effect.mean().to_numpy(),
            "positive_fraction":effect.gt(0).sum().div(effect.notna().sum()).to_numpy()})
        rows.to_csv(dest/(route+"_rna_time_trend.csv"),index=False)
    # Whole-route patient pseudobulk and Grade contrast.
    eligible_obs=obs.loc[obs.patient.isin(eligible)]
    if eligible_obs.empty:return
    codes,patients=pd.factorize(eligible_obs.patient,sort=True)
    mat=sparse.csr_matrix((np.ones(len(codes)),(codes,np.arange(len(codes)))),shape=(len(patients),len(codes)))
    pb=(mat@a[eligible_obs.index].X).toarray()
    total=pb.sum(1)
    keep=(pb>0).sum(0)>=3
    if keep.any():
        v=pd.DataFrame(np.log2(1+1e6*pb[:,keep]/total[:,None]),index=patients,columns=a.var_names[keep])
        grade_table(v,meta,route+"_rna").to_csv(dest/(route+"_rna_grade.csv"),index=False)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lineage",choices=LINEAGES,required=True)
    p.add_argument("--min-cells",type=int,default=30)
    args=p.parse_args()
    d=OUT/args.lineage
    a=ad.read_h5ad(d/"counts.h5ad")
    meta=pd.read_csv(OUT/"clinical.csv",index_col="trajectory_patient")
    features=pd.DataFrame(index=a.obs_names)
    for f,prefix in [("usage.csv.gz","usage"),("independent_scores.csv.gz","score")]:
        path=d/"cnmf"/f
        if path.exists():
            features=features.join(pd.read_csv(path,index_col="cell").add_prefix(prefix+"_"))
    modes=["trajectory_raw","trajectory_adjusted"]
    for mode in modes:
        fit=d/mode
        if not (fit/"cells.csv").exists():continue
        dest=d/(mode+"_routes")
        dest.mkdir(exist_ok=True)
        routes={}
        if (fit/"monocle3_cells.csv").exists():
            try:
                cells,paths=rooted_paths(fit)
                routes.update({"M3_"+str(leaf):(ids,cells.pseudotime) for leaf,ids in paths.items()})
            except (ValueError,KeyError,OSError) as e:
                (dest/"m3_unavailable.txt").write_text(str(e),encoding="utf-8")
        if (fit/"palantir_fates.csv").exists() and (fit/"palantir_cells.csv").exists():
            f=pd.read_csv(fit/"palantir_fates.csv",index_col="cell")
            pt=pd.read_csv(fit/"palantir_cells.csv",index_col="cell").pseudotime
            for i,col in enumerate(f.columns):
                ids=f.index[f[col].ge(.7)&f.idxmax(axis=1).eq(col)]
                routes["Palantir_"+str(i+1)]=(ids,pt)
            pd.DataFrame({"route":["Palantir_"+str(i+1) for i in range(len(f.columns))],"terminal":f.columns}).to_csv(dest/"palantir_terminal_map.csv",index=False)
        # Keep original Monocle2 branches as an additional reference once.
        if args.lineage=="Tumor" and mode=="trajectory_adjusted":
            old=ROOT/"003_2_trajectory"
            if (old/"monocle_path_segments.csv").exists() and (old/"monocle_cells.csv").exists():
                z=pd.read_csv(old/"monocle_path_segments.csv",index_col="cell")
                time=pd.read_csv(old/"monocle_cells.csv",index_col="cell")
                if "Pseudotime" in time:
                    for i,(label,g) in enumerate(z.groupby("TrajectoryPath")):
                        routes["M2_"+str(label).replace(" ","_")]=(g.index,time.Pseudotime)
        if not routes:continue
        count=pd.DataFrame({r:a.obs.loc[a.obs_names.intersection(pd.Index(ids))].groupby("patient",observed=True).size() for r,(ids,pt) in routes.items()}).reindex(meta.index).fillna(0)
        denom=a.obs.groupby("patient",observed=True).size().reindex(meta.index)
        frac=count.div(denom,axis=0)
        count.to_csv(dest/"route_patient_counts.csv")
        frac.to_csv(dest/"route_patient_fractions.csv")
        grade_table(frac,meta,mode+"_route_fraction").to_csv(dest/"route_fraction_grade.csv",index=False)
        for route,(ids,pt) in routes.items():
            summarize_route(a,meta,route,ids,pt,features,dest,args.min_cells)

if __name__=="__main__":main()
