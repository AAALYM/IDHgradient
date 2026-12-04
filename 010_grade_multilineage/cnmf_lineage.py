"""Grade-blind cNMF by lineage; reuse the tested 007 solver and fixed-spectrum projection."""
import argparse
import sys
import json
from pathlib import Path
from prepare import ROOT,OUT,LINEAGES

# Import the tested 007 solver before Scanpy so its thread limits apply before Numba starts.
sys.path.insert(0,str(ROOT/"007_cnmf_branch_grade"))
import discover as legacy

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lineage",choices=LINEAGES,required=True)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--cap",type=int,default=1000)
    p.add_argument("--repeats",type=int,default=50)
    p.add_argument("--seed",type=int,default=42)
    args=p.parse_args()
    d=OUT/args.lineage/"cnmf"
    d.mkdir(parents=True,exist_ok=False)
    # Redirect all legacy outputs, never write to 007.
    legacy.HERE=d
    a=ad.read_h5ad(OUT/args.lineage/"counts.h5ad")
    a.X=a.X.astype(np.float32)
    rng=np.random.default_rng(args.seed)
    ids=[]
    for _,g in a.obs.groupby("patient",observed=True):
        ids.extend(rng.choice(g.index.to_numpy(),min(len(g),args.cap),replace=False))
    if len(ids)<100 or a.obs.patient.nunique()<3:
        (d/"status.json").write_text(json.dumps({"status":"not_evaluable"}))
        return
    fit=a[ids].copy()
    fit=fit[:,np.asarray(fit.X.sum(0)).ravel()>0].copy()
    fit.obs[["patient"]].to_csv(d/"discovery_contribution.csv")
    norm=fit.copy()
    sc.pp.normalize_total(norm,target_sum=1e4);sc.pp.log1p(norm)
    sc.pp.highly_variable_genes(norm,n_top_genes=min(2000,norm.n_vars),batch_key="patient",flavor="seurat")
    genes=norm.var_names[norm.var.highly_variable]
    del norm
    ks=[2,3,4,5,6] if len(ids)<1000 else [4,6,8,10,12]
    obj=legacy.run_object("discovery")
    run=d/"fits"/obj.name
    run.mkdir(parents=True,exist_ok=True)
    fit.obs[["patient"]].to_csv(run/"discovery_cells.csv",index_label="cell")
    panel=run/"selected_genes.txt"
    panel.write_text("\n".join(genes),encoding="utf-8")
    raw=run/"discovery_counts.h5ad"
    fit.write_h5ad(raw)
    obj.prepare(str(raw),components=ks,n_iter=args.repeats,genes_file=str(panel),
                seed=args.seed,max_NMF_iter=legacy.MAX_ITER)
    raw.unlink()
    legacy.factorize(obj,args.workers)
    rank=legacy.finish(obj,ks)
    x=rank.index.to_numpy(dtype=float)
    y=rank.prediction_error.to_numpy(dtype=float)
    x=(x-x.min())/max(x.max()-x.min(),1e-12)
    y=(y-y.min())/max(y.max()-y.min(),1e-12)
    rank["elbow"]=y[0]+(y[-1]-y[0])*x-y
    rank["selection_rank"]=rank.silhouette.rank(ascending=False)+rank.elbow.rank(ascending=False)
    k=int(rank.sort_values(["selection_rank","silhouette"],ascending=[True,False]).index[0])
    rank.to_csv(d/"rank_selection.csv")
    spec=legacy.spectra(obj,k)
    spec.to_csv(d/"program_gene_weights.csv")
    try:
        score=legacy.spectra(obj,k,"gene_spectra_score")
        score.to_csv(d/"program_gene_scores.csv")
    except (KeyError,FileNotFoundError):
        score=spec
    # Full-lineage projection in batches. TPM uses full original UMI denominator.
    usage=[];unclosed=[]
    panel_genes=Path(obj.paths["nmf_genes_list"]).read_text(encoding="utf-8").splitlines()
    for start in range(0,a.n_obs,2000):
        block=legacy.compute_tpm(a[start:start+2000].copy())
        keep=np.asarray(block[:,panel_genes].X.sum(axis=1)).ravel()>0
        if keep.any():
            u,v=legacy.project(obj,k,block[keep].copy())
            usage.append(u);unclosed.append(v)
    if not usage: raise ValueError("No cells with detectable discovery genes")
    pd.concat(usage).to_csv(d/"usage.csv.gz",compression="gzip",index_label="cell")
    pd.concat(unclosed).to_csv(d/"unclosed_usage.csv.gz",compression="gzip",index_label="cell")
    pd.concat(usage).join(a.obs[["patient"]]).groupby("patient").mean().to_csv(d/"patient_usage.csv")
    top={f"P{i}":r.sort_values(ascending=False).head(50).index.tolist() for i,r in score.iterrows()}
    pd.DataFrame(top).to_csv(d/"top50_genes.csv",index=False)
    expr=a.copy();sc.pp.normalize_total(expr,target_sum=1e4);sc.pp.log1p(expr)
    for program,markers in top.items():
        sc.tl.score_genes(expr,markers,score_name=program,random_state=args.seed)
    expr.obs[list(top)].to_csv(d/"independent_scores.csv.gz",compression="gzip",index_label="cell")
    expr.obs.groupby("patient",observed=True)[list(top)].mean().to_csv(d/"patient_independent_scores.csv")
    pd.DataFrame({"cell":a.obs_names,"projected":a.obs_names.isin(pd.concat(usage).index)}).to_csv(d/"projection_coverage.csv",index=False)
    (d/"selection.json").write_text(json.dumps({"k":k,"grid":ks,"seed":args.seed,"cap":args.cap,"repeats":args.repeats},indent=2))
if __name__=="__main__":main()
