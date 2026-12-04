"""Exploratory Grade-oriented trajectories per source lineage."""
import argparse
import json
import subprocess
from pathlib import Path
import traceback
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from prepare import ROOT, OUT, LINEAGES

# Parse one lineage and choose raw or patient-adjusted trajectory representation.
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lineage",choices=LINEAGES,required=True)
    p.add_argument("--adjust",action="store_true")
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--rscript",default="Rscript")
    args=p.parse_args()
    d=OUT/args.lineage/("trajectory_adjusted" if args.adjust else "trajectory_raw")
    d.mkdir(parents=True,exist_ok=False)
    # Load source counts and apply the prespecified minimum data requirement.
    a=ad.read_h5ad(OUT/args.lineage/"counts.h5ad")
    if a.n_obs<100 or a.obs.patient.nunique()<3:
        (d/"status.json").write_text(json.dumps({"status":"insufficient_cells_or_patients"}))
        return
    # Normalize, select patient-aware variable genes, and build the low-dimensional graph.
    raw=sparse.csr_matrix(a.X)
    sc.pp.normalize_total(a,target_sum=1e4);sc.pp.log1p(a)
    b=a.copy();sc.pp.filter_genes(b,min_cells=3)
    sc.pp.highly_variable_genes(b,n_top_genes=min(2000,b.n_vars),batch_key="patient",flavor="seurat")
    b=b[:,b.var.highly_variable].copy()
    sc.pp.pca(b,n_comps=min(30,b.n_vars-1,b.n_obs-1),random_state=args.seed)
    if args.adjust:
        sc.external.pp.harmony_integrate(b,"patient",random_state=args.seed)
        b.obsm["X_pca"]=b.obsm["X_pca_harmony"].copy()
    sc.pp.neighbors(b,n_neighbors=30,use_rep="X_pca",random_state=args.seed)
    sc.tl.leiden(b,random_state=args.seed,resolution=.7)
    sc.tl.umap(b,random_state=args.seed)
    # Grade is used only to orient the exploratory trajectory, not to learn features.
    b.obs["root_score"]=b.obs.grade.eq(2).astype(float)
    weights=1/b.obs.patient.map(b.obs.patient.value_counts()).astype(float)
    rankings=[]
    for cluster,sub in b.obs.groupby("leiden",observed=True):
        w=weights.loc[sub.index]
        rankings.append({"cluster":str(cluster),"cells":len(sub),
                         "patients":sub.patient.nunique(),
                         "g2_patients":sub.loc[sub.grade.eq(2),"patient"].nunique(),
                         "g2_weighted_fraction":np.average(sub.root_score,weights=w)})
    ranks=pd.DataFrame(rankings).sort_values(["g2_patients","g2_weighted_fraction","cells"],ascending=False)
    # At least two G2 patients if available; choose fraction then coverage.
    eligible=ranks[ranks.g2_patients>=2]
    if eligible.empty: eligible=ranks[ranks.g2_patients>=1]
    if eligible.empty: raise ValueError("No Grade 2 cells")
    chosen=eligible.sort_values(["g2_weighted_fraction","g2_patients","cells"],ascending=False).iloc[0]
    idx=np.flatnonzero(b.obs.leiden.astype(str).eq(chosen.cluster).to_numpy())
    pcs=b.obsm["X_pca"]
    cand=idx[b.obs.grade.iloc[idx].eq(2).to_numpy()]
    root=str(b.obs_names[cand[np.argmin(((pcs[cand]-pcs[idx].mean(0))**2).sum(1))]])
    # Save the selected root and compact input files needed by Monocle3.
    ranks.to_csv(d/"root_ranks.csv",index=False)
    b.obs.to_csv(d/"cells.csv",index_label="cell")
    pd.DataFrame(b.obsm["X_umap"],index=b.obs_names,columns=["UMAP1","UMAP2"]).to_csv(d/"umap.csv")
    pd.Series(a.var_names).to_csv(d/"genes.tsv",index=False,header=False)
    pd.Series(b.var_names).to_csv(d/"hvg.tsv",index=False,header=False)
    status={"root":root,"root_rule":"Grade2 enriched cluster; descriptive","cells":b.n_obs}
    for suffix,arr in [("p",raw.indptr),("i",raw.indices),("x",raw.data)]:
        arr.astype("<i4").tofile(d/("counts."+suffix+".bin"))
    # Run the official Monocle3 entry point and remove its temporary binary count exchange files.
    try:
        subprocess.run([args.rscript,str(ROOT/"009_trajectory_robustness/monocle3.R"),str(d),root,str(args.adjust).upper(),str(args.seed)],check=True)
        status["monocle3"]="ok"
    except Exception:
        status["monocle3"]="error"
        (d/"monocle3_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    finally:
        for suffix in ["p","i","x"]:(d/("counts."+suffix+".bin")).unlink(missing_ok=True)
    # Run Palantir on the connected root component and preserve fate probabilities.
    try:
        import palantir
        n,labels=connected_components(b.obsp["connectivities"],directed=False)
        component=labels[b.obs_names.get_loc(root)]
        sub=b[labels==component].copy()
        status["palantir_root_component_cells"]=sub.n_obs
        if sub.n_obs<100: raise ValueError("Root component too small")
        palantir.utils.run_diffusion_maps(sub,n_components=10,knn=30,seed=args.seed)
        ms=palantir.utils.determine_multiscale_space(sub)
        if ms is None: ms=sub.obsm["DM_EigenVectors_multiscaled"]
        ms=pd.DataFrame(np.asarray(ms),index=sub.obs_names)
        res=palantir.core.run_palantir(ms,root,terminal_states=None,knn=30,num_waypoints=min(1200,sub.n_obs),n_jobs=4,use_early_cell_as_start=True,seed=args.seed)
        pd.DataFrame({"pseudotime":res.pseudotime,"entropy":res.entropy}).to_csv(d/"palantir_cells.csv",index_label="cell")
        res.branch_probs.to_csv(d/"palantir_fates.csv",index_label="cell")
        status["palantir"]="ok"
    except Exception:
        status["palantir"]="error"
        (d/"palantir_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    (d/"status.json").write_text(json.dumps(status,indent=2),encoding="utf-8")
if __name__=="__main__":main()
