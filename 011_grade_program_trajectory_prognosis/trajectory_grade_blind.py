"""Grade-blind trajectory prototype. Marker roots are coordinate anchors, not inferred ancestry. Not yet run on project data."""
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
import sys
HERE=Path(__file__).resolve().parent
CODE_ROOT=HERE.parent
sys.path.insert(0,str(CODE_ROOT/"010_grade_multilineage"))
from prepare import ROOT, OUT as COUNTS_OUT
OUT=HERE/"results"
PANELS={"Tumor":["PDGFRA","CSPG4","OLIG1","OLIG2","SOX10"],"Myeloid":["P2RY12","TMEM119","CX3CR1","SALL1"],"Oligodendrocytes":["MBP","PLP1","MOG","MAG","MOBP"]}

# Parse one lineage and choose raw or patient-adjusted trajectory representation.
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lineage",choices=PANELS,required=True)
    p.add_argument("--adjust",action="store_true")
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--counts-root",type=Path,default=COUNTS_OUT)
    p.add_argument("--tag",default="baseline")
    args=p.parse_args()
    d=OUT/args.tag/args.lineage/("trajectory_adjusted" if args.adjust else "trajectory_raw")
    d.mkdir(parents=True,exist_ok=False)
    # Load source counts and apply the prespecified minimum data requirement.
    a=ad.read_h5ad(args.counts_root/args.lineage/"counts.h5ad")
    # Grade and recurrence are deliberately excluded from the fitting metadata.
    a.obs=a.obs[["patient","umi","n_gene"]].copy()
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
    # Root based on predefined lineage identity markers, never Grade.
    panel=[g for g in PANELS[args.lineage] if g in a.var_names]
    if len(panel)<3:
        (d/"status.json").write_text(json.dumps({"status":"root_panel_insufficient","panel":panel}))
        return
    signal=a[:,panel].X
    b.obs["root_score"]=np.asarray(signal.mean(axis=1)).ravel()
    ranks=(b.obs.groupby(["leiden","patient"],observed=True).root_score.mean()
           .groupby(level=0,observed=True).agg(["mean","count"]).reset_index())
    ranks=ranks.rename(columns={"mean":"patient_equal_root_score","count":"patients"})
    ranks=ranks.sort_values(["patient_equal_root_score","patients"],ascending=False)
    eligible=ranks[ranks.patients>=3]
    if eligible.empty or not np.isfinite(eligible.patient_equal_root_score.iloc[0]) or eligible.patient_equal_root_score.iloc[0]<=0:
        ranks.to_csv(d/"root_ranks.csv",index=False)
        (d/"status.json").write_text(json.dumps({"status":"root_not_supported","panel":panel}))
        return
    chosen=eligible.iloc[0]
    idx=np.flatnonzero(b.obs.leiden.astype(str).eq(str(chosen.leiden)).to_numpy())
    pcs=b.obsm["X_pca"]
    scores=b.obs.root_score.to_numpy()[idx]
    cand=idx[scores>=np.quantile(scores,.75)]
    center=np.stack([pcs[idx[b.obs.patient.iloc[idx].eq(p).to_numpy()]].mean(0) for p in b.obs.patient.iloc[idx].unique()]).mean(0)
    root=str(b.obs_names[cand[np.argmin(((pcs[cand]-center)**2).sum(1))]])
    # Save the selected root and compact input files needed by Monocle3.
    ranks.to_csv(d/"root_ranks.csv",index=False)
    b.obs.to_csv(d/"cells.csv",index_label="cell")
    pd.DataFrame(b.obsm["X_umap"],index=b.obs_names,columns=["UMAP1","UMAP2"]).to_csv(d/"umap.csv")
    pd.Series(a.var_names).to_csv(d/"genes.tsv",index=False,header=False)
    pd.Series(b.var_names).to_csv(d/"hvg.tsv",index=False,header=False)
    status={"root":root,"root_rule":"predefined marker panel, patient-equal cluster mean; coordinate anchor","panel":panel,"seed":args.seed,"cells":b.n_obs}
    for suffix,arr in [("p",raw.indptr),("i",raw.indices),("x",raw.data)]:
        arr.astype("<i4").tofile(d/("counts."+suffix+".bin"))
    # Run the official Monocle3 entry point and remove its temporary binary count exchange files.
    try:
        subprocess.run([args.rscript,str(CODE_ROOT/"009_trajectory_robustness/monocle3.R"),str(d),root,str(args.adjust).upper(),str(args.seed)],check=True)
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
        res=palantir.core.run_palantir(ms,root,terminal_states=None,knn=30,num_waypoints=min(1200,sub.n_obs),n_jobs=4,use_early_cell_as_start=False,seed=args.seed)
        pd.DataFrame({"pseudotime":res.pseudotime,"entropy":res.entropy}).to_csv(d/"palantir_cells.csv",index_label="cell")
        res.branch_probs.to_csv(d/"palantir_fates.csv",index_label="cell")
        status["palantir"]="ok"
    except Exception:
        status["palantir"]="error"
        (d/"palantir_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    (d/"status.json").write_text(json.dumps(status,indent=2),encoding="utf-8")
if __name__=="__main__":main()
