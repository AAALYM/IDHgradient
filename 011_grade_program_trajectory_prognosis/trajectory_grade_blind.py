"""Grade-blind trajectories with marker-panel roots as coordinate anchors.

Numeric preprocessing, graph and Palantir settings are reused from
010_grade_multilineage/trajectory.py; the root panel and Grade-blind rule are
specified in 011 METHODS.md section 3. The root is not inferred ancestry.
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
import traceback
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.sparse.csgraph import connected_components
import sys
from runtime_paths import PROJECT_ROOT, R_TEMP_ROOT, RSCRIPT, build_r_environment

os.environ["IDHGRADIENT_DATA_ROOT"] = str(PROJECT_ROOT)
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
    p.add_argument("--rscript",default=str(RSCRIPT))
    p.add_argument("--counts-root",type=Path,default=COUNTS_OUT)
    p.add_argument("--tag",default="baseline")
    args=p.parse_args()
    d=OUT/args.tag/args.lineage/("trajectory_adjusted" if args.adjust else "trajectory_raw")
    d.mkdir(parents=True,exist_ok=False)
    # Load source counts and apply the 010 trajectory feasibility guard.
    a=ad.read_h5ad(args.counts_root/args.lineage/"counts.h5ad")
    # Grade and recurrence are deliberately excluded from the fitting metadata.
    a.obs=a.obs[["patient","umi","n_gene"]].copy()
    if a.n_obs<100 or a.obs.patient.nunique()<3:
        (d/"status.json").write_text(json.dumps({"status":"insufficient_cells_or_patients"}))
        return
    # Reuse 010 trajectory.py settings: library size 1e4, min_cells 3,
    # patient-aware 2000 HVGs, up to 30 PCs, 30 neighbors and Leiden 0.7.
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
    if len(panel)!=len(PANELS[args.lineage]):
        (d/"status.json").write_text(json.dumps({"status":"root_panel_insufficient","panel":panel}))
        return
    signal=a[:,panel].X
    b.obs["root_score"]=np.asarray(signal.mean(axis=1)).ravel()
    ranks=(b.obs.groupby(["leiden","patient"],observed=True).root_score.mean()
           .groupby(level=0,observed=True).agg(["mean","count"]).reset_index())
    ranks=ranks.rename(columns={"mean":"patient_equal_root_score","count":"patients"})
    ranks=ranks.sort_values(["patient_equal_root_score","patients"],ascending=False)
    # Do not impose a new patient-count cutoff: retain and report the observed
    # support, then refuse a direction only when the panel score is unsupported.
    eligible=ranks
    if eligible.empty or not np.isfinite(eligible.patient_equal_root_score.iloc[0]) or eligible.patient_equal_root_score.iloc[0]<=0:
        ranks.to_csv(d/"root_ranks.csv",index=False)
        (d/"status.json").write_text(json.dumps({"status":"root_not_supported","panel":panel}))
        return
    chosen=eligible.iloc[0]
    idx=np.flatnonzero(b.obs.leiden.astype(str).eq(str(chosen.leiden)).to_numpy())
    pcs=b.obsm["X_pca"]
    center=np.stack([pcs[idx[b.obs.patient.iloc[idx].eq(p).to_numpy()]].mean(0) for p in b.obs.patient.iloc[idx].unique()]).mean(0)
    root=str(b.obs_names[idx[np.argmin(((pcs[idx]-center)**2).sum(1))]])
    # Save the selected root and compact input files needed by Monocle3.
    ranks.to_csv(d/"root_ranks.csv",index=False)
    b.obs.to_csv(d/"cells.csv",index_label="cell")
    pd.DataFrame(b.obsm["X_umap"],index=b.obs_names,columns=["UMAP1","UMAP2"]).to_csv(d/"umap.csv")
    pd.Series(a.var_names).to_csv(d/"genes.tsv",index=False,header=False)
    pd.Series(b.var_names).to_csv(d/"hvg.tsv",index=False,header=False)
    status={"root":root,"root_rule":"predefined marker panel, patient-equal cluster mean; coordinate anchor","root_support_patients":int(chosen.patients),"panel":panel,"seed":args.seed,"cells":b.n_obs}
    # Run Monocle3 in the existing R environment's writable exchange directory.
    r_environment=build_r_environment()
    exchange_root=R_TEMP_ROOT/"011_monocle_exchange"
    exchange_root.mkdir(parents=True,exist_ok=True)
    r_job=Path(tempfile.mkdtemp(prefix=f"{args.tag}_{args.lineage}_",dir=exchange_root))
    for name in ["cells.csv","genes.tsv","hvg.tsv"]:
        shutil.copy2(d/name,r_job/name)
    try:
        for suffix,arr in [("p",raw.indptr),("i",raw.indices),("x",raw.data)]:
            arr.astype("<i4").tofile(r_job/("counts."+suffix+".bin"))
        command=[args.rscript,str(CODE_ROOT/"009_trajectory_robustness/monocle3.R"),str(r_job),root,str(args.adjust).upper(),str(args.seed)]
        completed=subprocess.run(command,check=True,capture_output=True,text=True,env=r_environment)
        status["monocle3"]="ok"
        status["monocle3_exit_status"]=0
        # Copy only completed Monocle3 outputs back into the analysis directory.
        for output in r_job.iterdir():
            if output.is_file() and (output.name.startswith("monocle3_") or output.name=="R_sessionInfo.txt"):
                shutil.copy2(output,d/output.name)
        (d/"monocle3_console.log").write_text(completed.stdout+completed.stderr,encoding="utf-8")
    except subprocess.CalledProcessError as error:
        status["monocle3"]="error"
        status["monocle3_exit_status"]=error.returncode
        detail=f"command={command}\nexit_status={error.returncode}\nstdout:\n{error.stdout}\nstderr:\n{error.stderr}"
        (d/"monocle3_error.txt").write_text(detail,encoding="utf-8")
        (d/"monocle3_console.log").write_text((error.stdout or "")+(error.stderr or ""),encoding="utf-8")
    except Exception:
        status["monocle3"]="error"
        (d/"monocle3_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    finally:
        shutil.rmtree(r_job,ignore_errors=True)
    # Run Palantir on the connected root component and preserve fate probabilities.
    try:
        import palantir
        n,labels=connected_components(b.obsp["connectivities"],directed=False)
        component=labels[b.obs_names.get_loc(root)]
        sub=b[labels==component].copy()
        status["palantir_root_component_cells"]=sub.n_obs
        # The 010 trajectory feasibility guard uses 100 cells for a component.
        if sub.n_obs<100: raise ValueError("Root component too small under 010 trajectory guard")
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
