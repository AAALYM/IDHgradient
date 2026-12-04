"""Build independent, pooled, and leave-one-patient-out trajectory inputs."""
import argparse
import itertools
import json
import re
import subprocess
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, io
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = ROOT / "002_single_cell/tumor_processed.h5ad"
PROGENITOR = ["PDGFRA", "PTPRZ1", "BCAN", "SOX6"]
MATURE = ["MBP", "PLP1", "MOG", "MAG"]
PANELS = {"OPC": ["DLL3", "OLIG1", "OLIG2"], "AC": ["APOE", "CLU", "CRYAB"],
          "MES": ["VIM", "S100A10", "IGFBP2", "CD74"],
          "NPC": ["RND3", "CCND2", "STMN2"],
          "cycle": ["TYMS", "PCNA", "TOP2A", "UBE2C"],
          "IFN": ["B2M", "HLA-B", "HLA-C"],
          "candidate": ["CCS", "GRM5", "NLGN1"]}
EXCLUDE = set(PROGENITOR + MATURE + sum(PANELS.values(), []))
def safe(s):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", s) or s in (".", ".."):
        raise ValueError("Unsafe name: " + s)
    return s
def save_status(path, **kwargs):
    path.write_text(json.dumps(kwargs, indent=2, ensure_ascii=False), encoding="utf-8")
def load():
    a = ad.read_h5ad(SOURCE)
    assert a.obs_names.is_unique and a.var_names.is_unique
    assert {"patient", "orig.ident", "Grade", "malignancy_002"} <= set(a.obs)
    x = sparse.csr_matrix(a.layers["counts"])
    assert np.isfinite(x.data).all() and (x.data >= 0).all()
    assert np.allclose(x.data, np.round(x.data), rtol=0, atol=1e-6)
    assert not a.obs.patient.isna().any()
    a = ad.AnnData(x, obs=a.obs[["patient","orig.ident","Grade","malignancy_002"]].copy(),
                   var=pd.DataFrame(index=a.var_names))
    a.obs["umi"] = np.asarray(x.sum(1)).ravel()
    a.obs["n_gene"] = np.asarray((x > 0).sum(1)).ravel()
    assert (a.obs.umi > 0).all()
    return a
def audit(a, out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for keys in [["patient"], ["patient","malignancy_002"], ["patient","Grade"]]:
        for label, d in a.obs.groupby(keys, observed=True):
            row = dict(zip(keys, label if isinstance(label, tuple) else (label,)))
            row.update(group="+".join(keys), n=len(d), n_gene_median=d.n_gene.median())
            row.update({f"umi_q{int(q*100)}": d.umi.quantile(q) for q in [.05,.1,.25,.5,.75,.9,.95]})
            rows.append(row)
    pd.DataFrame(rows).to_csv(out/"audit.csv", index=False)
def panel_mean(a, genes):
    present = sorted(set(genes) & set(a.var_names))
    if len(present) < 2:
        raise ValueError("Insufficient marker coverage: "+str(genes))
    return np.asarray(a[:, present].X.mean(axis=1)).ravel()
def thin(a, depth, rng):
    x = a.X.tocsr(copy=True)
    for i in range(x.shape[0]):
        sl = slice(x.indptr[i], x.indptr[i+1])
        x.data[sl] = rng.multivariate_hypergeometric(x.data[sl].astype(np.int64), depth)
    x.eliminate_zeros()
    a.X = x
    a.obs["umi"] = np.asarray(x.sum(1)).ravel()
    a.obs["n_gene"] = np.asarray((x > 0).sum(1)).ravel()
def fit(a, args, dest):
    dest.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(args.seed)
    a.obs["original_umi"] = a.obs.umi
    before = a.obs.groupby("patient", observed=True).size().rename("before")
    if args.cnv_only:
        a = a[a.obs.malignancy_002.eq("malignant_CNV_supported")].copy()
    if args.depth:
        a = a[a.obs.umi.ge(args.depth)].copy()
    if args.cap:
        ids = []
        for _, d in a.obs.groupby("patient", observed=True):
            ids.extend(rng.choice(d.index.to_numpy(), min(len(d), args.cap), replace=False))
        a = a[ids].copy()
    after = a.obs.groupby("patient", observed=True).size().rename("retained")
    pd.concat([before, after], axis=1).fillna(0).to_csv(dest/"retention.csv")
    if a.n_obs < 100:
        save_status(dest/"status.json", status="not_evaluable", cells=a.n_obs)
        return
    if args.depth and not args.no_thin:
        thin(a, args.depth, rng)
    for col in ["patient","orig.ident","Grade","malignancy_002"]:
        a.obs[col] = a.obs[col].astype(str).astype("category")
    counts = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.obs["root_score"] = panel_mean(a, PROGENITOR)-panel_mean(a, MATURE)
    for name, genes in PANELS.items():
        if name != "candidate":
            a.obs["held_"+name] = panel_mean(a, genes)
    for gene in PANELS["candidate"]:
        if gene in a.var_names:
            a.obs["held_"+gene] = np.asarray(a[:,gene].X.toarray()).ravel()
    candidates = a[:, ~a.var_names.isin(EXCLUDE)].copy()
    sc.pp.filter_genes(candidates, min_cells=3)
    if args.hvg == "frozen":
        genes = pd.read_csv(ROOT/"003_trajectory/hvg.tsv", header=None)[0]
        genes = candidates.var_names[candidates.var_names.isin(genes)]
    else:
        batch = "patient" if a.obs.patient.nunique() > 1 else None
        sc.pp.highly_variable_genes(candidates, n_top_genes=min(2000,candidates.n_vars),
                                    batch_key=batch, flavor="seurat")
        genes = candidates.var_names[candidates.var.highly_variable]
    if len(genes) < 50:
        raise ValueError("Too few ordering genes")
    b = candidates[:, genes].copy()
    n_pc = min(30,b.n_obs-1,b.n_vars-1)
    sc.pp.pca(b, n_comps=n_pc, random_state=args.seed)
    if args.adjust and b.obs.patient.nunique() > 1:
        sc.external.pp.harmony_integrate(b, "patient", random_state=args.seed)
        b.obsm["X_pca"] = b.obsm["X_pca_harmony"].copy()
    sc.pp.neighbors(b, n_neighbors=30, use_rep="X_pca", random_state=args.seed)
    sc.tl.leiden(b, resolution=args.resolution, random_state=args.seed)
    sc.tl.umap(b, random_state=args.seed)
    ncomp, labels = connected_components(b.obsp["connectivities"], directed=False)
    b.obs["component"] = labels
    sc.tl.paga(b, groups="leiden")
    by = b.obs.groupby(["leiden","patient"], observed=True).root_score.mean()
    ranks = by.groupby(level=0).agg(["mean","count"])
    # Require multi-patient support in pooled analysis, unless no such cluster.
    minimum = min(3,b.obs.patient.nunique())
    eligible = ranks[ranks["count"] >= minimum]
    if eligible.empty:
        raise ValueError("No root cluster with required patient coverage")
    root_group = str(eligible["mean"].idxmax())
    idx = np.flatnonzero(b.obs.leiden.astype(str).eq(root_group).to_numpy())
    top = idx[b.obs.root_score.iloc[idx].to_numpy() >= b.obs.root_score.iloc[idx].quantile(.75)]
    pcs = b.obsm["X_pca"]
    center = pcs[idx].mean(axis=0)
    root = str(b.obs_names[top[np.argmin(((pcs[top]-center)**2).sum(1))]])
    ranks.to_csv(dest/"root_ranks.csv")
    save_status(dest/"root.json", cell=root, cluster=root_group, components=int(ncomp),
                score=float(b.obs.at[root,"root_score"]), patient=str(b.obs.at[root,"patient"]))
    b.obs.to_csv(dest/"cells.csv", index_label="cell")
    pd.DataFrame(b.obsm["X_umap"], index=b.obs_names, columns=["UMAP1","UMAP2"]).to_csv(dest/"umap.csv")
    b.raw = b.copy()
    if ncomp == 1:
        sc.tl.diffmap(b, n_comps=10, random_state=args.seed)
    b.write_h5ad(dest/"capital_input.h5ad")
    pd.Series(genes).to_csv(dest/"hvg.tsv",index=False,header=False)
    status = {"status":"fit_complete", "n":b.n_obs, "components":int(ncomp)}
    if not args.skip_palantir:
        try:
            if ncomp != 1:
                raise ValueError("Disconnected graph; not forcing Palantir")
            import palantir
            palantir.utils.run_diffusion_maps(b,n_components=10,knn=30,seed=args.seed)
            ms = palantir.utils.determine_multiscale_space(b)
            if ms is None:
                ms = b.obsm["DM_EigenVectors_multiscaled"]
            ms = pd.DataFrame(np.asarray(ms), index=b.obs_names)
            result = palantir.core.run_palantir(ms,root,terminal_states=None,knn=30,
                num_waypoints=min(1200,b.n_obs),n_jobs=4,use_early_cell_as_start=True,seed=args.seed)
            pd.DataFrame({"pseudotime":result.pseudotime,"entropy":result.entropy}).to_csv(dest/"palantir_cells.csv",index_label="cell")
            result.branch_probs.to_csv(dest/"palantir_fates.csv",index_label="cell")
            terminals = list(map(str,result.branch_probs.columns))
            save_status(dest/"palantir_terminals.json",terminals=terminals,root_terminal=root in terminals)
            status["palantir"]="ok"
        except Exception as e:
            status["palantir"]=str(e)
            (dest/"palantir_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    if not args.skip_r:
        try:
            io.mmwrite(dest/"counts.mtx",counts.T)
            pd.Series(a.var_names).to_csv(dest/"genes.tsv",index=False,header=False)
            subprocess.run(["Rscript",str(HERE/"monocle3.R"),str(dest),root,
                            str(args.adjust).upper(),str(args.seed)],check=True)
            status["monocle3"]="ok"
        except Exception as e:
            status["monocle3"]=str(e)
            (dest/"monocle3_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
        finally:
            (dest/"counts.mtx").unlink(missing_ok=True)
    save_status(dest/"status.json",**status)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=["audit","fit","capital"],required=True)
    p.add_argument("--scope",choices=["pooled","individual","loso"],default="individual")
    p.add_argument("--tag",default="baseline")
    p.add_argument("--patients",nargs="+")
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--cap",type=int,default=0)
    p.add_argument("--depth",type=int,default=0)
    p.add_argument("--no-thin",action="store_true")
    p.add_argument("--adjust",action="store_true")
    p.add_argument("--cnv-only",action="store_true")
    p.add_argument("--hvg",choices=["local","frozen"],default="local")
    p.add_argument("--resolution",type=float,default=0.7)
    p.add_argument("--skip-r",action="store_true")
    p.add_argument("--skip-palantir",action="store_true")
    p.add_argument("--pairs",nargs=2)
    p.add_argument("--all-pairs",action="store_true")
    p.add_argument("--dtw",action="store_true")
    p.add_argument("--tree",choices=["native","m3"],default="native")
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    out=HERE/"results"/safe(args.tag)
    if args.stage=="capital":
        from capital_align import run_pairs
        run_pairs(out,args)
        return
    a=load()
    if args.stage=="audit":
        audit(a,out)
        return
    patients=sorted(map(str,a.obs.patient.unique()))
    selected=args.patients or patients
    if not set(selected)<=set(patients):
        raise ValueError("Unknown patient")
    if args.adjust and args.scope=="individual":
        raise ValueError("Patient adjustment not meaningful within patient")
    jobs=[("pooled",a)] if args.scope=="pooled" else (
        [(safe(x),a[a.obs.patient.astype(str).eq(x)]) for x in selected] if args.scope=="individual"
        else [("loso_"+safe(x),a[~a.obs.patient.astype(str).eq(x)]) for x in selected])
    for name,d in jobs:
        dest=out/args.scope/name
        if dest.exists():
            if args.resume and (dest/"status.json").exists():
                prior = json.loads((dest/"parameters.json").read_text())
                keys = ["scope","seed","cap","depth","no_thin","adjust","cnv_only","hvg","resolution","skip_r","skip_palantir"]
                if any(prior.get(k) != vars(args)[k] for k in keys):
                    raise ValueError("Existing run has different parameters: "+str(dest))
                if json.loads((dest/"status.json").read_text()).get("status") == "fit_complete":
                    continue
            raise FileExistsError(str(dest))
        try:
            fit(d.copy(),args,dest)
        except Exception:
            dest.mkdir(parents=True,exist_ok=True)
            save_status(dest/"status.json",status="error",traceback=traceback.format_exc())
        save_status(dest/"parameters.json",**vars(args))
if __name__=="__main__":
    main()
