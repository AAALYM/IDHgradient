"""Extract patient features, full-denominator regions and program-region associations."""
import argparse,json,sys
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse,stats
from common import *
sys.path.insert(0,str(HERE.parent/"009_trajectory_robustness"))
from loso_paths import rooted_paths

def bins(pt,n=10):
    good=np.isfinite(pt); b=pd.Series(-1,index=pt.index,dtype=int)
    if good.any():
        a=pt[good]; lo,hi=a.min(),a.max()
        b.loc[good]=np.minimum(n-1,np.floor((a-lo)/max(hi-lo,1e-12)*n)).astype(int)
    return b

def memberships(fit,ids,method,n_bins=10):
    if method=="M3":
        c,paths=rooted_paths(fit)
        pt=c.pseudotime.reindex(ids); b=bins(pt,n_bins)
        route=pd.Series("shared_or_internal",index=ids)
        for leaf,members in paths.items():
            hit=ids.intersection(pd.Index(list(members)))
            if route.loc[hit].ne("shared_or_internal").any():raise ValueError("Overlapping exclusive routes")
            route.loc[hit]="leaf_"+str(leaf)
        route=route+"__bin"+b.astype(str)
        route.loc[b.lt(0)]="unassigned"
        w=pd.get_dummies(route,dtype=float)
    else:
        pt=read_index(fit/"palantir_cells.csv","cell").pseudotime.reindex(ids)
        b=bins(pt,n_bins)
        f=read_index(fit/"palantir_fates.csv","cell").reindex(ids)
        ok=b.ge(0)&f.notna().all(axis=1)&f.ge(0).all(axis=1)&f.sum(axis=1).gt(0)
        f=f.div(f.sum(axis=1),axis=0).where(ok,0)
        w=pd.DataFrame({str(k)+"__bin"+str(j):f[k]*b.eq(j) for k in f for j in range(n_bins)},index=ids)
        w["unassigned"]=(~ok).astype(float)
    if "unassigned" not in w:w["unassigned"]=0.
    if not np.allclose(w.sum(axis=1),1):raise ValueError("Membership does not close")
    return w.loc[:,w.sum(axis=0).gt(0)|w.columns.isin(["unassigned"])]

def run(root,tag,out,scope,min_cells):
    meta=clinical(root,scope)
    statuses=[]; features=[]; associations=[]; occup=[]; regional=[]; contrasts=[]; catalog=[]; cross=[]; comps=[]
    for lineage in LINEAGES:
        d=root/lineage
        if not (d/"counts.h5ad").exists():
            statuses.append(dict(lineage=lineage,method="counts",status="missing"));continue
        a=ad.read_h5ad(d/"counts.h5ad")
        if not a.obs_names.is_unique:raise ValueError("Duplicate cell IDs")
        patient=a.obs.patient.astype(str); keep=patient.isin(meta.index)
        a=a[keep].copy(); patient=patient.loc[a.obs_names]
        if not len(patient):continue
        counts=patient.value_counts(); elig=counts[counts>=min_cells].index
        for p,n in counts.items():comps.append(dict(patient_id=p,lineage=lineage,n_cells=n))
        codes,patients=pd.factorize(patient,sort=True)
        design=sparse.csr_matrix((np.ones(len(codes),dtype=np.int64),(codes,np.arange(len(codes)))),shape=(len(patients),len(codes)))
        pb=design@a.X
        pb=pb.toarray() if sparse.issparse(pb) else np.asarray(pb)
        if not np.allclose(pb,np.round(pb)) or (pb<0).any():raise ValueError("Expected raw counts")
        write(pd.DataFrame(pb.astype(np.int64),index=patients,columns=a.var_names).loc[elig].rename_axis("patient_id"),out/"pseudobulk",lineage+".tsv.gz",True)
        ufile=d/"cnmf"/"usage.csv.gz"
        if not ufile.exists():
            statuses.append(dict(lineage=lineage,method="cNMF",status="missing"));continue
        u=read_index(ufile,"cell").reindex(a.obs_names)
        u=u[[k for k in u if k.startswith("P") and k[1:].isdigit()]]
        if u.empty:raise ValueError("No cNMF P-number columns")
        sfile=d/"cnmf"/"independent_scores.csv.gz"
        s=read_index(sfile,"cell").reindex(a.obs_names) if sfile.exists() else pd.DataFrame(index=a.obs_names)
        pm=u.groupby(patient).mean().reindex(elig)
        valid=u.notna().all(axis=1)
        cov=valid.groupby(patient).mean()
        topfile=d/"cnmf"/"top50_genes.csv"
        top=pd.read_csv(topfile) if topfile.exists() else pd.DataFrame()
        for k in u:
            catalog.append(dict(lineage=lineage,program_id=k,top_genes=";".join(top[k].dropna().astype(str)) if k in top else "",identity_activity="review_required",fit_version=str(d/"cnmf")))
            for p in elig:
                # Full pooled 90th percentile is descriptive, not a cross-fit predictor.
                th=u[k].quantile(.9)
                v=u.loc[patient.eq(p),k].dropna()
                features.append(dict(patient_id=p,lineage=lineage,program_id=k,mean_usage=pm.loc[p,k],independent_score=s.loc[patient.eq(p),k].mean() if k in s else np.nan,high_fraction=v.ge(th).mean() if len(v) else np.nan,n_cells=counts[p],coverage=cov[p],threshold_scope="pooled_descriptive"))
        associations.append(grade_table(pm,meta).rename(columns={"feature":"program_id"}).assign(lineage=lineage))
        if len(elig)<3:continue
        for mode in ["trajectory_raw","trajectory_adjusted"]:
            fit=HERE/"results"/tag/lineage/mode
            if not (fit/"status.json").exists():
                statuses.append(dict(lineage=lineage,method=mode,status="missing"));continue
            st=json.loads((fit/"status.json").read_text())
            if "marker panel" not in st.get("root_rule",""):
                statuses.append(dict(lineage=lineage,method=mode,status="root_not_grade_blind_or_unavailable"));continue
            both={}
            for method,key in [("M3","monocle3"),("Palantir","palantir")]:
                if st.get(key)!="ok":
                    statuses.append(dict(lineage=lineage,method=method,adjustment=mode,status=st.get(key,"not_evaluable")));continue
                # Regions must use the entire Grade-blind fitted cohort, even when
                # summarizing a primary-only subset, so reference bins are identical.
                all_ids=read_index(fit/"cells.csv","cell").index
                try:w_all=memberships(fit,all_ids,method)
                except (ValueError,KeyError,OSError) as e:
                    statuses.append(dict(lineage=lineage,method=method,adjustment=mode,status="not_evaluable",reason=str(e)));continue
                if not a.obs_names.isin(w_all.index).all():raise ValueError("Fit/counts cell IDs mismatch")
                w=w_all.reindex(a.obs_names);both[method]=w.drop(columns="unassigned")
                occ=w.groupby(patient).mean().reindex(elig)
                coverage=1-occ.unassigned
                statuses.append(dict(lineage=lineage,method=method,adjustment=mode,status="ok",root_rule=st["root_rule"],root_cell=st.get("root"),root_panel=";".join(st.get("panel",[])),coverage=coverage.mean()))
                for p,row in occ.iterrows():
                    for r,v in row.items():occup.append(dict(patient_id=p,lineage=lineage,method=method,fit_id=mode,region_id=r,occupancy=v,n_cells=counts[p],coverage=coverage[p]))
                contrasts.append(grade_table(occ,meta).rename(columns={"feature":"region_id"}).assign(lineage=lineage,method=method,fit_id=mode))
                for r in w.columns:
                    if r=="unassigned":continue
                    wt=w[r].where(valid,0)
                    n=wt.groupby(patient).sum()
                    # Weighted region means; soft Palantir mass is an effective count.
                    means=u.mul(wt,axis=0).groupby(patient).sum(min_count=1).div(n.replace(0,np.nan),axis=0).reindex(elig)
                    means=means.where(n.reindex(elig).ge(5),np.nan,axis=0)
                    delta=means-pm
                    for k in u:
                        v=delta[k].dropna()
                        pv=stats.wilcoxon(v).pvalue if len(v)>=3 and v.abs().sum()>0 else np.nan
                        regional.append(dict(lineage=lineage,method=method,fit_id=mode,region_id=r,program_id=k,effect=v.mean(),p=pv,n_patients=len(v)))
                        for p in means.index:
                            if pd.notna(means.loc[p,k]):
                                cross.append(dict(patient_id=p,lineage=lineage,method=method,fit_id=mode,region_id=r,program_id=k,mean_usage=means.loc[p,k],effective_cells=n[p],occupancy=occ.loc[p,r]))
            if len(both)==2:
                # Per-patient soft intersection, then equal-patient average.
                x,y=both["M3"],both["Palantir"]
                p_ix=[patient.index[patient.eq(p)] for p in elig]
                inter=np.mean([x.loc[i].to_numpy().T@y.loc[i].to_numpy()/len(i) for i in p_ix],axis=0)
                xx=x.groupby(patient).mean().loc[elig].mean().to_numpy()[:,None]
                yy=y.groupby(patient).mean().loc[elig].mean().to_numpy()[None,:]
                j=inter/np.maximum(xx+yy-inter,1e-12)
                write(pd.DataFrame(j,index=x.columns,columns=y.columns).rename_axis("M3_region"),out/"cross_algorithm",lineage+"_"+mode+".tsv",True)
    for name,rows in [("patient_program_features.tsv",features),("program_catalog.tsv",catalog),("trajectory_fit_status.tsv",statuses),("patient_trajectory_occupancy.tsv",occup),("patient_region_program.tsv",cross),("lineage_patient_counts.tsv",comps)]:
        if rows:write(pd.DataFrame(rows),out,name)
    if associations:write(pd.concat(associations,ignore_index=True),out,"program_grade.tsv")
    if contrasts:write(pd.concat(contrasts,ignore_index=True),out,"trajectory_grade.tsv")
    if regional:
        q=pd.DataFrame(regional);q["q"]=q.groupby(["lineage","method","fit_id"]).p.transform(bh);write(q,out,"program_region_enrichment.tsv")
    write(meta.rename_axis("patient_id"),out,"clinical.tsv",True)
    if not features:raise RuntimeError("No patient program features")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--counts-root",type=Path,required=True);p.add_argument("--tag",default="baseline");p.add_argument("--out",type=Path,required=True);p.add_argument("--scope",choices=["all","primary"],default="all");p.add_argument("--min-cells",type=int,default=30);a=p.parse_args()
    run(a.counts_root,a.tag,a.out,a.scope,a.min_cells)
