"""Genome-wide patient-level trajectory contrasts on existing Grade-blind fits.
BEAM-like branch contrast, NOT Monocle2 BEAM or cell-level tradeSeq.
Three common time windows; patient is the independent replicate.
"""
import argparse,json,sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse,stats
from common import HERE,clinical,compare,bh,write
sys.path.insert(0,str(HERE.parent/"009_trajectory_robustness"))
from loso_paths import rooted_paths

def read(path,key):
    d=pd.read_csv(path,dtype={key:str}).set_index(key)
    if not d.index.is_unique:raise ValueError(f"Duplicate {key}: {path}")
    return d

def routes(fit,method,ids):
    if method=="M3":
        c,paths=rooted_paths(fit)
        pt=c.pseudotime.reindex(ids)
        # Distal exclusive paths only. Shared/internal region stays separate.
        path=pd.Series("shared_or_internal",index=ids)
        for leaf,members in paths.items():
            hit=ids.intersection(pd.Index(list(members)))
            if path.loc[hit].ne("shared_or_internal").any():raise ValueError("Overlapping distal paths")
            path.loc[hit]="leaf_"+str(leaf)
    else:
        pt=read(fit/"palantir_cells.csv","cell").pseudotime.reindex(ids)
        f=read(fit/"palantir_fates.csv","cell").reindex(ids)
        ok=f.notna().all(1)&f.ge(0).all(1)&f.sum(1).gt(0)
        f=f.div(f.sum(1),axis=0)
        path=pd.Series("unassigned",index=ids)
        if ok.any():
            q=f.loc[ok];chosen=q.max(1).ge(.7)
            path.loc[q.index[chosen]]="fate_"+q.idxmax(1).loc[chosen].astype(str)
    pt=pd.to_numeric(pt,errors="coerce").replace([np.inf,-np.inf],np.nan)
    path.loc[pt.isna()]="unassigned"
    return pd.DataFrame({"pt":pt,"route":path},index=ids)

def matrix(a,obs,keys):
    """Pseudobulk integer counts; CPM denominator uses ALL original genes."""
    if obs.empty:return None,None,None
    idx=a.obs_names.get_indexer(obs.index)
    if (idx<0).any():raise ValueError("Unknown cell")
    codes,groups=pd.MultiIndex.from_frame(obs[keys]).factorize(sort=True)
    design=sparse.csr_matrix((np.ones(len(codes),dtype=np.int64),(codes,np.arange(len(codes)))),shape=(len(groups),len(codes)))
    x=design@a.X[idx]
    x=x.toarray() if sparse.issparse(x) else np.asarray(x)
    lib=x.sum(1);cpm=np.divide(1e6*x,lib[:,None],out=np.zeros_like(x,dtype=float),where=lib[:,None]>0)
    info=pd.DataFrame(list(groups),columns=keys);info["n_cells"]=np.bincount(codes);info["library"]=lib
    return info,np.log2(1+cpm),cpm

def ttest(x):
    """One patient-level contrast per row. Constant zero is null; other
    zero-variance genes are left unevaluable rather than infinite certainty."""
    n=len(x);m=x.mean(0);sd=x.std(0,ddof=1)
    se=sd/np.sqrt(n);valid=se>1e-12
    t=np.divide(m,se,out=np.zeros_like(m),where=valid)
    p=np.where(valid,2*stats.t.sf(abs(t),n-1),np.where(abs(m)<1e-12,1.,np.nan))
    crit=stats.t.ppf(.975,n-1)
    sign=np.mean(np.sign(x)==np.sign(m),axis=0)
    return m,p,m-crit*se,m+crit*se,sign

def contrast_rows(x,genes,meta):
    effect,p,lo,hi,sign=ttest(x)
    return pd.DataFrame(dict(gene=genes,effect=effect,p=p,ci_low=lo,ci_high=hi,direction_consistency=sign,n_patients=len(x),**meta))

def phase_data(a,z,route,bounds,min_cells,genes_idx):
    """Three common absolute pseudotime windows within a fixed route/range."""
    lo,hi=bounds
    s=z[z.route.eq(route)&z.pt.between(lo,hi)].copy()
    if hi<=lo or s.empty:return {},None
    s["phase"]=np.minimum(2,np.floor(3*(s.pt-lo)/(hi-lo))).astype(int)
    info,y,_=matrix(a,s,["patient","phase"])
    good=info.n_cells.ge(min_cells)&info.library.gt(0)
    info=info.loc[good].reset_index(drop=True);y=y[good.to_numpy()][:,genes_idx]
    values={}
    for p,g in info.groupby("patient"):
        if len(g)==3 and g.n_cells.sum()>=30:
            values[p]=y[g.sort_values("phase").index.to_numpy()]
    return values,s

def phase_contrasts(arr):
    return {"mid-early":arr[:,1]-arr[:,0],"late-mid":arr[:,2]-arr[:,1],"late-early":arr[:,2]-arr[:,0]}

def grade_test(x,meta):
    g=meta.grade.reindex(x.index)
    return compare(x[g.eq(2)],x[g.isin([3,4])])

def grade_expression(arr,genes,patient_ids,meta,extra):
    g=meta.grade.reindex(patient_ids).to_numpy()
    l=arr[g==2];h=arr[np.isin(g,[3,4])]
    if min(len(l),len(h))<3:return None
    m=h.mean(0)-l.mean(0)
    with np.errstate(invalid="ignore",divide="ignore"):
        p=stats.ttest_ind(h,l,axis=0,equal_var=False).pvalue
    p=np.where((np.ptp(np.vstack([h,l]),axis=0)==0),1.,p)
    return pd.DataFrame(dict(gene=genes,grade_effect=m,grade_p=p,n_low=len(l),n_high=len(h),**extra))

def run(args):
    # Register legacy AnnData null decoder through the existing prepare module.
    sys.path.insert(0,str(HERE.parent/"010_grade_multilineage"))
    import prepare
    import anndata as ad
    meta=clinical(args.counts_root,args.scope)
    args.out.mkdir(parents=True,exist_ok=False)
    status=[];dynamic=[];preference=[];grade_rows=[];occup_rows=[]
    for lineage in args.lineages:
        source=args.counts_root/lineage/"counts.h5ad"
        if not source.exists():
            status.append(dict(lineage=lineage,status="counts_missing"));continue
        a=ad.read_h5ad(source)
        if not a.obs_names.is_unique or not a.var_names.is_unique:raise ValueError("Nonunique IDs")
        a=a[a.obs.patient.astype(str).isin(meta.index)].copy()
        if not a.n_obs:continue
        a.X=sparse.csr_matrix(a.X,dtype=np.float64)
        if not np.isfinite(a.X.data).all() or (a.X.data<0).any() or not np.allclose(a.X.data,np.round(a.X.data)):raise ValueError("Raw integer counts required")
        obs=pd.DataFrame({"patient":a.obs.patient.astype(str)},index=a.obs_names)
        total=obs.patient.value_counts();eligible=total[total>=30].index
        a=a[obs.patient.isin(eligible)].copy();obs=obs.loc[a.obs_names];total=obs.patient.value_counts()
        if len(total)<4:continue
        i,y,cpm=matrix(a,obs,["patient"])
        keep=np.flatnonzero((cpm>=1).sum(0)>=3)
        genes=a.var_names[keep].to_numpy()
        if not len(genes):continue
        gg=grade_expression(y[:,keep],genes,i.patient,meta,dict(lineage=lineage,method="whole_lineage",fit_id="none",route="all",window="all"))
        if gg is not None:grade_rows.append(gg)
        for mode in ["trajectory_raw","trajectory_adjusted"]:
            fit=HERE/"results"/args.tag/lineage/mode
            if not (fit/"status.json").exists():continue
            st=json.loads((fit/"status.json").read_text())
            if "marker panel" not in st.get("root_rule",""):
                status.append(dict(lineage=lineage,fit_id=mode,status="not_grade_blind"));continue
            all_ids=read(fit/"cells.csv","cell").index
            if not a.obs_names.isin(all_ids).all():raise ValueError("Fit/counts mismatch")
            for method,key in [("M3","monocle3"),("Palantir","palantir")]:
                if st.get(key)!="ok":continue
                zfull=routes(fit,method,all_ids)
                z=zfull.reindex(a.obs_names).join(obs)
                base=dict(lineage=lineage,method=method,fit_id=mode)
                # Include overall finite trajectory for within-route dynamics.
                names=sorted(set(zfull.route)-{"unassigned"})
                zall=z.copy();zall.loc[zall.pt.notna(),"route"]="all_finite"
                names2=names+["all_finite"]
                bounds={}
                for r in names2:
                    frame=zall if r=="all_finite" else z
                    ref=zfull.loc[zfull.pt.notna()] if r=="all_finite" else zfull[zfull.route.eq(r)]
                    if ref.empty:continue
                    limits=(ref.pt.min(),ref.pt.max());bounds[r]=limits
                    values,s=phase_data(a,frame,r,limits,args.min_cells,keep)
                    status.append(dict(**base,route=r,status="ok" if len(values)>=args.min_patients else "insufficient_patient_windows",n_patients=len(values),n_genes=len(genes),pt_min=limits[0],pt_max=limits[1]))
                    if s is None:continue
                    # Full-lineage denominator, explicit zero for absent windows.
                    occ=pd.crosstab(s.patient,s.phase).reindex(index=total.index,columns=[0,1,2],fill_value=0).div(total,axis=0)
                    occ=occ.fillna(0)
                    for p,row in occ.iterrows():
                        for phase in [0,1,2]:occup_rows.append(dict(**base,route=r,patient_id=p,phase=phase,occupancy=row[phase]))
                    pref={"mid-early":occ[1]-occ[0],"late-mid":occ[2]-occ[1],"late-early":occ[2]-occ[0]}
                    for name,v in pref.items():
                        preference.append(dict(**base,route=r,contrast=name,test_family="within_route",**grade_test(v,meta)))
                    if len(values)<args.min_patients:continue
                    pats=list(values);arr=np.stack(list(values.values()))
                    for name,x in phase_contrasts(arr).items():
                        dynamic.append(contrast_rows(x,genes,dict(**base,route=r,contrast=name,test_family="within_route")))
                    for phase in range(3):
                        gg=grade_expression(arr[:,phase],genes,pats,meta,dict(**base,route=r,window=str(phase)))
                        if gg is not None:grade_rows.append(gg)
                # Branch comparisons: only distinct exclusive terminal paths,
                # not trunk/all-finite. Match absolute pseudotime range first.
                leaves=[r for r in names if r.startswith(("leaf_","fate_")) and r in bounds]
                for r1,r2 in itertools.combinations(leaves,2):
                    lo=max(bounds[r1][0],bounds[r2][0]);hi=min(bounds[r1][1],bounds[r2][1])
                    key=r1+"__vs__"+r2
                    if hi<=lo:
                        status.append(dict(**base,route=key,status="no_common_time"));continue
                    v1,s1=phase_data(a,z,r1,(lo,hi),args.min_cells,keep)
                    v2,s2=phase_data(a,z,r2,(lo,hi),args.min_cells,keep)
                    pats=sorted(set(v1)&set(v2))
                    status.append(dict(**base,route=key,status="ok" if len(pats)>=args.min_patients else "insufficient_paired_patients",n_patients=len(pats),pt_min=lo,pt_max=hi))
                    # Grade preference of branch 2 vs branch 1 on the SAME time range.
                    for phase in range(3):
                        n1=s1[s1.phase.eq(phase)].patient.value_counts().reindex(total.index,fill_value=0) if s1 is not None else total*0
                        n2=s2[s2.phase.eq(phase)].patient.value_counts().reindex(total.index,fill_value=0) if s2 is not None else total*0
                        preference.append(dict(**base,route=key,contrast="phase"+str(phase),test_family="branch_level",**grade_test((n2-n1)/total,meta)))
                    if len(pats)<args.min_patients:continue
                    diff=np.stack([v2[p]-v1[p] for p in pats])
                    for phase in range(3):
                        dynamic.append(contrast_rows(diff[:,phase],genes,dict(**base,route=key,contrast="phase"+str(phase),test_family="branch_level")))
                    for name,x in phase_contrasts(diff).items():
                        dynamic.append(contrast_rows(x,genes,dict(**base,route=key,contrast=name,test_family="branch_shape")))
    write(pd.DataFrame(status),args.out,"dynamic_status.tsv")
    if occup_rows:write(pd.DataFrame(occup_rows),args.out,"dynamic_occupancy.tsv.gz")
    if preference:
        p=pd.DataFrame(preference);p["grade_q"]=p.groupby(["lineage","method","fit_id","test_family"]).p.transform(bh)
        p=p.rename(columns={"effect":"occupancy_grade_effect","p":"occupancy_grade_p","grade_q":"occupancy_grade_q"})
        write(p,args.out,"dynamic_grade_preference.tsv")
    if grade_rows:
        d=pd.concat(grade_rows,ignore_index=True)
        d["grade_q"]=d.groupby(["lineage","method","fit_id"]).grade_p.transform(bh)
        write(d,args.out,"dynamic_grade_expression.tsv.gz")
    if not dynamic:raise RuntimeError("No evaluable dynamic contrasts; inspect dynamic_status.tsv")
    d=pd.concat(dynamic,ignore_index=True)
    # All genes, paths and contrasts within each predeclared family corrected together.
    d["q"]=d.groupby(["lineage","method","fit_id","test_family"]).p.transform(bh)
    write(d,args.out,"dynamic_gene_tests.tsv.gz")
    (args.out/"dynamic_run.json").write_text(json.dumps(dict(scope=args.scope,tag=args.tag,min_cells=args.min_cells,min_patients=args.min_patients,contrast="G34-G2",expression="log2(1+CPM)",tests="patient-level t-tests; conditional on fitted reference; not BEAM",palantir_fate_threshold=.7),indent=2),encoding="utf-8")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts-root",type=Path,required=True);p.add_argument("--tag",required=True)
    p.add_argument("--scope",choices=["all","primary"],default="all");p.add_argument("--out",type=Path,required=True)
    p.add_argument("--lineages",nargs="+",default=["Tumor","Myeloid","Oligodendrocytes"])
    p.add_argument("--min-cells",type=int,default=5);p.add_argument("--min-patients",type=int,default=4)
    a=p.parse_args()
    if a.min_cells<5 or a.min_patients<4:p.error("min-cells >=5; min-patients >=4")
    run(a)
