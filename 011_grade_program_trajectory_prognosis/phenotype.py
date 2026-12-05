"""Patient-held-out weight fitting on shared cNMF/trajectory references.
This is explicitly transductive, not an independently held-out graph projection.
"""
import argparse,json
from common import *

def fit_hps(x,g,held,min_n=3):
    tr=x.drop(index=held,errors="ignore"); g=g.reindex(tr.index)
    lo=tr[g.eq(2)];hi=tr[g.isin([3,4])]
    cols=[]; directions=[]; mus=[]; sigmas=[]; effects=[]
    for k in tr:
        l=lo[k].dropna();h=hi[k].dropna();sd=tr[k].std()
        if min(len(l),len(h))<min_n or not np.isfinite(sd) or sd<=0:continue
        d=(h.mean()-l.mean())/sd
        if abs(d)<.5:continue
        # Leave-one-training-patient sign consistency.
        signs=[]
        for p in tr[k].dropna().index:
            ll=l.drop(index=p,errors="ignore");hh=h.drop(index=p,errors="ignore")
            if len(ll) and len(hh):signs.append(np.sign(hh.mean()-ll.mean())==np.sign(d))
        if not signs or np.mean(signs)<.8:continue
        cols.append(k);directions.append(np.sign(d));mus.append(tr[k].mean());sigmas.append(sd);effects.append(d)
    model=dict(programs=cols,direction=directions,mean=mus,sd=sigmas,effect=effects)
    if not cols or x.loc[held,cols].isna().any():return np.nan,model
    return float(np.mean((x.loc[held,cols].to_numpy()-mus)/sigmas*directions)),model

def fit_hts(x,g,held,alpha=.01,min_n=3):
    # Exclude unassigned from score but retain its coverage separately. Conditional
    # distribution among ordered cells; missing/low coverage not assigned zero.
    x=x.drop(columns="unassigned",errors="ignore")
    c=x.sum(1,min_count=1);x=x.div(c.replace(0,np.nan),axis=0)
    x=x.where(c.ge(.5),np.nan,axis=0)
    tr=x.drop(index=held,errors="ignore").dropna();g=g.reindex(tr.index)
    lo=tr[g.eq(2)];hi=tr[g.isin([3,4])]
    if x.shape[1]==0 or min(len(lo),len(hi))<min_n or x.loc[held].isna().any():return np.nan,{},c.loc[held]
    a=alpha/x.shape[1]
    w=np.log((hi.mean()+a)/(lo.mean()+a))
    return float(x.loc[held]@w),dict(weights=w.to_dict(),low=lo.index.tolist(),high=hi.index.tolist()),c.loc[held]

def run(src,out):
    m=pd.read_csv(src/"clinical.tsv",sep="\t",index_col="patient_id");m.index=m.index.astype(str)
    p=pd.read_csv(src/"patient_program_features.tsv",sep="\t",dtype={"patient_id":str})
    p.loc[p.coverage.lt(.8),"mean_usage"]=np.nan
    path=src/"patient_trajectory_occupancy.tsv"
    t=pd.read_csv(path,sep="\t",dtype={"patient_id":str}) if path.exists() else pd.DataFrame()
    rows=[];models=[]
    for l,d in p.groupby("lineage"):
        x=d.pivot(index="patient_id",columns="program_id",values="mean_usage")
        for held in x.index:
            h,hm=fit_hps(x,m.grade,held)
            models.append(dict(patient_id=held,lineage=l,score="HPS",model=hm,training_patients=x.index.drop(held).tolist()))
            modes=t.loc[t.lineage.eq(l),"fit_id"].unique() if not t.empty else []
            for mode in list(modes) or ["unavailable"]:
                rec=dict(patient_id=held,grade=m.loc[held,"grade"],lineage=l,fit_id=mode,fold=held,HPS=h,HTS_M3=np.nan,HTS_Palantir=np.nan,coverage_M3=np.nan,coverage_Palantir=np.nan,training_scope="transductive_LOPO_weights_only")
                if not t.empty:
                    for method in ["M3","Palantir"]:
                        v=t[t.lineage.eq(l)&t.fit_id.eq(mode)&t.method.eq(method)]
                        if v.empty:continue
                        y=v.pivot(index="patient_id",columns="region_id",values="occupancy")
                        if held not in y.index:continue
                        z,w,c=fit_hts(y,m.grade,held)
                        rec["HTS_"+method]=z;rec["coverage_"+method]=c
                        models.append(dict(patient_id=held,lineage=l,score="HTS_"+method,fit_id=mode,model=w))
                rows.append(rec)
    result=pd.DataFrame(rows)
    write(result,out,"phenotype_scores.tsv")
    (out/"fold_models.json").write_text(json.dumps(models,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),encoding="utf-8")
    # No arbitrary G2 median split. Draw continuous grade-labelled points.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for (l,mode),d in result.groupby(["lineage","fit_id"]):
        for method in ["M3","Palantir"]:
            q=d.dropna(subset=["HPS","HTS_"+method])
            if q.empty:continue
            fig,ax=plt.subplots(figsize=(6,5))
            legend_handles=[]
            for grade,g in q.groupby("grade"):
                # Keep patient IDs in the score table; omitting point labels prevents overlap.
                legend_handles.append(ax.scatter(g.HPS,g["HTS_"+method],label="G"+str(grade)))
            ax.set(xlabel="HPS (LOPO weights)",ylabel="HTS "+method+" (LOPO weights)",title=l+" | "+mode+" | shared reference")
            # Pass explicit point handles so the Grade legend remains visible in saved images.
            ax.legend(handles=legend_handles,labels=["G"+str(g) for g in sorted(q.grade.unique())])
            fig.tight_layout();fig.savefig(out/f"{l}_{mode}_{method}_phenotype.png",dpi=180);plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--features",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.features,a.out)
