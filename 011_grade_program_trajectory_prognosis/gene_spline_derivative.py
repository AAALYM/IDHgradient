"""Optional candidate-level smooth/derivative verification.
Uses actual patient x common-bin pseudobulk; conditional on frozen graph.
Produces patient-equal spline contrasts and pointwise derivative uncertainty.
No significance claims about genome-wide selection from these post-selection curves.
"""
import argparse,json
from common import *
from trajectory_genes import routes,matrix,read
import sys
def fit_curve(t,y,patient,seed=42,nboot=500):
    # Natural-scale time grid, fixed cubic polynomial spline on supported interval.
    # Fixed knots; no tuning to gene or Grade. Patient-equal weighted least squares.
    lo,hi=t.min(),t.max()
    if hi<=lo:return None
    def basis(x):
        return np.column_stack([np.ones(len(x)),x,x*x,x*x*x,np.maximum(x-1/3,0)**3,np.maximum(x-2/3,0)**3])
    def deriv(x):
        return np.column_stack([np.zeros(len(x)),np.ones(len(x)),2*x,3*x*x,3*np.maximum(x-1/3,0)**2,3*np.maximum(x-2/3,0)**2])/(hi-lo)
    A=basis((t-lo)/(hi-lo));grid=np.linspace(lo,hi,101);B=basis((grid-lo)/(hi-lo));D=deriv((grid-lo)/(hi-lo))
    p=pd.Series(patient).reset_index(drop=True);ids=p.unique()
    w=1/p.map(p.value_counts()).to_numpy()
    def fit(w):
        Aw=A*np.sqrt(w)[:,None]
        if np.linalg.matrix_rank(Aw)<A.shape[1]:return None
        return np.linalg.lstsq(Aw,y*np.sqrt(w),rcond=None)[0]
    coef=fit(w)
    if coef is None:return None
    rng=np.random.default_rng(seed);boot=[]
    for _ in range(nboot):
        m=pd.Series(rng.choice(ids,len(ids),replace=True)).value_counts()
        c=fit(w*p.map(m).fillna(0).to_numpy())
        if c is not None:boot.append(c)
    if len(boot)<max(50,nboot//2):return None
    boot=np.stack(boot);pred=B@coef;sl=D@coef
    low,high=np.quantile(boot@B.T,[.025,.975],axis=0)
    # Simultaneous derivative band using max standardized bootstrap deviation.
    db=boot@D.T;se=db.std(0,ddof=1);valid=se>1e-12
    if valid.any():
        crit=np.quantile(np.max(np.abs((db[:,valid]-sl[valid])/se[valid]),axis=1),.95)
    else:crit=np.nan
    dl=sl-crit*se;dh=sl+crit*se
    # Mask unsupported interior gaps.
    t_unique=np.unique(t)
    spacing=np.min(np.diff(t_unique))
    ok=np.min(abs(grid[:,None]-t_unique[None,:]),axis=1)<=.51*spacing
    direction=np.where((dl>0)&ok,"up",np.where((dh<0)&ok,"down","uncertain"))
    return pd.DataFrame(dict(pseudotime=grid,mean=np.where(ok,pred,np.nan),lower=np.where(ok,low,np.nan),upper=np.where(ok,high,np.nan),derivative=np.where(ok,sl,np.nan),derivative_lower=np.where(ok,dl,np.nan),derivative_upper=np.where(ok,dh,np.nan),direction=direction,n_patients=len(ids),n_boot=len(boot)))
def run(a):
    sys.path.insert(0,str(HERE.parent/"010_grade_multilineage"));import prepare
    import anndata as ad
    meta=clinical(a.counts_root,a.scope)
    obj=ad.read_h5ad(a.counts_root/a.lineage/"counts.h5ad")
    obj=obj[obj.obs.patient.astype(str).isin(meta.index)].copy()
    if not obj.obs_names.is_unique or not obj.var_names.is_unique:raise ValueError("Duplicate identifiers")
    idx=obj.var_names.get_indexer(a.genes)
    genes=np.array(a.genes)[idx>=0];idx=idx[idx>=0]
    if not len(idx):raise ValueError("No requested gene in counts")
    fit=a.fit
    status=json.loads((fit/"status.json").read_text())
    if "marker panel" not in status.get("root_rule",""):raise ValueError("Not Grade-blind fit")
    full=routes(fit,a.method,read(fit/"cells.csv","cell").index)
    if not obj.obs_names.isin(full.index).all():raise ValueError("Fit mismatch")
    z=full.reindex(obj.obs_names);z["patient"]=obj.obs.patient.astype(str).to_numpy()
    out=a.out;out.mkdir(parents=True,exist_ok=False);rows=[];audit=[]
    for route in sorted(set(full.route)-{"unassigned"}):
        rr=full[full.route.eq(route)];lo,hi=rr.pt.min(),rr.pt.max()
        if hi<=lo:continue
        q=z[z.route.eq(route)].copy()
        if q.empty:continue
        q["bin"]=np.minimum(9,np.floor(10*(q.pt-lo)/(hi-lo))).astype(int)
        info,y,_=matrix(obj,q,["patient","bin"])
        good=info.n_cells.ge(5)&info.library.gt(0)
        info=info.loc[good].reset_index(drop=True);y=y[good.to_numpy()][:,idx]
        by=info.groupby("patient").agg(n=("bin","nunique"),cells=("n_cells","sum"))
        eligible=by[(by.n>=3)&(by.cells>=30)].index
        good=info.patient.isin(eligible);info=info.loc[good].reset_index(drop=True);y=y[good.to_numpy()]
        support=info.groupby("bin").patient.nunique();good=info.bin.isin(support[support>=3].index)
        info=info.loc[good].reset_index(drop=True);y=y[good.to_numpy()]
        if info.patient.nunique()<4 or info.bin.nunique()<6:
            audit.append(dict(route=route,status="insufficient_support"));continue
        times=lo+(info.bin.to_numpy()+.5)*(hi-lo)/10
        for j,gene in enumerate(genes):
            v=fit_curve(times,y[:,j],info.patient.to_numpy(),nboot=a.bootstrap)
            audit.append(dict(route=route,gene=gene,status="ok" if v is not None else "rank_or_bootstrap_failure"))
            if v is not None:rows.append(v.assign(gene=gene,route=route,method=a.method))
    write(pd.DataFrame(audit),out,"spline_status.tsv")
    if rows:
        d=pd.concat(rows,ignore_index=True);write(d,out,"gene_spline_derivatives.tsv.gz")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        for gene,z in d.groupby("gene"):
            fig,ax=plt.subplots(2,1,figsize=(5,5),sharex=True,layout="constrained")
            for route,v in z.groupby("route"):
                x=v.pseudotime.to_numpy()
                line=ax[0].plot(x,v["mean"].to_numpy(),label=route)[0]
                ax[0].fill_between(x,v.lower.to_numpy(),v.upper.to_numpy(),color=line.get_color(),alpha=.15)
                ax[1].plot(x,v.derivative.to_numpy(),color=line.get_color())
                ax[1].fill_between(x,v.derivative_lower.to_numpy(),v.derivative_upper.to_numpy(),color=line.get_color(),alpha=.15)
            ax[0].set(title=gene,ylabel="log2(1+CPM)");ax[0].legend(fontsize=7,frameon=False)
            ax[1].axhline(0,color="grey",ls="--");ax[1].set(xlabel="Pseudotime",ylabel="Derivative")
            for a1 in ax:
                for k in ["top","right"]:a1.spines[k].set_visible(False)
            name="".join(c if c.isalnum() or c in "_-." else "_" for c in gene)
            for ext in ["png","svg"]:fig.savefig(out/(name+"_dynamic."+ext),dpi=600)
            plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts-root",type=Path,required=True);p.add_argument("--fit",type=Path,required=True);p.add_argument("--lineage",required=True);p.add_argument("--method",choices=["M3","Palantir"],required=True);p.add_argument("--genes",nargs="+",required=True);p.add_argument("--scope",choices=["all","primary"],default="all");p.add_argument("--bootstrap",type=int,default=500);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.bootstrap<100:p.error("bootstrap >=100")
    run(a)
