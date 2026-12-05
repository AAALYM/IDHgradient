"""Fig.5B and Fig.5F-inspired plots from fitted Monocle3 and real counts."""
import argparse,json,re,sys
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.collections import LineCollection
from matplotlib import font_manager
HERE=Path(__file__).resolve().parent
CMAP=LinearSegmentedColormap.from_list("fig5b",["#2639C9","#208CDD","#20C5C5","#49C747","#DBDC34","#FFD338","#F87832","#D7191C"])
FONT="Arial" if any(f.name=="Arial" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({"font.family":FONT,"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","savefig.facecolor":"white"})
COLORS=["#D04E45","#2D78B7","#44967B","#A67DB8","#D99B36","#536779"]
def read(path,key):
    d=pd.read_csv(path,dtype={key:str}).set_index(key)
    if not d.index.is_unique:raise ValueError(f"Duplicate {key}: {path}")
    return d
def geometry(fit):
    required=["monocle3_umap.csv","monocle3_node_coordinates.csv","monocle3_edges.csv","monocle3_root.csv"]
    missing=[p for p in required if not (fit/p).exists()]
    if missing:raise FileNotFoundError("Actual Monocle3 geometry missing: "+", ".join(missing)+". Export matching CDS; never substitute Scanpy UMAP.")
    xy=read(fit/required[0],"cell")[["UMAP1","UMAP2"]]
    nodes=read(fit/required[1],"node")[["UMAP1","UMAP2"]]
    edges=pd.read_csv(fit/required[2],dtype=str)
    root=pd.read_csv(fit/required[3],dtype=str).iloc[0]
    if not np.isfinite(xy.to_numpy()).all() or not np.isfinite(nodes.to_numpy()).all():raise ValueError("Nonfinite geometry")
    seg=np.stack([nodes.loc[edges["from"]].to_numpy(),nodes.loc[edges["to"]].to_numpy()],axis=1)
    g=nx.Graph();g.add_nodes_from(nodes.index);g.add_edges_from(zip(edges["from"],edges["to"]))
    c=g.subgraph(nx.node_connected_component(g,root.node));arrows=[]
    if nx.is_tree(c):
        for leaf in sorted(c.nodes):
            if leaf==root.node or c.degree(leaf)!=1:continue
            path=nx.shortest_path(c,root.node,leaf)
            a,b=nodes.loc[path[-2]].to_numpy(),nodes.loc[path[-1]].to_numpy()
            if np.linalg.norm(b-a)>0:arrows.append((a,b))
    return xy,seg,arrows
def base(ax,xy):
    z=xy.to_numpy();pad=.045*max(np.ptp(z,axis=0))
    ax.set(xlim=(z[:,0].min()-pad,z[:,0].max()+pad),ylim=(z[:,1].min()-pad,z[:,1].max()+pad),aspect="equal",xlabel="UMAP_1",ylabel="UMAP_2")
    ax.set_xticks([]);ax.set_yticks([])
    [ax.spines[k].set_visible(False) for k in ("top","right")]
def graph(ax,seg,arrows):
    ax.add_collection(LineCollection(seg,colors="black",linewidths=.65,zorder=3))
    for a,b in arrows:
        ax.annotate("",xy=b,xytext=a,arrowprops=dict(arrowstyle="-|>",color="black",lw=1.15,mutation_scale=9,connectionstyle="arc3,rad=.1",shrinkA=0,shrinkB=0),zorder=4)
def panel(ax,xy,v,title,label,seg=None,arrows=()):
    base(ax,xy);ax.set_title(title);z=xy.to_numpy();v=np.asarray(v,float);ok=np.isfinite(v)
    ax.scatter(*z[~ok].T,s=2,c="#D4D4D4",linewidths=0,rasterized=True)
    if ok.any():
        i=np.flatnonzero(ok);i=i[np.argsort(v[i],kind="stable")]
        p=ax.scatter(*z[i].T,c=v[i],s=2.3,cmap=CMAP,linewidths=0,rasterized=True)
        cb=ax.figure.colorbar(p,ax=ax,fraction=.042,pad=.035);cb.set_label(label)
    else:ax.text(.5,.5,"Not evaluable",transform=ax.transAxes,ha="center")
    if seg is not None:graph(ax,seg,arrows)
def density(xy,w,grid=120):
    z=xy.to_numpy();w=np.asarray(w,float);ok=np.isfinite(w)&(w>=0)
    if not ok.any() or w[ok].sum()<=0 or (np.ptp(z,axis=0)<=0).any():return np.full(len(z),np.nan)
    bw=max(float(np.sqrt(np.mean(np.var(z,axis=0,ddof=1))))*len(z)**(-1/6),max(np.ptp(z,axis=0))/grid)
    e=[np.linspace(z[:,j].min()-4*bw,z[:,j].max()+4*bw,grid+1) for j in range(2)]
    h,_,_=np.histogram2d(z[ok,0],z[ok,1],bins=e,weights=w[ok]/w[ok].sum())
    sm=gaussian_filter(h,sigma=bw/np.array([v[1]-v[0] for v in e]),mode="constant")
    v=RegularGridInterpolator([(x[1:]+x[:-1])/2 for x in e],sm,bounds_error=False,fill_value=0)(z)
    if v.max()<=0:return np.full(len(z),np.nan)
    v=v/v.max();v[~ok]=np.nan;return v
def save(fig,out,name,formats):
    for ext in formats:fig.savefig(out/(name+"."+ext),dpi=600 if ext=="png" else 300,bbox_inches="tight",facecolor="white")
    plt.close(fig)
def safe(s):return re.sub(r"[^A-Za-z0-9_.-]+","_",str(s))
def spline_basis(x):
    x=np.asarray(x,float)
    # Fixed cubic regression spline, knots at 1/3 and 2/3 of common range.
    return np.column_stack([np.ones(len(x)),x,x*x,x*x*x,np.maximum(x-1/3,0)**3,np.maximum(x-2/3,0)**3])
def curve(d,nboot=500,seed=42):
    # Each patient has equal total weight; bootstrap whole patients, not cells.
    # Fit only bins with >=3 distinct patients; no extrapolation beyond supported bins.
    support=d.groupby("bin").patient.nunique()
    d=d[d.bin.isin(support[support>=3].index)].copy()
    pats=d.patient.unique()
    if len(pats)<4 or d.bin.nunique()<6:return None
    lo,hi=d.time.min(),d.time.max()
    if hi<=lo:return None
    x=(d.time.to_numpy()-lo)/(hi-lo)
    A=spline_basis(x);y=d.value.to_numpy()
    w=1/d.patient.map(d.patient.value_counts()).to_numpy()
    grid=np.linspace(lo,hi,150);B=spline_basis((grid-lo)/(hi-lo))
    def fit(weights):
        Aw=A*np.sqrt(weights)[:,None];yw=y*np.sqrt(weights)
        if np.linalg.matrix_rank(Aw)<A.shape[1]:return None
        return B@np.linalg.lstsq(Aw,yw,rcond=None)[0]
    est=fit(w)
    if est is None:return None
    rng=np.random.default_rng(seed);boot=[]
    for _ in range(nboot):
        sampled=pd.Series(rng.choice(pats,len(pats),replace=True)).value_counts()
        counts=d.patient.map(sampled).fillna(0).to_numpy()
        b=fit(w*counts)
        if b is not None:boot.append(b)
    if len(boot)<max(50,nboot//2):return None
    ci=np.quantile(boot,[.025,.975],axis=0)
    # Mask gaps in observed supported common bins.
    bins=d[["bin","time"]].drop_duplicates().sort_values("time")
    bidx=np.abs(grid[:,None]-bins.time.to_numpy()[None,:]).argmin(1)
    # Allow predictions only within one common bin width of a supported center.
    gap=(hi-lo)/max(d.bin.max()-d.bin.min(),1)
    keep=np.abs(grid-bins.time.to_numpy()[bidx])<=gap*.51
    return pd.DataFrame(dict(pseudotime=grid,mean=np.where(keep,est,np.nan),lower=np.where(keep,ci[0],np.nan),upper=np.where(keep,ci[1],np.nan),n_patients=len(pats),successful_bootstraps=len(boot)))
def trends(cells,meta,expr,fit,out,groups,formats,nboot):
    # Root-to-leaf paths use actual graph, shared trunk included. Pooled result
    # is separately labelled and may mix branches. Never fabricate a topology.
    graph_edges=pd.read_csv(fit/"monocle3_edges.csv",dtype=str)
    root=pd.read_csv(fit/"monocle3_root.csv",dtype=str).iloc[0].node
    g=nx.from_pandas_edgelist(graph_edges,"from","to");g.add_node(root)
    component=g.subgraph(nx.node_connected_component(g,root))
    paths={"all_finite":cells.index[np.isfinite(cells.pseudotime)]}
    if nx.is_tree(component):
        for leaf in sorted(component.nodes):
            if leaf!=root and component.degree(leaf)==1:
                nodes=nx.shortest_path(component,root,leaf)
                paths["leaf_"+leaf]=cells.index[cells.node.astype(str).isin(nodes)&np.isfinite(cells.pseudotime)]
    rows=[];observed=[];status=[]
    for route,ids in paths.items():
        pt=cells.loc[ids,"pseudotime"].astype(float)
        if len(pt)<30 or pt.max()<=pt.min():continue
        edges=np.linspace(pt.min(),pt.max(),21)
        b=np.minimum(19,np.searchsorted(edges,pt,side="right")-1)
        info=pd.DataFrame({"patient":meta.patient.reindex(ids).astype(str),"bin":b},index=ids)
        info["time"]=(edges[b]+edges[b+1])/2
        for gene in expr:
            v=info.assign(value=expr[gene].reindex(ids))
            z=v.groupby(["patient","bin","time"],as_index=False).agg(value=("value","mean"),count=("value","count"))
            z=z[z["count"]>=5]
            n=z.groupby("patient").bin.nunique();z=z[z.patient.isin(n[n>=3].index)]
            observed.append(z.assign(route=route,gene=gene))
            pred=curve(z,nboot=nboot)
            status.append(dict(route=route,gene=gene,status="ok" if pred is not None else "insufficient_patient_bin_support",n_patients=z.patient.nunique()))
            if pred is not None:rows.append(pred.assign(route=route,gene=gene))
    pd.DataFrame(status).to_csv(out/"fig5f_status.tsv",sep="\t",index=False)
    if observed:pd.concat(observed,ignore_index=True).to_csv(out/"fig5f_patient_bins.tsv.gz",sep="\t",index=False)
    if not rows:return
    results=pd.concat(rows,ignore_index=True)
    results.to_csv(out/"fig5f_curves.tsv",sep="\t",index=False)
    for route,d in results.groupby("route"):
        for group,genes in groups.items():
            chosen=[gene for gene in genes if gene in set(d.gene)]
            if not chosen:continue
            # A compact multipanel figure with each gene's actual expression scale.
            nc=min(3,len(chosen));nr=int(np.ceil(len(chosen)/nc))
            fig,axs=plt.subplots(nr,nc,figsize=(3.0*nc,2.5*nr),squeeze=False,layout="constrained")
            for j,gene in enumerate(chosen):
                ax=axs.flat[j];v=d[d.gene.eq(gene)].sort_values("pseudotime")
                x=v.pseudotime.to_numpy();color=COLORS[j%len(COLORS)]
                ax.fill_between(x,v.lower.to_numpy(),v.upper.to_numpy(),color=color,alpha=.2,linewidth=0)
                ax.plot(x,v["mean"].to_numpy(),color=color,lw=1.8)
                ax.set(title=gene,xlabel="Pseudotime",ylabel="Mean log1p(CP10k)")
                [ax.spines[k].set_visible(False) for k in ("top","right")]
            for ax in list(axs.flat)[len(chosen):]:ax.axis("off")
            fig.suptitle(route+" | "+group+" | patient bootstrap 95% CI",fontsize=10)
            save(fig,out,"06_fig5f_"+safe(route)+"_"+safe(group),formats)
def run(a):
    fit=a.fit;out=a.out
    cells=read(fit/"monocle3_cells.csv","cell")
    cells.pseudotime=pd.to_numeric(cells.pseudotime,errors="coerce").replace([np.inf,-np.inf],np.nan)
    meta=read(fit/"cells.csv","cell")
    if not cells.index.isin(meta.index).all():raise ValueError("Metadata mismatch")
    d=a.counts_root/a.lineage
    top=pd.read_csv(d/"cnmf/top50_genes.csv") if (d/"cnmf/top50_genes.csv").exists() else pd.DataFrame()
    u=read(d/"cnmf/usage.csv.gz","cell") if (d/"cnmf/usage.csv.gz").exists() else pd.DataFrame()
    available=[k for k in u if re.fullmatch(r"P\d+",k)]
    selected=a.programs or available
    if not set(selected)<=set(available):raise ValueError("Unknown requested program")
    groups={"selected":a.genes} if a.genes else {k:top[k].dropna().astype(str).head(a.top_genes).tolist() for k in selected if k in top}
    genes=list(dict.fromkeys(g for gg in groups.values() for g in gg))
    expr={}
    if genes:
        import anndata as ad
        sys.path.insert(0,str(HERE.parent/"010_grade_multilineage"))
        import prepare
        adata=ad.read_h5ad(d/"counts.h5ad")
        if not adata.obs_names.is_unique or not adata.var_names.is_unique or not cells.index.isin(adata.obs_names).all():raise ValueError("Counts/fit cell IDs mismatch")
        adata=adata[cells.index]
        lib=np.asarray(adata.X.sum(axis=1)).ravel()
        for gene in genes:
            if gene not in adata.var_names:continue
            x=adata[:,gene].X;x=x.toarray().ravel() if hasattr(x,"toarray") else np.asarray(x).ravel()
            if not np.isfinite(x).all() or (x<0).any() or not np.allclose(x,np.round(x)):raise ValueError("Expected raw nonnegative integer counts")
            v=np.log1p(np.divide(x*1e4,lib,out=np.zeros(len(x)),where=lib>0));v[lib<=0]=np.nan
            expr[gene]=pd.Series(v,index=cells.index)
    # Fig5F can use existing saved pseudotime and counts even without geometry.
    if a.kind!="5f":xy,seg,arrows=geometry(fit)
    out.mkdir(parents=True,exist_ok=False)
    if a.kind!="5f":
        if set(xy.index)!=set(cells.index):raise ValueError("Monocle3 coordinate/fit ID mismatch")
        pt=cells.pseudotime.reindex(xy.index)
        fig,ax=plt.subplots(figsize=(5.2,4.4),layout="constrained");panel(ax,xy,pt,"Monocle3","Pseudotime",seg,arrows);save(fig,out,"01_pseudotime",a.formats)
        clin=read(a.counts_root/"clinical.csv","trajectory_patient")
        grade=pd.to_numeric(meta.patient.astype(str).map(clin.grade),errors="coerce").reindex(xy.index)
        fig,ax=plt.subplots(figsize=(5.2,4.4),layout="constrained");base(ax,xy);ax.set_title("WHO Grade")
        for k,color in [(2,"#517EBD"),(3,"#D9A33C"),(4,"#BD4A4D"),(0,"#D4D4D4")]:
            hit=grade.eq(k) if k else ~grade.isin([2,3,4])
            if hit.any():ax.scatter(*xy.to_numpy()[hit.to_numpy()].T,s=2.3,c=color,linewidths=0,label=f"G{k}" if k else "Unknown",rasterized=True)
        graph(ax,seg,arrows);ax.legend(frameon=False,loc="upper left",bbox_to_anchor=(1.01,1));save(fig,out,"02_grade",a.formats)
        for k in selected:
            fig,ax=plt.subplots(figsize=(5.2,4.4),layout="constrained");panel(ax,xy,u[k].reindex(xy.index),k,"cNMF usage",seg,arrows);save(fig,out,"03_usage_"+safe(k),a.formats)
        den={g:density(xy,v.reindex(xy.index)) for g,v in expr.items()}
        for group,gg in groups.items():
            gg=[g for g in gg if g in den and np.isfinite(den[g]).any()][:2]
            if len(gg)<2:continue
            fig=plt.figure(figsize=(8,7.4),layout="constrained");gs=fig.add_gridspec(2,2,height_ratios=[1,1.3])
            for j,g in enumerate(gg):panel(fig.add_subplot(gs[0,j]),xy,den[g],g,"Relative density")
            panel(fig.add_subplot(gs[1,:]),xy,pt,"Monocle3","Pseudotime",seg,arrows);save(fig,out,"05_fig5b_"+safe(group),a.formats)
    if a.kind!="5b":trends(cells,meta,expr,fit,out,groups,a.formats,a.bootstrap)
    (out/"plot_status.json").write_text(json.dumps(dict(lineage=a.lineage,kind=a.kind,genes=genes,missing_genes=[g for g in genes if g not in expr],programs=selected,n_cells=len(cells),finite_pseudotime=int(cells.pseudotime.notna().sum()),font=FONT,bootstrap=a.bootstrap,curve="patient-equal cubic regression spline; patient bootstrap pointwise 95% CI; fixed reference"),indent=2),encoding="utf-8")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit",type=Path,required=True);p.add_argument("--counts-root",type=Path,required=True)
    p.add_argument("--lineage",required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--genes",nargs="+");p.add_argument("--programs",nargs="+");p.add_argument("--top-genes",type=int,default=6)
    p.add_argument("--kind",choices=["5b","5f","both"],default="both");p.add_argument("--bootstrap",type=int,default=500)
    p.add_argument("--formats",nargs="+",choices=["png","pdf","svg"],default=["png","pdf","svg"])
    a=p.parse_args()
    if a.bootstrap<100 or a.top_genes<1:p.error("bootstrap >=100; top-genes >=1")
    run(a)
