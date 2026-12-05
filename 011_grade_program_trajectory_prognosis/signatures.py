"""Freeze exploratory signed gene lists; apply to independent bulk expression.
Requires explicit training cohort and gene selection; no survival outcome is used.
"""
import argparse
from common import *

def freeze(args):
    d=pd.read_csv(args.associations,sep="\t")
    d=d[(d.lineage==args.lineage)&(d.fit_id==args.fit_id)&(d.score==args.score)&(d.model==args.model)]
    # Exclude known program-defining top50 genes; remaining genes may still be
    # related to the same matrix. This is a candidate list, not independent evidence.
    d=d[d.definition_gene.astype(str).str.lower().isin(["false","0"])]
    d=d.dropna(subset=["effect","q"]).query("q <= @args.qmax")
    d=d.sort_values(["q","p"]).drop_duplicates("gene").head(args.max_genes)
    if len(d)<args.min_genes:raise ValueError("Insufficient qualifying genes; do not silently relax criteria")
    ans=pd.DataFrame(dict(signature=args.name,gene=d.gene,direction=np.sign(d.effect),weight=1.,scale_rule="within_sample_rank_signed",training_cohort=args.cohort,version=args.version))
    args.out.parent.mkdir(parents=True,exist_ok=True);ans.to_csv(args.out,sep="\t",index=False)

def score(args):
    x=pd.read_csv(args.expression,sep="\t",index_col=0)
    x.index=x.index.astype(str)
    if not x.index.is_unique or not x.columns.is_unique:raise ValueError("Duplicate patient or gene")
    s=pd.read_csv(args.signatures,sep="\t")
    if s.duplicated(["signature","gene"]).any():raise ValueError("Duplicate signature gene")
    x=x.apply(pd.to_numeric,errors="raise")
    r=x.rank(axis=1,pct=True)
    result=pd.DataFrame(index=x.index)
    coverage=[]
    for name,d in s.groupby("signature"):
        if not d.direction.isin([-1,1]).all() or not d.weight.gt(0).all():raise ValueError("Invalid frozen weights")
        # Require the preselected panel to be covered on each platform.
        genes=d.gene[d.gene.isin(r.columns)]
        cov=len(genes)/len(d);coverage.append(dict(signature=name,coverage=cov,n_genes=len(genes),total_genes=len(d)))
        if cov<args.min_coverage or len(genes)==0:result[name]=np.nan;continue
        d=d.set_index("gene").loc[genes];v=r[genes]
        ok=v.notna().mean(1).ge(args.min_coverage)
        w=d.weight*d.direction
        result[name]=v.mul(w,axis=1).sum(1,min_count=1).div(v.notna().mul(d.weight,axis=1).sum(1)).where(ok)
    args.out.mkdir(parents=True,exist_ok=True)
    write(result.rename_axis("patient_id"),args.out,"signature_scores.tsv",True)
    write(pd.DataFrame(coverage),args.out,"signature_coverage.tsv")

def transfer(args):
    a=pd.read_csv(args.scores,sep="\t",index_col="patient_id")
    b=pd.read_csv(args.targets,sep="\t",index_col="patient_id")
    if not a.index.is_unique or not b.index.is_unique:raise ValueError("Duplicate IDs")
    x=a[[args.signature]].rename(columns={args.signature:"score"}).join(b[[args.target]].rename(columns={args.target:"target"}),how="inner").dropna()
    if len(x)<5 or x.score.nunique()<2 or x.target.nunique()<2:raise ValueError("Insufficient independent paired target data")
    # Scale-free rank correlation; calibration slopes/MAE require a frozen mapping.
    st=stats.spearmanr(x.score,x.target)
    write(pd.DataFrame([dict(cohort=args.cohort,signature=args.signature,target=args.target,n_patients=len(x),rho=st.statistic,p=st.pvalue,status="correlation_only",mae=np.nan)]),args.out,"signature_transfer.tsv")
if __name__=="__main__":
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="cmd",required=True)
    f=sub.add_parser("freeze")
    for k in ["lineage","fit-id","score","model","name","cohort","version"]:f.add_argument("--"+k,required=True)
    f.add_argument("--associations",type=Path,required=True);f.add_argument("--out",type=Path,required=True);f.add_argument("--qmax",type=float,default=.05);f.add_argument("--min-genes",type=int,default=5);f.add_argument("--max-genes",type=int,default=30)
    f=sub.add_parser("score");f.add_argument("--expression",type=Path,required=True);f.add_argument("--signatures",type=Path,required=True);f.add_argument("--out",type=Path,required=True);f.add_argument("--min-coverage",type=float,default=.8)
    f=sub.add_parser("transfer");f.add_argument("--scores",type=Path,required=True);f.add_argument("--targets",type=Path,required=True);f.add_argument("--signature",required=True);f.add_argument("--target",required=True);f.add_argument("--cohort",required=True);f.add_argument("--out",type=Path,required=True)
    a=p.parse_args();{"freeze":freeze,"score":score,"transfer":transfer}[a.cmd](a)
