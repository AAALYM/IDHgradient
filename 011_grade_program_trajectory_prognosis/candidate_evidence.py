"""Evidence table without conflating missing, negative, representative and hub."""
import argparse
from common import *
def run(a):
    d=pd.read_csv(a.genes,sep="\t")
    d=d.rename(columns={"effect":"phenotype_effect","q":"phenotype_q","p":"phenotype_p"})
    cat=pd.read_csv(a.catalog,sep="\t")
    records=[]
    for _,r in cat.iterrows():
        for i,g in enumerate(str(r.top_genes).split(";"),1):
            if g and g!="nan":records.append(dict(lineage=r.lineage,gene=g,program=r.program_id,weight_rank=i))
    ranks=pd.DataFrame(records,columns=["lineage","gene","program","weight_rank"])
    if len(ranks):d=d.merge(ranks,on=["lineage","gene"],how="left")
    if a.protein:
        p=pd.read_csv(a.protein,sep="\t")
        cols=["lineage","fit_id","score","model","gene"]
        p=p[cols+["protein_effect","protein_q","direction_agrees"]].drop_duplicates()
        if p.duplicated(cols).any():raise ValueError("Select one protein cohort per run")
        d=d.merge(p,on=cols,how="left",validate="many_to_one")
    if a.hubs:
        h=pd.read_csv(a.hubs,sep="\t")
        d=d.merge(h[["gene","kME","module","hub_status"]],on="gene",how="left",validate="many_to_one")
    # Optional independent single-gene survival evidence, not program Cox results.
    if a.gene_survival:
        s=pd.read_csv(a.gene_survival,sep="\t")
        req=["gene","HR","q","cohort"]
        if not set(req)<=set(s):raise ValueError("Gene-level survival evidence required")
        s=s[req].rename(columns={"q":"prognostic_q","HR":"prognostic_HR","cohort":"prognostic_cohort"})
        d=d.merge(s,on="gene",how="left",validate="many_to_one")
    d["phenotype_support"]=d.phenotype_q.lt(.05)
    if "protein_q" in d:d["protein_support"]=d.protein_q.lt(.05)&d.direction_agrees.astype(str).str.lower().eq("true")
    if "prognostic_q" in d:d["prognostic_support"]=d.prognostic_q.lt(.05)&(np.sign(np.log(d.prognostic_HR))==np.sign(d.phenotype_effect))
    # No hard-coded rank score or causal claim. Definition genes explicitly marked.
    write(d.sort_values(["phenotype_q","lineage","gene"]),a.out,"candidate_evidence.tsv")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--genes",type=Path,required=True);p.add_argument("--catalog",type=Path,required=True);p.add_argument("--protein",type=Path);p.add_argument("--hubs",type=Path);p.add_argument("--gene-survival",type=Path);p.add_argument("--out",type=Path,required=True);run(p.parse_args())
