"""Compare phenotype-related genes against independent protein Grade effects.
Optionally correlate patient-matched protein abundances with HPS/HTS.
"""
import argparse
from common import *

def run(a):
    g=pd.read_csv(a.genes,sep="\t")
    p=pd.read_csv(a.protein)
    # Explicit schemas supported: external PXD056311 or local 010 grade table.
    effect="g4_minus_g2"; q="p_g4_g2_bh"
    for c in ["gene",effect,q]:
        if c not in p:raise ValueError("Missing protein column "+c)
    p=p[p.gene.astype(str).str.fullmatch(r"[A-Za-z0-9_.-]+",na=False)].copy()
    p=p[~p.gene.duplicated(keep=False)]
    p=p[["gene",effect,q]].rename(columns={effect:"protein_effect",q:"protein_q"})
    z=g.merge(p,on="gene",how="left",validate="many_to_one")
    z["protein_measured"]=z.protein_effect.notna()
    z["direction_agrees"]=(np.sign(z.effect)==np.sign(z.protein_effect)).where(z.protein_measured)
    z["cohort"]=a.cohort;z["validation_type"]="grade_direction_only_not_phenotype"
    write(z,a.out,"proteome_validation.tsv")
    if not a.paired_abundance:return
    if not a.phenotypes:raise ValueError("Paired phenotype table required")
    b=pd.read_csv(a.paired_abundance,sep="\t",index_col="patient_id")
    if not b.index.is_unique or not b.columns.is_unique:raise ValueError("Duplicate protein/patient")
    h=pd.read_csv(a.phenotypes,sep="\t")
    rows=[]
    for (l,f),v in h.groupby(["lineage","fit_id"]):
        v=v.set_index("patient_id")
        if not v.index.is_unique:raise ValueError("Duplicate phenotype")
        for score in ["HPS","HTS_M3","HTS_Palantir"]:
            for gene in sorted(set(b.columns)&set(g.gene[g.lineage.eq(l)])):
                x=v[[score]].join(b[[gene]].rename(columns={gene:"protein"})).dropna()
                if len(x)<5 or x[score].nunique()<2 or x.protein.nunique()<2:continue
                r=stats.spearmanr(x[score],x.protein)
                rows.append(dict(lineage=l,fit_id=f,score=score,gene=gene,n_patients=len(x),rho=r.statistic,p=r.pvalue,validation_type="paired_measurement_not_independent_patient"))
    if rows:
        d=pd.DataFrame(rows);d["q"]=d.groupby(["lineage","fit_id","score"]).p.transform(bh);write(d,a.out,"paired_phenotype_protein.tsv")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--genes",type=Path,required=True);p.add_argument("--protein",type=Path,required=True);p.add_argument("--cohort",required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--paired-abundance",type=Path);p.add_argument("--phenotypes",type=Path);run(p.parse_args())
