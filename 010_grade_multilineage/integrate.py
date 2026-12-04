"""Cross-assay concordance after independent Grade discovery."""
import numpy as np
import pandas as pd
from scipy import stats
from prepare import ROOT,OUT,LINEAGES
from grade_analysis import bh
# Compare independently discovered grade rankings, pathway signs, and program weights.
def main():
    dest=OUT/"integration";dest.mkdir(exist_ok=True)
    summary=OUT/"grade_summary"
    p=summary/"rna_protein_grade_concordance.csv"
    # Gene-level RNA/protein Grade effect correlations are descriptive, not patient-level tests.
    if p.exists():
        d=pd.read_csv(p);rows=[]
        for name,g in d.groupby("lineage"):
            g=g.dropna(subset=["g4_minus_g2","protein_g4_minus_g2"])
            if len(g)<3:continue
            r=stats.spearmanr(g.g4_minus_g2,g.protein_g4_minus_g2)
            rows.append({"lineage":name,"n_genes":len(g),"rho":r.statistic,"p_descriptive":r.pvalue,"same_direction":g.direction_agrees.mean()})
        pd.DataFrame(rows).to_csv(dest/"grade_effect_concordance.csv",index=False)
    # Same pathway, same independently ranked direction: report even non-significant.
    gsea=OUT/"enrichment"/"gsea"
    rows=[]
    for pf in gsea.glob("protein_*__*.csv"):
        if "_g4_minus_g2__" in pf.name: metric="g4_minus_g2"
        elif "_rho__" in pf.name: metric="rho"
        else:continue
        lib=pf.stem.split("__")[-1]
        pp=pd.read_csv(pf)[["pathway","NES","padj"]].rename(columns={"NES":"protein_NES","padj":"protein_FDR"})
        for lineage in LINEAGES:
            rf=gsea/(lineage+"_RNA_"+metric+"__"+lib+".csv")
            if not rf.exists():continue
            rr=pd.read_csv(rf)[["pathway","NES","padj"]].rename(columns={"NES":"rna_NES","padj":"rna_FDR"})
            q=rr.merge(pp,on="pathway",validate="one_to_one")
            q["same_direction"]=np.sign(q.rna_NES)==np.sign(q.protein_NES)
            q["both_fdr_05"]=q.rna_FDR.lt(.05)&q.protein_FDR.lt(.05)&q.same_direction
            rows.append(q.assign(lineage=lineage,protein_rank=pf.stem,metric=metric,library=lib))
    if rows:pd.concat(rows,ignore_index=True).to_csv(dest/"pathway_concordance.csv",index=False)
    # Compare frozen independent protein program weights with each lineage's RNA spectra.
    weights=ROOT/"008_proteome_cnmf/signed_protein_weights.csv"
    if weights.exists():
        p=pd.read_csv(weights)
        if "gene_annotation" in p:
            p=p.loc[p.gene_annotation.astype(str).str.fullmatch(r"[A-Za-z0-9_.-]+")]
            p=p.loc[~p.gene_annotation.duplicated(keep=False)].set_index("gene_annotation")
            cols=[c for c in p if c.startswith("Prot") and c[4:].isdigit()]
            matches=[]
            for name in LINEAGES:
                f=OUT/name/"cnmf"/"program_gene_weights.csv"
                if not f.exists():continue
                w=pd.read_csv(f,index_col=0).T
                genes=p.index.intersection(w.index)
                for pc in cols:
                    for rc in w:
                        q=pd.concat([p.loc[genes,pc],w.loc[genes,rc]],axis=1).dropna()
                        if len(q)<30:continue
                        r=stats.spearmanr(q.iloc[:,0],q.iloc[:,1])
                        matches.append({"lineage":name,"rna_program":str(rc),"protein_program":pc,"n_genes":len(q),"rho":r.statistic,"p_descriptive":r.pvalue})
            pd.DataFrame(matches).to_csv(dest/"program_weight_concordance.csv",index=False)
if __name__=="__main__":main()
