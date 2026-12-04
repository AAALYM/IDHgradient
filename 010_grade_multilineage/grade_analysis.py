"""Patient-level exploratory Grade associations and independent proteome contrasts."""
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import stats, sparse
from prepare import ROOT, OUT, LINEAGES, clinical

DEST=OUT/"grade_summary"
# Apply Benjamini-Hochberg correction separately within each planned feature family.
def bh(p):
    p=np.asarray(p,dtype=float); out=np.full(len(p),np.nan)
    keep=np.isfinite(p)
    if keep.any():
        v=p[keep];order=np.argsort(v);n=len(v)
        adj=np.minimum.accumulate((v[order]*n/np.arange(1,n+1))[::-1])[::-1]
        back=np.empty(n);back[order]=np.minimum(adj,1)
        out[keep]=back
    return out

# Summarize repeated patient-level measurements by WHO Grade without imputing missing values.
def grade_table(matrix, meta, family, min_n=2):
    """One row per patient/specimen, missing values not imputed."""
    assert matrix.index.is_unique and meta.index.is_unique
    g=meta.grade.reindex(matrix.index)
    rows=[]
    for col in matrix:
        z=pd.to_numeric(matrix[col],errors="coerce")
        a=[z[g.eq(k)].dropna().to_numpy() for k in [2,3,4]]
        rec={"feature":col,"family":family}
        for k,v in zip([2,3,4],a):
            rec.update({f"n_g{k}":len(v),f"mean_g{k}":np.mean(v) if len(v) else np.nan,
                        f"median_g{k}":np.median(v) if len(v) else np.nan})
        if len(a[0])>=min_n and len(a[2])>=min_n:
            rec["g4_minus_g2"]=np.mean(a[2])-np.mean(a[0])
            if np.ptp(np.r_[a[0],a[2]])>0:
                rec["p_g4_g2"]=stats.mannwhitneyu(a[2],a[0],alternative="two-sided").pvalue
            else: rec["p_g4_g2"]=1.
        ok=g.notna()&z.notna()
        if ok.sum()>=4 and g[ok].nunique()>1 and z[ok].nunique()>1:
            rho=stats.spearmanr(g[ok],z[ok])
            rec.update(rho=rho.statistic,p_trend=rho.pvalue)
        if min(map(len,a))>=min_n:
            rec["p_kw"]=stats.kruskal(*a).pvalue if np.ptp(np.concatenate(a))>0 else 1.
        rows.append(rec)
    result=pd.DataFrame(rows)
    for key in ["g4_minus_g2","rho","p_g4_g2","p_trend","p_kw"]:
        if key not in result: result[key]=np.nan
    for key in ["p_g4_g2","p_trend","p_kw"]:
        if key in result: result[key+"_bh"]=bh(result[key])
    return result

def write(table,name,index=False):
    table.to_csv(DEST/(name+".csv"),index=index,encoding="utf-8-sig")

# Produce lineage composition, RNA pseudobulk, program, trajectory, and proteome summaries.
def main():
    DEST.mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(OUT/"clinical.csv",index_col="trajectory_patient")
    assert meta.index.is_unique
    cells=pd.read_csv(OUT/"patient_lineage_counts.csv")
    counts=cells.pivot_table(index="patient",columns="lineage",values="n",aggfunc="sum",fill_value=0).reindex(meta.index,fill_value=0)
    fractions=counts.div(counts.sum(axis=1),axis=0)
    write(counts,"lineage_counts",True);write(fractions,"lineage_fractions",True)
    write(grade_table(fractions,meta,"lineage_composition"),"lineage_grade")
    rna=[];rna_programs=[]
    for name in LINEAGES:
        d=OUT/name
        if not (d/"counts.h5ad").exists():continue
        a=ad.read_h5ad(d/"counts.h5ad")
        # Pseudobulk totals: exclude patient-lineage with fewer than 10 observed cells.
        codes,patients=pd.factorize(a.obs.patient,sort=True)
        sizes=np.bincount(codes)
        design=sparse.csr_matrix((np.ones(a.n_obs),(codes,np.arange(a.n_obs))),shape=(len(patients),a.n_obs))
        pb=(design@a.X).toarray()
        use=sizes>=10
        totals=pb[use].sum(axis=1)
        keep=(pb[use]>0).sum(axis=0)>=3
        if use.sum()>=3 and keep.any():
            m=pd.DataFrame(np.log2(1+1e6*pb[use][:,keep]/totals[:,None]),index=patients[use],columns=a.var_names[keep])
            write(m,name+"_patient_logCPM",True)
            t=grade_table(m,meta,name+"_RNA");write(t,name+"_RNA_grade")
            rna.append(t.assign(lineage=name))
        usage_path=d/"cnmf"/"usage.csv.gz"
        u=None
        if usage_path.exists():
            u=pd.read_csv(usage_path,index_col="cell").join(a.obs[["patient","grade"]],validate="one_to_one")
            cols=[c for c in u if c.startswith("P") and c[1:].isdigit()]
            pm=u.groupby("patient")[cols].mean()
            pm=pm.loc[pm.index.intersection(pd.Index(patients[use]))]
            write(pm,name+"_program_patient",True)
            write(grade_table(pm,meta,name+"_program"),name+"_program_grade")
            rna_programs.append(pm.add_prefix(name+"__usage__"))
        independent=d/"cnmf"/"patient_independent_scores.csv"
        if independent.exists():
            scores=pd.read_csv(independent,index_col="patient")
            scores=scores.loc[scores.index.intersection(pd.Index(patients[use]))]
            write(grade_table(scores,meta,name+"_independent_program"),name+"_independent_program_grade")
            rna_programs.append(scores.add_prefix(name+"__score__"))
        for mode in ["trajectory_raw","trajectory_adjusted"]:
            f=d/mode
            if not (f/"cells.csv").exists():continue
            c=pd.read_csv(f/"cells.csv",index_col="cell")
            occ=pd.crosstab(c.patient,c.leiden,normalize="index")
            write(grade_table(occ,meta,name+"_"+mode+"_cluster_fraction"),name+"_"+mode+"_clusters_grade")
            for method in ["monocle3","palantir"]:
                path=f/(method+"_cells.csv")
                if not path.exists():continue
                t=pd.read_csv(path,index_col="cell")
                z=c[["patient","grade"]].join(t[["pseudotime"]])
                z["pseudotime"]=z.pseudotime.replace([np.inf,-np.inf],np.nan)
                z["finite"]=z.pseudotime.notna()
                patient=z.groupby("patient").agg(n=("finite","size"),coverage=("finite","mean"),median_pt=("pseudotime","median"))
                write(patient,name+"_"+mode+"_"+method+"_patient",True)
                write(grade_table(patient[["coverage","median_pt"]],meta,name+"_"+mode+"_"+method+"_grade_oriented"),name+"_"+mode+"_"+method+"_grade")
                if u is not None and z.finite.sum()>0:
                    q=z.loc[z.finite].join(u[cols])
                    lo,hi=q.pseudotime.min(),q.pseudotime.max()
                    if hi>lo:
                        q["bin"]=pd.cut(q.pseudotime,np.linspace(lo,hi,11),include_lowest=True,labels=False)
                        trend=q.groupby(["patient","grade","bin"],observed=True)[cols].agg("mean")
                        n=q.groupby(["patient","grade","bin"],observed=True).size().rename("n")
                        write(trend.join(n).reset_index(),name+"_"+mode+"_"+method+"_program_trends")
    clin=clinical().set_index("Cohort_ID")
    # Independent proteome: no RNA gene filtering at discovery or Grade testing.
    prot_path=ROOT/"CGGA_IDH_A_Proteomics_MS_Abundance_20250915.txt"
    raw=pd.read_csv(prot_path,sep="\t").set_index("Protein.Group")
    assert raw.index.is_unique
    genes=raw.pop("Genes")
    raw=raw.apply(pd.to_numeric,errors="coerce")
    protein=np.log2(raw.where(raw>0)).T
    assert protein.index.isin(clin.index).all()
    paired=clin.trajectory_patient.notna()
    scopes={"all":protein.index,"unpaired":protein.index.intersection(clin.index[~paired])}
    protein_table=None
    for scope,ids in scopes.items():
        t=grade_table(protein.loc[ids],clin,"protein_"+scope)
        t["gene"]=t.feature.map(genes)
        write(t,"protein_grade_"+scope)
        if scope=="all":protein_table=t
    for f in ["protein_program_scores.csv","unpaired_discovery_projected_scores.csv","median_centered_program_scores.csv"]:
        path=ROOT/"008_proteome_cnmf"/f
        if not path.exists():continue
        s=pd.read_csv(path,index_col="sample")
        for scope,ids in scopes.items():
            ids=s.index.intersection(ids)
            if len(ids):write(grade_table(s.loc[ids],clin,f+"_"+scope),Path(f).stem+"_grade_"+scope)
        if f=="protein_program_scores.csv" and rna_programs:
            ps=s.join(clin[["trajectory_patient"]]).dropna(subset=["trajectory_patient"]).set_index("trajectory_patient")
            rp=pd.concat(rna_programs,axis=1)
            rows=[]
            for x in s.columns:
                for y in rp.columns:
                    q=ps[[x]].join(rp[[y]]).dropna()
                    if len(q)>=5 and q[x].nunique()>1 and q[y].nunique()>1:
                        st=stats.spearmanr(q[x],q[y])
                        rows.append({"protein_program":x,"rna_program":y,"n":len(q),"rho":st.statistic,"p":st.pvalue})
            if rows:
                r=pd.DataFrame(rows);r["p_bh"]=bh(r.p);write(r,"paired_rna_protein_programs")
    if rna and protein_table is not None:
        # Require unique protein group mapping per gene, compare independent Grade effect directions.
        gene=protein_table.gene.astype(str)
        unique=gene.str.fullmatch(r"[A-Za-z0-9_.-]+")&~gene.duplicated(keep=False)
        ptab=protein_table.loc[unique,["gene","g4_minus_g2","rho","p_g4_g2","p_g4_g2_bh"]].set_index("gene").add_prefix("protein_")
        rtab=pd.concat(rna,ignore_index=True).rename(columns={"feature":"gene"})
        m=rtab.join(ptab,on="gene")
        m=m.dropna(subset=["g4_minus_g2","protein_g4_minus_g2"])
        m["direction_agrees"]=np.sign(m.g4_minus_g2)==np.sign(m.protein_g4_minus_g2)
        write(m,"rna_protein_grade_concordance")
if __name__=="__main__":main()
