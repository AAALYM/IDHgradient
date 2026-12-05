"""Integrate dynamic tests, Grade-related occupancy, expression, cNMF and protein.
No survival-based selection and no automatic causal/hub claims.
"""
import argparse
from common import *
def run(a):
    src=a.dynamic
    d=pd.read_csv(src/"dynamic_gene_tests.tsv.gz",sep="\t")
    p=pd.read_csv(src/"dynamic_grade_preference.tsv",sep="\t")
    g=pd.read_csv(src/"dynamic_grade_expression.tsv.gz",sep="\t") if (src/"dynamic_grade_expression.tsv.gz").exists() else pd.DataFrame()
    # Retain all results in source; evidence table focuses on supported dynamic tests.
    d=d[d.q.lt(.05)&d.direction_consistency.ge(.8)&d.effect.abs().ge(a.min_effect)].copy()
    if d.empty:
        write(d,a.out,"dynamic_gene_evidence.tsv.gz");return
    keys=["lineage","method","fit_id","route","contrast","test_family"]
    d=d.merge(p[keys+["occupancy_grade_effect","occupancy_grade_p","occupancy_grade_q","n_low","n_high"]],on=keys,how="left",validate="many_to_one")
    d["redistribution_direction"]=np.sign(d.effect*d.occupancy_grade_effect)
    # This is a directional hypothesis, not an estimate of a composition effect.
    d["grade_region_support"]=d.occupancy_grade_q.lt(.05)
    if not g.empty:
        whole=g[g.method.eq("whole_lineage")][["lineage","gene","grade_effect","grade_q"]].rename(columns={"grade_effect":"whole_grade_effect","grade_q":"whole_grade_q"})
        d=d.merge(whole,on=["lineage","gene"],how="left",validate="many_to_one")
        within=g[~g.method.eq("whole_lineage")].copy()
        # Report any significant within-route/window Grade contrast; direction
        # counts are kept separately. Not a formal interaction test.
        within["positive"]=(within.grade_q.lt(.05)&within.grade_effect.gt(0)).astype(int)
        within["negative"]=(within.grade_q.lt(.05)&within.grade_effect.lt(0)).astype(int)
        q=within.groupby(["lineage","method","fit_id","route","gene"]).agg(within_grade_min_q=("grade_q","min"),within_grade_up_windows=("positive","sum"),within_grade_down_windows=("negative","sum")).reset_index()
        d=d.merge(q,on=["lineage","method","fit_id","route","gene"],how="left",validate="many_to_one")
    for k in ["whole_grade_effect","whole_grade_q","within_grade_min_q"]:
        if k not in d:d[k]=np.nan
    d["whole_grade_support"]=d.whole_grade_q.lt(.05)
    d["within_grade_support"]=d.within_grade_min_q.lt(.05)
    # Branch-shape hits may lack a signed Grade occupancy contrast; preserve them
    # and link to independently significant branch-level contrasts for same gene.
    ix=["lineage","method","fit_id","route","gene"]
    branch=d[d.test_family.eq("branch_level")&d.grade_region_support].groupby(ix).size().rename("branch_grade_supported_phases").reset_index()
    d=d.merge(branch,on=ix,how="left")
    d["branch_grade_supported_phases"]=d.branch_grade_supported_phases.fillna(0).astype(int)
    d["grade_linked"]=d.grade_region_support|d.whole_grade_support|d.within_grade_support|d.branch_grade_supported_phases.gt(0)
    # Cross-algorithm repeatability at gene/family level, NOT matched branch or
    # direction equivalence. Separate raw/adjusted support.
    k=["lineage","gene","test_family"]
    support=d.groupby(k).agg(n_methods=("method","nunique"),n_fit_modes=("fit_id","nunique")).reset_index()
    d=d.merge(support,on=k,validate="many_to_one")
    # cNMF membership is interpretation, not an inclusion requirement.
    cat=[]
    for l in d.lineage.unique():
        f=a.counts_root/l/"cnmf"/"top50_genes.csv"
        if not f.exists():continue
        z=pd.read_csv(f)
        for prog in z:
            for rank,gene in enumerate(z[prog].dropna().astype(str),1):cat.append(dict(lineage=l,gene=gene,program=prog,rank=rank))
    if cat:
        c=pd.DataFrame(cat).groupby(["lineage","gene"]).agg(programs=("program",lambda v:";".join(v)),best_program_rank=("rank","min")).reset_index()
        d=d.merge(c,on=["lineage","gene"],how="left",validate="many_to_one")
    else:d["programs"]=np.nan
    d["cnmf_support"]=d.programs.notna()
    if a.protein:
        prot=pd.read_csv(a.protein)
        req={"gene","g4_minus_g2","p_g4_g2_bh"}
        if not req<=set(prot):raise ValueError("Protein Grade table schema missing: "+str(req-set(prot)))
        prot=prot[prot.gene.astype(str).str.fullmatch(r"[A-Za-z0-9_.-]+",na=False)]
        prot=prot[~prot.gene.duplicated(keep=False)]
        prot=prot[["gene","g4_minus_g2","p_g4_g2_bh"]].rename(columns={"g4_minus_g2":"protein_G4_G2","p_g4_g2_bh":"protein_q"})
        d=d.merge(prot,on="gene",how="left",validate="many_to_one")
    else:d["protein_G4_G2"]=np.nan;d["protein_q"]=np.nan
    # Prefer direct RNA Grade direction; otherwise use directional redistribution
    # hypothesis. Contrasts differ (G34-G2 vs G4-G2), explicitly exploratory.
    sign=np.sign(d.whole_grade_effect.where(d.whole_grade_support,d.redistribution_direction.where(d.grade_region_support)))
    d["protein_measured"]=d.protein_G4_G2.notna()
    d["protein_direction_agrees"]=(sign.eq(np.sign(d.protein_G4_G2))).where(d.protein_measured&sign.notna())
    d["protein_support"]=d.protein_q.lt(.05)&d.protein_direction_agrees.eq(True)
    d["tier"]=np.select([d.grade_linked&d.cnmf_support&d.protein_support,d.grade_linked&d.protein_support,d.grade_linked&d.cnmf_support,d.grade_linked],["T1","T2","T3","T4"],default="dynamic_only")
    d["interpretation"]="conditional_shared_reference; cross_algorithm_gene_level_only"
    write(d.sort_values(["tier","q","lineage","gene"]),a.out,"dynamic_gene_evidence.tsv.gz")
    # One row per gene/lineage, with evidence provenance; do not rank by minimum P alone.
    gene=d.groupby(["lineage","gene"]).agg(tier=("tier",lambda x:sorted(x,key=lambda y:["T1","T2","T3","T4","dynamic_only"].index(y))[0]),n_significant_contrasts=("q","size"),min_dynamic_q=("q","min"),methods=("method",lambda x:";".join(sorted(set(x)))),fit_modes=("fit_id",lambda x:";".join(sorted(set(x)))),families=("test_family",lambda x:";".join(sorted(set(x)))),grade_linked=("grade_linked","any"),cnmf_support=("cnmf_support","any"),protein_support=("protein_support","any")).reset_index()
    write(gene.sort_values(["tier","min_dynamic_q"]),a.out,"dynamic_gene_shortlist.tsv")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--dynamic",type=Path,required=True);p.add_argument("--counts-root",type=Path,required=True);p.add_argument("--protein",type=Path);p.add_argument("--out",type=Path,required=True);p.add_argument("--min-effect",type=float,default=.25);run(p.parse_args())
