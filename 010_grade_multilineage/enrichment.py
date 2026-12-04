"""Prepare independent RNA/protein rankings and perform cNMF top-gene enrichment."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from prepare import ROOT,OUT,LINEAGES
from grade_analysis import bh
DEST=OUT/"enrichment"
# Local reference gene sets; missing libraries are recorded and skipped explicitly.
LIBS={
    "GO_BP":ROOT/"003_trajectory/pathways/go_bp.gmt",
    "KEGG":ROOT/"003_trajectory/pathways/kegg_human.gmt",
    "Hallmark":ROOT/"007_cnmf_branch_grade/h.all.v2026.2.Hs.symbols.gmt",
    "Reactome":ROOT/"007_cnmf_branch_grade/c2.cp.reactome.v2026.2.Hs.symbols.gmt",
}
# Read GMT files into a pathway-to-gene-set mapping.
def gmt(path):
    return {t[0]:set(t[2:]) for line in path.read_text(encoding="utf-8-sig").splitlines() if len(t:=line.split("\t"))>2}
# Test cNMF top-gene overlap against the program's observed-gene background.
def ora(top,universe,library):
    top=set(top)&universe
    rows=[]
    for term,gs in library.items():
        gs=gs&universe
        if not 15<=len(gs)<=500 or not top:continue
        hits=top&gs
        rows.append({"term":term,"background":len(universe),"set_size":len(gs),"query_size":len(top),"overlap":len(hits),"genes":";".join(sorted(hits)),"p":hypergeom.sf(len(hits)-1,len(universe),len(gs),len(top))})
    return rows
# Save a unique, signed gene ranking for the official fgseaMultilevel stage.
def ranking(d,name,gene,value,unique=True):
    z=d[[gene,value]].rename(columns={gene:"gene",value:"score"}).dropna()
    z=z.loc[z.gene.astype(str).str.fullmatch(r"[A-Za-z0-9_.-]+")&np.isfinite(z.score)]
    if unique:z=z.loc[~z.gene.duplicated(keep=False)]
    if len(z)>=30:z.sort_values("score",ascending=False).to_csv(DEST/"ranks"/(name+".tsv"),sep="\t",index=False)
# Build independent patient-level RNA/protein rankings and cNMF program ORA tables.
def main():
    (DEST/"ranks").mkdir(parents=True,exist_ok=True)
    libs={k:gmt(v) for k,v in LIBS.items() if v.exists()}
    pd.DataFrame([{"library":k,"path":str(v),"available":v.exists()} for k,v in LIBS.items()]).to_csv(DEST/"libraries.csv",index=False)
    rows=[]
    summary=OUT/"grade_summary"
    # Independent protein rankings are generated before any RNA filtering.
    for scope in ["all","unpaired"]:
        p=summary/("protein_grade_"+scope+".csv")
        if p.exists():
            d=pd.read_csv(p)
            for value in ["rho","g4_minus_g2"]:ranking(d,"protein_"+scope+"_"+value,"gene",value)
    for name in LINEAGES:
        d=OUT/name
        p=summary/(name+"_RNA_grade.csv")
        if p.exists():
            a=pd.read_csv(p)
            for value in ["rho","g4_minus_g2"]:ranking(a,name+"_RNA_"+value,"feature",value)
        for folder in d.glob("trajectory_*_routes"):
            for p in folder.glob("*_rna_time_trend.csv"):
                ranking(pd.read_csv(p),name+"_"+folder.name+"_"+p.stem,"gene","rho_mean")
        top=d/"cnmf"/"top50_genes.csv"
        weights=d/"cnmf"/"program_gene_weights.csv"
        if not top.exists() or not weights.exists():continue
        t=pd.read_csv(top)
        universe=set(pd.read_csv(weights,nrows=0).columns[1:])
        for program in t:
            for library,sets in libs.items():
                rows.extend(dict(x,lineage=name,program=program,library=library) for x in ora(t[program].dropna().head(50),universe,sets))
    if rows:
        out=pd.DataFrame(rows)
        out["fdr"]=out.groupby(["lineage","library"]).p.transform(bh)
        out.to_csv(DEST/"cnmf_top50_ORA.csv",index=False)
if __name__=="__main__":main()
