from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

out = Path(__file__).resolve().parent
support = pd.read_csv(out/"branch_sample_support.csv").set_index("patient")
manifest = pd.read_csv(out/"sample_manifest.tsv",sep="\t")
m = manifest[manifest.trajectory_cohort_status.eq("in_003")].set_index("Cohort_ID")
m["branch6_fraction"] = m.trajectory_patient.map(support.state6_fraction_exclusive)
panel = pd.read_csv(out/"branch_gene_panel.csv")
protein = pd.read_csv(out/"proteomics_003_aligned.tsv",sep="\t").set_index("Protein.Group")
bulk = pd.read_csv(out/"bulk_rna_003_aligned.tsv",sep="\t").set_index("Gene")
protein = protein[m.index]
bulk = bulk[m.index]
rows = []
rng = np.random.default_rng(8)
def rho(x,y):
    if len(x)<3 or x.nunique()<2 or y.nunique()<2:
        return np.nan
    return float(stats.spearmanr(x,y).statistic)

def permuted_spearman(x,y):
    r = rho(x,y)
    if not np.isfinite(r):
        return r,np.nan
    # Spearman is Pearson correlation of centered ranks. Permute only the paired predictor.
    a,b = (stats.rankdata(v) for v in (x,y))
    a = (a-a.mean())/np.linalg.norm(a-a.mean())
    b = (b-b.mean())/np.linalg.norm(b-b.mean())
    def stat(v, axis=-1):
        return np.sum(v*b,axis=axis)
    test = stats.permutation_test((a,),stat,permutation_type="pairings",rng=rng)
    return r,float(test.pvalue)

def adjusted(frame,clinical):
    mod = smf.ols(f"log2_protein ~ branch6_fraction + C({clinical})",data=frame).fit()
    if mod.df_resid<=0 or np.linalg.matrix_rank(mod.model.exog)<mod.model.exog.shape[1]:
        return np.nan
    return float(mod.params["branch6_fraction"])

for row in panel.itertuples(index=False,name=None):
    pg,gene = row[:2]
    frame = m[["trajectory_patient","Grade_2021","PR_Status","branch6_fraction"]].copy()
    frame["log2_protein"] = np.log2(protein.loc[pg])
    frame = frame.dropna(subset=["log2_protein","branch6_fraction"])
    r,p = permuted_spearman(frame.branch6_fraction,frame.log2_protein)
    result = {"gene":gene,"protein_group":pg,"protein_n":len(frame),
              "protein_branch6_rho":r,"protein_branch6_permutation_p":p}
    for cl in ("Grade_2021","PR_Status"):
        result[f"protein_adjust_{cl}_slope"] = adjusted(frame,cl) if len(frame)>2 else np.nan
    for patient in ("P698","P711","P660","P736"):
        keep = frame.trajectory_patient.ne(patient)
        result[f"protein_rho_without_{patient}"] = rho(frame.loc[keep,"branch6_fraction"],
                                                       frame.loc[keep,"log2_protein"])
    if gene in bulk.index and isinstance(bulk.loc[gene],pd.Series):
        frame["bulk_rna"] = bulk.loc[gene]
        b = frame.dropna(subset=["bulk_rna"])
        result["bulk_protein_n"] = len(b)
        result["bulk_rna_protein_rho"] = rho(b.bulk_rna,b.log2_protein)
        branched = m.assign(bulk_rna=bulk.loc[gene]).dropna(subset=["bulk_rna","branch6_fraction"])
        result["bulk_rna_branch6_rho"] = rho(branched.branch6_fraction,branched.bulk_rna)
    rows.append(result)
a=pd.DataFrame(rows)
valid=a.protein_branch6_permutation_p.notna()
a.loc[valid,"protein_branch6_BH"]=multipletests(a.loc[valid,"protein_branch6_permutation_p"],method="fdr_bh")[1]
a.to_csv(out/"protein_branch_associations.csv",index=False)
print(a.sort_values("protein_branch6_permutation_p").head(8).to_string(index=False))
