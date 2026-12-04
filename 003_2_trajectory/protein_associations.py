from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

out = Path(__file__).resolve().parent
source = out.parent / "004-1_branch_proteomics"
manifest = pd.read_csv(source / "sample_manifest.tsv", sep="\t")
samples = manifest.loc[manifest.trajectory_cohort_status.eq("in_003")].set_index("Cohort_ID")
cells = pd.read_csv(out / "monocle_path_segments.csv")
labels = pd.read_csv(out.parent / "003_trajectory/cells.csv", usecols=["cell", "malignancy_002"])
cells = cells.merge(labels, on="cell", validate="one_to_one")

# Exclude the shared trunk from the branch-proportion denominator, as in 004 A.
def counts(data):
    return pd.crosstab(data.patient, data.TrajectoryPath).reindex(
        columns=["Leaf 70", "Leaf 102"], fill_value=0
    )

support = counts(cells)
cnv = counts(cells.loc[cells.malignancy_002.eq("malignant_CNV_supported")])
for name, table in [("leaf102_fraction", support), ("cnv_leaf102_fraction", cnv)]:
    samples[name] = samples.trajectory_patient.map(table["Leaf 102"] / table.sum(axis=1))
for prefix, table in [("", support), ("cnv_", cnv)]:
    for leaf in table.columns:
        samples[prefix + leaf] = samples.trajectory_patient.map(table[leaf])
samples.to_csv(out / "protein_branch_sample_support.csv")

panel = pd.read_csv(source / "branch_gene_panel.csv")
proteins = pd.read_csv(source / "proteomics_003_aligned.tsv", sep="\t").set_index("Protein.Group")
rng = np.random.default_rng(8)  # Same seed and SciPy permutation defaults as 004 A.

def rho(x, y):
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan
    return stats.spearmanr(x, y).statistic

results = []
for pg, gene in panel[["Protein.Group", "Genes"]].itertuples(index=False, name=None):
    frame = samples.copy()
    abundance = proteins.loc[pg, samples.index]
    frame["log2_protein"] = np.log2(abundance.where(abundance.gt(0)))
    frame = frame.dropna(subset=["log2_protein", "leaf102_fraction"])
    x, y = frame.leaf102_fraction, frame.log2_protein
    observed = rho(x, y)
    p = np.nan
    if np.isfinite(observed):
        a, b = (stats.rankdata(values) for values in (x, y))
        a, b = [(v - v.mean()) / np.linalg.norm(v - v.mean()) for v in (a, b)]
        p = stats.permutation_test(
            (a,), lambda v, axis=-1: np.sum(v * b, axis=axis),
            permutation_type="pairings", rng=rng
        ).pvalue
    loo = [rho(x.drop(i), y.drop(i)) for i in frame.index]
    cnv_frame = frame.dropna(subset=["cnv_leaf102_fraction"])
    result = dict(gene=gene, protein_group=pg, n=len(frame), rho=observed, p=p,
                  loo_min=pd.Series(loo).min(), loo_max=pd.Series(loo).max(),
                  cnv_n=len(cnv_frame),
                  cnv_rho=rho(cnv_frame.cnv_leaf102_fraction, cnv_frame.log2_protein))
    for clinical in ("Grade_2021", "PR_Status"):
        slope = np.nan
        if np.isfinite(observed):
            model = smf.ols(f"log2_protein ~ leaf102_fraction + C({clinical})", data=frame).fit()
            if model.df_resid > 0 and np.linalg.matrix_rank(model.model.exog) == model.model.exog.shape[1]:
                slope = model.params["leaf102_fraction"]
        result[f"adjusted_{clinical}_slope"] = slope
    results.append(result)

result = pd.DataFrame(results).sort_values("p")
valid = result.p.notna()
result.loc[valid, "fdr_bh"] = multipletests(result.loc[valid, "p"], method="fdr_bh")[1]
result.to_csv(out / "protein_branch_associations.csv", index=False)
print(f"Tested {valid.sum()} of {len(result)} panel proteins; BH < 0.05: {result.fdr_bh.lt(0.05).sum()}")
print(result.head(8).to_string(index=False))
print(result.loc[result.gene.isin(["CTSL", "ALOX5AP", "MTSS2", "APOE"])].to_string(index=False))
