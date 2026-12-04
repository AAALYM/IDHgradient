"""Apply the existing RNA and raw protein significance criteria in sequence."""
from pathlib import Path
import pandas as pd

# Read full-path GAM results and the existing branch tests.
base = Path(__file__).resolve().parent
out = base / "trajectory_rna_protein_filter"
gam = pd.read_csv(out / "within_lineage_association.csv").rename(columns={
    "pvalue_1_BH": "gam_grade3_bh", "pvalue_2_BH": "gam_r4_bh"
})
intervals = pd.read_csv(out / "directional_intervals.csv")
grid = pd.read_csv(out / "derivative_grid.csv")
fork = pd.read_csv(base / "early_window.csv").fork_pseudotime.iloc[0]

# Require a supported directional run with at least two post-fork grid points.
# Retain all intervals separately, including changes confined to the trunk.
post = grid.loc[grid.pseudotime.ge(fork)].groupby(["gene","branch"]).pseudotime.nsmallest(2)
second = post.groupby(level=[0,1]).max().rename("second_post_fork_time")
intervals = intervals.join(second, on=["gene","branch"])
intervals["extends_after_fork"] = intervals.end.ge(intervals.second_post_fork_time)
intervals.to_csv(out / "directional_intervals_annotated.csv", index=False)
alpha = 0.05  # Reuse the existing 004-2 RNA and raw protein screen thresholds.
for branch, tag in [("Leaf 70","grade3"),("Leaf 102","r4")]:
    genes = intervals.loc[intervals.branch.eq(branch) & intervals.extends_after_fork,"gene"]
    gam[f"gradual_{tag}"] = gam[f"gam_{tag}_bh"].lt(alpha) & gam.gene.isin(genes)
gam["pass_gam"] = gam.gradual_grade3 | gam.gradual_r4

# Compare the two branches early or at the endpoint, then filter on raw protein p.
for label in ["early","end"]:
    result = pd.read_csv(base / f"tradeseq_{label}.csv")
    gam = gam.merge(result[["gene","pvalue_BH"]].rename(
        columns={"pvalue_BH":f"tradeseq_{label}_bh"}),on="gene",how="left")
gam["pass_tradeseq"] = gam.tradeseq_early_bh.lt(alpha) | gam.tradeseq_end_bh.lt(alpha)
protein = pd.read_csv(base.parent / "003_2_trajectory/protein_branch_associations.csv")
protein = protein.rename(columns={"p":"protein_raw_p","rho":"protein_rho_r4","n":"protein_n",
                                  "fdr_bh":"protein_bh"})
columns = ["gene","protein_group","protein_n","protein_rho_r4","protein_raw_p","protein_bh"]
result = gam.merge(protein[columns],on="gene",how="left")
result["protein_rho_grade3"] = -result.protein_rho_r4
result["pass_protein"] = result.protein_raw_p.lt(alpha)
rna = result.loc[result.pass_gam & result.pass_tradeseq]
final = rna.loc[rna.pass_protein].sort_values("protein_raw_p")
result.to_csv(out / "screen_all.csv",index=False)
rna.to_csv(out / "rna_after_two_filters.csv",index=False)
final.to_csv(out / "rna_protein_candidates.csv",index=False)
print(f"Total {len(result)}, Grade 3 GAM {result.gradual_grade3.sum()}, R4 GAM {result.gradual_r4.sum()}, either GAM {result.pass_gam.sum()}, GAM and tradeSeq {len(rna)}, final {len(final)}")
print(final[["gene","gradual_grade3","gradual_r4","tradeseq_early_bh","tradeseq_end_bh",
             "protein_rho_r4","protein_raw_p"]].to_string(index=False))
print(intervals.loc[intervals.gene.isin(final.gene) & intervals.extends_after_fork,
                    ["gene","branch","direction","start","end"]].to_string(index=False))
