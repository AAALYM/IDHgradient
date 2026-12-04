from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
smooth = pd.read_csv(out/"tradeseq_smoothers.csv")
time = next(col for col in ("time","pseudotime") if col in smooth)
lineages = sorted(smooth.lineage.unique(),key=str)
if len(lineages)!=2:
    raise RuntimeError(f"Expected two smoothers, got {lineages}")
mapping = dict(zip(lineages,["state6","state7"]))
smooth["branch"] = smooth.lineage.map(mapping)
end = smooth.sort_values(time).groupby(["gene","branch"]).tail(1).pivot(
    index="gene",columns="branch",values="yhat")
end["end_log2_state6_vs_state7"] = np.log2(end.state6/end.state7)
joined = end.reset_index()
for test in ["end","pattern","association","start_end"]:
    x = pd.read_csv(out/f"tradeseq_{test}.csv")
    x = x.rename(columns={name:f"{test}_{name}" for name in x if name!="gene"})
    joined = joined.merge(x,on="gene")
pb = pd.read_csv(out/"branch_patient_pseudobulk.csv")
pb = pb.merge(joined[["gene","end_log2_state6_vs_state7"]],on="gene")
pb["direction_matches"] = (np.sign(pb.state6_minus_state7_cpm)
                           == np.sign(pb.end_log2_state6_vs_state7))
for scope,g in pb.groupby("scope"):
    a=g.groupby("gene").agg(paired_patients=("patient","size"),
                     same_direction=("direction_matches","sum"),
                     median_cpm_difference=("state6_minus_state7_cpm","median"))
    joined=joined.merge(a.add_prefix(f"{scope}_"), left_on="gene",right_index=True,how="left")
protein = pd.read_csv(out/"protein_branch_associations.csv")
joined=joined.merge(protein,on="gene",how="left")
joined["protein_direction_matches"]=(np.sign(joined.protein_branch6_rho)
                                        == np.sign(joined.end_log2_state6_vs_state7))
joined["bulk_direction_matches"]=(np.sign(joined.bulk_rna_branch6_rho)
                                       == np.sign(joined.end_log2_state6_vs_state7))
end_q = next((c for c in joined if c=="end_pvalue_BH"),None)
if end_q is None:
    end_q=next(c for c in joined if c.startswith("end_pvalue") and c.endswith("_BH"))
pattern_q=next((c for c in joined if c=="pattern_pvalue_BH"),None)
if pattern_q is None:
    pattern_q=next(c for c in joined if c.startswith("pattern_pvalue") and c.endswith("_BH"))
joined=joined.sort_values([end_q,pattern_q])
joined.to_csv(out/"branch_gene_protein_results.csv",index=False)
nom=joined[joined[end_q].lt(.05)]
shared=nom[nom.protein_direction_matches].sort_values("protein_branch6_permutation_p")
confirmed=shared[shared.protein_branch6_BH.lt(.05)]
print("Tested",len(joined),"end BH<.05",len(nom),"pattern BH<.05",joined[pattern_q].lt(.05).sum())
print("Protein BH<.05",joined.protein_branch6_BH.lt(.05).sum(),"with matching branch end",len(confirmed))
fields=["gene","end_log2_state6_vs_state7",end_q,pattern_q,"all_same_direction",
        "all_paired_patients","CNV_supported_same_direction","CNV_supported_paired_patients",
        "protein_n","protein_branch6_rho","protein_branch6_permutation_p","protein_branch6_BH",
        "bulk_rna_protein_rho"]
print(joined[fields].head(10).to_string(index=False))
print("Top concordant proteins:")
print(shared[fields].head(10).to_string(index=False))

patient_supported = shared.sort_values(["CNV_supported_same_direction", "all_same_direction",
                                       "protein_branch6_permutation_p"], ascending=[False,False,True])
top = pd.concat([shared.head(2),patient_supported,nom]).drop_duplicates("gene").head(4)
if top.empty:
    top=joined.head(4)
fig, axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
colors={"state6":"#992948","state7":"#216778"}
for ax,gene in zip(axes.flat,top.gene):
    for state,b in smooth[smooth.gene.eq(gene)].groupby("branch"):
        ax.plot(b[time],b.yhat,color=colors[state],label=state)
    ax.set(title=gene,xlabel="Monocle 2 pseudotime",ylabel="Fitted expression")
for ax in list(axes.flat)[len(top):]:
    ax.set_axis_off()
h,l=axes.flat[0].get_legend_handles_labels()
fig.legend(h,l,loc="outside upper center",ncol=2,frameon=False)
fig.savefig(out/"branch_gene_smoothers.png",dpi=170)
plt.close(fig)

manifest=pd.read_csv(out/"sample_manifest.tsv",sep="\t")
support=pd.read_csv(out/"branch_sample_support.csv").set_index("patient")
p=pd.read_csv(out/"proteomics_003_aligned.tsv",sep="\t").set_index("Protein.Group")
samples=manifest[manifest.trajectory_cohort_status.eq("in_003")].copy().set_index("Cohort_ID")
samples["fraction"]=samples.trajectory_patient.map(support.state6_fraction_exclusive)
fig,axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
for ax, row in zip(axes.flat,top.itertuples(index=False)):
    y=np.log2(p.loc[row.protein_group,samples.index].astype(float))
    a=samples.assign(log2_protein=y).dropna(subset=["log2_protein"])
    ax.scatter(a.fraction,a.log2_protein,s=25,color="#216778")
    ax.set(title=f"{row.gene} | n={len(a)}",xlabel="State 6 fraction among branch-specific cells",
           ylabel="log2 protein abundance")
for ax in list(axes.flat)[len(top):]:
    ax.set_axis_off()
fig.savefig(out/"branch_protein_scatter.png",dpi=170)
plt.close(fig)

