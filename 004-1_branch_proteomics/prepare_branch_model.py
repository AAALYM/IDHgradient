from pathlib import Path

import pandas as pd

out = Path(__file__).resolve().parent
base = out.parent / "003_trajectory"
traj = pd.read_csv(base/"cell_trajectory.csv", index_col="cell")
paths = pd.read_csv(out/"ddrtree_path_membership.csv", index_col=0)
m = traj.join(paths[["leaf_60","leaf_61"]])
a,b=m.leaf_60,m.leaf_61
m["branch_class"] = "other_paths"
m.loc[a&b,"branch_class"] = "shared"
m.loc[a&~b,"branch_class"] = "state6"
m.loc[b&~a,"branch_class"] = "state7"
m[["orig.ident","patient","total_counts","monocle_pseudotime","malignancy_002",
   "leaf_60","leaf_61","branch_class"]].to_csv(out/"branch_cell_inputs.csv",index_label="cell")
support = pd.crosstab(m.patient,m.branch_class)
support["state6_fraction_exclusive"] = support.state6/(support.state6+support.state7)
support.to_csv(out/"branch_sample_support.csv")

gsea = pd.read_csv(base/"pathways/gsea_full.csv")
selected = pd.read_csv(base/"pathways/figure_pathways.csv")
map_df = pd.read_csv(out/"protein_gene_map.tsv",sep="\t")
keep = map_df[map_df.mapping_status.eq("one_gene_one_group") & map_df.n_quantified_003.gt(0)]
gsea = gsea[gsea.scope.eq("CNV_supported") & gsea.Term.isin(selected.Term)]
sets = {term:set.intersection(*(set(s.split(";")) for s in g.leadingEdge)) for term,g in gsea.groupby("Term")}
genes = sorted(set.union(*sets.values()) & set(keep.Genes))
panel = keep[keep.Genes.isin(genes)].copy()
panel["source_terms"] = panel.Genes.map(lambda g: ";".join(term for term,members in sets.items() if g in members))
panel.to_csv(out/"branch_gene_panel.csv",index=False)
print(f"Pilot genes with paired protein mappings: {len(panel)}")
print(support)
