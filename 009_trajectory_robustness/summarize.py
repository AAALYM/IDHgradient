"""Diagnostic summary; never interpret full-cell rho as homologous-path evidence."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from loso_paths import rooted_paths
HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--tag",default="baseline")
args=p.parse_args()
out=HERE/"results"/args.tag
rows=[]; pairs=[]
for scope in ("individual","pooled","loso"):
    for d in sorted((out/scope).glob("*")):
        if not d.is_dir() or not (d/"status.json").exists():
            continue
        status=json.loads((d/"status.json").read_text())
        row={"scope":scope,"run":d.name,**status}
        if (d/"cells.csv").exists():
            a=pd.read_csv(d/"cells.csv",index_col="cell")
            # Report the root score and patient locally; omit barcode identifiers.
            root=json.loads((d/"root.json").read_text())
            row.update(root_cluster=root["cluster"], root_score=root["score"], root_patient=root["patient"])
            if (d/"monocle3_cells.csv").exists():
                m=pd.read_csv(d/"monocle3_cells.csv",index_col="cell")
                a=a.join(m.pseudotime.rename("m3"))
                row["m3_finite_cells"]=int(np.isfinite(a.m3).sum())
                row["m3_finite_fraction"]=np.isfinite(a.m3).mean()
                row["m3_partitions"]=m.partition.nunique()
                nodes=pd.read_csv(d/"monocle3_nodes.csv")
                row["m3_leaves"]=int(nodes.degree.eq(1).sum())
                row["m3_branchpoints"]=int(nodes.degree.gt(2).sum())
                try:
                    _, routes = rooted_paths(d)
                    row["m3_occupied_rooted_leaves"]=len(routes)
                except ValueError as error:
                    row["m3_rooted_route_status"]=str(error)
            if (d/"palantir_cells.csv").exists():
                b=pd.read_csv(d/"palantir_cells.csv",index_col="cell")
                a=a.join(b.pseudotime.rename("palantir"))
                t=json.loads((d/"palantir_terminals.json").read_text())
                row["palantir_nonroot_terminals"]=len(t["terminals"])-int(t["root_terminal"])
            diag=[]
            for patient,g in a.groupby("patient"):
                rr={"patient":patient,"cells":len(g)}
                for x,y in [("m3","palantir"),("m3","original_umi"),("palantir","original_umi")]:
                    if x in g and y in g:
                        q=g[[x,y]].replace([np.inf,-np.inf],np.nan).dropna()
                        rr[x+"__"+y]=spearmanr(q[x],q[y]).statistic if len(q)>=30 else np.nan
                diag.append(rr)
            pd.DataFrame(diag).to_csv(d/"patient_diagnostic_correlations.csv",index=False)
        rows.append(row)
pd.DataFrame(rows).to_csv(out/"run_summary.csv",index=False)
for folder in out.glob("capital_*"):
    for d in folder.glob("*__*"):
        if not (d/"status.json").exists(): continue
        x,y=d.name.split("__",1)
        r=json.loads((d/"status.json").read_text())
        pairs.append({"mode":folder.name,"patient_a":x,"patient_b":y,**r})
pd.DataFrame(pairs).to_csv(out/"capital_pair_summary.csv",index=False)
if pairs:
    tab=pd.DataFrame(pairs)
    for mode,d in tab.groupby("mode"):
        if "paired_leaf_paths" not in d: continue
        ids=sorted(set(d.patient_a)|set(d.patient_b))
        mat=pd.DataFrame(np.nan,index=ids,columns=ids)
        for r in d.itertuples():
            if r.status=="ok":
                mat.loc[r.patient_a,r.patient_b]=r.paired_leaf_paths
                mat.loc[r.patient_b,r.patient_a]=r.paired_leaf_paths
        mat.to_csv(out/(mode+"_paired_leaf_counts.csv"))
        fig,ax=plt.subplots(figsize=(9,8))
        coverage = mat.to_numpy()
        palette = plt.get_cmap("viridis").with_extremes(bad="#e7e9ed")
        im=ax.imshow(np.ma.masked_invalid(coverage),cmap=palette,vmin=0)
        ax.set_xticks(range(len(ids)),ids,rotation=90);ax.set_yticks(range(len(ids)),ids)
        if np.isfinite(coverage).any():
            ax.set_title("Aligned leaf paths")
            scale = fig.colorbar(im, ax=ax, label="Paired terminal paths")
            scale.locator = MaxNLocator(integer=True)
            scale.update_ticks()
        else:
            ax.set_title("Aligned leaf paths · no evaluable pairs")
        fig.tight_layout()
        fig.savefig(out/(mode+"_paired_leaf_counts.png"),dpi=150);plt.close(fig)
