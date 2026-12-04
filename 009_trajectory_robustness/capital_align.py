"""Native PAGA-supported tree / optional imported M3 tree, official CAPITAL alignment."""
import itertools
import json
import traceback
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import networkx as nx

def build(path, mode):
    import capital as cp
    a = ad.read_h5ad(path/"capital_input.h5ad")
    root = json.loads((path/"root.json").read_text())
    if root["components"] != 1:
        raise ValueError("Disconnected cell graph; no forced tree")
    if mode == "native":
        group = "leiden"
        labels = list(map(str,a.obs[group].cat.categories))
        matrix = a.uns["paga"]["connectivities"].toarray()
        g = nx.Graph()
        g.add_nodes_from(labels)
        for i,j in itertools.combinations(range(len(labels)),2):
            if matrix[i,j] > 0:
                g.add_edge(labels[i],labels[j],weight=float(matrix[i,j]))
        if not nx.is_connected(g):
            raise ValueError("Disconnected PAGA; no forced tree")
        g = nx.maximum_spanning_tree(g)
        start = root["cluster"]
    else:
        group = "m3_node"
        cells = pd.read_csv(path/"monocle3_cells.csv",dtype={"cell":str,"node":str}).set_index("cell")
        a.obs[group] = cells.loc[a.obs_names,"node"].astype("category")
        edges = pd.read_csv(path/"monocle3_edges.csv",dtype=str)
        nodes = pd.read_csv(path/"monocle3_nodes.csv",dtype={"node":str})
        g = nx.Graph()
        g.add_nodes_from(nodes.node)
        g.add_edges_from(edges[["from","to"]].itertuples(index=False,name=None))
        start = str(pd.read_csv(path/"monocle3_root.csv",dtype=str).iloc[0].node)
        if set(g) != set(a.obs[group].astype(str)):
            raise ValueError("M3 unoccupied vertices; no silent contraction")
        if not nx.is_tree(g):
            raise ValueError("M3 not a single tree")
    if len(g) < 2 or len(g)>50:
        raise ValueError("Tree node count outside 2..50; report as not evaluable")
    if start not in g:
        raise ValueError("Root missing")
    tree = nx.bfs_tree(g,start)
    # No prior biological state labels or Grade used in tree alignment.
    cp.tl.trajectory_tree(a,root_node=start,groupby=group,tree=tree)
    return a,group,tree

def score_vectors(a,group,node):
    d=a.obs.loc[a.obs[group].astype(str).eq(str(node))]
    return d.filter(regex="^held_").mean(),len(d)

def compare(a,ga,ta,b,gb,tb,dest,dtw):
    import capital as cp
    common = sorted(set(a.var_names)&set(b.var_names))
    if len(common)<50:
        raise ValueError("Fewer than 50 common ordering genes")
    # Rebuild trajectory metadata after slicing (avoid stale raw feature indices).
    a=a[:,common].copy(); b=b[:,common].copy()
    a.raw=a.copy(); b.raw=b.copy()
    cp.tl.trajectory_tree(a,root_node=next(n for n in ta if ta.in_degree(n)==0),groupby=ga,tree=ta)
    cp.tl.trajectory_tree(b,root_node=next(n for n in tb if tb.in_degree(n)==0),groupby=gb,tree=tb)
    c=cp.tl.tree_alignment(a,b,num_genes1=len(common),num_genes2=len(common),use_raw=True)
    leaves_a={str(n) for n in ta if ta.out_degree(n)==0}
    leaves_b={str(n) for n in tb if tb.out_degree(n)==0}
    rows=[]; node_rows=[]; trends=[]
    for name,pa,pb in c.alignmentlist:
        pa=list(map(str,pa));pb=list(map(str,pb))
        if len(pa)!=len(pb):
            raise ValueError("Unexpected unequal alignment lengths")
        matched=sum(x!="#" and y!="#" for x,y in zip(pa,pb))
        end_a=next((x for x in reversed(pa) if x!="#"),"#")
        end_b=next((y for y in reversed(pb) if y!="#"),"#")
        paired_leaf=bool(pa[-1]!="#" and pb[-1]!="#" and end_a in leaves_a and end_b in leaves_b)
        row={"alignment":name,"path_a":";".join(pa),"path_b":";".join(pb),"matched":matched,
             "length":len(pa),"coverage":matched/max(1,len(pa)),
             "end_a":end_a,"end_b":end_b,"paired_leaf":paired_leaf,"both_end_occupied":False}
        if paired_leaf:
            va,na=score_vectors(a,ga,end_a);vb,nb=score_vectors(b,gb,end_b)
            ids=va.index.intersection(vb.index)
            x=va.loc[ids].to_numpy();y=vb.loc[ids].to_numpy()
            row.update(end_cells_a=na,end_cells_b=nb,both_end_occupied=na>0 and nb>0)
            if np.linalg.norm(x)*np.linalg.norm(y)>0:
                row["held_marker_cosine"]=float(np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y)))
        rows.append(row)
        for i,(x,y) in enumerate(zip(pa,pb)):
            nrow={"alignment":name,"position":i,"node_a":x,"node_b":y}
            if x!="#":
                va,na=score_vectors(a,ga,x);nrow["cells_a"]=na
                trends.extend({"alignment":name,"position":i,"side":"a","marker":k,"mean":v} for k,v in va.items())
            if y!="#":
                vb,nb=score_vectors(b,gb,y);nrow["cells_b"]=nb
                trends.extend({"alignment":name,"position":i,"side":"b","marker":k,"mean":v} for k,v in vb.items())
            node_rows.append(nrow)
    pd.DataFrame(rows).to_csv(dest/"paths.csv",index=False)
    pd.DataFrame(node_rows).to_csv(dest/"nodes.csv",index=False)
    pd.DataFrame(trends).to_csv(dest/"held_marker_node_trends.csv",index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Plot is optional; failure must not lose numerical outputs.
    try:
        cp.pl.tree_alignment(c)
        plt.gcf().savefig(dest/"capital_alignment.png",dpi=150,bbox_inches="tight")
        plt.close("all")
    except Exception:
        (dest/"plot_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    if dtw:
        try:
            cp.tl.dpt(c)
            cp.tl.dtw(c,gene=c.genes_for_tree_align,multi_genes=True)
            c.write(str(dest/"capital_dtw"))
            (dest/"dtw_status.txt").write_text("ok",encoding="utf-8")
        except Exception:
            (dest/"dtw_status.txt").write_text(traceback.format_exc(),encoding="utf-8")
    return {"status":"ok","n_common_genes":len(common),"n_paths":len(rows),
            "leaves_a":len(leaves_a),"leaves_b":len(leaves_b),
            "paired_leaf_paths":sum(r["paired_leaf"] for r in rows)}

def run_pairs(out,args):
    source=out/"individual"
    if not source.is_dir():
        raise FileNotFoundError(source)
    ids=sorted(p.name for p in source.iterdir() if p.is_dir())
    if bool(args.pairs)==bool(args.all_pairs):
        raise ValueError("Specify exactly one of --pairs or --all-pairs")
    pairs=[tuple(args.pairs)] if args.pairs else list(itertools.combinations(ids,2))
    if any(x not in ids or y not in ids or x==y for x,y in pairs):
        raise ValueError("Pair must use distinct existing individual runs")
    if args.all_pairs and args.dtw:
        raise ValueError("Run DTW only on preselected pairs")
    target=out/("capital_"+args.tree+("_dtw" if args.dtw else ""))
    target.mkdir(parents=True,exist_ok=True)
    cache={}; records=[]
    for x,y in pairs:
        dest=target/(x+"__"+y)
        if dest.exists():
            raise FileExistsError(dest)
        dest.mkdir()
        try:
            for p in (x,y):
                if p not in cache:
                    cache[p]=build(source/p,args.tree)
            result=compare(*cache[x],*cache[y],dest,args.dtw)
        except Exception:
            result={"status":"error","traceback":traceback.format_exc()}
        (dest/"status.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
        records.append({"patient_a":x,"patient_b":y,**result})
        # Write incrementally: errors or interruption must not erase completed pairs.
        pd.DataFrame(records).to_csv(target/"latest_batch_summary.csv",index=False)
