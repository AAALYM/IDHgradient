"""Native PAGA-supported tree / optional imported M3 tree, official CAPITAL alignment."""
import itertools
import json
import traceback
import warnings
from pathlib import Path
from unittest.mock import patch
import anndata as ad
import numpy as np
import pandas as pd
import networkx as nx


class IneligibleTree(ValueError):
    """A fitted topology or input does not meet the prespecified pair criteria."""


def build(path, mode):
    import capital as cp
    if not (path/"capital_input.h5ad").exists():
        status_path = path/"status.json"
        if status_path.exists() and json.loads(status_path.read_text())["status"] == "not_evaluable":
            raise IneligibleTree("Independent run was below the fitted-cell threshold")
        raise FileNotFoundError(path/"capital_input.h5ad")
    a = ad.read_h5ad(path/"capital_input.h5ad")
    root = json.loads((path/"root.json").read_text())
    if mode != "m3" and root["components"] != 1:
        raise IneligibleTree("Disconnected cell graph; no forced tree")
    if mode != "m3" and a.obs.leiden.nunique() < 2:
        raise IneligibleTree("Single Leiden cluster; no native CAPITAL trajectory")
    if mode == "euclidean":
        # Use CAPITAL's own default Euclidean tree on the same Leiden groups.
        group = "leiden"
        start = root["cluster"]
        cp.tl.trajectory_tree(a, root_node=start, groupby=group, tree=None)
        tree = nx.from_pandas_adjacency(a.uns["capital"]["tree"]["tree"], create_using=nx.DiGraph)
        if not 2 <= len(tree) <= 50:
            raise IneligibleTree("Tree node count outside 2..50")
        return a, group, tree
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
            raise IneligibleTree("Disconnected PAGA; no forced tree")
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
            raise IneligibleTree("M3 unoccupied vertices; no silent contraction")
        if not nx.is_tree(g):
            raise IneligibleTree("M3 not a single tree")
    if len(g) < 2 or len(g)>50:
        raise IneligibleTree("Tree node count outside 2..50")
    if start not in g:
        raise ValueError("Root missing")
    tree = nx.bfs_tree(g,start)
    # No prior biological state labels or Grade used in tree alignment.
    cp.tl.trajectory_tree(a,root_node=start,groupby=group,tree=tree)
    return a,group,tree

def score_vectors(a,group,node):
    d=a.obs.loc[a.obs[group].astype(str).eq(str(node))]
    return d.filter(regex="^held_").mean(),len(d)

def plot_alignment(alignment, dest):
    # Give Graphviz safe identifiers while preserving CAPITAL's exact graph.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from networkx.drawing.nx_pydot import graphviz_layout

    mapping = {node: f"node_{index}" for index, node in enumerate(alignment.nodes)}
    graph = nx.relabel_nodes(alignment, mapping, copy=True)
    labels = {name: f"{node[0]} | {node[1]}" for node, name in mapping.items()}
    colors = ["#d8dee6" if "#" in node else "#bfdced" for node in mapping]
    position = graphviz_layout(graph, prog="dot")
    fig, axis = plt.subplots(constrained_layout=True)
    nx.draw_networkx(
        graph, position, labels=labels, node_color=colors, edge_color="#42546a", ax=axis
    )
    axis.set_title("CAPITAL aligned nodes")
    axis.set_axis_off()
    fig.savefig(dest/"capital_alignment.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def compare(a,ga,ta,b,gb,tb,dest,dtw,plot=True):
    import capital as cp
    common = sorted(set(a.var_names)&set(b.var_names))
    if len(common)<50:
        raise IneligibleTree("Fewer than 50 common ordering genes")
    # Rebuild trajectory metadata after slicing (avoid stale raw feature indices).
    a=a[:,common].copy(); b=b[:,common].copy()
    # AnnData omits a null base on disk. Scanpy 1.9.1 expects the key and
    # None denotes the natural logarithm already used for these matrices.
    for data in (a, b):
        data.uns.setdefault("log1p", {}).setdefault("base", None)
    a.raw=a.copy(); b.raw=b.copy()
    cp.tl.trajectory_tree(a,root_node=next(n for n in ta if ta.in_degree(n)==0),groupby=ga,tree=ta)
    cp.tl.trajectory_tree(b,root_node=next(n for n in tb if tb.in_degree(n)==0),groupby=gb,tree=tb)
    # CAPITAL 1.1.2 uses the old NumPy alias of Python's warnings module.
    # Restore only that alias for the official calculation and then remove it.
    with warnings.catch_warnings(), patch.object(np, "warnings", warnings, create=True):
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
    # Plot is optional; failure must not lose numerical outputs.
    if plot:
        try:
            plot_alignment(c.alignedtree, dest)
        except Exception:
            (dest/"plot_error.txt").write_text(traceback.format_exc(),encoding="utf-8")
    dtw_result = "not_requested"
    if dtw:
        selected = [row["alignment"] for row in rows if row["paired_leaf"] and row["both_end_occupied"]]
        try:
            if selected:
                # Only compare real endpoints; avoid interpreting gap-only paths.
                cp.tl.dpt(c, alignment=selected)
                cp.tl.dtw(c,gene=c.genes_for_tree_align,alignment=selected,multi_genes=True)
                c.write(str(dest/"capital_dtw"))
                dtw_result = "ok"
            else:
                dtw_result = "not_evaluable_no_paired_leaves"
            (dest/"dtw_status.txt").write_text(dtw_result,encoding="utf-8")
        except Exception:
            dtw_result = "error"
            (dest/"dtw_status.txt").write_text(traceback.format_exc(),encoding="utf-8")
    return {"status":"ok","n_common_genes":len(common),"n_paths":len(rows),
            "alignment_cost":float(np.asarray(c.alignmentcost).item()),
            "dtw_status":dtw_result,
            "leaves_a":len(leaves_a),"leaves_b":len(leaves_b),
            "paired_leaf_paths":sum(r["paired_leaf"] for r in rows)}

def run_pairs(out,args):
    if args.loso_reference_tag:
        run_loso_pairs(out, args)
        return
    source=out/("care" if args.scope == "care" else "individual")
    if not source.is_dir():
        raise FileNotFoundError(source)
    # Early batches may run beside the independent fits; the final batch calls
    # --resume without this restriction to cover the complete patient roster.
    ids=sorted(
        p.name for p in source.iterdir()
        if p.is_dir() and (not args.completed_inputs_only or (p/"status.json").is_file())
    )
    if bool(args.pairs)==bool(args.all_pairs):
        raise ValueError("Specify exactly one of --pairs or --all-pairs")
    specimen_patient = care_patients(source) if args.scope == "care" else None
    pairs=[tuple(args.pairs)] if args.pairs else list(itertools.combinations(ids,2))
    if specimen_patient is not None:
        # CARE repeatability uses pairs from the same patient.
        pairs = [
            (x,y) for x,y in pairs
            if x in specimen_patient and specimen_patient[x] == specimen_patient.get(y)
        ]
    if any(x not in ids or y not in ids or x==y for x,y in pairs):
        raise ValueError("Pair must use distinct existing individual runs")
    if args.all_pairs and args.dtw:
        raise ValueError("Run DTW only on preselected pairs")
    target=out/("capital_"+args.tree+("_dtw" if args.dtw else ""))
    target.mkdir(parents=True,exist_ok=True)
    cache={}; unavailable={}; records=[]
    for x,y in pairs:
        dest=target/(x+"__"+y)
        pair_labels = (
            {"specimen_a": x, "specimen_b": y, "patient": specimen_patient[x]}
            if specimen_patient is not None else {"patient_a":x,"patient_b":y}
        )
        if dest.exists():
            if args.resume and (dest/"status.json").exists():
                prior = json.loads((dest/"status.json").read_text())
                records.append({**pair_labels, **prior})
                continue
            raise FileExistsError(dest)
        dest.mkdir()
        try:
            for p in (x,y):
                if p in unavailable:
                    raise IneligibleTree(unavailable[p])
                if p not in cache:
                    try:
                        cache[p]=build(source/p,args.tree)
                    except IneligibleTree as error:
                        unavailable[p] = f"{p}: {error}"
                        raise IneligibleTree(unavailable[p]) from error
            result=compare(*cache[x],*cache[y],dest,args.dtw,plot=args.dtw)
        except IneligibleTree as error:
            result={"status":"not_evaluable","reason":str(error)}
        except Exception:
            result={"status":"error","traceback":traceback.format_exc()}
        (dest/"status.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
        records.append({**pair_labels,**result})
        # Write incrementally: errors or interruption must not erase completed pairs.
        pd.DataFrame(records).to_csv(target/"latest_batch_summary.csv",index=False)
    if records:
        pd.DataFrame(records).to_csv(target/"latest_batch_summary.csv",index=False)


def care_patients(source):
    # Retention rows persist even when a specimen is below the fitting gate.
    mapping = {}
    for specimen in sorted(source.iterdir()):
        retention = specimen/"retention.csv"
        if not retention.exists():
            continue
        patients = pd.read_csv(retention, usecols=["patient"], dtype=str).patient
        if len(patients) != 1:
            raise ValueError(f"CARE specimen requires one patient: {specimen.name}")
        mapping[specimen.name] = patients.iloc[0]
    return mapping


def run_loso_pairs(out, args):
    """Use each held-out patient's independent fit and its own excluded reference."""
    from path_support import evaluate_pair

    if not args.all_pairs or args.pairs or args.dtw:
        raise ValueError("LOSO reference alignment requires --all-pairs and no DTW")
    source = out / "individual"
    references = out.parent / args.loso_reference_tag / "loso"
    output = out / ("capital_loso_" + args.loso_reference_tag + "_" + args.tree)
    output.mkdir(parents=True, exist_ok=True)
    records = []
    for held in sorted(path for path in source.iterdir() if path.is_dir()):
        reference = references / ("loso_" + held.name)
        dest = output / held.name
        dest.mkdir()
        try:
            # Apply the primary individual-fit eligibility rule before reading membership.
            held_status = json.loads((held / "status.json").read_text())
            if held_status["status"] == "not_evaluable":
                raise IneligibleTree("Held-out individual fit did not meet the primary eligibility rule")
            # Verify the actual fitted reference membership before alignment.
            ref_cells = pd.read_csv(reference / "cells.csv", usecols=["patient"], dtype=str)
            held_cells = pd.read_csv(held / "cells.csv", usecols=["patient"], dtype=str)
            if set(held_cells.patient) != {held.name} or held.name in set(ref_cells.patient):
                raise ValueError("LOSO fit membership does not match held-out patient")
            result = compare(
                *build(held, args.tree), *build(reference, args.tree), dest, dtw=False, plot=False
            )
            candidates = evaluate_pair(dest)
            for field in ("terminal_supported", "direction_supported"):
                result[field] = int(candidates[field].sum()) if not candidates.empty else 0
        except IneligibleTree as error:
            result = {"status": "not_evaluable", "reason": str(error)}
        except Exception:
            result = {"status": "error", "traceback": traceback.format_exc()}
        (dest / "status.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
        records.append({"held_out": held.name, **result})
        pd.DataFrame(records).to_csv(output / "loso_reference_alignment.csv", index=False)
