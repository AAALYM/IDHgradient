"""Annotate blind protein programs and compare them to the frozen RNA programs."""

from functools import lru_cache
from itertools import product
import json

from discover import (HERE, ROOT, save, load_matrix, inputs_for_nmf, fit,
                      upstream_model, weights, coefficient, SCAN, SEED)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits


RNA = ROOT / "007_cnmf_branch_grade"
TOP = 30  # Frozen prior RNA comparison; compare equal-length available signatures.
MIN_SEGMENT = 30  # Same inclusion rule as the existing within-segment comparison.
SEGMENTS = {"Shared trunk": "Trunk", "Leaf 70": "OPC-like branch", "Leaf 102": "AC-like branch"}
RNA_NAMES = {"P1": "OPC-like", "P2": "AC-like", "P3": "Complement / myeloid-like",
             "P4": "Interferon / antigen presentation", "P5": "Cell cycle", "P6": "Extracellular matrix"}
PROTEIN_NAMES = {"Prot1": "Small-molecule metabolism",
                 "Prot2": "Synaptic vesicle trafficking",
                 "Prot3": "RNA splicing"}


def signed_weights(w):
    # CPTAC sign reconstruction: keep the larger of the two nonnegative channels.
    hi = w.loc[:, w.columns.str.startswith("high:")].copy()
    lo = w.loc[:, w.columns.str.startswith("low:")].copy()
    hi.columns = hi.columns.str.removeprefix("high:")
    lo.columns = lo.columns.str.removeprefix("low:")
    out = hi.where(hi.ge(lo), -lo).T
    out.columns = [f"Prot{i}" for i in out.columns]
    return out.rename_axis("protein_group")


def bh(p):
    result = p.copy()
    result.loc[p.notna()] = stats.false_discovery_control(p.dropna()) if p.notna().any() else []
    return result


def gmt(path):
    with path.open(encoding="utf-8-sig") as handle:
        return {row[0]: set(row[2:]) for row in (line.rstrip().split("\t") for line in handle)}


def overlap_row(query, target, background):
    a, b = set(query) & background, set(target) & background
    shared = a & b
    p = stats.hypergeom.sf(len(shared)-1, len(background), len(b), len(a))
    return {"query_n": len(a), "reference_n": len(b), "overlap": len(shared),
            "jaccard": len(shared) / len(a | b) if a | b else np.nan,
            "genes": ",".join(sorted(shared)), "p": p}


# Map unambiguous protein groups to gene symbols only after blind fitting.
def annotation(w, audit):
    annotated = w.join(audit[["gene_annotation"]])
    save(annotated, "signed_protein_weights", True)
    symbol = audit.gene_annotation
    one_gene = symbol.str.fullmatch(r"[A-Za-z0-9_.-]+", na=False)
    multiplicity = symbol[one_gene].value_counts()
    unique = symbol[one_gene & symbol.map(multiplicity).eq(1)]
    marked = annotated.loc[annotated.index.intersection(unique.index)]
    gene = marked.set_index("gene_annotation")
    background = set(gene.index)
    panels, representatives, results = {}, [], []
    collections = {
        "Hallmark": gmt(RNA / "h.all.v2026.2.Hs.symbols.gmt"),
        "Reactome": gmt(RNA / "c2.cp.reactome.v2026.2.Hs.symbols.gmt"),
        "GO BP": gmt(ROOT / "003_trajectory/pathways/go_bp.gmt"),
    }
    for protein in w:
        for direction, descending in [("higher", False), ("lower", True)]:
            sign = (1 if direction == "higher" else -1)
            full = annotated.loc[annotated[protein].mul(sign).gt(0)]
            full = full.sort_values(protein, ascending=descending).head(TOP)
            representatives.append(full[[protein, "gene_annotation"]].rename(columns={protein: "weight"})
                                   .assign(program=protein, direction=direction).reset_index())
            panel = gene.loc[gene[protein].mul(sign).gt(0), protein].sort_values(ascending=descending).head(TOP).index
            panels[protein, direction] = set(panel)
            for library, terms in collections.items():
                for term, members in terms.items():
                    target = members & background
                    if target:
                        results.append(dict(program=protein, direction=direction, library=library, term=term,
                                            **overlap_row(panel, target, background)))
    save(pd.concat(representatives), "representative_proteins")
    enriched = pd.DataFrame(results)
    enriched["q"] = enriched.groupby("library").p.transform(bh)
    save(enriched.sort_values(["library", "q", "p"]), "pathway_enrichment")
    return panels, gene


def cross_assay_genes(panels, gene, audit):
    rna = pd.read_csv(RNA / "results/program_gene_weights.csv", index_col="gene")
    shared = set(gene.index) & set(rna.index)
    merged = gene.loc[sorted(shared)].join(rna.filter(regex="^gene_score_").loc[sorted(shared)])
    frozen_top = pd.read_csv(RNA / "results/top30_genes.csv")
    coverage, overlap, shape = [], [], []
    for rp in RNA_NAMES:
        query = set(frozen_top.loc[frozen_top.program.eq(rp), "gene"])
        coverage.append(dict(rna_program=RNA_NAMES[rp], n_query=len(query),
                             n_detected_in_source=len(query & set(audit.gene_annotation.dropna())),
                             n_unique_fit=len(query & shared), covered_genes=",".join(sorted(query & shared))))
        for (pp, direction), panel in panels.items():
            overlap.append(dict(protein_program=pp, direction=direction, rna_program=RNA_NAMES[rp],
                                **overlap_row(panel, query, shared)))
        for pp in gene:
            rho = stats.spearmanr(merged[pp], merged[f"gene_score_{rp}"]).statistic
            shape.append({"protein_program": pp, "rna_program": RNA_NAMES[rp],
                          "n_shared_genes": len(shared), "signed_weight_rho": rho})
    save(pd.DataFrame(coverage), "rna_signature_protein_coverage")
    result = pd.DataFrame(overlap)
    result["q"] = bh(result.p)
    save(result.sort_values(["p", "overlap"], ascending=[True, False]), "protein_rna_gene_overlap")
    save(pd.DataFrame(shape), "protein_rna_weight_correlations")


@lru_cache(maxsize=None)
def permutations(n):
    # Fixed random stream and SciPy permutation_test's default 9,999 resamples.
    rng = np.random.default_rng(SEED)
    return np.array([rng.permutation(n) for _ in range(9999)])


def rank_test(a, b):
    rank_a, rank_b = [stats.rankdata(x) for x in (a, b)]
    x, y = rank_a - rank_a.mean(), rank_b - rank_b.mean()
    norm = np.linalg.norm(x)*np.linalg.norm(y)
    if norm == 0 or len(a) < 3:
        return np.nan, np.nan
    rho = x @ y / norm
    null = y[permutations(len(y))] @ x / norm
    p = (1 + np.count_nonzero(np.abs(null) >= abs(rho) - np.finfo(float).eps * len(x))) / (len(null) + 1)
    return rho, p


def assay_pairs(scores, table, group, metric, scope):
    rows = []
    for p, trait in product(scores, table):
        joined = scores[[p]].join(table[[trait]]).dropna()
        x, y = joined[p].to_numpy(), joined[trait].to_numpy()
        rho, prob = rank_test(x, y)
        # Re-estimate the patient correlation after leaving out each specimen.
        left = [stats.spearmanr(np.delete(x, i), np.delete(y, i)).statistic
                for i in range(len(x))] if len(x) > 3 and np.isfinite(rho) else []
        left = [z for z in left if np.isfinite(z)]
        rows.append(dict(protein_program=p, endpoint=trait, family=group, measure=metric, scope=scope,
                         n=len(x), rho=rho, p=prob, loo_min=min(left, default=np.nan),
                         loo_max=max(left, default=np.nan), loo_same_sign=sum(z*rho > 0 for z in left),
                         loo_n=len(left)))
    result = pd.DataFrame(rows)
    result["q"] = bh(result.p)
    return result


def cross_assay_samples(scores, scope):
    clinical = pd.read_csv(ROOT / "004-1_branch_proteomics/sample_manifest.tsv", sep="\t")
    clinical = clinical[clinical.trajectory_patient.notna()].set_index("trajectory_patient")
    sample_ids = clinical.Cohort_ID[clinical.Cohort_ID.isin(scores.index)]
    assert len(sample_ids) == 17 and sample_ids.is_unique
    scores = scores.loc[sample_ids].set_axis(sample_ids.index)
    summary = pd.read_csv(RNA / "results/patient_segment_programs.csv")
    counts = pd.read_csv(RNA / "results/patient_branch_composition.csv").query("scope=='all'").set_index("patient")
    n = counts[list(SEGMENTS)].sum(axis=1)
    fractions = counts[list(SEGMENTS)].div(n, axis=0).rename(columns=SEGMENTS)
    tables = [assay_pairs(scores, fractions, "Segment fraction", "fraction", scope)]
    for metric in ["usage", "independent score"]:
        selected = summary[(summary.scope == "all") & (summary.metric == metric)].copy()
        selected["weighted"] = selected["mean"] * selected.n_cells
        bulk = (selected.groupby(["patient", "program"]).weighted.sum() /
                selected.groupby(["patient", "program"]).n_cells.sum()).unstack().rename(columns=RNA_NAMES)
        tables.append(assay_pairs(scores, bulk, "All cell RNA programs", metric, scope))
        local = selected.loc[selected.n_cells.ge(MIN_SEGMENT)].pivot(
            index="patient", columns=["TrajectoryPath", "program"], values="mean")
        local.columns = [f"{SEGMENTS[seg]} / {RNA_NAMES[rna]}" for seg, rna in local.columns]
        tables.append(assay_pairs(scores, local, "Within segment RNA programs", metric, scope))
        if scope == "all 35 trained":
            save(bulk.rename_axis("patient"), f"matched_RNA_{metric.replace(' ', '_')}", True)
    if scope == "all 35 trained":
        save(scores.join(clinical[["Cohort_ID", "Grade_2021", "PR_Status"]]).join(fractions),
             "paired_scores_and_segment_fractions", True)
    return pd.concat(tables, ignore_index=True)


def match_programs(reference, candidate, k, name):
    a, b = weights(reference, k[0]), weights(candidate, k[1])
    common = a.columns.intersection(b.columns)
    av, bv = a[common].to_numpy(copy=True), b[common].to_numpy(copy=True)
    for v in (av, bv):
        norm = np.linalg.norm(v, axis=1, keepdims=True)
        np.divide(v, norm, out=v, where=norm > 0)
    s = av @ bv.T
    ri, ci = linear_sum_assignment(s, maximize=True)
    return pd.DataFrame({"reference": [f"Prot{a.index[i]}" for i in ri],
                         "matched": [f"Prot{b.index[j]}" for j in ci],
                         "cosine": s[ri, ci], "n_shared_channels": len(common), "fit": name})


def plot(rank, scores, associations):
    mark = int(json.loads((HERE / "selection.json").read_text())["k"])
    fig, ax = plt.subplots(1, 2, figsize=(8, 3), layout="constrained")
    for a, field, label in zip(ax, ["silhouette", "prediction_error"],
                               ["Consensus silhouette", "Reconstruction error"]):
        a.plot(rank.k, rank[field], "o-", color="#166976")
        a.axvline(mark, linestyle="--", color="#BE6040")
        a.set(xlabel="Program count", ylabel=label, xticks=rank.k)
    fig.savefig(HERE / "rank_diagnostics.png", dpi=220)
    plt.close(fig)

    relative = scores.div(scores.sum(axis=1), axis=0)
    clinical = pd.read_csv(ROOT / "004-1_branch_proteomics/sample_manifest.tsv", sep="\t").set_index("Cohort_ID")
    order = clinical.loc[relative.index].assign(grade_sort=clinical.loc[relative.index, "Grade_2021"].astype(str))
    order = order.sort_values(["grade_sort", "PR_Status"]).index
    fig, ax = plt.subplots(figsize=(12, max(3, scores.shape[1]*.55)), layout="constrained")
    img = ax.imshow(relative.loc[order].T, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set(yticks=range(scores.shape[1]), yticklabels=[PROTEIN_NAMES.get(p, p) for p in scores.columns],
           xticks=range(len(order)),
           xticklabels=order.str.removeprefix("CGGA_"), title="Protein program scores by specimen")
    ax.tick_params(axis="x", labelrotation=60)
    fig.colorbar(img, label="Fraction of fitted scores")
    fig.savefig(HERE / "protein_program_scores_heatmap.png", dpi=220)
    plt.close(fig)

    primary = associations.query("scope=='all 35 trained' and measure in ['usage','fraction']")
    primary = primary[primary.family.isin(["Segment fraction", "All cell RNA programs"])]
    heat = primary.pivot(index="endpoint", columns="protein_program", values="rho")
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    img = ax.imshow(heat, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    short = {"Prot1": "Small-molecule\nmetabolism", "Prot2": "Synaptic vesicle\ntrafficking",
             "Prot3": "RNA\nsplicing"}
    ax.set(xticks=range(len(heat.columns)), xticklabels=[short.get(p, p) for p in heat.columns],
           yticks=range(len(heat.index)), yticklabels=heat.index, title="17 matched specimens")
    for yi, xi in product(range(len(heat)), range(len(heat.columns))):
        value = heat.iloc[yi, xi]
        ax.text(xi, yi, f"{value:+.2f}", ha="center", va="center",
                color="white" if abs(value) > .62 else "#152b36", fontsize=10)
    fig.colorbar(img, label="Spearman rank correlation")
    fig.savefig(HERE / "paired_protein_RNA_correlations.png", dpi=220)
    plt.close(fig)


def run():
    k = json.loads((HERE / "selection.json").read_text())["k"]
    audit = pd.read_csv(HERE / "protein_input_audit.csv", index_col="protein_group")
    main = upstream_model("full_proteome")
    scores = pd.read_csv(HERE / "protein_program_scores.csv", index_col="sample")
    w = signed_weights(weights(main, k))
    panels, gene = annotation(w, audit)
    cross_assay_genes(panels, gene, audit)
    assays = [cross_assay_samples(scores, "all 35 trained")]
    input_qc = pd.read_csv(HERE / "sample_input_audit.csv", index_col="sample")
    save(assay_pairs(scores, input_qc, "Protein input association", "rank", "all 35 trained"),
         "protein_technical_associations")

    # Hold out all matched specimens from protein program discovery as a sensitivity.
    clinical = pd.read_csv(ROOT / "004-1_branch_proteomics/sample_manifest.tsv", sep="\t").set_index("Cohort_ID")
    fit_ids = scores.index[clinical.loc[scores.index, "trajectory_patient"].isna()]
    full, _, _, _ = load_matrix()
    scale = pd.read_csv(HERE / "training_protein_scales.csv", index_col="protein_group")
    training = full.loc[fit_ids, scale.index]
    mean, sd = training.mean(), training.std()
    obj, _ = fit(inputs_for_nmf(training, mean, sd), "unpaired_discovery", [k], SCAN)
    match = match_programs(main, obj, (k, k), "unpaired_discovery")
    held = coefficient(obj, k, inputs_for_nmf(full, mean, sd))
    held = held.rename(columns=dict(zip(match.matched, match.reference))).reindex(columns=scores.columns)
    assays.append(cross_assay_samples(held, "18 unpaired trained"))
    save(held, "unpaired_discovery_projected_scores", True)
    save(signed_weights(weights(obj, k)).rename(columns=dict(zip(match.matched, match.reference))),
         "unpaired_discovery_signed_weights", True)

    # Sensitivity to specimen-wide median abundance. This is an explicit
    # normalization variant, holding the set of complete protein groups fixed.
    centered = full.loc[:, scale.index]
    centered = centered.sub(centered.median(axis=1), axis=0)
    matrix = inputs_for_nmf(centered, centered.mean(), centered.std())
    norm_obj, _ = fit(matrix, "sample_median_centered", [k], SCAN)
    norm_match = match_programs(main, norm_obj, (k, k), "sample_median_centered")
    norm_score = coefficient(norm_obj, k, matrix).rename(
        columns=dict(zip(norm_match.matched, norm_match.reference))).reindex(columns=scores.columns)
    save(norm_score, "median_centered_program_scores", True)
    assays.append(cross_assay_samples(norm_score, "median centered"))

    rank_obj = upstream_model("rank_scan")
    adjacent = [x for x in (k-1, k+1) if 2 <= x <= 8]
    recovery = [match, norm_match] + [match_programs(main, rank_obj, (k, x), f"adjacent_k_{x}") for x in adjacent]
    save(pd.concat(recovery, ignore_index=True), "program_sensitivity_matches")
    results = pd.concat(assays, ignore_index=True)
    save(results.sort_values(["scope", "family", "q", "p"]), "paired_protein_RNA_associations")
    plot(pd.read_csv(HERE / "rank_selection.csv"), scores, results)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
