"""Project cNMF programs and perform patient-level analysis on the frozen trees."""

from itertools import combinations, product
import json
from pathlib import Path
import sys
from time import perf_counter

from discover import (DENSITY, GRID, HERE, ROOT, SEED, SEGMENTS, compute_tpm,
                      inputs, match, project, run_object, spectra)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits


RESULT = HERE / "results"
RESULT.mkdir(exist_ok=True)
MIN_CELLS = 30  # Execution brief; 20 is the stated sensitivity.
ALPHA = .05  # Notebook 003 and Benjamini-Hochberg decision level.
TOP = 30  # Execution brief and CARE top-gene program comparisons.
SEGMENT_COLORS = dict(zip(SEGMENTS, ["#596e86", "#007f87", "#c46a39"]))


def save(table, name, index=False):
    table.to_csv(RESULT / f"{name}.csv", index=index, encoding="utf-8-sig")


def figure(fig, name):
    fig.savefig(RESULT / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def panel(obj):
    return Path(obj.paths["nmf_genes_list"]).read_text(encoding="utf-8").splitlines()


def get_k():
    return json.loads((HERE / "selected_k.json").read_text())["k"]


def fit_matches(ref, k, run, other_k):
    other = run_object(run)
    return match(spectra(ref, k), spectra(other, other_k), panel(ref), panel(other)).assign(
        ref_k=k, other_k=other_k, run=run)


# Grade-blind selection: K error elbow, native silhouette, independent repeat recovery.
def select():
    main = run_object("balanced_1")
    ks = pd.read_csv(HERE / "fits" / main.name / "k_selection.csv").set_index("k")
    ks["scan_density_applied"] = False
    matches = pd.concat([fit_matches(main, k, run, k) for k, run in
                         product(GRID, ["balanced_2", "balanced_3"])], ignore_index=True)
    scores = matches.groupby("ref_k").cosine.agg(["median", "min"])
    ks = ks.join(scores.rename(columns={"median": "median_recovery_cosine", "min": "min_recovery_cosine"}))
    # Ask whether repeated fits reproduce between-patient expression differences in
    # each segment. These are explicit patient-average TPM profiles, not cell usages.
    data = inputs()
    data.X = data.X.astype(np.float32)
    observed = data.obs[["patient", "TrajectoryPath"]]
    groups = pd.MultiIndex.from_frame(observed)
    codes, labels = groups.factorize(sort=True)
    weights = 1 / np.bincount(codes)[codes]
    averages = csr_matrix((weights, (codes, np.arange(len(codes)))),
                          shape=(len(labels), len(codes))) @ compute_tpm(data).X
    profile_meta = pd.DataFrame(labels.tolist(), columns=observed.columns)
    profile_meta.index = pd.Index(profile_meta.patient.str.cat(profile_meta.TrajectoryPath, sep=" "),
                                 name="profile")
    from anndata import AnnData
    patient_tpm = AnnData(averages, obs=profile_meta, var=data.var.copy())
    recovery = []
    for k in GRID:
        ref, _ = project(main, k, patient_tpm)
        for run in ["balanced_2", "balanced_3"]:
            test, _ = project(run_object(run), k, patient_tpm)
            mapping = matches[(matches.ref_k == k) & matches.run.eq(run)]
            for row in mapping.itertuples():
                for segment, sub in patient_tpm.obs.groupby("TrajectoryPath"):
                    aa = ref.loc[sub.index, f"P{row.reference}"]
                    bb = test.loc[sub.index, f"P{row.test}"]
                    rho = stats.spearmanr(aa, bb).statistic if min(aa.nunique(), bb.nunique()) > 1 else np.nan
                    recovery.append((k, run, row.reference, segment, len(sub), rho))
    cross_pt = pd.DataFrame(recovery, columns=["k", "run", "reference", "TrajectoryPath", "n_patients", "rho"])
    ks["median_patient_recovery_rho"] = cross_pt.groupby("k").rho.median()
    save(cross_pt, "k_repeat_patient_recovery")
    scale = lambda x: (x - np.min(x)) / (np.max(x) - np.min(x))
    x = scale(ks.index.to_numpy())
    y = scale(ks.prediction_error.to_numpy())
    ks["error_elbow_distance"] = y[0] + (y[-1] - y[0]) * x - y
    # Borda rank-sum gives the three requested criteria equal weight, with
    # reproducibility integrating gene-weight recurrence and patient recurrence.
    columns = ["silhouette", "error_elbow_distance", "median_recovery_cosine", "median_patient_recovery_rho"]
    ranks = ks[columns].rank(ascending=False, na_option="bottom")
    ks["selection_rank_sum"] = ranks[columns[:2]].sum(axis=1) + ranks[columns[2:]].mean(axis=1)
    k = int(ks.sort_values(["selection_rank_sum", "silhouette"], ascending=[True, False]).index[0])
    (HERE / "selected_k.json").write_text(json.dumps({"k": k, "adjacent": adjacent(k)}, indent=2))
    save(ks, "k_selection", True)
    save(matches, "k_repeat_matching")
    print("Selected K", k, "\n", ks.to_string(), flush=True)
    fig, axes = plt.subplots(1, 4, figsize=(13, 3), layout="constrained")
    for axis, column, label in zip(axes, [columns[0], "prediction_error", *columns[2:]],
                                  ["Consensus silhouette", "Reconstruction error",
                                   "Repeat recovery (cosine)", "Patient-profile recovery (rho)"]):
        axis.plot(ks.index, ks[column], "o-", color="#0b6979")
        axis.axvline(k, color="#b45e39", linestyle="--")
        axis.set(xlabel="K", ylabel=label, xticks=ks.index)
    figure(fig, "k_selection")


def adjacent(k):
    ix = GRID.index(k)
    return GRID[max(0, ix-1):ix] + GRID[ix+1:ix+2]


def bh(p):
    keep = p.notna()
    adjusted = pd.Series(np.nan, index=p.index)
    if keep.any():
        adjusted.loc[keep] = stats.false_discovery_control(p[keep].to_numpy())
    return adjusted


# Exact two-sided randomization tests; Welch and paired t intervals on the mean scale.
def compare(a, b, paired=False):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if min(len(a), len(b)) < 2:
        return dict(effect=np.nan, ci_low=np.nan, ci_high=np.nan, p=np.nan)
    effect = b.mean() - a.mean()
    if paired:
        diff = b - a
        se = stats.sem(diff)
        df = len(diff) - 1
        p = stats.permutation_test((diff,), np.mean, permutation_type="samples",
                                   n_resamples=np.inf, batch=1024).pvalue
    else:
        est = stats.ttest_ind(b, a, equal_var=False).confidence_interval(1-ALPHA)
        p = stats.permutation_test((b, a), lambda x, y, axis: np.mean(x, axis)-np.mean(y, axis),
                                   n_resamples=np.inf, batch=1024).pvalue
        if not np.isfinite(est.low) and np.ptp(np.r_[a, b]) == 0:
            est = (effect, effect)
        return dict(effect=effect, ci_low=est[0], ci_high=est[1], p=p)
    margin = stats.t.ppf(1 - ALPHA/2, df) * se
    return dict(effect=effect, ci_low=effect-margin, ci_high=effect+margin, p=p)


def pr_permutation(frame):
    # Within-PR exchangeability; overlap weights are proportional to Group x PR information.
    distributions, observed, weights = [], [], []
    for _, sub in frame.groupby("pr"):
        x = sub.value.to_numpy()
        test = sub.grade.eq("G4").to_numpy()
        n1, n0 = test.sum(), (~test).sum()
        if min(n1, n0) == 0:
            continue
        sums = np.array([x[list(ix)].sum() for ix in combinations(range(len(x)), n1)])
        distributions.append(sums/n1 - (x.sum()-sums)/n0)
        observed.append(x[test].mean()-x[~test].mean())
        weights.append(n1*n0/len(x))
    if not weights:
        return np.nan, np.nan, 0
    average = np.average(observed, weights=weights)
    null = np.average(np.array(list(product(*distributions))), axis=1, weights=weights)
    p = np.mean((np.abs(null) >= abs(average)) | np.isclose(np.abs(null), abs(average)))
    return average, p, len(weights)


def patient_tables(obs, matrix, scope, metric):
    keys = ["patient", "TrajectoryPath"]
    joined = obs[keys].join(matrix)
    grouped = joined.groupby(keys)
    mean = grouped[matrix.columns].mean()
    med = grouped[matrix.columns].median()
    n = grouped.size()
    pts = obs[["patient", "Grade_2021", "PR_Status", "Grade"]].drop_duplicates().set_index("patient")
    table = mean.stack().rename("mean").to_frame().join(med.stack().rename("median"))
    table.index = table.index.set_names([*keys, "program"])
    table = table.join(n.rename("n_cells")).reset_index().join(pts, on="patient")
    return table.assign(scope=scope, metric=metric)


def grade_analysis(summary, obs, comparisons=True):
    clin = obs[["patient", "Grade_2021", "PR_Status"]].drop_duplicates().set_index("patient")
    grade_rows, loo_rows, desc, paired_rows = [], [], [], []

    def grade_test(family, feature, values, scope, metric, threshold):
        frame = values.rename("value").to_frame().join(clin)
        frame = frame.dropna(subset="value").rename(columns={"Grade_2021": "grade", "PR_Status": "pr"})
        key = dict(scope=scope, metric=metric, threshold=threshold, family=family, feature=feature)
        for g, sample in frame.groupby("grade"):
            desc.append(dict(key, grade=g, n=len(sample), mean=sample.value.mean(),
                             median=sample.value.median(), patients=",".join(sample.index)))
        frame = frame[frame.grade.isin(["G2", "G4"])]
        a = frame.loc[frame.grade.eq("G2"), "value"]
        b = frame.loc[frame.grade.eq("G4"), "value"]
        effect_pr, p_pr, n_pr = pr_permutation(frame)
        test = compare(a, b)
        grade_rows.append(dict(key, n_g2=len(a), n_g4=len(b), **test,
                               pr_effect=effect_pr, pr_p=p_pr, pr_overlap_strata=n_pr,
                               excluded_g2g4=",".join(clin.index[clin.Grade_2021.isin(["G2", "G4"])].difference(frame.index))))
        for held in frame.index:
            g2 = a.drop(held, errors="ignore")
            g4 = b.drop(held, errors="ignore")
            loo_rows.append(dict(key, omitted_patient=held, effect=g4.mean()-g2.mean(),
                                 n_g2=len(g2), n_g4=len(g4)))

    for scope, scope_obs in [("all", obs), ("CNV supported", obs[obs.cnv_supported])]:
        n = pd.crosstab(scope_obs.patient, scope_obs.TrajectoryPath).reindex(
            index=clin.index, columns=SEGMENTS, fill_value=0)
        if comparisons:
            for denominator, totals in [("all cells", n.sum(axis=1)), ("two branches", n[SEGMENTS[1:]].sum(axis=1))]:
                for leaf in SEGMENTS[1:]:
                    grade_test("A composition", f"{leaf} / {denominator}",
                               n[leaf].div(totals.where(totals.gt(0))), scope, "fraction", 0)

    groups = [] if summary is None else summary.groupby(["scope", "metric", "program"])
    for (scope, metric, program), sub in groups:
        counts = sub.pivot(index="patient", columns="TrajectoryPath", values="n_cells").reindex(columns=SEGMENTS)
        values = sub.pivot(index="patient", columns="TrajectoryPath", values="mean").reindex(columns=SEGMENTS)
        for threshold in [MIN_CELLS, 20]:
            available = values.where(counts.ge(threshold))
            differences = available[SEGMENTS[2]] - available[SEGMENTS[1]]
            for leaf in SEGMENTS[1:]:
                grade_test("B within branch", f"{program} | {leaf}", available[leaf], scope, metric, threshold)
            grade_test("C branch difference", program, differences, scope, metric, threshold)
            paired = available.dropna(subset=SEGMENTS[1:])
            paired_rows.append(dict(scope=scope, metric=metric, threshold=threshold, program=program,
                                    n=len(paired), excluded=",".join(clin.index.difference(paired.index)),
                                    **compare(paired[SEGMENTS[1]], paired[SEGMENTS[2]], paired=True)))
    grade = pd.DataFrame(grade_rows)
    pair = pd.DataFrame(paired_rows)
    grade["q"] = grade.groupby(["scope", "metric", "threshold", "family"]).p.transform(bh)
    grade["pr_q"] = grade.groupby(["scope", "metric", "threshold", "family"]).pr_p.transform(bh)
    if not pair.empty:
        pair["q"] = pair.groupby(["scope", "metric", "threshold"]).p.transform(bh)
    return grade, pair, pd.DataFrame(loo_rows), pd.DataFrame(desc)


# Use fixed top genes and Scanpy's native expression-control score.
def expression_score(data, top):
    expr = data.copy()
    expr.X = expr.X.astype(np.float32)
    expr = expr[:, np.asarray(expr.X.sum(axis=0)).ravel() > 0].copy()
    sc.pp.normalize_total(expr, target_sum=1e4)
    sc.pp.log1p(expr)
    for p, genes in top.groupby("program"):
        sc.tl.score_genes(expr, genes.gene.tolist(), score_name=p, random_state=SEED)
    return expr.obs[top.program.unique().tolist()].copy()


def annotate(obj, k, data):
    # Positive gene weights from the official regression spectra define the ranked panels.
    from openpyxl import load_workbook

    tpm = spectra(obj, k)
    z = spectra(obj, k, "gene_spectra_score")
    wide = pd.concat({"tpm_weight": tpm.T, "gene_score": z.T}, axis=1)
    wide.columns = [f"{stat}_P{p}" for stat, p in wide.columns]
    wide["patients_detected"] = np.sum([
        data[data.obs.patient.eq(p), wide.index].X.getnnz(axis=0) > 0 for p in data.obs.patient.unique()
    ], axis=0)
    wide.index.name = "gene"
    save(wide, "program_gene_weights", True)
    top = pd.concat([z.loc[i].nlargest(50).rename("gene_score").rename_axis("gene").reset_index()
                     .assign(program=f"P{i}", rank=np.arange(1, 51)) for i in z.index])
    save(top, "top50_genes")
    top30 = top[top["rank"].le(TOP)]
    save(top30, "top30_genes")

    def gmt(path):
        with path.open(encoding="utf-8") as handle:
            return {f[0]: set(f[2:]) for f in (line.rstrip().split("\t") for line in handle)}

    care = ROOT / "006_external_validation/data/care/41586_2026_10612_MOESM3_ESM.xlsx"
    book = load_workbook(care, read_only=True, data_only=True)
    rows = iter(book["SupplementaryTable4"].values)
    next(rows)
    headers = next(rows)
    care_sets = {str(name): {str(g) for g in col if g} for name, col in zip(headers, zip(*rows)) if name}
    book.close()
    markers = pd.read_csv(ROOT / "003_trajectory/state_markers.csv")
    lists = {
        "GO BP": gmt(ROOT / "003_trajectory/pathways/go_bp.gmt"),
        "Reactome": gmt(HERE / "c2.cp.reactome.v2026.2.Hs.symbols.gmt"),
        "Hallmark": gmt(HERE / "h.all.v2026.2.Hs.symbols.gmt"),
        "Chromosome bands": gmt(HERE / "c1.all.v2026.2.Hs.symbols.gmt"),
        "CARE IDHmut": care_sets,
        "Tang IDHmut": {p: set(sub.gene) for p, sub in markers.groupby("program")},
    }
    genes = set(z.columns)
    annotations = []
    for library, gene_sets in lists.items():
        filtered = {term: gene_set & genes for term, gene_set in gene_sets.items()}
        filtered = {term: gene_set for term, gene_set in filtered.items() if gene_set}
        for prog, group in top30.groupby("program"):
            query = set(group.gene)
            for term, gene_set in filtered.items():
                overlap = query & gene_set
                p = stats.hypergeom.sf(len(overlap)-1, len(genes), len(gene_set), len(query))
                annotations.append((library, prog, term, len(gene_set), len(overlap),
                                    len(overlap)/len(query | gene_set), ",".join(sorted(overlap)), p))
    enriched = pd.DataFrame(annotations, columns=[
        "library", "program", "term", "n_in_background", "n_overlap", "jaccard", "genes", "p"])
    enriched["q"] = enriched.groupby("library").p.transform(bh)
    save(enriched.sort_values(["library", "program", "q", "p"]), "program_enrichment")
    candidates = {"CCS", "FSTL4", "GRM5", "NLGN1"}
    ranked = z.rank(ascending=False, axis=1, method="min")
    rows = []
    for gene, prog in product(sorted(candidates), z.index):
        if gene in z:
            rows.append(dict(gene=gene, program=f"P{prog}", gene_score=z.loc[prog, gene],
                             rank=ranked.loc[prog, gene], tpm_weight=tpm.loc[prog, gene]))
    save(pd.DataFrame(rows), "candidate_gene_ranks")
    return top30, enriched


def patient_correlations(obs, usage, covariates, group_keys):
    out = []
    frame = obs.join(usage)
    for key, sub in frame.groupby(group_keys):
        group = dict(zip(group_keys, key if isinstance(key, tuple) else [key]))
        for p, cov in product(usage, covariates):
            valid = sub[[p, cov]].dropna()
            correlation = (stats.spearmanr(valid[p], valid[cov]).statistic
                           if len(valid) >= MIN_CELLS and valid.nunique().min() > 1 else np.nan)
            out.append(dict(group, program=p, covariate=cov, n=len(valid), rho=correlation))
    return pd.DataFrame(out)


def time_and_technical(obs, usage, raw):
    # Fixed-tree comparison by barcode, plus the old branch labels specific to that tree.
    old = pd.read_csv(ROOT / "003_trajectory/cell_trajectory.csv", index_col="cell")
    assert old.index.is_unique and obs.index.difference(old.index).empty
    legacy = pd.read_csv(ROOT / "004-1_branch_proteomics/branch_cell_inputs.csv", index_col="cell")
    assert legacy.index.is_unique and obs.index.difference(legacy.index).empty
    frame = obs.join(old[["monocle_pseudotime", "AC_like", "OC_like", "MES_like", "NPC_like", "cycling"]])
    frame = frame.join(legacy[["branch_class"]])
    technical = patient_correlations(frame, usage, [
        "umi", "genes_detected", "cnv_burden", "AC_like", "OC_like", "MES_like", "NPC_like", "cycling"
    ], ["patient"])
    save(technical, "patient_program_technical_state_rho")
    save(technical.groupby(["program", "covariate"]).rho.agg(["median", "min", "max", "count"]),
         "program_technical_state_summary", True)
    total = raw.groupby(obs.patient).sum()
    weighted = total.div(total.sum(axis=0), axis=1).stack().rename("fraction_of_program_coefficients")
    weighted.index.names = ["patient", "program"]
    patient_contribution = weighted.reset_index()
    patient_contribution["fraction_of_cells"] = patient_contribution.patient.map(obs.patient.value_counts(normalize=True))
    patient_contribution["enrichment_vs_cells"] = (
        patient_contribution.fraction_of_program_coefficients / patient_contribution.fraction_of_cells)
    save(patient_contribution, "patient_program_contribution")
    save(patient_correlations(frame, usage, ["monocle_pseudotime"], ["patient"]), "uncorrected_tree_program_rho")
    save(frame.join(usage).groupby(["patient", "branch_class"])[list(usage)].agg(["mean", "size"]),
         "uncorrected_tree_branch_usage", True)
    legacy_rows = []
    old_branch = frame[frame.branch_class.isin(["state6", "state7"])].join(usage)
    for threshold in (MIN_CELLS, 20):
        n_old = pd.crosstab(old_branch.patient, old_branch.branch_class)
        retained = n_old.index[n_old[["state6", "state7"]].ge(threshold).all(axis=1)]
        means = old_branch[old_branch.patient.isin(retained)].groupby(["patient", "branch_class"])
        for p in usage:
            m = means[p].mean().unstack().reindex(columns=["state6", "state7"])
            legacy_rows.append(dict(program=p, threshold=threshold, n=len(m),
                                    **compare(m.state6, m.state7, paired=True)))
    legacy_results = pd.DataFrame(legacy_rows)
    legacy_results["q"] = legacy_results.groupby("threshold").p.transform(bh)
    save(legacy_results, "uncorrected_tree_paired_state7_minus_state6")
    rows, binned, ordering = [], [], []
    for scope, current in [("all", frame), ("CNV supported", frame[frame.cnv_supported])]:
        rho = patient_correlations(current, usage, ["Pseudotime"], ["patient", "TrajectoryPath"])
        rows.append(rho.assign(scope=scope))
        for keys, sub in current.groupby(["patient", "TrajectoryPath"]):
            ordering.append(dict(patient=keys[0], TrajectoryPath=keys[1], scope=scope,
                                 n_cells=len(sub), rho=stats.spearmanr(
                                     sub.Pseudotime, sub.monocle_pseudotime).statistic))
            if len(sub) >= MIN_CELLS:
                # Existing notebook 003 deciles: ties are represented by equal midranks.
                quantile = np.ceil(sub.Pseudotime.rank(pct=True)*10).astype(int).rename("decile")
                averages = usage.loc[sub.index].groupby(quantile).mean()
                binned.append(averages.assign(patient=keys[0], TrajectoryPath=keys[1], scope=scope))
    save(pd.concat(rows), "corrected_tree_patient_trends")
    save(pd.DataFrame(ordering), "fixed_tree_order_agreement")
    bins = pd.concat(binned).reset_index()
    save(bins, "patient_pseudotime_deciles")
    return bins


def draw(summary, grade, pair, bins, usage, obs):
    programs = list(usage.columns)
    main = summary.query("scope == 'all' and metric == 'usage'")
    heat = main.groupby(["program", "TrajectoryPath"])["mean"].mean().unstack().reindex(index=programs, columns=SEGMENTS)
    fig, ax = plt.subplots(figsize=(6, max(3, len(programs)*.35)), layout="constrained")
    img = ax.imshow(heat.to_numpy()*100, cmap="Blues", aspect="auto")
    ax.set(xticks=range(len(SEGMENTS)), xticklabels=SEGMENTS, yticks=range(len(programs)), yticklabels=programs)
    fig.colorbar(img, ax=ax, label="Mean usage (%)")
    figure(fig, "segment_usage_heatmap")

    n = pd.crosstab(obs.patient, obs.TrajectoryPath).reindex(columns=SEGMENTS)
    clin = obs[["patient", "Grade_2021"]].drop_duplicates().set_index("patient")
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True, layout="constrained")
    for ax, denominator, total in zip(axes, ["All candidate cells", "Two branches"],
                                     [n.sum(axis=1), n[SEGMENTS[1:]].sum(axis=1)]):
        for i, leaf in enumerate(SEGMENTS[1:]):
            y = n[leaf]/total*100
            x = clin.loc[y.index, "Grade_2021"].map({"G2": 0, "G3": 1, "G4": 2})
            ax.scatter(x + (i-.5)/5, y, label=leaf, color=SEGMENT_COLORS[leaf], alpha=.75)
        ax.set(title=denominator, xticks=[0,1,2], xticklabels=["G2","G3","G4"], ylabel="Cells in branch (%)")
    axes[-1].legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    figure(fig, "patient_branch_composition")

    cols = 3
    rows = int(np.ceil(len(programs)/cols))
    for kind in ["grade", "pseudotime"]:
        fig, axes = plt.subplots(rows, cols, figsize=(10, rows*2.65), squeeze=False, layout="constrained")
        for ax, p in zip(axes.flat, programs):
            for i, leaf in enumerate(SEGMENTS):
                color = SEGMENT_COLORS[leaf]
                if kind == "grade" and i:
                    sub = main[(main.program == p) & (main.TrajectoryPath == leaf) & (main.n_cells >= MIN_CELLS)]
                    x = sub.Grade_2021.map({"G2": 0, "G3": 1, "G4": 2})
                    ax.scatter(x+(i-1.5)/5, 100*sub["mean"], s=20, c=color, label=leaf, alpha=.8)
                elif kind == "pseudotime":
                    sub = bins[(bins.scope == "all") & (bins.TrajectoryPath == leaf)]
                    grouped = sub.groupby("decile")[p]
                    center = 100*grouped.mean()
                    sem = 100*grouped.sem()
                    ax.plot(center.index, center, color=color, label=leaf)
                    ax.fill_between(center.index, center-sem, center+sem, color=color, alpha=.15)
            ax.set(title=p, ylabel="Usage (%)")
            if kind == "grade":
                ax.set(xticks=[0,1,2], xticklabels=["G2","G3","G4"])
            else:
                ax.set(xlabel="Within-patient segment decile")
        for ax in list(axes.flat)[len(programs):]:
            ax.set_visible(False)
        handles, labels = axes.flat[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="outside upper center", ncol=len(labels), frameon=False)
        figure(fig, f"patient_{kind}_programs")

    d = pair.query("metric == 'usage' and threshold == 30")
    p = d.pivot(index="program", columns="scope", values="effect").reindex(programs).mul(100)
    fig, ax = plt.subplots(figsize=(6, max(3.5, len(programs)*.38)), layout="constrained")
    y = np.arange(len(p))
    ax.axvline(0, color=".8")
    ax.hlines(y, p["all"], p["CNV supported"], color=".7")
    for scope, offset, color in [("all", -.1, "#007f87"), ("CNV supported", .1, "#c46a39")]:
        ax.scatter(p[scope], y+offset, color=color, label=scope)
    ax.set(xlabel="Leaf 102 minus Leaf 70 (percentage points)", yticks=y, yticklabels=p.index)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    figure(fig, "cnv_branch_sensitivity")

    primary = grade.query("metric == 'usage' and threshold == 30 and family == 'B within branch'")
    fig, axes = plt.subplots(1, 2, figsize=(10, max(3.8, len(programs)*.4)),
                             sharey=True, layout="constrained")
    for ax, leaf in zip(axes, SEGMENTS[1:]):
        ax.axvline(0, color=".8")
        for scope, offset, color in [("all", -.13, "#007f87"), ("CNV supported", .13, "#c46a39")]:
            sub = primary[(primary.scope == scope) & primary.feature.str.endswith(leaf)].copy()
            sub.index = sub.feature.str.split(" ", n=1).str[0]
            sub = sub.reindex(programs)
            errs = [sub.effect-sub.ci_low, sub.ci_high-sub.effect]
            ax.errorbar(100*sub.effect, y+offset, xerr=100*np.array(errs),
                        fmt="o", color=color, label=scope, capsize=2)
        ax.set(title=leaf, xlabel="G4 minus G2 (percentage points)", yticks=y, yticklabels=programs)
    axes[-1].legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    figure(fig, "cnv_grade_sensitivity")


def analysis():
    k = get_k()
    obj = run_object("balanced_1")
    data = inputs()
    data.X = data.X.astype(np.float32)
    tpm = compute_tpm(data)
    print("Fixed program projection", k, flush=True)
    usage, raw = project(obj, k, tpm)
    for m, title in [(usage, "all_cell_usage"), (raw, "all_cell_unclosed_usage")]:
        m.index.name = "cell"
        m.to_csv(RESULT / f"{title}.csv.gz", compression="gzip")
    # Primary spectrum and its exact discovery scaling are both needed to project.
    save(spectra(obj, k, "consensus_spectra"), "consensus_discovery_spectra", True)
    from cnmf.cnmf import load_df_from_npz
    save(load_df_from_npz(obj.paths["tpm_stats"]).loc[panel(obj)], "projection_gene_scale", True)
    print("Annotation and control-gene scores", flush=True)
    top, _ = annotate(obj, k, data)
    score = expression_score(data, top)
    score.to_csv(RESULT / "all_cell_expression_scores.csv.gz", compression="gzip", index_label="cell")
    summary = pd.concat([
        patient_tables(obs, matrix.loc[obs.index], scope, metric)
        for scope, obs in [("all", data.obs), ("CNV supported", data.obs[data.obs.cnv_supported])]
        for metric, matrix in [("usage", usage), ("independent score", score)]
    ], ignore_index=True)
    save(summary, "patient_segment_programs")
    counts = pd.concat([pd.crosstab(o.patient, o.TrajectoryPath).assign(scope=s) for s, o in
                        [("all", data.obs), ("CNV supported", data.obs[data.obs.cnv_supported])]])
    for leaf in SEGMENTS[1:]:
        counts[f"{leaf} / all"] = counts[leaf]/counts[SEGMENTS].sum(axis=1)
        counts[f"{leaf} / branches"] = counts[leaf]/counts[SEGMENTS[1:]].sum(axis=1)
    save(counts, "patient_branch_composition", True)
    grade, pair, loo, desc = grade_analysis(summary, data.obs)
    for table, name in zip([grade, pair, loo, desc],
                           ["grade_associations", "paired_branches", "grade_fixed_spectra_LOO", "grade_group_description"]):
        save(table, name)
    bins = time_and_technical(data.obs, usage, raw)
    draw(summary, grade, pair, bins, usage, data.obs)
    print("Projecting adjacent K and independent balanced fits", flush=True)
    alternatives = [("balanced_1", alt) for alt in adjacent(k)] + [("balanced_2", k), ("balanced_3", k)]
    compare_alternatives(obj, k, alternatives, tpm, data.obs)


def compare_alternatives(main, k, alternatives, tpm, obs, fixed=None):
    matches, paired, grade, held_out_rows, concordance = [], [], [], [], []
    for run, alt in alternatives:
        obj = run_object(run)
        mapping = fit_matches(main, k, run, alt)
        matches.append(mapping)
        excluded = run.removeprefix("exclude_") if run.startswith("exclude_") else None
        cohort = obs if excluded is None else obs[obs.patient.eq(excluded)]
        u, _ = project(obj, alt, tpm[cohort.index])
        u = u.rename(columns={f"P{r.test}": f"ref_P{r.reference}" for r in mapping.itertuples()})
        u = u[[p for p in u if p.startswith("ref_")]]
        u.columns = u.columns.str.removeprefix("ref_")
        s = patient_tables(cohort, u, "all", "usage")
        if excluded is not None:
            held_out_rows.append(s.assign(run=run, k=alt))
            for segment, subset in [("All segments", cohort), *cohort.groupby("TrajectoryPath")]:
                for program in u:
                    ref = fixed.loc[subset.index, program]
                    held = u.loc[subset.index, program]
                    rho = (stats.spearmanr(ref, held).statistic if len(subset) >= MIN_CELLS
                           and min(ref.nunique(), held.nunique()) > 1 else np.nan)
                    concordance.append(dict(patient=excluded, TrajectoryPath=segment, program=program,
                                            n=len(subset), primary_mean=ref.mean(), held_out_mean=held.mean(),
                                            rho=rho))
        else:
            g, p, _, _ = grade_analysis(s, obs, comparisons=False)
            paired.append(p.assign(run=run, k=alt))
            grade.append(g.assign(run=run, k=alt))
        print(f"Compared {run} K={alt}", flush=True)
    prefix = "rediscovery_LOO" if held_out_rows else "sampling_adjacent"
    save(pd.concat(matches), f"{prefix}_matches")
    if held_out_rows:
        save(pd.concat(held_out_rows), "rediscovery_LOO_held_out_usage")
        save(pd.DataFrame(concordance), "rediscovery_LOO_held_out_agreement")
    else:
        save(pd.concat(grade), "sampling_adjacent_grade")
        save(pd.concat(paired), "sampling_adjacent_paired")


def recovery():
    k = get_k()
    obs = pd.read_csv(HERE / "cell_audit.csv", index_col="cell")
    data = inputs()
    data.X = data.X.astype(np.float32)
    alternatives = [(f"exclude_{p}", k) for p in sorted(obs.patient.unique())]
    fixed = pd.read_csv(RESULT / "all_cell_usage.csv.gz", index_col="cell")
    compare_alternatives(run_object("balanced_1"), k, alternatives, compute_tpm(data), obs, fixed)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        start = perf_counter()
        {"select": select, "analysis": analysis, "recovery": recovery}[sys.argv[1]]()
        print(f"{sys.argv[1]} elapsed: {perf_counter()-start:.1f}s", flush=True)
