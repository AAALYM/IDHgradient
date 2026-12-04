"""Blind consensus factorization of the CGGA whole-tissue protein matrix."""

from datetime import datetime
from importlib.metadata import version
from pathlib import Path
import json
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["MPLBACKEND"] = "Agg"

from cnmf.cnmf import cNMF, get_mean_var, load_df_from_npz, save_df_to_npz
from anndata import AnnData
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MATRIX = ROOT / "CGGA_IDH_A_Proteomics_MS_Abundance_20250915.txt"
GRID = list(range(2, 9))  # Wang et al., Cancer Cell 2021, NMF rank survey.
SCAN = 50  # Wang et al. rank survey.
REFIT = 200  # Wang et al. selected rank refit.
MAX_ITER = 400  # Kotliar et al. cNMF Methods; exact upstream coordinate descent.
SEED = 1  # Upstream consensus KMeans seed, also used to seed this run.
DENSITY = .5  # Upstream cNMF outlier criterion, upstream neighborhood 0.30.
LOW_VAR = .05  # Wang et al. remove bottom fifth percentile of feature SD.


def save(df, name, index=False):
    df.to_csv(HERE / f"{name}.csv", index=index, encoding="utf-8-sig")


# Log2 positive abundances, keep complete protein groups and split each protein's
# standardized high and low expression into nonnegative channels (Wang et al.).
def load_matrix(samples=None, keep_all=False):
    raw = pd.read_csv(MATRIX, sep="\t").set_index("Protein.Group")
    annotation = raw.pop("Genes")
    if samples is not None:
        raw = raw[samples]
    data = np.log2(raw.where(raw > 0)).T
    complete = data.dropna(axis=1)
    sd = complete.std()
    selected = sd.gt(0) if keep_all else sd.ge(sd.quantile(LOW_VAR)) & sd.gt(0)
    standard = complete.loc[:, selected]
    mean = standard.mean()
    deviation = standard.std()
    protein_audit = pd.DataFrame({"gene_annotation": annotation, "n_quantified": data.count(),
                                  "complete": data.notna().all(), "fitted": annotation.index.isin(standard.columns)})
    return data, mean, deviation, protein_audit


def inputs_for_nmf(data, mean, sd):
    z = (data[mean.index] - mean) / sd
    return pd.concat([z.clip(lower=0).add_prefix("high:"),
                      (-z).clip(lower=0).add_prefix("low:")], axis=1)


def upstream_model(name):
    return cNMF(str(HERE / "fits"), name)


def fit(matrix, name, ranks, n):
    # Use the upstream count-matrix solver and consensus on the protein channels
    # directly. There is no library-size transform or TPM refit for bulk proteins.
    obj = upstream_model(name)
    out = HERE / "fits" / name / "run_stats.csv"
    if out.exists():
        return obj, pd.read_csv(out).set_index("k")
    arr = AnnData(matrix)
    obj.save_norm_counts(arr)
    arr.write_h5ad(obj.paths["tpm"])
    means, var = get_mean_var(matrix.to_numpy())
    save_df_to_npz(pd.DataFrame({"__mean": means, "__std": np.sqrt(var)},
                              index=matrix.columns), obj.paths["tpm_stats"])
    reps, params = obj.get_nmf_iter_params(ks=ranks, n_iter=n, random_state_seed=SEED,
                                          beta_loss="frobenius", max_iter=MAX_ITER)
    obj.save_nmf_iter_params(reps, params)
    obj.factorize(skip_completed_runs=True)
    obj.combine(components=ranks)
    records = []
    for k in ranks:
        stat = obj.consensus(k, show_clustering=False,
                             skip_density_and_return_after_stats=True).stats.to_dict()
        obj.consensus(k, density_threshold=DENSITY, show_clustering=False,
                      build_ref=False, refit_usage=False)
        density = load_df_from_npz(obj.paths["local_density_cache"] % k)
        records.append({"k": k, "silhouette": stat["silhouette"],
                        "prediction_error": stat["prediction_error"],
                        "n_retained": int(density.iloc[:, 0].lt(DENSITY).sum())})
    results = pd.DataFrame(records).set_index("k")
    results.to_csv(out)
    return obj, results


def weights(obj, k):
    return load_df_from_npz(obj.paths["consensus_spectra"] % (k, "0_5"))


def coefficient(obj, k, matrix):
    w = weights(obj, k)
    return pd.DataFrame(obj.refit_usage(matrix.to_numpy(), w.to_numpy()),
                        index=matrix.index.rename("sample"), columns=[f"Prot{i}" for i in w.index])


def run():
    data, mean, sd, audit = load_matrix()
    save(audit.rename_axis("protein_group"), "protein_input_audit", True)
    save(pd.DataFrame({"n_quantified": data.count(axis=1),
                       "median_log2": data.median(axis=1)}).rename_axis("sample"),
         "sample_input_audit", True)
    x = inputs_for_nmf(data, mean, sd)
    print(f"Blind input: {x.shape[0]} specimens, {len(mean)} protein groups", flush=True)
    _, ranks = fit(x, "rank_scan", GRID, SCAN)
    # cNMF stability versus error; equal rank sum combines silhouette and the
    # normalized distance from the endpoint chord (Satopaa et al. elbow heuristic).
    abscissa = (ranks.index - min(ranks.index)) / (max(ranks.index) - min(ranks.index))
    y = (ranks.prediction_error - ranks.prediction_error.min()) / np.ptp(ranks.prediction_error)
    ranks["error_elbow"] = y.iloc[0] + (y.iloc[-1]-y.iloc[0])*abscissa - y
    ranks["rank_sum"] = ranks[["silhouette", "error_elbow"]].rank(ascending=False).sum(axis=1)
    k = int(ranks.sort_values(["rank_sum", "silhouette"], ascending=[True, False]).index[0])
    save(ranks, "rank_selection", True)
    print(ranks.to_string(), "\nSelected rank", k, flush=True)
    obj, _ = fit(x, "full_proteome", [k], REFIT)
    save(weights(obj, k), "nonnegative_protein_channel_weights", True)
    save(coefficient(obj, k, x), "protein_program_scores", True)
    save(pd.DataFrame({"training_mean_log2": mean, "training_sd_log2": sd}).rename_axis("protein_group"),
         "training_protein_scales", True)
    (HERE / "selection.json").write_text(json.dumps({"k": k, "grid": GRID, "scan_restarts": SCAN,
        "selected_restarts": REFIT, "seed": SEED, "max_iterations": MAX_ITER,
        "timestamp": datetime.now().astimezone().isoformat(), "versions": {
            p: version(p) for p in ("cnmf", "scikit-learn", "anndata", "numpy", "pandas", "scipy")}}, indent=2))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
