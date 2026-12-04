"""Audit the frozen trajectory and run the authors' cNMF implementation."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from importlib.metadata import version
import json
import os
from pathlib import Path
from time import perf_counter
import warnings

# Limit native threads per repeat. Parallelism is over independent repeats.
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ["MPLBACKEND"] = "Agg"

import anndata as ad
from cnmf.cnmf import cNMF, compute_tpm, load_df_from_npz
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_info, threadpool_limits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SEGMENTS = ["Shared trunk", "Leaf 70", "Leaf 102"]
GRID = [6, 8, 10, 12, 15, 18, 20]  # Execution brief.
SEED = 1  # Official cNMF consensus KMeans seed; spawned streams are recorded.
CAP = 500  # Execution brief.
HVG = 2000  # Kotliar 2019 and notebook 002.
DENSITY = 0.5  # Official cNMF default; neighborhood fraction uses its default 0.30.
MAX_ITER = 400  # Kotliar 2019 Methods; cNMF uses native scikit-learn convergence.
MAIN_REPEATS = 100  # Execution brief and upstream default.
SUPPORT_REPEATS = 30  # Official cNMF README example.
SUPPORTED = "malignant_CNV_supported"
INPUT = {
    "expression": "002_single_cell/tumor_processed.h5ad",
    "segments": "003_2_trajectory/monocle_path_segments.csv",
    "time": "003_2_trajectory/monocle_cells.csv",
    "clinical": "004-1_branch_proteomics/sample_manifest.tsv",
    "support": "003_2_trajectory/protein_branch_sample_support.csv",
    "cnv": "002_single_cell/cell_malignancy.csv",
}


# Frozen roster, recorded RNA layer and patient-level WHO mapping.
def inputs(write=False):
    source = ad.read_h5ad(ROOT / INPUT["expression"], backed="r")
    counts = csr_matrix(source.layers["counts"])
    obs = source.obs[["orig.ident", "patient", "Grade", "malignancy_002"]].copy()
    obs.index.name = "cell"
    genes = source.var_names.copy()
    if write:
        example = source.X[:1].data
        print("X example (logged):", example[:5], "counts dtype:", counts.dtype, flush=True)
        assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
        assert (counts.data == np.floor(counts.data)).all()
    source.file.close()
    counts.eliminate_zeros()
    obs["umi"] = np.asarray(counts.sum(axis=1)).ravel()
    obs["genes_detected"] = counts.getnnz(axis=1)
    paths = pd.read_csv(ROOT / INPUT["segments"], index_col="cell")
    time = pd.read_csv(ROOT / INPUT["time"], index_col="cell")
    cnv = pd.read_csv(ROOT / INPUT["cnv"], index_col="cell")
    assert all(x.index.is_unique for x in [obs, paths, time, cnv])
    assert obs.index.difference(paths.index).empty and paths.index.difference(obs.index).empty
    assert obs.index.difference(time.index).empty and time.index.difference(obs.index).empty
    assert obs.index.difference(cnv.index).empty
    assert (obs.patient == paths.loc[obs.index, "patient"]).all()
    assert (obs["orig.ident"] == cnv.loc[obs.index, "orig.ident"]).all()
    assert (obs.malignancy_002 == cnv.loc[obs.index, "malignancy_002"]).all()
    assert (paths.State == time.loc[paths.index, "State"]).all()
    clinical = pd.read_csv(ROOT / INPUT["clinical"], sep="\t").dropna(subset=["trajectory_patient"])
    support = pd.read_csv(ROOT / INPUT["support"])
    keys = ["trajectory_patient", "trajectory_sample", "trajectory_grade",
            "Grade_2021", "PR_Status", "Cohort_ID"]
    clinical = clinical[keys].set_index("trajectory_patient").sort_index()
    support = support[keys].set_index("trajectory_patient").sort_index()
    assert clinical.index.is_unique and clinical.trajectory_sample.is_unique
    pd.testing.assert_frame_equal(clinical, support)
    assert clinical.index.difference(obs.patient.unique()).empty
    obs = obs.join(paths.drop(columns="patient"), validate="one_to_one")
    obs = obs.join(time.drop(columns="State"), validate="one_to_one")
    obs = obs.join(cnv[["cnv_burden", "cnv_cutoff"]], validate="one_to_one")
    obs = obs.join(clinical, on="patient", validate="many_to_one")
    assert (obs["orig.ident"] == obs.trajectory_sample).all()
    assert (obs.Grade == obs.trajectory_grade).all()
    assert obs.TrajectoryPath.value_counts().reindex(SEGMENTS).tolist() == [6420, 9937, 9587]
    obs["cnv_supported"] = obs.malignancy_002.eq(SUPPORTED)
    assert int(obs.cnv_supported.sum()) == 10477 and (obs.umi > 0).all()
    if write:
        obs.to_csv(HERE / "cell_audit.csv")
        clinical.to_csv(HERE / "patient_audit.csv")
        clinical.groupby(["Grade_2021", "PR_Status"]).size().rename("n_patients").to_csv(HERE / "grade_pr_counts.csv")
        groups = obs.groupby(["patient", "TrajectoryPath"])
        audit = groups.agg(n_cells=("umi", "size"), total_umi=("umi", "sum"),
                           median_umi=("umi", "median"), n_cnv_supported=("cnv_supported", "sum"))
        audit = audit.reindex(pd.MultiIndex.from_product(
            [clinical.index, SEGMENTS], names=["patient", "TrajectoryPath"]), fill_value=0)
        audit["n_cnv_uncertain"] = audit.n_cells - audit.n_cnv_supported
        for threshold in (20, 30):
            audit[f"at_least_{threshold}"] = audit.n_cells.ge(threshold)
            audit[f"cnv_at_least_{threshold}"] = audit.n_cnv_supported.ge(threshold)
        audit.join(clinical, on="patient").to_csv(HERE / "patient_segment_audit.csv")
    return ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=genes))


# Hamilton largest-remainder allocation with a coverage floor for nonempty segments.
def balanced(obs, stream):
    rng = np.random.default_rng(stream)
    sample = []
    for _, cells in obs.groupby("patient", sort=True):
        groups = [cells.index[cells.TrajectoryPath.eq(segment)].to_numpy() for segment in SEGMENTS]
        sizes = np.array([len(group) for group in groups])
        if len(cells) <= CAP:
            sample.extend(cells.index)
            continue
        target = CAP * sizes / sizes.sum()
        seats = np.maximum(np.floor(target).astype(int), sizes > 0)
        while seats.sum() < CAP:
            seats[np.argmax(np.where(seats < sizes, target - seats, -np.inf))] += 1
        while seats.sum() > CAP:
            seats[np.argmax(np.where(seats > (sizes > 0), seats - target, -np.inf))] -= 1
        for group, n in zip(groups, seats):
            sample.extend(rng.choice(group, n, replace=False))
    return pd.Index(sample, name="cell")


def run_object(name):
    return cNMF(output_dir=str(HERE / "fits"), name=name)


# Batch-aware Scanpy selection uses only discovery cells; cNMF owns fit and both refits.
def prepare(data, name, ks, repeats, stream, leave_out=None):
    obj = run_object(name)
    if Path(obj.paths["nmf_replicate_parameters"]).exists():
        return obj
    if leave_out is None:
        rows = balanced(data.obs, stream)
    else:
        # Keep the first draw fixed for the other patients to isolate the omission.
        roster = pd.read_csv(HERE / "fits/balanced_1/discovery_cells.csv", index_col="cell")
        rows = roster.index[roster.patient.ne(leave_out)]
    fit = data[rows].copy()
    fit.obs = fit.obs[["patient", "TrajectoryPath"]]
    fit.X = fit.X.astype(np.float32)
    fit = fit[:, np.asarray(fit.X.sum(axis=0)).ravel() > 0].copy()
    fit.obs.to_csv(HERE / "fits" / name / "discovery_cells.csv")
    fit.obs.value_counts().rename("n_fit").to_csv(HERE / "fits" / name / "discovery_contribution.csv")
    normalized = fit.copy()
    sc.pp.normalize_total(normalized, target_sum=1e4)
    sc.pp.log1p(normalized)
    sc.pp.highly_variable_genes(normalized, n_top_genes=HVG, batch_key="patient")
    panel = normalized.var_names[normalized.var.highly_variable]
    filename = HERE / "fits" / name / "selected_genes.txt"
    filename.write_text("\n".join(panel), encoding="utf-8")
    coverage = normalized.var.loc[panel, ["highly_variable_nbatches", "dispersions_norm"]].copy()
    coverage["n_patients_detected"] = np.sum([
        np.asarray(fit[fit.obs.patient.eq(p), panel].X.getnnz(axis=0)) > 0
        for p in fit.obs.patient.unique()
    ], axis=0)
    coverage.to_csv(HERE / "fits" / name / "gene_selection.csv")
    del normalized
    raw = HERE / "fits" / name / "discovery_counts.h5ad"
    fit.write_h5ad(raw)
    obj.prepare(str(raw), components=ks, n_iter=repeats, genes_file=str(filename),
                seed=int(stream.generate_state(1)[0]), max_NMF_iter=MAX_ITER)
    raw.unlink()
    return obj


def factorize(obj, workers):
    # Use the same upstream worker entry point and configuration for benchmark and scan.
    predicted = load_df_from_npz(obj.paths["nmf_replicate_parameters"])
    if all(Path(obj.paths["iter_spectra"] % (p.n_components, p.iter)).exists()
           for p in predicted.itertuples()):
        return
    norm = ad.read_h5ad(obj.paths["normalized_counts"])
    import yaml
    kwargs = yaml.safe_load(Path(obj.paths["nmf_run_parameters"]).read_text())
    # Sparse versus dense storage changes computation cost, not the NMF objective.
    t0 = perf_counter()
    args = dict(kwargs, n_components=int(predicted.iloc[0].n_components),
                random_state=int(predicted.iloc[0]["nmf_seed"]))
    obj._nmf(norm.X, args)
    sparse_seconds = perf_counter() - t0
    t0 = perf_counter()
    dense = np.ascontiguousarray(norm.X.toarray())
    obj._nmf(dense, args)
    dense_seconds = perf_counter() - t0
    matrix = dense if dense_seconds < sparse_seconds else norm.X
    print(f"{obj.name}: sparse {sparse_seconds:.2f}s, dense {dense_seconds:.2f}s; "
          f"dense matrix {dense.nbytes / 1024**2:.1f} MiB; {len(predicted)} factors", flush=True)
    del dense
    from cnmf.cnmf import save_df_to_npz

    def repeat(row):
        path = obj.paths["iter_spectra"] % (row.n_components, row.iter)
        if not Path(path).exists():
            h, _ = obj._nmf(matrix, dict(kwargs, n_components=int(row.n_components),
                                         random_state=int(row.nmf_seed)))
            save_df_to_npz(pd.DataFrame(h, columns=norm.var_names), path)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, _ in enumerate(pool.map(repeat, predicted.itertuples()), start=1):
            if i % SUPPORT_REPEATS == 0 or i == len(predicted):
                print(f"{obj.name}: {i}/{len(predicted)} restarts", flush=True)


def spectra(obj, k, key="gene_spectra_tpm"):
    return load_df_from_npz(obj.paths[key] % (k, str(DENSITY).replace(".", "_")))


def finish(obj, ks):
    path = HERE / "fits" / obj.name / "k_selection.csv"
    if path.exists():
        return pd.read_csv(path).set_index("k")
    rows = []
    for k in ks:
        cache = path.with_name(f"k_stats_{k}.json")
        if cache.exists():
            rows.append(json.loads(cache.read_text()))
            continue
        obj.combine(components=k)
        row = obj.consensus(k, show_clustering=False, skip_density_and_return_after_stats=True).stats.to_dict()
        obj.consensus(k, density_threshold=DENSITY, show_clustering=False, build_ref=False)
        density = load_df_from_npz(obj.paths["local_density_cache"] % k)
        row["n_components_retained"] = int((density.iloc[:, 0] < DENSITY).sum())
        cache.write_text(json.dumps(row))
        rows.append(row)
        print(f"{obj.name}: official consensus K={k}", flush=True)
    result = pd.DataFrame(rows).set_index("k").rename(columns={"local_density_threshold": "scan_density"})
    result.index = result.index.astype(int)
    result.to_csv(path)
    return result


# Reapply discovery TPM standard deviations and the package's final fixed-H refit.
def project(obj, k, tpm):
    panel = Path(obj.paths["nmf_genes_list"]).read_text(encoding="utf-8").splitlines()
    std = load_df_from_npz(obj.paths["tpm_stats"]).loc[panel, "__std"]
    n_fit = len(pd.read_csv(HERE / "fits" / obj.name / "discovery_cells.csv", usecols=["cell"]))
    # Upstream divides expression by sample SD and TPM spectra by population SD.
    sample_std = std.to_numpy() * np.sqrt(n_fit / (n_fit-1))
    normed = tpm[:, panel].X.multiply(1 / sample_std).tocsr()
    h = spectra(obj, k)[panel].div(std, axis=1)
    assert (std > 0).all() and np.isfinite(normed.data).all()
    u = obj.refit_usage(normed, h.to_numpy())
    total = u.sum(axis=1)
    assert (total > 0).all()
    names = [f"P{i}" for i in h.index]
    usage = pd.DataFrame(u / total[:, None], index=tpm.obs_names, columns=names)
    u = pd.DataFrame(u, index=tpm.obs_names, columns=names)
    return usage, u


def match(ref, test, ref_panel, test_panel):
    # Shared HVGs in TPM units make matches insensitive to per-fit usage scaling.
    common = sorted(set(ref_panel) & set(test_panel))
    a = ref[common].to_numpy(copy=True)
    b = test[common].to_numpy(copy=True)
    for spectra_values in (a, b):
        norms = np.linalg.norm(spectra_values, axis=1, keepdims=True)
        np.divide(spectra_values, norms, out=spectra_values, where=norms > 0)
    similarity = a @ b.T
    rows, cols = linear_sum_assignment(similarity, maximize=True)
    return pd.DataFrame({
        "reference": np.asarray(ref.index)[rows], "test": np.asarray(test.index)[cols],
        "cosine": similarity[rows, cols], "n_shared_hvgs": len(common),
    })


def fit_one(data, name, ks, repeats, stream, workers, leave_out=None):
    obj = prepare(data, name, ks, repeats, stream, leave_out)
    factorize(obj, workers)
    return obj, finish(obj, ks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["main", "repeat", "loo"])
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1)
    options = parser.parse_args()
    if not 0 <= options.shard < options.shards:
        parser.error("shard must be in [0, shards)")
    data = inputs(write=options.stage == "main")
    streams = np.random.SeedSequence(SEED).spawn(3 + data.obs.patient.nunique())
    print(datetime.now().astimezone().isoformat(), options.stage, flush=True)
    metadata = {"input": INPUT, "matrix_layer": "counts", "seed": SEED, "cap": CAP,
                "k_grid": GRID, "max_iter": MAX_ITER, "hvg": HVG, "density_threshold": DENSITY,
                "main_repeats": MAIN_REPEATS, "support_repeats": SUPPORT_REPEATS,
                "workers": options.workers, "versions": {k: version(k) for k in (
                    "cnmf", "scanpy", "numpy", "pandas", "anndata", "scipy", "scikit-learn", "matplotlib")},
                "threadpools": threadpool_info(), "started": datetime.now().astimezone().isoformat()}
    suffix = f"_{options.shard}" if options.shards > 1 else ""
    (HERE / f"environment_{options.stage}{suffix}.json").write_text(json.dumps(metadata, indent=2))
    with threadpool_limits(limits=1):
        warnings.filterwarnings("once", category=ConvergenceWarning)
        if options.stage == "main":
            fit_one(data, "balanced_1", GRID, MAIN_REPEATS, streams[0], options.workers)
        elif options.stage == "repeat":
            for i in (1, 2):
                fit_one(data, f"balanced_{i+1}", GRID, SUPPORT_REPEATS, streams[i], options.workers)
        else:
            k = json.loads((HERE / "selected_k.json").read_text())["k"]
            for i, patient in enumerate(sorted(data.obs.patient.unique())):
                if i % options.shards == options.shard:
                    fit_one(data, f"exclude_{patient}", [k], SUPPORT_REPEATS, streams[i+3], options.workers, patient)


if __name__ == "__main__":
    main()
