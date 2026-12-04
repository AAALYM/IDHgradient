from pathlib import Path

import anndata as ad
import infercnvpy as cnv
from gtfparse import read_gtf
import numpy as np
import pandas as pd
import scanpy as sc

def main():
    out = Path(__file__).resolve().parent
    root = out.parent / "001_qc"
    gtf = Path("C:/VisiumHD/analysis/reference/gencode.v44.primary_assembly.annotation.gtf.gz")
    filtered = ad.read_h5ad(root / "umi_2z/tumor_no_P1088_umi_2z.h5ad", backed="r")
    retained = filtered.obs_names.copy()
    filtered.file.close()
    source = ad.read_h5ad(root / "merged_seurat.h5ad", backed="r")
    # gtfparse can already return a pandas DataFrame in this environment.
    positions = read_gtf(gtf, usecols=["seqname", "feature", "start", "end", "gene_name"])
    if not isinstance(positions, pd.DataFrame):
        positions = positions.to_pandas()
    positions = positions.loc[positions.feature.eq("gene"),
                              ["gene_name", "seqname", "start", "end"]].drop_duplicates()
    positions = positions.loc[~positions.gene_name.duplicated(keep=False)].set_index("gene_name")
    positions = positions.rename(columns={"seqname": "chromosome"})
    var = source.var.copy().join(positions)
    # infercnvpy 0.6.1 indexes gene names with 2D NumPy indices.
    var.index = pd.Index(var.index.to_numpy(dtype=object), dtype=object)
    print(f"GENCODE-matched features: {var.chromosome.notna().sum()}", flush=True)
    reference_types = ["Myeloid_cells", "Lymphocyte", "B_cells", "Oligodendrocytes"]
    cohort = source.obs.loc[source.obs.patient.ne("P1088")]
    result = []
    arm_tables = []
    for sample, obs in cohort.groupby("orig.ident", observed=True):
        # 同样本非肿瘤细胞作参照，候选仅纳入 001 的截尾后细胞。
        obs = obs.loc[obs.index.isin(retained) | obs.Cell_type.isin(reference_types)].copy()
        data = ad.AnnData(source.X[source.obs_names.get_indexer(obs.index), :], obs=obs, var=var)
        sc.pp.normalize_total(data, target_sum=1e4)
        sc.pp.log1p(data)
        refs = [name for name in reference_types if name in set(obs.Cell_type)]
        print(f"{sample}: {len(obs)} cells, refs={refs}", flush=True)
        starts, matrix, _ = cnv.tl.infercnv(data, reference_key="Cell_type",
                                          reference_cat=refs, n_jobs=1, inplace=False)
        # 对零中心的 infercnvpy 信号取平方和；以同样本参照的中位数 + 3 SD 为上界。
        obs["cnv_burden"] = np.asarray(matrix.power(2).sum(axis=1)).ravel()
        ref = ~obs.index.isin(retained)
        cutoff = obs.loc[ref, "cnv_burden"].median() + 3 * obs.loc[ref, "cnv_burden"].std()
        obs["cnv_cutoff"] = cutoff
        obs["malignancy_002"] = np.select(
            [ref, obs.cnv_burden.gt(cutoff)],
            ["reference_nonmalignant", "malignant_CNV_supported"],
            default="tumor_candidate_CNV_uncertain",
        )
        # 保存各染色体平均信号供复核，分类依据为上述全基因组负荷。
        starts = sorted(starts.items(), key=lambda item: item[1])
        chrom = {}
        for (name, left), right in zip(starts, [i for _, i in starts[1:]] + [matrix.shape[1]]):
            chrom[name] = np.asarray(matrix[:, left:right].mean(axis=1)).ravel()
        arm_tables.append(pd.DataFrame(chrom, index=obs.index))
        result.append(obs[["orig.ident", "Cell_type", "cnv_burden", "cnv_cutoff", "malignancy_002"]])
        print(obs.malignancy_002.value_counts().to_dict(), flush=True)
    source.file.close()
    labels = pd.concat(result)
    labels.to_csv(out / "cell_malignancy.csv", index_label="cell")
    pd.concat(arm_tables).to_csv(out / "chromosome_mean_cnv.csv", index_label="cell")
    pd.crosstab(labels["orig.ident"], labels.malignancy_002).to_csv(out / "sample_malignancy.csv")


if __name__ == "__main__":
    main()

