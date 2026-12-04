from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

out = Path(__file__).resolve().parent
qc = pd.read_csv(out.parent / "cell_qc.csv", index_col="cell")
tumor = qc.loc[qc.patient.ne("P1088") & qc.Cell_type.eq("Tumor_cells")].copy()
tumor["removed"] = False
summaries = []
fig, axes = plt.subplots(5, 4, figsize=(15, 12), layout="constrained")
for ax, (sample, cells) in zip(axes.flat, tumor.groupby("orig.ident")):
    umi = cells.total_counts
    # 两种分布都固定 loc=0，通过 AIC 选择，取单侧 2z 等价分位数。
    fits = [dist(*dist.fit(umi, floc=0)) for dist in (stats.gamma, stats.lognorm)]
    fit = min(fits, key=lambda model: 2 * 2 - 2 * model.logpdf(umi).sum())
    cutoff = fit.isf(stats.norm.sf(2))
    remove = umi.gt(cutoff)
    tumor.loc[cells.index, "removed"] = remove
    retained = umi[~remove]
    summaries.append({
        "sample": sample, "model": fit.dist.name, "cutoff_umi": cutoff,
        "before_n": len(umi), "after_n": len(retained), "removed_n": int(remove.sum()),
        "before_median": umi.median(), "after_median": retained.median(),
        "before_max": umi.max(), "after_max": retained.max(),
    })
    # 两条曲线共用从过滤前数据计算的 Freedman–Diaconis 分箱与坐标。
    bins = np.histogram_bin_edges(umi, bins="fd")
    ax.hist(umi, bins=bins, density=True, histtype="step", color="#52606D", label="Before")
    ax.hist(retained, bins=bins, density=True, histtype="step", color="#087E8B", label="After")
    if cutoff < umi.max():
        ax.axvline(cutoff, color="#B24D32", linestyle=":", label="2z cutoff")
    ax.set(xlim=(bins[0], bins[-1]), title=f"{sample}  |  removed {remove.sum():,}")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
for ax in list(axes.flat)[len(summaries):]:
    ax.set_axis_off()
handles, labels = axes.flat[0].get_legend_handles_labels()
axes.flat[len(summaries)].legend(handles, labels, loc="center", frameon=False)
fig.supxlabel("UMI per tumor cell")
fig.supylabel("Density")
fig.savefig(out / "umi_before_after_by_sample.png", dpi=160)
plt.close(fig)

before = tumor.total_counts
after = tumor.loc[~tumor.removed, "total_counts"]
fig, (ax, tail) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
bins = np.histogram_bin_edges(before, bins="fd")
for x, label, color in ((before, "Before", "#52606D"), (after, "After", "#087E8B")):
    ax.hist(x, bins=bins, density=True, histtype="step", color=color, label=label)
    values, frequency = np.unique(x, return_counts=True)
    survival = np.cumsum(frequency[::-1])[::-1] / len(x)
    tail.step(values, survival, where="pre", color=color, label=label)
ax.set(xlabel="UMI per tumor cell", ylabel="Density", title="UMI distribution")
tail.set(xlabel="UMI per tumor cell", ylabel="Fraction at or above UMI", yscale="log",
         title="Upper tail")
ax.legend(frameon=False)
fig.savefig(out / "umi_before_after_cohort.png", dpi=160)
plt.close(fig)

summary = pd.DataFrame(summaries)
summary.to_csv(out / "sample_2z_filter.csv", index=False)
tumor.loc[tumor.removed, ["orig.ident", "total_counts", "n_genes_by_counts", "pct_counts_mt"]].to_csv(
    out / "removed_cells.csv")
source = ad.read_h5ad(out.parent / "merged_seurat.h5ad", backed="r")
keep = source.obs_names.isin(after.index)
filtered = source[keep].to_memory()
source.file.close()
filtered.uns["umi_upper_tail_filter"] = {
    "models": "Gamma or lognormal, loc fixed at zero, selected by AIC per orig.ident",
    "upper_probability": float(stats.norm.sf(2)),
    "cohort": "Tumor_cells excluding P1088",
}
filtered.write_h5ad(out / "tumor_no_P1088_umi_2z.h5ad")
print(summary.to_string(index=False))
print("before",len(before),"after",len(after),"written",filtered.shape)
print(pd.DataFrame({"before":before.describe(percentiles=[.95,.99,.999]),
                    "after":after.describe(percentiles=[.95,.99,.999])}))
