from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

out = Path(__file__).resolve().parent
qc = pd.read_csv(out.parent / "cell_qc.csv", index_col="cell")
removed = pd.read_csv(out / "removed_cells.csv", index_col="cell")
# 沿用已执行的 2z 剔除名单，逐样本绘制保留细胞。
keep = qc.patient.ne("P1088") & qc.Cell_type.eq("Tumor_cells") & ~qc.index.isin(removed.index)
cells = qc.loc[keep]
order = sorted(cells["orig.ident"].unique())
counts = cells["orig.ident"].value_counts()
fig, ax = plt.subplots(figsize=(13, 5.5), layout="constrained")
sns.violinplot(data=cells, x="orig.ident", y="total_counts", order=order,
               inner="quart", cut=0, color="#087E8B", ax=ax)
ax.set_xticks(range(len(order)), [f"{sample}\nn={counts[sample]:,}" for sample in order])
ax.set(xlabel="Original sample", ylabel="UMI per tumor cell",
       title="Tumor-cell UMI by sample after 2z filtering", ylim=(0, None))
ax.grid(axis="y", color="#e5e7eb")
ax.set_axisbelow(True)
sns.despine(ax=ax)
fig.savefig(out / "umi_after_2z_by_sample.png", dpi=180)
plt.close(fig)
