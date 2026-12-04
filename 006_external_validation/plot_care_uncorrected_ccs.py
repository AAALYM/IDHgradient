"""Map raw CCS UMIs to the existing CARE trajectory and summarize expression."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr


# Read the single gene from the full 10x-derived sparse counts by specimen.
base = Path(__file__).resolve().parent
source = base / 'care_monocle_author_labels'
run = base / 'care_monocle_author_full_uncorrected'
obs = pd.read_csv(source / 'cells.csv')
genes = (source / 'genes.tsv').read_text(encoding='utf-8').splitlines()
targets = ['CCS', 'GRM5']
pointer = np.memmap(source / 'counts.p.bin', dtype='<i4', mode='r')
index = np.memmap(source / 'counts.i.bin', dtype='<i4', mode='r')
value = np.memmap(source / 'counts.x.bin', dtype='<f8', mode='r')
obs[targets] = 0
for _, specimen in obs.groupby('orig.ident', sort=False):
    first, last = specimen.index[0], specimen.index[-1] + 1
    start, stop = pointer[first], pointer[last]
    matrix = csr_matrix((value[start:stop], index[start:stop], pointer[first:last+1] - start),
                        shape=(last-first, len(genes)))
    obs.loc[specimen.index, targets] = matrix[:, [genes.index(gene) for gene in targets]].toarray().astype(int)

# Use the same library-size factor as Monocle's geometric-mean convention.
totals = pd.read_csv(base / 'care_monocle_author_compact/cells.csv', usecols=['cell','full_umi'])
tree = pd.read_csv(run / 'uncorrected.rooted.cells.csv')
tree = tree.merge(obs[['cell', *targets]], on='cell').merge(totals, on='cell')
tree['expression'] = tree.CCS / tree.full_umi * np.exp(np.log(tree.full_umi).mean())
tree['detected'] = tree.CCS.gt(0)
tree.to_csv(run / 'ccs.gam_input.csv', index=False)

# Report per-nucleus means and detection, with per-patient values for paired comparison.
def summarize(groups):
    return groups.agg(n=('CCS','size'), detected=('detected','mean'), mean=('expression','mean'))

grades = summarize(tree.groupby('grade'))
patient = summarize(tree.groupby(['patient','grade']))
grades.to_csv(run / 'ccs.grade.csv')
patient.to_csv(run / 'ccs.patient_grade.csv')
print(grades)
for lower, higher in zip(grades.index, grades.index[1:]):
    paired = patient['mean'].unstack().dropna(subset=[lower,higher])
    print(lower, higher, 'paired patients', len(paired), 'increases', sum(paired[higher] > paired[lower]))

# Each path contains its leaf and the shared segments ancestral to that leaf.
# Plot observed means at the original principal vertices, without smoothing.
leaves = sorted(segment for segment in tree.Segment.unique() if segment.startswith('Leaf '))
fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharey=True, layout='constrained')
records = []
for leaf, ax in zip(leaves, axes.flat):
    endpoint = leaf.split()[-1]
    path = tree[tree.Segment.map(lambda s: s in (leaf, 'Shared trunk') or
                                 (s.startswith('Shared branch ') and endpoint in s.split()[2::2]))]
    for grade, cells in path.groupby('grade'):
        vertices = cells.groupby('vertex').agg(time=('Pseudotime','median'),
            expression=('expression','mean')).sort_values('time')
        ax.scatter(vertices.time, vertices.expression, label=grade)
        records.append(dict(leaf=leaf, grade=grade, nuclei=len(cells),
            mean=cells.expression.mean(), detected=cells.detected.mean(),
            rho=spearmanr(cells.Pseudotime, cells.expression).statistic))
    rho = spearmanr(path.Pseudotime, path.expression).statistic
    print(leaf, 'pooled rho', round(rho, 3))
    ax.set(title=leaf, xlabel='Monocle pseudotime', ylabel='Mean normalized CCS UMI')
    ax.legend(title='Grade')
fig.suptitle('CARE uncorrected DDRTree | CCS expression at principal vertices')
fig.savefig(run / 'ccs.pseudotime.png', dpi=160)
stats = pd.DataFrame(records)
stats.to_csv(run / 'ccs.path_grade.csv', index=False)
print(stats.to_string(index=False))
