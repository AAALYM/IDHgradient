"""Test the frozen 004-2 protein candidates using PXD024427 raw MaxLFQ values."""

import csv
import math
from pathlib import Path
from statistics import median

import openpyxl
from scipy.stats import false_discovery_control, mannwhitneyu, PermutationMethod


# PXD024427 Data S1 supplies the original clinical grade and tumor type.
here = Path(__file__).resolve().parent
data = here / "data" / "pxd024427"
clinical = openpyxl.load_workbook(data / "mmc2.xlsx", read_only=True, data_only=True)
clinical_rows = iter(clinical["sample overview"].values)
clinical_header = next(clinical_rows)
samples = {}
for values in clinical_rows:
    row = dict(zip(clinical_header, values))
    if row["WHO diagnosis \n/ origin of ctrl tissue"] == "Astrocytoma, IDH-mutant":
        samples[row["sample"]] = row
clinical.close()

# Freeze gene and UniProt identifiers from the local 004-2 result.
candidate_file = (
    here.parent / "004-2_branch_genes" / "trajectory_rna_protein_filter" /
    "rna_protein_candidates.csv"
)
with candidate_file.open(encoding="utf-8-sig", newline="") as handle:
    candidates = {row["gene"]: row["protein_group"] for row in csv.DictReader(handle)}

# Data S2 contains the raw, un-imputed MaxQuant LFQ values.
# Follow the source paper's exclusions and keep zero LFQ as missing.
protein = openpyxl.load_workbook(data / "mmc3.xlsx", read_only=True, data_only=True)
rows = iter(protein["raw and meta data"].values)
next(rows)
header = next(rows)
measurements = []
matched = set()
for values in rows:
    row = dict(zip(header, values))
    gene = row["Gene names"]
    if gene not in candidates or candidates[gene] not in str(row["Majority protein IDs"]).split(";"):
        continue
    if any(row[name] == "+" for name in ("Reverse", "Potential contaminant", "Only identified by site")):
        continue
    if gene in matched:
        raise ValueError(f"Ambiguous protein quantitation for {gene}")
    matched.add(gene)
    for sample, metadata in samples.items():
        lfq = row[f"LFQ intensity_{sample}"]
        measurements.append({
            "gene": gene,
            "uniprot": candidates[gene],
            "sample": sample,
            "source_grade": metadata["WHO grade"],
            "source_cdkn2ab_deletion": metadata["CDKN2A/B deletion"],
            "log2_lfq": math.log2(lfq) if lfq and lfq > 0 else None,
        })
protein.close()


def write_csv(path, data_rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(data_rows[0]))
        writer.writeheader()
        writer.writerows(data_rows)


# Use the source grades, and repeat after omitting the grade 3 deletion-positive
# specimen. The deletion field alone does not specify zygosity.
# SciPy's exact permutation mode enumerates all label allocations and handles ties.
# Benjamini-Hochberg correction is applied within each planned comparison.
results = []
for analysis in ("source_grade", "omit_grade3_cdkn2ab_deletion"):
    block = []
    for gene in candidates:
        grade3 = []
        grade4 = []
        for row in measurements:
            if row["gene"] != gene or row["log2_lfq"] is None:
                continue
            if row["source_grade"] == "WHO 4":
                grade4.append(row["log2_lfq"])
            elif analysis == "source_grade" or row["source_cdkn2ab_deletion"] != "yes":
                grade3.append(row["log2_lfq"])
        # SciPy's permutation test requires two observed measurements per group.
        test = None
        if min(len(grade4), len(grade3)) >= 2:
            test = mannwhitneyu(
                grade4, grade3, alternative="two-sided",
                method=PermutationMethod(n_resamples=math.inf),
            )
        median3 = median(grade3) if grade3 else None
        median4 = median(grade4) if grade4 else None
        block.append({
            "analysis": analysis,
            "gene": gene,
            "uniprot": candidates[gene],
            "n_grade3": len(grade3),
            "n_grade4": len(grade4),
            "median_log2_lfq_grade3": median3,
            "median_log2_lfq_grade4": median4,
            "grade4_minus_grade3_log2": median4 - median3 if grade4 and grade3 else None,
            "mann_whitney_u_grade4": test.statistic if test else None,
            "p_exact": test.pvalue if test else None,
        })
    # Preserve the frozen family size even when a candidate is untestable.
    p_values = [row["p_exact"] if row["p_exact"] is not None else 1.0 for row in block]
    for row, adjusted in zip(block, false_discovery_control(p_values)):
        results.append({**row, "bh_fdr": adjusted if row["p_exact"] is not None else None})

output = here / "results"
write_csv(output / "pxd024427_candidate_lfq.csv", measurements)
write_csv(output / "pxd024427_grade_comparison.csv", results)
for row in results:
    print(row)
