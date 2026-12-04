"""Compare published CARE metaprograms with the frozen local RNA signatures."""

import csv
import gzip
import re
from collections import Counter
from pathlib import Path

import openpyxl


# Read the author tables described in Nature, doi:10.1038/s41586-026-10612-6.
here = Path(__file__).resolve().parent
project = here.parent
care = here / "data" / "care"
results = here / "results"
results.mkdir(exist_ok=True)
book = openpyxl.load_workbook(
    care / "41586_2026_10612_MOESM3_ESM.xlsx", read_only=True, data_only=True
)


def table(number):
    """Read the published table, skipping its title row."""
    rows = iter(book[f"SupplementaryTable{number}"].values)
    next(rows)
    columns = next(rows)
    return [dict(zip(columns, row)) for row in rows if row[0] is not None]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Join official GEO accessions to the author's per-resection clinical labels.
geo_ids = {}
with gzip.open(care / "GSE326221_family.soft.gz", "rt", encoding="utf-8") as handle:
    for line in handle:
        if line.startswith("^SAMPLE = "):
            accession = line.strip().split(" = ", 1)[1]
        elif line.startswith("!Sample_characteristics_ch1 = care project_id: "):
            geo_ids[line.strip().split(": ", 1)[1]] = accession

qc = {row["care_id"]: row for row in table(3)}
astro = []
for row in table(2):
    if row["subtype"] == "Astrocytoma":
        sample = row["care_id"]
        cell_counts = qc[sample]
        astro.append({
            **row,
            "gsm": geo_ids[sample],
            "rna_cell_number": cell_counts["rna_cell_number"],
            "rna_malignant_cell_number": cell_counts["rna_malignant_cell_number"],
        })
write_csv(results / "care_astrocytoma_samples.csv", astro)

# Freeze the Tang marker list and CNV-supported leading edges already recorded in 003.
trajectory = project / "003_trajectory"
panels = {}
for row in read_csv(trajectory / "state_markers.csv"):
    panels.setdefault(row["program"], set()).add(row["gene"])
pathways = trajectory / "pathways"
selected = {row["Term"] for row in read_csv(pathways / "figure_pathways.csv")}
edges = {}
for row in read_csv(pathways / "gsea_full.csv"):
    if row["Term"] in selected:
        genes = set(re.findall(r"[A-Za-z0-9_.-]+", row["leadingEdge"]))
        edges.setdefault((row["Term"], row["scope"]), {})[row["method"]] = genes
for (term, scope), methods in edges.items():
    if "cnv" in scope.lower() and len(methods) == 2:
        panels[term] = set.intersection(*methods.values())
candidates = read_csv(
    project / "004-2_branch_genes" / "trajectory_rna_protein_filter" / "rna_protein_candidates.csv"
)
for row in candidates:
    panels[row["gene"]] = {row["gene"]}

# CARE Extended Data Fig. 2d uses Jaccard overlap for comparing programs.
comparisons = []
for number, compartment in ((4, "malignant"), (6, "myeloid")):
    rows = iter(book[f"SupplementaryTable{number}"].values)
    next(rows)
    headers = next(rows)
    for name, column in zip(headers, zip(*rows)):
        genes = {str(gene) for gene in column if gene}
        for panel, markers in panels.items():
            common = genes & markers
            comparisons.append({
                "query": panel,
                "care_compartment": compartment,
                "care_program": name,
                "n_query": len(markers),
                "n_care": len(genes),
                "n_shared": len(common),
                "jaccard": len(common) / len(genes | markers),
                "shared_genes": ";".join(sorted(common)),
            })
write_csv(results / "care_program_overlap.csv", comparisons)
print("CARE astrocytoma samples by grade:", dict(Counter(row["grade"] for row in astro)))
print("CARE astrocytoma patients:", len({row["patient_id"] for row in astro}))
print("Frozen queries:", list(panels))
for query in panels:
    hits = sorted(
        (row for row in comparisons if row["query"] == query and row["n_shared"]),
        key=lambda row: row["jaccard"],
        reverse=True,
    )
    for hit in hits[:2]:
        print(query, hit["care_program"], hit["shared_genes"])
