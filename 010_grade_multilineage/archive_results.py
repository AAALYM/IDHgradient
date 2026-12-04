"""Package compact patient-level and pathway summaries for the GitHub reports folder."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from prepare import LINEAGES, OUT


HERE = Path(__file__).resolve().parent
REPORTS = HERE / "reports"
DEST = REPORTS / "results"


def read_tables(paths: list[Path], source_name: str) -> pd.DataFrame:
    """Read existing CSV tables and retain the originating filename in merged outputs."""
    tables = []
    for path in paths:
        try:
            table = pd.read_csv(path)
        except (OSError, pd.errors.EmptyDataError, pd.errors.ParserError):
            continue
        if table.empty:
            continue
        table.insert(0, source_name, path.stem)
        tables.append(table)
    return pd.concat(tables, ignore_index=True, sort=False) if tables else pd.DataFrame()


def write_table(table: pd.DataFrame, name: str) -> None:
    """Write compact UTF-8 gzip CSV tables suitable for source control."""
    if table.empty:
        return
    DEST.mkdir(parents=True, exist_ok=True)
    table.to_csv(DEST / name, index=False, compression="gzip", encoding="utf-8")


def archive_lineage_tables() -> None:
    """Collect patient-level Grade, trajectory, and route summaries across lineages."""
    grade_dir = OUT / "grade_summary"
    for pattern, output, source in [
        ("*_RNA_grade.csv", "rna_grade_associations.csv.gz", "table"),
        ("*_program_grade.csv", "cnmf_program_grade_associations.csv.gz", "table"),
        ("*_independent_program_grade.csv", "independent_program_grade_associations.csv.gz", "table"),
        ("*_trajectory_*_grade.csv", "trajectory_grade_associations.csv.gz", "table"),
        ("*_trajectory_*_program_trends.csv", "trajectory_program_trends.csv.gz", "table"),
        ("*_trajectory_*_program_grade.csv", "route_program_grade_associations.csv.gz", "table"),
        ("*_trajectory_*_rna_grade.csv", "route_rna_grade_associations.csv.gz", "table"),
    ]:
        write_table(read_tables(list(grade_dir.glob(pattern)), source), output)

    # Keep the full independent core-proteome Grade comparison in compressed form.
    for source_file, output in [
        (grade_dir / "protein_grade_all.csv", "independent_protein_grade_all.csv.gz"),
        (grade_dir / "protein_grade_unpaired.csv", "independent_protein_grade_unpaired.csv.gz"),
        (grade_dir / "rna_protein_grade_concordance.csv", "rna_protein_grade_concordance.csv.gz"),
        (grade_dir / "paired_rna_protein_programs.csv", "paired_rna_protein_programs.csv.gz"),
        (grade_dir / "protein_program_scores_grade_all.csv", "protein_program_scores_grade_all.csv.gz"),
        (grade_dir / "protein_program_scores_grade_unpaired.csv", "protein_program_scores_grade_unpaired.csv.gz"),
        (grade_dir / "unpaired_discovery_projected_scores_grade_all.csv", "unpaired_protein_discovery_programs_grade_all.csv.gz"),
        (grade_dir / "lineage_grade.csv", "lineage_grade_associations.csv.gz"),
        (grade_dir / "lineage_fractions.csv", "lineage_patient_fractions.csv.gz"),
    ]:
        if source_file.exists():
            write_table(pd.read_csv(source_file), output)


def archive_cnmf_and_trajectories() -> None:
    """Preserve selected K diagnostics, top genes, coverage, and fit status."""
    selection_rows = []
    gene_rows = []
    coverage_rows = []
    trajectory_rows = []
    for lineage in LINEAGES:
        base = OUT / lineage
        cnmf = base / "cnmf"
        selection_path = cnmf / "selection.json"
        rank_path = cnmf / "rank_selection.csv"
        if selection_path.exists() and rank_path.exists():
            selected = json.loads(selection_path.read_text(encoding="utf-8"))["k"]
            ranks = pd.read_csv(rank_path)
            selection_rows.append(ranks.assign(lineage=lineage, selected_k=selected))
        top_path = cnmf / "top50_genes.csv"
        if top_path.exists():
            top = pd.read_csv(top_path)
            for program in top.columns:
                for rank, gene in enumerate(top[program], start=1):
                    gene_rows.append({"lineage": lineage, "program": program,
                                      "rank": rank, "gene": gene})
        coverage_path = cnmf / "projection_coverage.csv"
        if coverage_path.exists():
            cov = pd.read_csv(coverage_path)
            coverage_rows.append({"lineage": lineage, "n_cells": len(cov),
                                  "n_projected": int(cov["projected"].sum()),
                                  "coverage": float(cov["projected"].mean())})
        for mode in ("trajectory_raw", "trajectory_adjusted"):
            status_path = base / mode / "status.json"
            if status_path.exists():
                status = json.loads(status_path.read_text(encoding="utf-8"))
                trajectory_rows.append({"lineage": lineage, "mode": mode, **status})
    if selection_rows:
        write_table(pd.concat(selection_rows, ignore_index=True), "cnmf_k_selection.csv.gz")
    if gene_rows:
        write_table(pd.DataFrame(gene_rows), "cnmf_top50_genes.csv.gz")
    if coverage_rows:
        write_table(pd.DataFrame(coverage_rows), "cnmf_projection_coverage.csv.gz")
    if trajectory_rows:
        write_table(pd.DataFrame(trajectory_rows), "trajectory_fit_status.csv.gz")

    # Store patient-by-route counts and fractions from both trajectory representations.
    route_tables = []
    route_folder_tables = []
    for lineage in LINEAGES:
        for folder in ("trajectory_raw_routes", "trajectory_adjusted_routes"):
            source_dir = OUT / lineage / folder
            for filename in ("route_patient_counts.csv", "route_patient_fractions.csv", "route_fraction_grade.csv"):
                path = source_dir / filename
                if not path.exists():
                    continue
                table = pd.read_csv(path)
                table.insert(0, "lineage", lineage)
                table.insert(1, "trajectory", folder)
                table.insert(2, "table", path.stem)
                route_tables.append(table)
            for path in source_dir.glob("*_program_grade.csv"):
                table = pd.read_csv(path)
                table.insert(0, "lineage", lineage)
                table.insert(1, "trajectory", folder)
                table.insert(2, "route", path.stem.removesuffix("_program_grade"))
                route_folder_tables.append(table)
            for suffix in ("_rna_grade.csv", "_rna_time_trend.csv"):
                for path in source_dir.glob("*" + suffix):
                    table = pd.read_csv(path)
                    table.insert(0, "lineage", lineage)
                    table.insert(1, "trajectory", folder)
                    table.insert(2, "route", path.stem.removesuffix(suffix[:-4]))
                    table.insert(3, "table", path.stem)
                    route_folder_tables.append(table)
    if route_tables:
        write_table(pd.concat(route_tables, ignore_index=True, sort=False), "route_patient_summaries.csv.gz")
    if route_folder_tables:
        combined = pd.concat(route_folder_tables, ignore_index=True, sort=False)
        for lineage, table in combined.groupby("lineage", sort=False):
            write_table(table, f"route_program_and_rna_summaries_{lineage}.csv.gz")


def archive_enrichment() -> None:
    """Combine all executed GSEA rows and cNMF ORA results by ranking and library."""
    gsea_dir = OUT / "enrichment" / "gsea"
    rows = []
    for path in sorted(gsea_dir.glob("*.csv")):
        try:
            table = pd.read_csv(path)
        except (OSError, pd.errors.EmptyDataError, pd.errors.ParserError):
            continue
        if table.empty:
            continue
        stem = path.stem
        rank, library = stem.rsplit("__", 1) if "__" in stem else (stem, "unknown")
        if "library" in table.columns:
            table = table.drop(columns="library")
        table.insert(0, "rank", rank)
        table.insert(1, "library", library)
        rows.append(table)
    if rows:
        combined = pd.concat(rows, ignore_index=True, sort=False)
        for library, table in combined.groupby("library", sort=False):
            write_table(table, f"gsea_{library}_all_rankings.csv.gz")
    ora_path = OUT / "enrichment" / "cnmf_top50_ORA.csv"
    if ora_path.exists():
        write_table(pd.read_csv(ora_path), "cnmf_top50_ora.csv.gz")
    for filename in ("grade_effect_concordance.csv", "pathway_concordance.csv", "program_weight_concordance.csv"):
        path = OUT / "integration" / filename
        if path.exists():
            write_table(pd.read_csv(path), filename.replace(".csv", ".csv.gz"))


def main() -> None:
    """Archive curated aggregate tables; cell-level intermediate matrices stay local."""
    archive_lineage_tables()
    archive_cnmf_and_trajectories()
    archive_enrichment()
    print(f"Archived compressed summary tables under {DEST}")


if __name__ == "__main__":
    main()
