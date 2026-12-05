"""Render compact report figures from completed 011 result tables."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_cohort_distribution(results_root: Path, report_dir: Path) -> None:
    # Show the audited discovery cohort counts without deriving new patient labels.
    frame = pd.read_csv(report_dir / "cohort_distribution.tsv", sep="\t")
    grade = frame[frame["variable"] == "grade"].copy()
    grade["value"] = pd.Categorical(grade["value"].astype(str), ["2", "3", "4"], ordered=True)
    grade = grade.sort_values("value")
    sample_status = frame[frame["variable"] == "PR_Status"].copy()
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
    for axis, values, title in (
        (axes[0], grade, "Pathology grade"),
        (axes[1], sample_status, "Primary / recurrent"),
    ):
        axis.bar(values["value"].astype(str), values["n"], color="#4776A8")
        axis.set_title(title)
        axis.set_xlabel("Category")
        axis.set_ylabel("Patients")
        axis.bar_label(axis.containers[0], fmt="%d", padding=3)
    fig.suptitle("Discovery cohort composition (n=17)")
    fig.tight_layout()
    fig.savefig(report_dir / "cohort_composition.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_tumor_program_grade(results_root: Path, report_dir: Path) -> None:
    # Plot the existing Tumor program effects and confidence intervals by contrast.
    frame = pd.read_csv(
        results_root / "phase1_corrected" / "analysis_all" / "features" / "program_grade.tsv",
        sep="\t",
    )
    frame = frame[frame["lineage"] == "Tumor"].copy()
    contrasts = ["G4-G2", "G34-G2"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    for axis, contrast in zip(axes, contrasts, strict=True):
        values = frame[frame["contrast"] == contrast].sort_values("program_id")
        y = np.arange(len(values))
        color = np.where(values["q"].to_numpy() < 0.05, "#B4473D", "#6B7C8F")
        for row_index, (_, row) in enumerate(values.iterrows()):
            axis.errorbar(
                row["effect"], row_index,
                xerr=[[row["effect"] - row["ci_low"]], [row["ci_high"] - row["effect"]]],
                fmt="none", ecolor=color[row_index], capsize=3,
            )
        axis.scatter(values["effect"], y, c=color, s=32, zorder=3)
        axis.axvline(0, color="#777777", linestyle="--", linewidth=1)
        axis.set_yticks(y, values["program_id"])
        axis.set_title(contrast)
        axis.set_xlabel("Difference in mean program usage")
        axis.grid(axis="x", alpha=0.2)
    axes[0].set_ylabel("Tumor cNMF program")
    fig.suptitle("Tumor program preference by grade")
    fig.tight_layout()
    fig.savefig(report_dir / "tumor_program_grade_effects.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_gam_summary(results_root: Path, report_dir: Path) -> None:
    # Summarize the existing 138 patient-level GAM tests by lineage and trajectory fit.
    frame = pd.read_csv(
        results_root / "phase1_corrected" / "analysis_all" / "integration" / "gam_program_results.tsv",
        sep="\t",
    )
    frame["significant"] = frame["q"] < 0.05
    summary = frame.groupby(["lineage", "method", "fit_id"], observed=True)["significant"].agg(
        significant="sum", total="size"
    ).reset_index()
    summary["label"] = summary["method"] + " " + summary["fit_id"].str.replace("trajectory_", "", regex=False)
    lineages = [value for value in ["Tumor", "Myeloid", "Oligodendrocytes"] if value in set(summary["lineage"])]
    labels = sorted(summary["label"].unique())
    width = 0.8 / max(1, len(labels))
    x = np.arange(len(lineages))
    fig, axis = plt.subplots(figsize=(11, 4.8))
    palette = plt.get_cmap("tab10")
    for index, label in enumerate(labels):
        values = summary[summary["label"] == label].set_index("lineage").reindex(lineages)
        positions = x - 0.4 + width * (index + 0.5)
        bars = axis.bar(positions, values["significant"], width=width, label=label, color=palette(index))
        for bar, total in zip(bars, values["total"], strict=True):
            if pd.notna(total):
                axis.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.15,
                          f"{int(bar.get_height())}/{int(total)}", ha="center", va="bottom", fontsize=7)
    axis.set_xticks(x, lineages)
    axis.set_ylabel("GAM tests with q < 0.05 (labels show significant / total)")
    axis.set_title("Program dynamics along Grade-blind trajectories")
    axis.legend(ncol=2, frameon=False, fontsize=8)
    axis.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(report_dir / "gam_program_dynamics_summary.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_protein_support(results_root: Path, report_dir: Path) -> None:
    # Count candidate association rows in chunks; rows are not independent genes or patients.
    path = results_root / "phase1_corrected" / "analysis_all" / "protein" / "PXD056311" / "proteome_validation.tsv"
    total = measured = direction_agree = significant = 0
    for chunk in pd.read_csv(path, sep="\t", chunksize=50000, usecols=[
        "protein_measured", "direction_agrees", "protein_q"
    ]):
        measured_mask = chunk["protein_measured"].astype(str).str.lower().eq("true")
        agree_mask = chunk["direction_agrees"].astype(str).str.lower().eq("true")
        q = pd.to_numeric(chunk["protein_q"], errors="coerce")
        total += len(chunk)
        measured += int(measured_mask.sum())
        direction_agree += int((measured_mask & agree_mask).sum())
        significant += int((measured_mask & (q < 0.05)).sum())
    values = [100 * measured / total, 100 * direction_agree / measured, 100 * significant / measured]
    labels = ["Measured / all RNA-protein\nassociation rows", "Direction agrees /\nmeasured rows", "Protein q<0.05 /\nmeasured rows"]
    fig, axis = plt.subplots(figsize=(8, 4.2))
    bars = axis.bar(labels, values, color=["#4776A8", "#5B9870", "#B7823D"])
    axis.bar_label(bars, fmt="%.1f%%", padding=3)
    axis.set_ylim(0, max(values) * 1.25)
    axis.set_ylabel("Percent of association rows")
    axis.set_title("PXD056311 protein support audit")
    axis.text(0.99, 0.98, f"n={total:,} candidate association rows", transform=axis.transAxes,
              ha="right", va="top", fontsize=8, color="#555555")
    axis.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(report_dir / "protein_validation_support.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    # Render stage figures from the completed result tables only.
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-root", required=True, type=Path)
    parser.add_argument("--report-dir", required=True, type=Path)
    args = parser.parse_args()
    args.report_dir.mkdir(parents=True, exist_ok=True)
    plot_cohort_distribution(args.results_root, args.report_dir)
    plot_tumor_program_grade(args.results_root, args.report_dir)
    plot_gam_summary(args.results_root, args.report_dir)
    plot_protein_support(args.results_root, args.report_dir)


if __name__ == "__main__":
    main()
