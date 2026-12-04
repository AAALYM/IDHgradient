"""Render compact PNG summaries from the completed Grade multilineage tables."""
from __future__ import annotations

from pathlib import Path
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from prepare import OUT, LINEAGES


REPORT = Path(__file__).resolve().parent / "reports"
FIGURES = REPORT / "figures"
GRADES = OUT / "grade_summary"


def set_style() -> None:
    """Keep typography and layout consistent across exportable figures."""
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def plot_lineage_composition() -> None:
    """Show average patient-level lineage fractions by WHO Grade."""
    fractions = pd.read_csv(GRADES / "lineage_fractions.csv", index_col=0)
    clinical = pd.read_csv(OUT / "clinical.csv").set_index("trajectory_patient")
    data = fractions.join(clinical[["grade"]], how="inner").dropna(subset=["grade"])
    lineage_names = list(LINEAGES)
    means = data.groupby("grade")[lineage_names].mean().reindex([2, 3, 4])
    ns = data.groupby("grade").size().reindex([2, 3, 4], fill_value=0)
    fig, ax = plt.subplots(figsize=(8.0, 5.2), constrained_layout=True)
    bottom = np.zeros(len(means))
    colors = plt.get_cmap("tab10").colors
    for index, lineage in enumerate(lineage_names):
        vals = means[lineage].fillna(0).to_numpy()
        ax.bar(["G2", "G3", "G4"], vals, bottom=bottom, label=lineage,
               color=colors[index], edgecolor="white", linewidth=0.5)
        bottom += vals
    ax.set_ylabel("Mean fraction of cells per patient")
    ax.set_ylim(0, 1)
    ax.set_title("Lineage composition by Grade (patient means)")
    ax.legend(title="Lineage", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.set_xticks([0, 1, 2], labels=[f"G{grade}\n(n={int(ns.loc[grade])})" for grade in [2, 3, 4]])
    fig.savefig(FIGURES / "01_lineage_composition_by_grade.png", bbox_inches="tight")
    plt.close(fig)


def plot_program_grade_effects() -> None:
    """Display patient-level cNMF program G4 minus G2 effects without significance filtering."""
    rows = []
    for lineage in LINEAGES:
        path = GRADES / f"{lineage}_program_grade.csv"
        if not path.exists():
            continue
        table = pd.read_csv(path)
        if {"feature", "g4_minus_g2"}.issubset(table.columns):
            rows.extend({"label": f"{lineage}:{r.feature}", "effect": r.g4_minus_g2}
                        for r in table.itertuples() if pd.notna(r.g4_minus_g2))
    if not rows:
        return
    data = pd.DataFrame(rows)
    height = max(5.2, 0.22 * len(data))
    fig, ax = plt.subplots(figsize=(9.0, height), constrained_layout=True)
    y = np.arange(len(data))
    ax.barh(y, data.effect, color=np.where(data.effect >= 0, "#B64C4C", "#3978A8"))
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_yticks(y, data.label)
    ax.invert_yaxis()
    ax.set_xlabel("Mean cNMF usage: G4 − G2")
    ax.set_title("Independent lineage program Grade effects (patient level)")
    fig.savefig(FIGURES / "02_cnmf_program_grade_effects.png", bbox_inches="tight")
    plt.close(fig)


def plot_external_concordance() -> None:
    """Compare independent Grade effects in the two external proteomic cohorts."""
    root = REPORT / "external_validation"
    first = pd.read_csv(root / "pxd056311_grade_comparison.csv")
    second = pd.read_csv(root / "pxd024427_grade_comparison.csv")
    merged = first[["accession", "gene", "g4_minus_g2", "p_g4_g2_bh"]].merge(
        second[["accession", "g4_minus_g3", "p_g4_g3_bh"]], on="accession",
        suffixes=("_pxd056311", "_pxd024427"), validate="one_to_one")
    merged = merged.dropna(subset=["g4_minus_g2", "g4_minus_g3"])
    if merged.empty:
        return
    fig, ax = plt.subplots(figsize=(7.2, 6.2), constrained_layout=True)
    q = merged["p_g4_g2_bh"].fillna(1).to_numpy()
    points = ax.scatter(merged.g4_minus_g2, merged.g4_minus_g3, c=-np.log10(np.maximum(q, 1e-12)),
                        cmap="viridis", s=18, alpha=0.7, linewidths=0)
    ax.axhline(0, color="grey", linewidth=0.7)
    ax.axvline(0, color="grey", linewidth=0.7)
    ax.set_xlabel("PXD056311 patient-level G4 − G2")
    ax.set_ylabel("PXD024427 sample-level G4 − G3")
    ax.set_title("External protein Grade effects (shared accessions)")
    colorbar = fig.colorbar(points, ax=ax, pad=0.02)
    colorbar.set_label("−log10 PXD056311 BH-adjusted P")
    fig.savefig(FIGURES / "03_external_protein_grade_effects.png", bbox_inches="tight")
    plt.close(fig)


def plot_gam_curves() -> None:
    """Show the strongest exploratory GAM smooths, with patient-adjusted uncertainty."""
    path = REPORT / "gam" / "gam_program_results.csv"
    curves_path = REPORT / "gam" / "gam_program_curves.csv"
    if not path.exists() or not curves_path.exists():
        return
    results = pd.read_csv(path)
    curves = pd.read_csv(curves_path)
    if results.empty or curves.empty:
        return
    chosen = results.sort_values(["q_bh", "p"]).head(6)
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.2), constrained_layout=True, sharex=True)
    for ax, row in zip(axes.flat, chosen.itertuples()):
        key = (curves.lineage == row.lineage) & (curves.trajectory == row.trajectory)
        key &= (curves.route == row.route) & (curves.program == row.program)
        dat = curves.loc[key].sort_values("bin")
        ax.plot(dat.bin, dat.fit, color="#315B7D", linewidth=1.8)
        ax.fill_between(dat.bin, dat.fit - 1.96 * dat.se, dat.fit + 1.96 * dat.se,
                        color="#8FB6CE", alpha=0.35, linewidth=0)
        ax.set_title(f"{row.lineage} | {row.route} | {row.program}\nBH q={row.q_bh:.2g}", fontsize=8)
        ax.set_ylabel("Program score")
        ax.set_xlabel("Common path bin")
    for ax in axes.flat[len(chosen):]:
        ax.set_visible(False)
    fig.suptitle("Exploratory patient-adjusted GAMs along supported routes", fontsize=12)
    fig.savefig(FIGURES / "04_gam_program_curves.png", bbox_inches="tight")
    plt.close(fig)


def archive_trajectory_figures() -> None:
    """Copy official Monocle3 diagnostic PNGs into the tracked reports tree."""
    dest = FIGURES / "trajectories"
    dest.mkdir(parents=True, exist_ok=True)
    for lineage in LINEAGES:
        for mode in ("trajectory_raw", "trajectory_adjusted"):
            source = OUT / lineage / mode
            if not source.exists():
                continue
            for image in source.glob("monocle3_*.png"):
                target = dest / f"{lineage}_{mode.removeprefix('trajectory_')}_{image.name}"
                shutil.copy2(image, target)


def main() -> None:
    """Write requested non-PDF PNG summaries under the branch report folder."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    set_style()
    plot_lineage_composition()
    plot_program_grade_effects()
    if (REPORT / "external_validation" / "pxd056311_grade_comparison.csv").exists():
        plot_external_concordance()
    plot_gam_curves()
    archive_trajectory_figures()


if __name__ == "__main__":
    main()
