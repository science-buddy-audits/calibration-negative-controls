#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_09 (Li et al., Genome Biology 2022)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

CASE_DIR = Path(__file__).resolve().parent
METRICS_PATH = CASE_DIR / "audit_metrics.json"
FIGURES_DIR = CASE_DIR / "figures"


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#cbd5e1",
            "axes.linewidth": 0.9,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#e2e8f0",
            "grid.linestyle": "--",
            "grid.linewidth": 0.65,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Exchangeable-null FDR control vs. unequal-dispersion estimand sensitivity."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.2, 3.4), constrained_layout=True)

    rank_p = metrics["het_nb_tie_adj_rank_prob"]
    labels = [
        f"Wilcoxon (n=200/grp) · Estimand Stress Test\nEqual-mean NB, disp 0.2 vs 2.0 (rank prob {rank_p:.3f})",
        f"Wilcoxon (n=50/grp) · Estimand Stress Test\nEqual-mean NB, disp 0.2 vs 2.0 (rank prob {rank_p:.3f})",
        "Welch Raw t-test (n=50/grp) · Same Stress Test\nTests mean equality under unequal dispersion",
        "Wilcoxon (n=50/grp) · Exchangeable Null Control\nFamily FDR across 20 fam × 1,000 genes (rank prob 0.500)",
        "Welch Raw t-test (n=50/grp) · Exchangeable Null\nFamily FDR across 20 fam × 1,000 genes (rank prob 0.500)",
    ]
    vals = [
        metrics["het_nb_n200_wilc_bh05"] * 100,
        metrics["het_nb_n50_wilc_bh05"] * 100,
        metrics["het_nb_n50_welch_raw_bh05"] * 100,
        metrics["exch_nb_n50_wilc_family_fdr"] * 100,
        metrics["exch_nb_n50_welch_raw_family_fdr"] * 100,
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#b91c1c", "#dc2626", "#0f766e", "#0d9488", "#0284c7"], height=0.56)
    ax.axvline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% Nominal BH-FDR Threshold")
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.8,
            yi,
            f"{v:.1f}%",
            va="center",
            fontweight="bold",
            fontsize=8.8,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.1)
    ax.set_xlim(0, 115)
    ax.set_xlabel("BH < 0.05 Rejection Proportion (Stress Test) or Family Empirical FDR (Exchangeable Null) (%)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.3)
    return fig


def plot_layer2_perm_and_pairing(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): TCGA permutation regimes & evidence-based author-script taxonomy."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)

    # Panel A: Mean FP across TCGA permutation regimes
    p_labels = [
        "TCGA IQR/Rand\n(Wilcoxon)",
        "Example 100g\n(200 Perms)",
        "LUAD Paired\n(Python NB-Log)",
        "LUAD Extreme\nOverlap (Wilc.)",
    ]
    p_vals = [
        metrics["tcga_iqr_rand_wilc_mean_fp"],
        metrics["example_wilc_200perm_mean_fp"],
        metrics["luad_paired_flip_nblog_mean_fp"],
        metrics["luad_extreme_overlap_wilc_mean_fp"],
    ]
    x1 = np.arange(len(p_labels))
    bars = ax1.bar(x1, p_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], width=0.52)
    for r, v in zip(bars, p_vals):
        ax1.text(
            r.get_x() + r.get_width() / 2,
            v + 0.25,
            f"{v:.2f}",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(p_labels, fontsize=7.9)
    ax1.set_ylim(0, 11.4)
    ax1.set_ylabel("Mean False Positives per Permutation")
    ax1.set_title("A. Permutation FP & Overlap Leakage", fontweight="bold", pad=8)

    # Panel B: Evidence-based taxonomy of the 4 audited author-script checks
    t_labels = [
        "Confirmed Discrepancy\n(NOISeq -s=l at L286)",
        "Methodological Choice\n(DESeq2 no filterByExpr)",
        "Sensitivity Concern\n(edgeR no robust=TRUE)",
        "Unresolved Provenance\n(1st-3rd vs 1000Perm)",
    ]
    t_vals = [
        metrics["confirmed_implementation_discrepancy_count"],
        metrics["methodological_choice_count"],
        metrics["sensitivity_concern_count"],
        metrics["unresolved_provenance_inconsistency_count"],
    ]
    y2 = np.arange(len(t_labels))[::-1]
    ax2.barh(y2, t_vals, color=["#b91c1c", "#0284c7", "#d97706", "#64748b"], height=0.54)
    for yi, v in zip(y2, t_vals):
        ax2.text(
            v + 0.06,
            yi,
            f"{int(v)}",
            va="center",
            fontsize=8.6,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_labels, fontsize=8.0)
    ax2.set_xlim(0, 1.45)
    ax2.set_xticks([0, 1])
    ax2.set_xlabel("Count Among 4 Audited Script Checks")
    ax2.set_title("B. Author-Script Taxonomy (Not 4 Bugs)", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Exchangeable-Null FDR Control vs. Unequal-Dispersion Estimand Sensitivity",
        "caption": "Under a matched-distribution exchangeable NB null (20 independent families × 1,000 genes, rank probability 0.500), Wilcoxon controls family empirical FDR at 0.0%. Under an equal-mean unequal-dispersion NB estimand-sensitivity stress test (disp 0.2 vs 2.0, exact tie-adjusted rank probability 0.658), Wilcoxon rejects 73.1% (n=50) to 100.0% (n=200) of genes at BH<0.05 vs. 1.5% for Welch's raw t-test—reflecting stochastic-equality vs. mean-equality estimands rather than exchangeable-null Type I error.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_perm_and_pairing.png",
        "title": "Figure 2 · TCGA Permutation Leakage & Evidence-Based Author-Script Taxonomy",
        "caption": "Left: Wilcoxon yields 0.00 mean FP on balanced TCGA IQR/random shuffles, but leaks 9.60 mean FP on top-15 extreme-overlap TCGA-LUAD permutations; within-patient paired sign-flips give 2.10 mean FP for a Python MOM NB-Log proxy (distinct from R DESeq2/edgeR). Right: Evidence-based classification of 4 audited script checks distinguishes 1 confirmed TCGA real-data NOISeq -s=l discrepancy (L286 vs. -s=n at L308) from 1 documented methodological choice, 1 sensitivity concern, and 1 unresolved plot-filename provenance inconsistency.",
        "func": "plot_layer2_perm_and_pairing",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for spec in FIGURES:
        fn = globals()[spec["func"]]
        fig = fn(metrics)
        out = FIGURES_DIR / spec["filename"]
        fig.savefig(out, dpi=300, bbox_inches="tight")
        plt.close(fig)
        manifest.append(
            {
                "layer": spec["layer"],
                "filename": spec["filename"],
                "title": spec["title"],
                "caption": spec["caption"],
                "func": spec["func"],
            }
        )
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} figures -> {FIGURES_DIR}")


if __name__ == "__main__":
    main()
