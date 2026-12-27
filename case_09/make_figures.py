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
    """Layer 1 (Plain-English): Wilcoxon holds under balanced null, yet rejects 73%–100% under unequal variance."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Wilcoxon Rank-Sum (n=200/group)\nEqual-mean heteroskedastic NB null",
        "Wilcoxon Rank-Sum (n=50/group)\nEqual-mean heteroskedastic NB null",
        "Welch t-test on Raw Counts (n=50/group)\nSame equal-mean heteroskedastic null",
        "TCGA-LIHC Non-DEG Variance Ratio > 2×\nPervasive tumor-normal heteroskedasticity",
        "TCGA-LUAD Non-DEG Variance Ratio > 2×\nPervasive tumor-normal heteroskedasticity",
    ]
    vals = [
        metrics["het_nb_n200_wilc_bh05"] * 100,
        metrics["het_nb_n50_wilc_bh05"] * 100,
        metrics["het_nb_n50_welch_raw_bh05"] * 100,
        metrics["lihc_nondeg_var_ratio_gt2"] * 100,
        metrics["luad_nondeg_var_ratio_gt2"] * 100,
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#b91c1c", "#dc2626", "#0f766e", "#d97706", "#f59e0b"], height=0.56)
    ax.axvline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% Nominal FDR")
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.8, yi, f"{v:.1f}%", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(0, 114)
    ax.set_xlabel("False-Positive Rejection Rate / Fraction of Genes With >2× Variance Ratio (%)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.4)
    return fig


def plot_layer2_perm_and_pairing(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Permutation FDR vs. extreme-overlap leakage & unmodeled donor pairing."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Mean FP across TCGA permutation regimes
    p_labels = ["TCGA IQR/Rand\n(Wilcoxon)", "Example 100g\n(200 Perms)", "LUAD Paired\n(NB-Log Proxy)", "LUAD Extreme\nOverlap (Wilc.)"]
    p_vals = [
        metrics["tcga_iqr_rand_wilc_mean_fp"],
        metrics["example_wilc_200perm_mean_fp"],
        metrics["luad_paired_flip_nblog_mean_fp"],
        metrics["luad_extreme_overlap_wilc_mean_fp"],
    ]
    x1 = np.arange(len(p_labels))
    bars = ax1.bar(x1, p_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], width=0.52)
    for r, v in zip(bars, p_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.25, f"{v:.2f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(p_labels, fontsize=8.0)
    ax1.set_ylim(0, 11.4)
    ax1.set_ylabel("Mean False Positives per Permutation")
    ax1.set_title("A. Permutation FP & Overlap Leakage", fontweight="bold", pad=8)

    # Panel B: Heteroskedastic NB null rejection (Wilcoxon vs Welch Raw)
    h_labels = ["Wilcoxon\n(n=50/grp)", "Wilcoxon\n(n=200/grp)", "Welch Raw\n(n=50/grp)", "TCGA Paired\nDonors (%)"]
    h_vals = [
        metrics["het_nb_n50_wilc_bh05"] * 100,
        metrics["het_nb_n200_wilc_bh05"] * 100,
        metrics["het_nb_n50_welch_raw_bh05"] * 100,
        metrics["tcga_6cohort_prop_paired"] * 100,
    ]
    y2 = np.arange(len(h_labels))[::-1]
    ax2.barh(y2, h_vals, color=["#dc2626", "#b91c1c", "#0f766e", "#d97706"], height=0.56)
    for y, v in zip(y2, h_vals):
        ax2.text(v + 2.0, y, f"{v:.1f}%", va="center", fontsize=8.3, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(h_labels, fontsize=8.2)
    ax2.set_xlim(0, 118)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Heteroskedastic Null & 100% Pairing", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Wilcoxon Fails Under Unequal Tumor-Normal Variance",
        "caption": "While Wilcoxon controls permutation FDR under balanced shuffles, 58%–76% of TCGA non-DEGs have >2× tumor-normal variance ratios—where Wilcoxon rejects equal-mean heteroskedastic Negative Binomial nulls at 73.1% (n=50) to 100.0% (n=200), vs. 1.5% for Welch t-test.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_perm_and_pairing.png",
        "title": "Figure 2 · TCGA Permutation Leakage, 100% Unmodeled Donor Pairing & Heteroskedastic Nulls",
        "caption": "Left: Wilcoxon gives 0.0 mean FP on balanced IQR/random shuffles, but leaks 9.6 mean FP (max 144) under extreme-overlap TCGA-LUAD permutations. Right: All 6 staged TCGA cohorts (N=802) are 100% matched donor pairs analyzed unpaired alongside 4 verified script bugs.",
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
