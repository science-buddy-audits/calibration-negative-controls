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
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Matched-null discovery check vs. unequal-dispersion estimand sensitivity."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 4.3), constrained_layout=True)

    rank_p = metrics["het_nb_tie_adj_rank_prob"]
    labels = [
        f"Wilcoxon (n=200/grp) · Stress\n1×1,000; disp 0.2 vs 2.0 (p={rank_p:.6f})",
        "Welch t-test (n=200/grp) · Stress\nSame equal-mean unequal-disp family",
        f"Wilcoxon (n=50/grp) · Stress\n1×1,000; disp 0.2 vs 2.0 (p={rank_p:.6f})",
        "Welch t-test (n=50/grp) · Stress\nSame equal-mean unequal-disp family",
        "Wilcoxon (n=50/grp) · Matched Null\n0/20 families (20×1,000; p=0.500)",
        "Welch t-test (n=50/grp) · Matched Null\n0/20 families (20×1,000; p=0.500)",
    ]
    vals = [
        metrics["het_nb_n200_wilc_bh05"] * 100,
        metrics["het_nb_n200_welch_raw_bh05"] * 100,
        metrics["het_nb_n50_wilc_bh05"] * 100,
        metrics["het_nb_n50_welch_raw_bh05"] * 100,
        metrics["exch_nb_n50_wilc_family_fdr"] * 100,
        metrics["exch_nb_n50_welch_raw_family_fdr"] * 100,
    ]
    y = np.arange(len(labels))[::-1]
    bars = ax.barh(
        y,
        vals,
        color=["#b91c1c", "#0f766e", "#dc2626", "#0d9488", "#0284c7", "#38bdf8"],
        edgecolor="#0f172a",
        linewidth=0.6,
        height=0.58,
    )
    for bar, h in zip(bars, ["//", "//", "//", "//", "", ""]):
        if h:
            bar.set_hatch(h)
    ax.axvline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% BH Threshold")
    for yi, v in zip(y, vals):
        if v >= 65.0:
            ax.text(
                v - 2.0,
                yi,
                f"{v:.1f}%",
                va="center",
                ha="right",
                fontweight="bold",
                fontsize=9.0,
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92),
            )
        else:
            ax.text(
                v + 1.8,
                yi,
                f"{v:.1f}%",
                va="center",
                ha="left",
                fontweight="bold",
                fontsize=9.0,
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
            )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("BH < 0.05 Rejection % (Stress) or % of Families with Discoveries (Matched Null)")
    ax.legend(frameon=False, loc="lower right", fontsize=9.0)
    return fig


def plot_layer2_perm_and_pairing(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): TCGA permutation regimes & evidence-based author-script taxonomy."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.0), constrained_layout=True)

    # Panel A: Mean discoveries across TCGA shuffle regimes
    p_labels = [
        "TCGA Bal.\n(15+15)",
        "Example\n200 Shuf.",
        "LUAD Flips\n(NB-Log)",
        "LUAD Ext.\n(15 Shuf.)",
    ]
    p_vals = [
        metrics["tcga_iqr_rand_wilc_mean_fp"],
        metrics["example_wilc_200perm_mean_fp"],
        metrics["luad_paired_flip_nblog_mean_fp"],
        metrics["luad_extreme_overlap_wilc_mean_fp"],
    ]
    x1 = np.arange(len(p_labels))
    bars = ax1.bar(x1, p_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], edgecolor="#0f172a", linewidth=0.6, width=0.52)
    for bar, h in zip(bars, ["", "", "//", "//"]):
        if h:
            bar.set_hatch(h)
    for r, v in zip(bars, p_vals):
        ax1.text(
            r.get_x() + r.get_width() / 2,
            v + 0.25,
            f"{v:.2f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(p_labels, fontsize=9.0)
    ax1.set_ylim(0, 11.4)
    ax1.set_ylabel("Mean Discoveries per Shuffle")
    ax1.set_title("A. Shuffle Discoveries & Residual Signal", fontweight="bold", pad=8)

    # Panel B: Evidence-based taxonomy of the 4 audited author-script checks
    t_labels = [
        "Confirmed Discrep.\n(NOISeq -s=l L286)",
        "Method Choice\n(DESeq2 filter)",
        "Sensitivity Concern\n(edgeR robust)",
        "Unresolved Prov.\n(1st-3rd vs 1000P)",
    ]
    t_vals = [
        metrics["confirmed_implementation_discrepancy_count"],
        metrics["methodological_choice_count"],
        metrics["sensitivity_concern_count"],
        metrics["unresolved_provenance_inconsistency_count"],
    ]
    y2 = np.arange(len(t_labels))[::-1]
    bars2 = ax2.barh(y2, t_vals, color=["#b91c1c", "#0284c7", "#d97706", "#64748b"], edgecolor="#0f172a", linewidth=0.6, height=0.54)
    for bar, h in zip(bars2, ["//", "", "..", "\\\\"]):
        if h:
            bar.set_hatch(h)
    for yi, v in zip(y2, t_vals):
        ax2.text(
            v + 0.06,
            yi,
            f"{int(v)}",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_labels, fontsize=9.0)
    ax2.set_xlim(0, 1.45)
    ax2.set_xticks([0, 1])
    ax2.set_xlabel("Count Among 4 Audited Checks")
    ax2.set_title("B. Script Taxonomy (Not 4 Bugs)", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Matched-Null Discovery Check vs. Unequal-Dispersion Estimand Sensitivity",
        "caption": "In 20 independent identical-distribution NB families of 1,000 genes at n=50/group (rank probability 0.500), both Wilcoxon and Welch produced 0 discoveries (0/20 families; finite empirical check, not universal FDR proof). In the equal-mean unequal-dispersion stress test (1 family of 1,000 genes per sample size; disp 0.2 vs 2.0; exact tie-adjusted rank probability 0.657953), Wilcoxon rejects 73.1% vs. 1.5% for Welch at n=50/group and 100.0% vs. 0.0% for Welch at n=200/group (BH<0.05), reflecting stochastic-equality vs. mean-equality estimands.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_perm_and_pairing.png",
        "title": "Figure 2 · TCGA Shuffle Discoveries & Evidence-Based Author-Script Taxonomy",
        "caption": "Left: Mean discoveries (not universal FDR proof): Wilcoxon averaged 0.00 across 15 central and 15 random shuffles per cohort (BH<0.01) and 0.060 across 200 example shuffles (BH<0.05); the 15 extreme-overlap TCGA-LUAD shuffles yielded 14 zeros and one 144 (mean 9.60, median 0; rejections under residual signal, not verified false positives); 10 within-pair sign-flips averaged 2.10 under the approximate Python NB-Log proxy. Right: 4 audited script checks separate 1 confirmed NOISeq -s=l discrepancy (dataProcessing.sh L286 vs. -s=n at L308) from 3 distinct caveats.",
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
