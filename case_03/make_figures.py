#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_03 (Mallick et al., PLOS Comp Biol 2021)."""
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
    """Layer 1 (Plain-English): Longitudinal FDR beats ZIB/CPLM, yet still exceeds 0.05 nominal target."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "MaAsLin 2 Default\nMultivariable grid (48 settings)",
        "MaAsLin 2 Default\nUnivariate grid 1 (60 settings)",
        "MaAsLin 2 Default\nUnivariate grid 2 (60 settings)",
        "Zero-Inflated Beta Rival\nMultivariable grid (25 settings)",
        "Compound-Poisson Rival\nMultivariable grid (40 settings)",
    ]
    vals = [
        metrics["sim_s010_multiv_lmt_fdr_mean"],
        metrics["sim_s008_univ1_lmt_fdr_mean"],
        metrics["sim_s009_univ2_lmt_fdr_mean"],
        metrics["sim_s010_multiv_zib_fdr_mean"],
        metrics["sim_s010_multiv_cplm_fdr_mean"],
    ]
    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=["#d97706", "#d97706", "#d97706", "#b91c1c", "#991b1b"], edgecolor="#0f172a", linewidth=0.6, height=0.56)
    for bar, h in zip(bars, ["", "", "", "//", "//"]):
        if h:
            bar.set_hatch(h)
    ax.axvline(0.05, color="#0f766e", linestyle="--", linewidth=1.1, label="Nominal 0.05 FDR Target")
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.014, yi, f"FDR {v:.3f}", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 0.80)
    ax.set_xlabel("Mean Empirical False Discovery Rate in Author Longitudinal Grids")
    ax.legend(frameon=False, loc="upper right", fontsize=9.0)
    return fig


def plot_layer2_bovatus_and_multiverse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): B. ovatus sign reversal & HMP2 modeling sensitivity."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.0), constrained_layout=True)

    # Panel A: B. ovatus negative coefficients across all models (paper claimed increase)
    b_labels = [
        "M1 Default\nCD Dysbiosis",
        "M1 Default\nUC Dysbiosis",
        "M11 CLR Norm\nCD Dysbiosis",
        "M11 CLR Norm\nUC Dysbiosis",
        "Author R run1\nCD (TSS+AST)",
    ]
    b_vals = [
        metrics["hmp2_bovatus_m1_cd_beta"],
        metrics["hmp2_bovatus_m1_uc_beta"],
        metrics["hmp2_bovatus_clr_cd_beta"],
        metrics["hmp2_bovatus_clr_uc_beta"],
        metrics["bov_r1_cd"],
    ]
    y1 = np.arange(len(b_labels))[::-1]
    bars1 = ax1.barh(y1, b_vals, color=["#b91c1c", "#dc2626", "#d97706", "#f59e0b", "#64748b"], edgecolor="#0f172a", linewidth=0.6, height=0.56)
    for bar, h in zip(bars1, ["", "", "//", "//", ".."]):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0, color="#334155", linewidth=0.9)
    for y, v in zip(y1, b_vals):
        ax1.text(v - 0.08, y, f"{v:+.2f}", va="center", ha="right", fontsize=9.0, fontweight="bold", color="#7f1d1d")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(b_labels, fontsize=9.0)
    ax1.set_xlim(-4.10, 0.35)
    ax1.set_xlabel("B. ovatus Coefficient (Paper Claimed +)")
    ax1.set_title("A. B. ovatus Sign Reversal", fontweight="bold", pad=8)

    # Panel B: HMP2 Diagnosis Hits (Pooled vs Unpooled BH) across model specs
    m_slugs = ["m1", "m6", "m8", "m11"]
    m_lbls = ["M1 Default\n(Site+Subj)", "M6 Site FE\n+ Coll.", "M8 Global\nPC", "M11 CLR\nNorm."]
    pooled = [metrics[f"mv_{k}_diag_pool_q25"] for k in m_slugs]
    unpooled = [metrics[f"mv_{k}_diag_unp_q25"] for k in m_slugs]
    x2 = np.arange(len(m_slugs))
    w = 0.35
    b1 = ax2.bar(x2 - w / 2, pooled, width=w, color="#64748b", edgecolor="#0f172a", linewidth=0.6, hatch="//", label="Pooled BH")
    b2 = ax2.bar(x2 + w / 2, unpooled, width=w, color="#0f766e", edgecolor="#0f172a", linewidth=0.6, label="Unpooled BH")
    for r, v in zip(b1, pooled):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.9, f"{v}", ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    for r, v in zip(b2, unpooled):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.9, f"{v}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#115e59")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(m_lbls, fontsize=9.0)
    ax2.set_ylim(0, 56)
    ax2.set_ylabel("Significant Diagnosis Hits (q ≤ 0.25)")
    ax2.set_title("B. HMP2 Sensitivity to BH & Spec", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper center", ncol=2, fontsize=9.0)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: MaAsLin 2 Beats Rival Tools Yet Exceeds the 0.05 Target",
        "caption": "MaAsLin 2's default longitudinal model has much lower false discovery rate (0.080 across 48 multivariable settings) than zero-inflated beta (0.556 across 25 settings) and compound-Poisson rivals (0.628 across 40 settings), yet still exceeds the nominal 0.05 target in 34 of 48 multivariable settings (70.8%) and 45–48 of 60 univariate settings (mean 0.132–0.180).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_bovatus_and_multiverse.png",
        "title": "Figure 2 · B. ovatus Sign Reversal & HMP2 Diagnosis Discovery Sensitivity",
        "caption": "Left: B. ovatus (described in text as increased in UC/CD dysbiosis) is negative across every model including the authors' own R expected_results_run1. Right: Under the nested site+subject LMM, HMP2 diagnosis hits drop sharply from pooled to unpooled BH across M1 (40 → 9), M6 site fixed effects (22 → 6), M8 global pseudocount (39 → 10), and M11 CLR normalization (37 → 11).",
        "func": "plot_layer2_bovatus_and_multiverse",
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
