#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_05 (Lin & Peddada, Nature Communications 2020)."""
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
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): ANCOM-BC controls FDR at <= 0.05 across 600 Poisson-Gamma and 600 soil runs."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    labels = [
        "ANCOM-BC (Bonferroni)\nPoisson-Gamma (600 runs)",
        "ANCOM-BC (Matched BH)\nPoisson-Gamma (600 runs)",
        "ANCOM-BC (Soil Template)\nGlobal Patterns (600 runs)",
        "edgeR (BH)\nPoisson-Gamma (600 runs)",
        "DESeq2 (Soil Template)\nGlobal Patterns (600 runs)",
        "ZIG / metagenomeSeq (BH)\nPoisson-Gamma (600 runs)",
    ]
    vals = [
        metrics["sim_large_bonf_fdr"],
        metrics["sim_large_bh_fdr"],
        metrics["sim_soil_ancombc_fdr"],
        metrics["sim_large_edger_fdr"],
        metrics["sim_soil_deseq2_fdr"],
        metrics["sim_large_zig_fdr"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0d9488", "#14b8a6", "#d97706", "#ea580c", "#b91c1c"]
    bars = ax.barh(y, vals, color=colors, edgecolor="#0f172a", linewidth=0.6, height=0.58)
    for bar, h in zip(bars, ["", "", "", "//", "//", "//"]):
        if h:
            bar.set_hatch(h)
    ax.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="Nominal 0.05 FDR Target")
    for yi, v in zip(y, vals):
        x_txt = max(v, 0.05) + 0.025
        ax.text(
            x_txt, yi, f"FDR {v:.4f}", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Mean Empirical False Discovery Rate (0–1 Probability Scale; Lower = Better)")
    ax.legend(frameon=False, loc="upper right", fontsize=9.0)
    return fig


def plot_layer2_stress_and_bias(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): 40 fresh Python stress-test runs & Fig. 3 overall residual variance (N=60)."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.0), constrained_layout=True)

    s_labels = ["Base 15% DA\n(10 runs)", "Correlated\n(ρ = 0.5, 10 runs)", "Asym. 40%\nAll-Up (10 runs)", "Asym. 60%\nBoundary (10 runs)"]
    s_vals = [
        metrics["stress_base_fdr"],
        metrics["stress_rho05_fdr"],
        metrics["stress_asym40_fdr"],
        metrics["stress_asym60_fdr"],
    ]
    y1 = np.arange(len(s_labels))[::-1]
    bars1 = ax1.barh(y1, s_vals, color=["#0f766e", "#0d9488", "#14b8a6", "#d97706"], edgecolor="#0f172a", linewidth=0.6, height=0.56)
    bars1[-1].set_hatch("//")
    ax1.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="0.05 target")
    for y, v in zip(y1, s_vals):
        # Keep numeric labels well clear of the 0.05 dashed reference line
        x_txt = max(v, 0.05) + 0.04
        ax1.text(
            x_txt, y, f"{v:.4f}", va="center", fontsize=9.0, fontweight="bold", color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=9.0)
    ax1.set_xlim(0.0, 1.0)
    ax1.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax1.set_xlabel("Fresh Python FDR (0–1 Scale)")
    ax1.set_title("A. 40 Fresh Stress-Test Runs (m=300)", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.0)

    # Panel B: Overall sample residual variance across all 60 observations (distinct from group-mean gap)
    m_labels = ["ANCOM-BC\n(N = 60)", "TSS\n(N = 60)"]
    m_vals = [metrics["norm_large_var_ancombc"], metrics["norm_large_var_tss"]]
    x2 = np.arange(2)
    bars = ax2.bar(x2, m_vals, color=["#0f766e", "#b91c1c"], edgecolor="#0f172a", linewidth=0.6, width=0.48)
    bars[1].set_hatch("//")
    for r, v in zip(bars, m_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.006, f"{v:.6f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f172a")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(m_labels, fontsize=9.0)
    ax2.set_ylim(0, 0.22)
    ax2.set_ylabel("Overall Residual Variance (All 60 Obs., Fig. 3)")
    ax2.set_title("B. Sampling-Fraction Residual Variance", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Across 600 Poisson-Gamma and 600 Soil Runs",
        "caption": "Across 600 archived Poisson-Gamma runs and 600 archived Global Patterns soil runs (600 each; plotted on the full 0–1 probability scale), ANCOM-BC keeps mean FDR at 0.005–0.050 (80.5%–85.3% power), whereas edgeR (0.226), DESeq2 (0.275), and ZIG (0.460) inflate false discoveries well above the 0.05 target.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_stress_and_bias.png",
        "title": "Figure 2 · 40 Fresh Python Stress-Test Runs & Fig. 3 Overall Residual Variance (N = 60)",
        "caption": "Left: 40 fresh Python reimplementation runs (4 scenarios × 10 runs, plotted on the 0–1 scale) confirm low FDR under nominal, correlated (ρ=0.5), and 40% all-up shifts, with an expected 62.4% (0.6240) FDR breakdown at 60% all-up shift. Right: Overall sample residual variance across all 60 observations in Fig. 3 drops from 0.178208 (TSS) to 0.000128 (ANCOM-BC), distinct from the group-mean separation gap (0.837224 vs. 0.003483).",
        "func": "plot_layer2_stress_and_bias",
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
