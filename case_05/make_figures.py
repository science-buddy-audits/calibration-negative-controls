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
    """Layer 1 (Plain-English): ANCOM-BC controls FDR at <= 0.05 while edgeR/ZIG inflate to 23%-46%."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "ANCOM-BC (Bonferroni)\nPoisson-Gamma benchmark (N=600)",
        "ANCOM-BC (Matched BH)\nPoisson-Gamma benchmark (N=600)",
        "ANCOM-BC (Soil / Global Patterns)\nReal-template simulation (N=600)",
        "edgeR (BH)\nPoisson-Gamma benchmark (N=600)",
        "ZIG / metagenomeSeq (BH)\nPoisson-Gamma benchmark (N=600)",
    ]
    vals = [
        metrics["sim_large_bonf_fdr"],
        metrics["sim_large_bh_fdr"],
        metrics["sim_soil_ancombc_fdr"],
        metrics["sim_large_edger_fdr"],
        metrics["sim_large_zig_fdr"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#14b8a6", "#d97706", "#b91c1c"], height=0.56)
    ax.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="Nominal 0.05 FDR Target")
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.012, yi, f"FDR {v:.4f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 0.58)
    ax.set_xlabel("Mean Empirical False Discovery Rate (Lower = Better Calibration)")
    ax.legend(frameon=False, loc="upper right", fontsize=8.4)
    return fig


def plot_layer2_stress_and_bias(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Independent Python stress tests & sampling-fraction bias removal."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    s_labels = ["Base 20% DA\n(Nominal)", "Correlated\n(ρ = 0.5)", "Asym. 40%\nAll-Up", "Asym. 60%\n(Boundary)"]
    s_vals = [
        metrics["stress_base_fdr"],
        metrics["stress_rho05_fdr"],
        metrics["stress_asym40_fdr"],
        metrics["stress_asym60_fdr"],
    ]
    y1 = np.arange(len(s_labels))[::-1]
    ax1.barh(y1, s_vals, color=["#0f766e", "#0d9488", "#14b8a6", "#d97706"], height=0.56)
    ax1.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0)
    for y, v in zip(y1, s_vals):
        ax1.text(v + 0.015, y, f"{v:.4f}", va="center", fontsize=8.2, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=8.3)
    ax1.set_xlim(0, 0.78)
    ax1.set_xlabel("Fresh Python Reimplementation FDR")
    ax1.set_title("A. Independent Stress Tests (m=300)", fontweight="bold", pad=8)

    # Panel B: Sampling-fraction variance & 1,000-taxa CPU runtime comparison
    m_labels = ["ANCOM-BC\nResid. Var.", "TSS\nResid. Var."]
    m_vals = [metrics["norm_large_var_ancombc"], metrics["norm_large_var_tss"]]
    x2 = np.arange(2)
    bars = ax2.bar(x2, m_vals, color=["#0f766e", "#b91c1c"], width=0.48)
    for r, v in zip(bars, m_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.005, f"{v:.5f}", ha="center", va="bottom", fontsize=8.6, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(m_labels, fontsize=8.8)
    ax2.set_ylim(0, 0.22)
    ax2.set_ylabel("Between-Group Residual Variance (Fig. 3)")
    ax2.set_title("B. Sampling-Fraction Bias Removal", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Where Competitors Inflate",
        "caption": "Across 600 Poisson-Gamma and Global Patterns simulations, ANCOM-BC keeps mean FDR at 0.005–0.050 (80.5%–85.3% power), whereas edgeR (0.226) and ZIG (0.460) inflate false discoveries 4.5×–9.2× above target.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_stress_and_bias.png",
        "title": "Figure 2 · Fresh Python Stress Tests & Sampling-Fraction Bias Removal",
        "caption": "Left: Fresh Python reimplementation confirms low FDR under nominal, correlated (ρ=0.5), and 40% asymmetric shifts, with an expected boundary failure only at extreme 60% all-up shift. Right: ANCOM-BC eliminates sampling-fraction residual variance (0.00013 vs. TSS 0.17821).",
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
