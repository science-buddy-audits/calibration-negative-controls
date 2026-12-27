#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_06 (Vujkovic-Cvijin et al., Nature 2020)."""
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
    """Layer 1 (Plain-English): Confounder matching cuts disease effect sizes across 78%-94% of diseases."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Author Q-Weighted Matching\n18 testable diseases (N=4,324)",
        "Uniform-Weight Matching\nSensitivity check (18 diseases)",
        "Mahalanobis-Distance Matching\nSensitivity check (18 diseases)",
        "Paper Reported Benchmark\n13 of 19 diseases reduced",
    ]
    vals = [
        metrics["frac_red_q"] * 100,
        metrics["frac_red_u"] * 100,
        (metrics["n_red_m"] / 18.0) * 100,
        (13.0 / 19.0) * 100,
    ]
    counts = [f"{metrics['n_red_q']}/18", f"{metrics['n_red_u']}/18", f"{metrics['n_red_m']}/18", "13/19"]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#64748b"], height=0.56)
    for yi, v, c in zip(y, vals, counts):
        ax.text(
            v + 1.5, yi, f"{v:.1f}% ({c})", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 114)
    ax.set_xlabel("% of Diseases With Attenuated Microbiome Effect Size After Confounder Matching")
    return fig


def plot_layer2_t2d_ibd_and_corr(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): T2D attenuation vs. persistent IBD signal & Table S4B correlation."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Canberra PERMANOVA F-statistics (T2D unmatched -> matched vs IBD matched)
    c_labels = ["T2D\nUnmatched", "T2D\nMatched", "IBD\nMatched", "USA Alcohol\n(4 vs 0)"]
    c_vals = [metrics["t2d_fu"], metrics["t2d_fm"], metrics["ibd_fm"], metrics["usa_alc4_f"]]
    x1 = np.arange(len(c_labels))
    bars = ax1.bar(x1, c_vals, color=["#94a3b8", "#d97706", "#0f766e", "#2563eb"], width=0.54)
    for r, v in zip(bars, c_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.05, f"F = {v:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(c_labels, fontsize=8.4)
    ax1.set_ylim(0, 2.35)
    ax1.set_ylabel("Canberra PERMANOVA F-Statistic")
    ax1.set_title("A. T2D Attenuation vs. Persistent IBD", fontweight="bold", pad=8)

    # Panel B: Replication correlation against Table S4B & Aitchison marginal ratios
    r_labels = ["Table S4B\nUnmatched F (r)", "Table S4B\nMatched F (r)", "Depression\nAitch. Ratio", "Thyroid\nAitch. Ratio"]
    r_vals = [metrics["r_fu"], metrics["r_fm"], metrics["dep_marg_ratio"], metrics["thy_marg_ratio"]]
    y2 = np.arange(len(r_labels))[::-1]
    ax2.barh(y2, r_vals, color=["#0f766e", "#0d9488", "#2563eb", "#64748b"], height=0.56)
    for y, v in zip(y2, r_vals):
        ax2.text(v + 0.02, y, f"{v:.3f}", va="center", fontsize=8.4, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(r_labels, fontsize=8.3)
    ax2.set_xlim(0, 1.12)
    ax2.set_xlabel("Correlation (r) / Marginal F-Ratio")
    ax2.set_title("B. Table S4B Concordance & Robustness", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Confounder Matching Attenuates 83% of Diseases",
        "caption": "Across 4,324 American Gut Project participants, matching on host variables reduces microbiome PERMANOVA F-statistics in 15/18 testable diseases (83.3%) under Q-weighted, uniform, and Mahalanobis matching (paper benchmark: 13/19).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_t2d_ibd_and_corr.png",
        "title": "Figure 2 · T2D Attenuation vs. Persistent IBD & Table S4B Replication",
        "caption": "Left: Matching attenuates T2D Canberra F from 1.79 to 1.37 (p=0.006), while IBD (F=1.77, p=0.002) and alcohol consumption (F=1.84, p=0.002) remain strong. Right: Unmatched and matched F-statistics correlate at r=0.895 and r=0.894 with Supplementary Table 4B.",
        "func": "plot_layer2_t2d_ibd_and_corr",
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
