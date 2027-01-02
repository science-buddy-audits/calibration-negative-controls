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
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
            "legend.fontsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Matching shrank apparent gut-bacteria differences in 15 of 18 conditions."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 3.6), constrained_layout=True)

    labels = [
        "Adaptive Selected Traits\nQ-weighted (18 conditions)",
        "Uniform 11-Trait Matching\nAll host traits (18 conditions)",
        "Mahalanobis Matching\nSelected traits (18 conditions)",
        "Published Paper Benchmark\n13 of 19 conditions",
    ]
    vals = [
        metrics["frac_red_q"] * 100,
        metrics["frac_red_u"] * 100,
        metrics["frac_red_m"] * 100,
        (13.0 / 19.0) * 100,
    ]
    counts = [f"{metrics['n_red_q']}/18", f"{metrics['n_red_u']}/18", f"{metrics['n_red_m']}/18", "13/19"]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#14b8a6", "#2563eb", "#64748b"]
    hatches = ["", "//", "..", "xx"]
    bars = ax.barh(y, vals, color=colors, edgecolor="#0f172a", linewidth=0.7, height=0.56)
    for bar, h in zip(bars, hatches):
        bar.set_hatch(h)
    for yi, v, c in zip(y, vals, counts):
        ax.text(
            v - 2.0,
            yi,
            f"{v:.1f}% ({c})",
            va="center",
            ha="right",
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.94),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Conditions with smaller gut-bacteria difference (%)")
    return fig


def plot_layer2_t2d_ibd_and_corr(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): T2D vs. IBD PERMANOVA, Table S4B correlation & marginal F-ratios."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.9), constrained_layout=True)

    # Panel A: Canberra PERMANOVA F-statistics (T2D location-only -> matched vs IBD matched & USA alcohol)
    c_labels = ["T2D\nLoc-only\n(N=120)", "T2D\nMatched\n(N=120)", "IBD\nMatched\n(N=326)", "USA Alc.\nUnadj.\n(N=400)"]
    c_vals = [metrics["t2d_fu"], metrics["t2d_fm"], metrics["ibd_fm"], metrics["usa_alc4_f"]]
    x1 = np.arange(len(c_labels))
    c_cols = ["#94a3b8", "#f59e0b", "#0f766e", "#2563eb"]
    c_hatches = ["", "//", "", ".."]
    bars = ax1.bar(x1, c_vals, color=c_cols, edgecolor="#0f172a", linewidth=0.7, width=0.56)
    for r, h, v in zip(bars, c_hatches, c_vals):
        r.set_hatch(h)
        ax1.text(
            r.get_x() + r.get_width() / 2,
            v + 0.05,
            f"F={v:.2f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(c_labels, fontsize=9.0)
    ax1.set_ylim(0, 2.30)
    ax1.set_ylabel("Canberra PERMANOVA F-Statistic")
    ax1.set_title("A. T2D vs. IBD & USA Alcohol", fontweight="bold", pad=8)

    # Panel B: Table S4B correlation & condition-specific Aitchison marginal F-ratios
    dep_n = metrics["depression_marginal_n"]
    thy_n = metrics["thyroid_marginal_n"]
    r_labels = [
        "Table S4B\nLoc-only (r)",
        "Table S4B\nMatched (r)",
        f"Depression\nRatio (N={dep_n:,})",
        f"Thyroid\nRatio (N={thy_n:,})",
    ]
    r_vals = [metrics["r_fu"], metrics["r_fm"], metrics["dep_marg_ratio"], metrics["thy_marg_ratio"]]
    y2 = np.arange(len(r_labels))[::-1]
    r_cols = ["#0f766e", "#14b8a6", "#2563eb", "#64748b"]
    r_hatches = ["", "//", "..", "xx"]
    bars2 = ax2.barh(y2, r_vals, color=r_cols, edgecolor="#0f172a", linewidth=0.7, height=0.56)
    for b, h, yv, v in zip(bars2, r_hatches, y2, r_vals):
        b.set_hatch(h)
        ax2.text(
            v + 0.025,
            yv,
            f"{v:.3f}",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(r_labels, fontsize=9.0)
    ax2.set_xlim(0, 1.24)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel("Pearson r or Marginal F-Ratio")
    ax2.set_title("B. Table S4B r & Marginal Ratios", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Matching Shrank Apparent Differences in 15 of 18 Conditions",
        "caption": "Across 18 testable conditions in the American Gut Project (15 drawn from the 4,324-person core pool; type 2 diabetes, inflammatory bowel disease, and autism use separate eligibility rules), each of three matching methods produced a smaller gut-bacteria community difference statistic than the geographic location-only baseline in 15 of 18 conditions (83.3%; paper benchmark: 13 of 19).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_t2d_ibd_and_corr.png",
        "title": "Figure 2 · T2D vs. IBD PERMANOVA, Table S4B Concordance & Marginal Ratios",
        "caption": "Left: Matching lowers Type 2 diabetes Canberra F from 1.79 (location-only baseline) to 1.37 (N=120/draw; median matched-analysis permutation p=0.006, not a direct test of the drop), while IBD (matched F=1.77, p=0.002, N=326/draw) and unadjusted USA daily vs. never alcohol (F=1.84, p=0.002, N=400) remain large. Right: Independently computed F-statistics track published Table S4B rankings (Pearson r=0.895 before and 0.894 after matching across 18 conditions), and full-core Aitchison marginal F-ratios use condition-specific denominators (Depression N=2,943; Thyroid Disorder N=4,237).",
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
        fig.savefig(out, dpi=300)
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
