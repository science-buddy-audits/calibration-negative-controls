#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_07 (Nearing et al., Nature Communications 2022)."""
from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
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
    """Layer 1 (Plain-English): Huge 10x-49x spread in significant taxa calls across DA tools."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "limma voom (TMMwsp)\nUnfiltered 38-dataset mean",
        "edgeR (TMM)\nPrevalence-filtered 38-dataset mean",
        "ANCOM-II (Conservative)\nPrevalence-filtered 38-dataset mean",
        "ANCOM-II (Conservative)\nUnfiltered 38-dataset mean",
    ]
    vals = [
        metrics["fig1a_limma_tmmwsp_mean_pct"],
        metrics["fig1b_edger_mean_pct"],
        metrics["fig1b_ancom_mean_pct"],
        metrics["fig1a_ancom_mean_pct"],
    ]
    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=["#b91c1c", "#d97706", "#0d9488", "#0f766e"], edgecolor="#0f172a", linewidth=0.6, height=0.56)
    for bar, h in zip(bars, ["//", "", "", "//"]):
        if h:
            bar.set_hatch(h)
    for yi, v in zip(y, vals):
        vr = Decimal(f"{v:.6f}").quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
        ax.text(
            v + 0.9, yi, f"{vr}%", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 49)
    ax.set_xlabel("Mean % of ASVs Flagged Significant Across 38 16S Datasets (N=9,405 Samples)")
    return fig


def plot_layer2_overlap_and_null_fdr(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Multi-tool consensus overlap & null-split mean % sig. vs empirical FDR."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.1), constrained_layout=True)

    # Panel A: >12-tool consensus overlap & BH-FDR survival in Fig 2
    o_labels = [
        ">12-Tool Overlap\n(Unfiltered)",
        ">12-Tool Overlap\n(Filtered)",
        "BH-FDR Survival\n(Fig 2A Unfilt.)",
        "BH-FDR Survival\n(Fig 2B Filt.)",
    ]
    o_vals = [
        metrics["fig3a_gt12_mean_pct"],
        metrics["fig3b_gt12_mean_pct"],
        metrics["fig2a_bh_survival_prop"] * 100.0,
        metrics["fig2b_bh_survival_prop"] * 100.0,
    ]
    y1 = np.arange(len(o_labels))[::-1]
    bars1 = ax1.barh(y1, o_vals, color=["#d97706", "#0f766e", "#2563eb", "#0d9488"], edgecolor="#0f172a", linewidth=0.6, height=0.56)
    for bar, h in zip(bars1, ["//", "", "//", ""]):
        if h:
            bar.set_hatch(h)
    for y, v in zip(y1, o_vals):
        if v >= 70.0:
            ax1.text(
                v - 2.5, y, f"{v:.1f}%", va="center", ha="right", fontsize=9.0, fontweight="bold",
                color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
            )
        else:
            ax1.text(
                v + 1.8, y, f"{v:.1f}%", va="center", ha="left", fontsize=9.0, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
            )
    ax1.set_yticks(y1)
    ax1.set_yticklabels(o_labels, fontsize=9.0)
    ax1.set_xlim(0, 100)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xlabel("Percentage (%)")
    ax1.set_title("A. Filtering Doubles Overlap", fontweight="bold", pad=28)

    # Panel B: Filtered Fig. 4B — Authors' Mean % ASVs Sig. vs Formal Complete-Null Empirical FDR (N=800 runs per tool)
    tools = ["edgeR", "LEfSe", "ANCOM-II", "ALDEx2"]
    mean_pct_vals = [
        metrics["fig4b_filt_edger_mean_pct_sig"],
        metrics["fig4b_filt_lefse_mean_pct_sig"],
        metrics["fig4b_filt_ancom2_mean_pct_sig"],
        metrics["fig4b_filt_aldex2_mean_pct_sig"],
    ]
    emp_fdr_vals = [
        metrics["fig4b_filt_edger_empirical_fdr_pct"],
        metrics["fig4b_filt_lefse_empirical_fdr_pct"],
        metrics["fig4b_filt_ancom2_empirical_fdr_pct"],
        metrics["fig4b_filt_aldex2_empirical_fdr_pct"],
    ]
    x2 = np.arange(len(tools))
    w = 0.36
    b1 = ax2.bar(x2 - w / 2, mean_pct_vals, width=w, color="#2563eb", edgecolor="#0f172a", linewidth=0.6, label="Mean % Sig.")
    b2 = ax2.bar(x2 + w / 2, emp_fdr_vals, width=w, color="#b91c1c", edgecolor="#0f172a", linewidth=0.6, hatch="//", label="Null FDR")
    ax2.axhline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% Nom.")

    for r, v in zip(b1, mean_pct_vals):
        lbl = f"{v:.3f}%" if v < 0.1 else f"{v:.1f}%"
        y_pos = v + 6.5 if v < 1.0 else v + 2.2
        ax2.text(
            r.get_x() + r.get_width() / 2 - 0.05, y_pos, lbl, ha="center", va="bottom",
            fontsize=9.0, fontweight="bold", color="#1e3a8a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.85),
        )
    for r, v in zip(b2, emp_fdr_vals):
        lbl = f"{v:.2f}%" if v < 1.0 else f"{v:.1f}%"
        if v >= 80.0:
            ax2.text(
                r.get_x() + r.get_width() / 2, v - 4.0, lbl, ha="center", va="top",
                fontsize=9.0, fontweight="bold", color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.92),
            )
        else:
            y_pos = v + 15.0 if v < 1.0 else v + 2.2
            ax2.text(
                r.get_x() + r.get_width() / 2 + 0.05, y_pos, lbl, ha="center", va="bottom",
                fontsize=9.0, fontweight="bold", color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.85),
            )

    ax2.set_xticks(x2)
    ax2.set_xticklabels(tools, fontsize=9.0)
    ax2.set_ylim(0, 100)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("Percentage (%)")
    ax2.set_title("B. Fig. 4B Null: % Sig. vs FDR", fontweight="bold", pad=28)
    ax2.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=3,
        fontsize=9.0,
        columnspacing=0.4,
        handletextpad=0.25,
    )
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets",
        "caption": "Across 38 16S datasets (9,405 samples), limma voom (TMMwsp) flags 40.5% of ASVs on average unfiltered (edgeR 32.5% filtered), whereas conservative ANCOM-II flags just 0.83% unfiltered and 3.83% filtered.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_overlap_and_null_fdr.png",
        "title": "Figure 2 · Consensus Overlap, BH-FDR Survival & Fig. 4B Mean % Sig. vs Complete-Null Empirical FDR",
        "caption": "Left: Prevalence filtering more than doubles >12-tool overlap (17.3% → 38.6%), and 100% of filtered Fig 2B nominal correlations survive BH-FDR. Right: On 800 filtered null runs per tool (8 datasets × 100 replicates), ANCOM-II averages 0.029% ASVs significant but has 25.1% complete-null empirical FDR (201/800 runs with ≥1 hit), whereas ALDEx2 stays controlled at 0.75% (6/800) and edgeR/LEfSe reach 98.6%/99.9%.",
        "func": "plot_layer2_overlap_and_null_fdr",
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
