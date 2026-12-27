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
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Huge 10x–49x spread in significant taxa calls across DA tools."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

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
    ax.barh(y, vals, color=["#b91c1c", "#d97706", "#0d9488", "#0f766e"], height=0.56)
    for yi, v in zip(y, vals):
        vr = Decimal(f"{v:.6f}").quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
        ax.text(
            v + 0.9, yi, f"{vr}%", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 48)
    ax.set_xlabel("Mean % of ASVs Flagged Significant Across 38 16S Datasets (N=9,405 Samples)")
    return fig


def plot_layer2_overlap_and_null_fdr(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Multi-tool consensus overlap & null permutation FDR inflation."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: >12-tool consensus overlap & BH-FDR survival in Fig 2
    o_labels = [">12-Tool Overlap\n(Unfiltered)", ">12-Tool Overlap\n(Filtered)", "BH-FDR Survival\n(Fig 2A Unfilt.)", "BH-FDR Survival\n(Fig 2B Filt.)"]
    o_vals = [
        metrics["fig3a_gt12_mean_pct"],
        metrics["fig3b_gt12_mean_pct"],
        (metrics["fig2a_bh_sig"] / metrics["fig2a_nom_sig"]) * 100,
        (metrics["fig2b_bh_sig"] / metrics["fig2b_nom_sig"]) * 100,
    ]
    y1 = np.arange(len(o_labels))[::-1]
    ax1.barh(y1, o_vals, color=["#d97706", "#0f766e", "#2563eb", "#0d9488"], height=0.56)
    for y, v in zip(y1, o_vals):
        ax1.text(v + 1.8, y, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(o_labels, fontsize=8.1)
    ax1.set_xlim(0, 118)
    ax1.set_xlabel("Percentage (%)")
    ax1.set_title("A. Filtering Doubles Consensus Overlap", fontweight="bold", pad=8)

    # Panel B: Null permutation FDR (Excel source_data_all.xlsx)
    n_labels = ["edgeR\n(Filt. Null)", "limma TMM\n(Unf. Null)", "LEfSe\n(Filt. Null)", "ANCOM-II\n(Unf. Null)"]
    n_vals = [
        metrics["fig4b_excel_edger_grand_mean_pct"],
        metrics["fig4a_limma_tmm_grand_mean_pct"],
        4.33,
        0.006,
    ]
    x2 = np.arange(len(n_labels))
    bars = ax2.bar(x2, n_vals, color=["#b91c1c", "#d97706", "#64748b", "#0f766e"], width=0.52)
    ax2.axhline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% Nominal FDR")
    for r, v in zip(bars, n_vals):
        if v < 0.1:
            lbl = f"{v:.3f}%"
        else:
            vr = Decimal(f"{v:.6f}").quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
            lbl = f"{vr}%"
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.35, lbl, ha="center", va="bottom", fontsize=8.1, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax2.set_xticks(x2)
    ax2.set_xticklabels(n_labels, fontsize=8.2)
    ax2.set_ylim(0, 12.8)
    ax2.set_ylabel("Mean Null False Discovery Rate (%)")
    ax2.set_title("B. Null-Permutation FDR (Excel)", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.0)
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
        "title": "Figure 2 · Consensus Overlap, BH-FDR Survival & Null-Permutation FDR",
        "caption": "Left: Prevalence filtering more than doubles >12-tool overlap (17.3% → 38.6%), and 100% of filtered Fig 2B correlations survive BH-FDR. Right: Null-permutation FDR exceeds 5% for edgeR (10.35%) and limma TMM (8.19%), while ANCOM-II stays at 0.006%.",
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
