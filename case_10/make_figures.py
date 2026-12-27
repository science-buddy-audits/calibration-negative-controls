#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_10 (Gihawi et al., mBio 2023)."""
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
    """Layer 1 (Plain-English): Exact reproduction of Poore >=10x raw-count inflation across 3 cancers."""
    _apply_style()
    t2 = metrics["table2"]
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Bladder Cancer (BLCA, n=156)\n36,714 / 37,258 pairs ≥10× inflated",
        "Breast Cancer (BRCA, n=238)\n81,736 / 83,476 pairs ≥10× inflated",
        "Head & Neck (HNSC, n=334)\n106,544 / 114,640 pairs ≥10× inflated",
        "BLCA Shared-DB Genera Only\n1,353 genera verified in KrakenUniq DB",
    ]
    vals = [
        t2["BLCA"]["rate10"] * 100,
        t2["BRCA"]["rate10"] * 100,
        t2["HNSC"]["rate10"] * 100,
        metrics["blca_db1353_rate10"] * 100,
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#14b8a6"], height=0.56)
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.0, yi, f"{v:.2f}%", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 114)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("% of Poore Raw Read Counts (≥10 Reads) Inflated ≥10× Over KrakenUniq")
    return fig


def plot_layer2_kingdoms_and_zeros(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Kingdom breakdown of >=10x inflation & all-zero Voom-SNM discrimination."""
    _apply_style()
    t2 = metrics["table2"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Kingdom breakdown across BLCA, HNSC, BRCA
    cancers = ["BLCA", "HNSC", "BRCA"]
    bact = [t2[c]["by_kingdom"]["Bacteria"]["ge10x"] * 100 for c in cancers]
    vir = [t2[c]["by_kingdom"]["Viruses"]["ge10x"] * 100 for c in cancers]
    arch = [t2[c]["by_kingdom"]["Archaea"]["ge10x"] * 100 for c in cancers]
    x1 = np.arange(3)
    w = 0.26
    x_nudges = [-0.04, 0.0, 0.06]
    y_nudges = [0.6, 0.6, 1.9]
    for idx, (vals, col, lbl) in enumerate([(bact, "#0f766e", "Bacteria"), (vir, "#2563eb", "Viruses"), (arch, "#d97706", "Archaea")]):
        bars = ax1.bar(x1 + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for r, v in zip(bars, vals):
            ax1.text(
                r.get_x() + r.get_width() / 2 + x_nudges[idx],
                v + y_nudges[idx],
                f"{v:.1f}%",
                ha="center",
                va="bottom",
                fontsize=7.0,
                fontweight="bold",
            )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(cancers, fontsize=8.8)
    ax1.set_ylim(80, 111)
    ax1.set_yticks([80, 85, 90, 95, 100])
    ax1.set_ylabel("% Pairs ≥10× Inflated")
    ax1.set_title("A. Inflation Persists Across All Kingdoms", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper center", ncol=3, fontsize=7.6, bbox_to_anchor=(0.5, 1.01))

    # Panel B: All-zero Voom-SNM classification AUROCs (reproducing Gihawi's normalization-leakage finding)
    z_labels = [
        "Thiorhodospira KICH\n(All-Zero WGS, n=84)",
        "V24 All-Zero PC2–24\n(32 Cancers, n=13,508)",
        "V34 All-Zero Matrix\n(32 Cancers, n=12,862)",
        "V24 All-Zero Matrix\n(32 Cancers, n=13,508)",
        "Single-Batch UNC V24\n(28 Cancers, n=8,347)",
    ]
    clf = metrics["classifiers"]
    z_vals = [
        metrics["kich_wgs_thiorhodospira_zero"]["voom_thio_auc"],
        clf["M3_V24_PC2to24_Pat3CV"]["med_auc"],
        clf["M2_V34_AllZero_Pat3CV"]["med_auc"],
        clf["M1_V24_AllZero_Pat3CV"]["med_auc"],
        clf["M5_SB_V24_Pat3CV"]["med_auc"],
    ]
    y2 = np.arange(len(z_labels))[::-1]
    ax2.barh(y2, z_vals, color=["#b91c1c", "#dc2626", "#d97706", "#f59e0b", "#64748b"], height=0.56)
    ax2.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v in zip(y2, z_vals):
        ax2.text(v + 0.015, y, f"{v:.3f}", va="center", fontsize=8.1, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(z_labels, fontsize=7.8)
    ax2.set_xlim(0.40, 1.12)
    ax2.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax2.set_xlabel("Median One-vs-Rest AUROC (0.50 = Chance)")
    ax2.set_title("B. All-Zero Voom-SNM Leakage Holds", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation",
        "caption": "Gihawi et al.'s Table 2 raw-count inflation reproduces to the exact integer across BLCA (98.54%), BRCA (97.92%), and HNSC (92.94%), and persists at 98.84% when restricted to the 1,353 genera verified present in the KrakenUniq database.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_kingdoms_and_zeros.png",
        "title": "Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Classification Verification",
        "caption": "Left: ≥10× inflation persists across Bacteria (92.5%–98.5%), Viruses (98.5%–99.8%), and Archaea (99.9%–100.0%). Right: Strictly all-zero submatrices of Poore's Voom-SNM Full matrix yield median AUROC 0.821–0.882 across 32 cancers (and 0.995 for Thiorhodospira in KICH).",
        "func": "plot_layer2_kingdoms_and_zeros",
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
