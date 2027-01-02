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
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Exact reproduction of Poore >=10x raw-count inflation across 3 cancers."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "Bladder Cancer (BLCA, n=156)\n36,714 / 37,258 pairs ≥10×",
        "Breast Cancer (BRCA, n=238)\n81,736 / 83,476 pairs ≥10×",
        "Head & Neck (HNSC, n=334)\n106,544 / 114,640 pairs ≥10×",
        "BLCA Shared-DB Genera Only\n1,353 genera in KrakenUniq DB",
    ]
    vals = [
        metrics["table2_blca_rate10"] * 100,
        metrics["table2_brca_rate10"] * 100,
        metrics["table2_hnsc_rate10"] * 100,
        metrics["blca_db1353_rate10"] * 100,
    ]
    colors = ["#0f766e", "#0d9488", "#2563eb", "#14b8a6"]
    hatches = ["", "", "", "//"]
    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=colors, edgecolor="#0f172a", linewidth=0.6, height=0.58)
    for bar, h in zip(bars, hatches):
        if h:
            bar.set_hatch(h)
    for yi, v in zip(y, vals):
        ax.text(
            v - 2.0,
            yi,
            f"{v:.2f}%",
            va="center",
            ha="right",
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.4, alpha=0.92),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("% of Poore Raw Counts (≥10 Reads) Inflated ≥10× Over KrakenUniq")
    return fig


def plot_layer2_kingdoms_and_zeros(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Kingdom breakdown (restricted-axis dot plot) & all-zero AUROCs (0-1 bars)."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.5, 4.1), gridspec_kw={"width_ratios": [1.0, 1.25]}, constrained_layout=True
    )

    # Panel A: Restricted-axis dot plot (explicitly labeled 90%-100%) with distinct markers & colors
    cancers = ["BLCA", "HNSC", "BRCA"]
    bact = [metrics[f"table2_{c.lower()}_bacteria_ge10x"] * 100 for c in cancers]
    vir = [metrics[f"table2_{c.lower()}_viruses_ge10x"] * 100 for c in cancers]
    arch = [metrics[f"table2_{c.lower()}_archaea_ge10x"] * 100 for c in cancers]
    x1 = np.arange(3, dtype=float)
    offsets = [-0.25, 0.0, 0.25]
    series = [
        (bact, "#0f766e", "o", "Bacteria"),
        (vir, "#2563eb", "s", "Viruses"),
        (arch, "#d97706", "^", "Archaea"),
    ]
    for idx, (vals, col, marker, lbl) in enumerate(series):
        xs = x1 + offsets[idx]
        ax1.scatter(xs, vals, color=col, marker=marker, s=54, edgecolor="#0f172a", linewidth=0.6, zorder=4, label=lbl, clip_on=False)
        for ci, (xi, v) in enumerate(zip(xs, vals)):
            if idx == 0:
                dx, dy, va = -0.02, -0.55, "top"
            elif idx == 1:
                dx, dy, va = 0.0, -0.60, "top"
            else:
                dx, dy, va = 0.02, 0.45, "bottom"
            ax1.text(
                xi + dx,
                v + dy,
                f"{v:.1f}%",
                ha="center",
                va=va,
                fontsize=9.0,
                fontweight="bold",
                color=col,
                clip_on=False,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.88),
            )

    ax1.set_xticks(x1)
    ax1.set_xticklabels(cancers, fontsize=9.0)
    ax1.set_xlim(-0.68, 2.68)
    ax1.set_ylim(90.0, 100.0)
    ax1.set_yticks([90, 92, 94, 96, 98, 100])
    ax1.set_ylabel("% Pairs ≥10× Inflated\n(Restricted Axis: 90%–100%)")
    ax1.set_title("A. Inflation Across Kingdoms", fontweight="bold", pad=46)
    ax1.legend(
        frameon=False,
        loc="lower center",
        ncol=3,
        fontsize=9.0,
        bbox_to_anchor=(0.5, 1.12),
        columnspacing=0.8,
        handletextpad=0.3,
    )

    # Panel B: Zero-baseline horizontal bars for all-zero Voom-SNM AUROCs
    z_labels = [
        "Thiorhodospira KICH\n(Lower=Tumor, n=84)",
        "V24 PC2–24\n(32 Cancers)",
        "V34 All-Zero\n(32 Cancers)",
        "V24 All-Zero\n(32 Cancers)",
        "Single-Batch UNC\n(28 Cancers)",
    ]
    z_vals = [
        metrics["kich_wgs_thiorhodospira_voom_auc"],
        metrics["clf_m3_v24_pc2to24_med_auc"],
        metrics["clf_m2_v34_med_auc"],
        metrics["clf_m1_v24_med_auc"],
        metrics["clf_m5_sb_v24_med_auc"],
    ]
    z_cols = ["#b91c1c", "#dc2626", "#d97706", "#f59e0b", "#64748b"]
    z_hatches = ["", "//", "", "..", "\\\\"]
    y2 = np.arange(len(z_labels))[::-1]
    bars2 = ax2.barh(y2, z_vals, color=z_cols, edgecolor="#0f172a", linewidth=0.6, height=0.58)
    for bar, h in zip(bars2, z_hatches):
        if h:
            bar.set_hatch(h)
    ax2.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1, zorder=5)
    ax2.text(
        0.50,
        4.52,
        "Chance (0.50)",
        fontsize=9.0,
        color="#334155",
        va="bottom",
        ha="center",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
    )
    for y, v in zip(y2, z_vals):
        ax2.text(
            v - 0.025,
            y,
            f"{v:.3f}",
            va="center",
            ha="right",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(z_labels, fontsize=9.0)
    ax2.set_ylim(-0.6, 4.95)
    ax2.set_xlim(0.0, 1.00)
    ax2.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax2.set_xlabel("Median One-vs-Rest AUROC (or |AUC| Mag.)")
    ax2.set_title("B. All-Zero Voom-SNM Leakage", fontweight="bold", pad=46)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation",
        "caption": "Gihawi et al.'s Table 2 raw-count inflation reproduces to the exact integer across BLCA (98.54%), BRCA (97.92%), and HNSC (92.94%), and persists at 98.84% across the 1,353 genera verified present in the KrakenUniq database (zero-filling absent Table S8 columns).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_kingdoms_and_zeros.png",
        "title": "Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Ranking Verification",
        "caption": "Left (restricted axis, 90%–100%): ≥10× inflation persists across Bacteria (92.5%–98.5%), Viruses (98.5%–99.8%), and Archaea (99.9%–100.0%). Right (0–1 scale): Zero raw counts with varying adjusted values in Poore's Voom-SNM Full matrix yield median one-versus-rest AUROC 0.821–0.882 across 32 cancers (and 0.995 direction-free separation magnitude for Thiorhodospira in KICH, where lower adjusted values identify tumors).",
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
