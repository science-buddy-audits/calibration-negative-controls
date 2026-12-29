#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v1 case_01 (Wirbel et al., Nature Medicine 2019)."""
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
    """Layer 1 (Plain-English): Cross-country CRC classification holds across all 8 cohorts."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Multi-Study Species Model\nLeave-one-country-out (5 cohorts, n=575)",
        "Multi-Study Functional (KEGG)\nLeave-one-country-out (5 cohorts, n=575)",
        "Independent External Validation\n3 unseen countries (IT1, IT2, JP; n=193)",
        "Single-Study Transfer Baseline\nTrain 1 country → test another (n=575)",
    ]
    vals = [
        metrics["species_loso_mean_auc"],
        metrics["kegg_loso_mean_auc"],
        metrics["species_ext_val_mean_auc"],
        metrics["species_transfer_mean_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#64748b"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.015, yi, f"AUROC {v:.3f}", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0.45, 1.02)
    ax.set_xticks([0.50, 0.60, 0.70, 0.80, 0.90, 1.00])
    ax.set_xlabel("Colorectal Cancer Classification AUROC (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_per_cohort_and_specificity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Per-study LOSO & external AUROC plus cross-disease FPR drop."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    loso = {
        "AT-CRC": metrics["species_loso_auc_at_crc"],
        "CN-CRC": metrics["species_loso_auc_cn_crc"],
        "DE-CRC": metrics["species_loso_auc_de_crc"],
        "FR-CRC": metrics["species_loso_auc_fr_crc"],
        "US-CRC": metrics["species_loso_auc_us_crc"],
    }
    ext = {
        "IT-CRC": metrics["species_ext_val_auc_it_crc"],
        "IT-CRC-2": metrics["species_ext_val_auc_it_crc_2"],
        "JP-CRC": metrics["species_ext_val_auc_jp_crc"],
    }
    studies = list(loso.keys()) + list(ext.keys())
    vals = [loso[k] for k in loso] + [ext[k] for k in ext]
    cols = ["#0f766e"] * len(loso) + ["#2563eb"] * len(ext)
    y1 = np.arange(len(studies))[::-1]
    ax1.barh(y1, vals, color=cols, height=0.60)
    ax1.axvline(0.80, color="#475569", linestyle=":", linewidth=0.9)
    for y, v in zip(y1, vals):
        ax1.text(v + 0.012, y, f"{v:.3f}", va="center", fontsize=8.2, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(studies, fontsize=8.4)
    ax1.set_xlim(0.50, 1.02)
    ax1.set_xlabel("Species LASSO AUROC (Teal = LOSO, Blue = External)")
    ax1.set_title("A. Per-Cohort Replication (8 Studies)", fontweight="bold", pad=8)

    groups = ["External Controls\n(n=409)", "Non-CRC Diseases\n(n=310)"]
    s_fpr = [metrics["ext_ctr_fpr_single"] * 100, metrics["ext_dis_fpr_single"] * 100]
    l_fpr = [metrics["ext_ctr_fpr_loso"] * 100, metrics["ext_dis_fpr_loso"] * 100]
    x2 = np.arange(2)
    w = 0.34
    b1 = ax2.bar(x2 - w / 2, s_fpr, width=w, color="#94a3b8", label="Single-Study Model")
    b2 = ax2.bar(x2 + w / 2, l_fpr, width=w, color="#0f766e", label="Multi-Study LOSO")
    for r, v in zip(b1, s_fpr):
        vr = Decimal(f"{v:.4f}").quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.7, f"{vr}%", ha="center", va="bottom", fontsize=8.4, fontweight="bold")
    for r, v in zip(b2, l_fpr):
        vr = Decimal(f"{v:.4f}").quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.7, f"{vr}%", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#115e59")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(groups, fontsize=8.6)
    ax2.set_ylim(0, 34)
    ax2.set_ylabel("False-Positive Rate (%)")
    ax2.set_title("B. Multi-Study Pooling Cuts FPR", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper left", fontsize=8.2)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Cross-Country CRC Signatures Replicate Cleanly",
        "caption": "Multi-study leave-one-country-out models achieve mean AUROC 0.839 (species) and 0.834 (KEGG) across 5 discovery cohorts and 0.802 across 3 completely unseen external cohorts (IT1, IT2, JP), beating single-study transfer (0.743).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_per_cohort_and_specificity.png",
        "title": "Figure 2 · Per-Cohort AUROC Across 8 Countries & Cross-Disease Specificity",
        "caption": "Left: Every discovery (LOSO) and external validation cohort achieves strong CRC discrimination (0.734–0.925). Right: Pooling training studies cuts external control FPR from 18.8% to 9.1% and non-CRC disease FPR from 26.3% to 20.5%.",
        "func": "plot_layer2_per_cohort_and_specificity",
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
