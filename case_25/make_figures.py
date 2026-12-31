#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for Wave 2 case_25 (Torta et al., Nature Communications 2024)."""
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
    """Layer 1 (Plain-English): Authentic standards keep inter-lab CV <14% vs 58.3% non-authentic."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)

    labels = [
        "Cer 24:1 · Authentic IS\nSRM 1950 (n=29 workbooks)",
        "Cer 24:0 · Authentic IS\nSRM 1950 (n=34 workbooks)",
        "Cer 18:0 · Authentic IS\nSRM 1950 (n=31 workbooks)",
        "Cer 16:0 · Authentic IS\nSRM 1950 (n=34 workbooks)",
        "Cer 24:0 · Non-Authentic IS\nNormalized to D7-Cer16:0 (n=34)",
    ]
    vals = [
        metrics["srm_cer24_1_mp_inter_cv_pct"],
        metrics["srm_cer24_0_mp_inter_cv_pct"],
        metrics["srm_cer18_0_mp_inter_cv_pct"],
        metrics["srm_cer16_0_mp_inter_cv_pct"],
        metrics["cer24_0_nonauth_is1_cv_pct"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0f766e", "#0d9488", "#0d9488", "#b91c1c"]
    ax.barh(y, vals, color=colors, height=0.58)
    ax.axvline(14.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.2,
            yi,
            f"{v:.1f}%",
            va="center",
            fontweight="bold",
            fontsize=8.8,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 69)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_xlabel("Inter-laboratory CV across retained workbooks (%)")
    return fig


def plot_layer2_recal_and_foldchange(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): SRM 1950 recalibration CV fold-reduction & matched paired fold changes."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    mats = ["Diabetic (DB)\nRM 8231-1", "High-TG (hTAG)\nRM 8231-2", "Young AA (YAA)\nRM 8231-3"]
    all_folds = [
        metrics["recal_db_mean_fold"],
        metrics["recal_htag_mean_fold"],
        metrics["recal_yaa_mean_fold"],
    ]
    flt_mid = [
        0.5 * (metrics["recal_db_flt_min_fold"] + metrics["recal_db_flt_max_fold"]),
        0.5 * (metrics["recal_htag_flt_min_fold"] + metrics["recal_htag_flt_max_fold"]),
        0.5 * (metrics["recal_yaa_flt_min_fold"] + metrics["recal_yaa_flt_max_fold"]),
    ]
    x1 = np.arange(len(mats))
    w = 0.35
    b1 = ax1.bar(x1 - w / 2, all_folds, width=w, color="#0f766e", label="All 39 workbooks (mean fold)")
    b2 = ax1.bar(x1 + w / 2, flt_mid, width=w, color="#2563eb", label="Tukey-filtered (midrange fold)")
    for r, v in zip(b1, all_folds):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.15, f"{v:.2f}x", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for r, v in zip(b2, flt_mid):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.15, f"{v:.2f}x", ha="center", va="bottom", fontsize=8.5, color="#1e3a8a")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(mats, fontsize=8.5)
    ax1.set_ylim(0, 7.6)
    ax1.set_ylabel("Inter-Lab CV Fold-Reduction (Higher = Better)")
    ax1.set_title("A. SRM 1950 Recalibration Harmonization", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.5)

    fc_labels = [
        "hTAG Cer 24:0\n(n=34 matched)",
        "hTAG Cer 16:0\n(n=32 matched)",
        "DB Cer 18:0\n(n=31 matched)",
        "DB Cer 16:0\n(n=33 matched)",
        "YAA Cer 16:0\n(n=32 matched)",
    ]
    fc_vals = [
        metrics["htag_vs_srm_cer24_0_matched_fc"],
        metrics["htag_vs_srm_cer16_0_matched_fc"],
        metrics["db_vs_srm_cer18_0_matched_fc"],
        metrics["db_vs_srm_cer16_0_matched_fc"],
        metrics["yaa_vs_srm_cer16_0_matched_fc"],
    ]
    y2 = np.arange(len(fc_labels))[::-1]
    cols2 = ["#0f766e", "#0d9488", "#d97706", "#d97706", "#2563eb"]
    ax2.barh(y2, fc_vals, height=0.55, color=cols2)
    ax2.axvline(1.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y2, fc_vals):
        ax2.text(
            v + 0.03,
            yi,
            f"{v:.2f}x",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(fc_labels, fontsize=8.5)
    ax2.set_xlim(0.4, 1.82)
    ax2.set_xlabel("Matched Paired Fold Change vs SRM 1950")
    ax2.set_title("B. Matched Biological Differences (vs SRM)", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Authentic Standards Keep Inter-Lab CV Below 14%",
        "caption": "Across 39 active workbooks (representing 34 unique laboratories before analyte-specific Tukey filtering; 29–34 retained workbooks and 27–30 unique laboratories per analyte: Cer 16:0: 30, Cer 18:0: 28, Cer 24:0: 30, Cer 24:1: 27), authentic isotope-labeled internal standards yield 8.3%–13.7% inter-laboratory CV in NIST SRM 1950 (dashed line = 14%), whereas normalizing Cer 24:0 with non-authentic D7-Cer 16:0 inflates CV 5.16-fold to 58.3%.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_recal_and_foldchange.png",
        "title": "Figure 2 · SRM 1950 Recalibration & Matched Paired Biological Fold Changes",
        "caption": "Left: Rescaling RM 8231 materials by shared SRM 1950 cuts inter-lab CVs 6.23x (DB), 2.66x (hTAG), and 2.12x (YAA). Right: Matched paired intersections confirm strong hTAG elevation (up to 1.55x) and YAA depletion (0.60x), plus modest but consistent DB shifts for Cer 16:0 (0.89x) and Cer 18:0 (1.15x).",
        "func": "plot_layer2_recal_and_foldchange",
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
