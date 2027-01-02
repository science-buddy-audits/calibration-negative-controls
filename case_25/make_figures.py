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
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
            "legend.fontsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Authentic standards keep SRM 1950 variability at 8.3%–13.7% vs. 58.3% for mismatched Cer 24:0."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 3.7), constrained_layout=True)

    labels = [
        "Cer 24:1 · Authentic IS\nSRM 1950 (n=29 wb, 27 labs)",
        "Cer 24:0 · Authentic IS\nSRM 1950 (n=34 wb, 30 labs)",
        "Cer 18:0 · Authentic IS\nSRM 1950 (n=31 wb, 28 labs)",
        "Cer 16:0 · Authentic IS\nSRM 1950 (n=34 wb, 30 labs)",
        "Cer 24:0 · Non-Authentic IS\nD7-Cer 16:0 (n=34 wb)",
    ]
    vals = [
        metrics["srm_cer24_1_mp_inter_cv_pct"],
        metrics["srm_cer24_0_mp_inter_cv_pct"],
        metrics["srm_cer18_0_mp_inter_cv_pct"],
        metrics["srm_cer16_0_mp_inter_cv_pct"],
        metrics["cer24_0_nonauth_is1_cv_pct"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0f766e", "#14b8a6", "#14b8a6", "#b91c1c"]
    hatches = ["", "", "", "", "///"]
    bars = ax.barh(y, vals, color=colors, edgecolor="#0f172a", linewidth=0.7, height=0.58)
    for b, h in zip(bars, hatches):
        b.set_hatch(h)
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.3,
            yi,
            f"{v:.1f}%",
            va="center",
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 70)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_xlabel("Between-laboratory variability (CV %) in NIST SRM 1950")
    return fig


def plot_layer2_recal_and_foldchange(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): SRM 1950 recalibration CV fold-reduction & matched paired fold changes."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.2, 4.0), gridspec_kw={"width_ratios": [1.12, 1.0]}, constrained_layout=True
    )

    mats = ["Diabetic\n(DB)", "High-TG\n(hTAG)", "Young AA\n(YAA)"]
    all_folds = [
        metrics["recal_db_mean_fold"],
        metrics["recal_htag_mean_fold"],
        metrics["recal_yaa_mean_fold"],
    ]
    flt_means = [
        metrics["recal_db_flt_mean_fold"],
        metrics["recal_htag_flt_mean_fold"],
        metrics["recal_yaa_flt_mean_fold"],
    ]
    x1 = np.arange(len(mats))
    w = 0.38
    b1 = ax1.bar(
        x1 - w / 2 - 0.02,
        all_folds,
        width=w,
        color="#0f766e",
        edgecolor="#0f172a",
        linewidth=0.7,
        label="All 39 workbooks (mean)",
    )
    b2 = ax1.bar(
        x1 + w / 2 + 0.02,
        flt_means,
        width=w,
        color="#60a5fa",
        edgecolor="#1e3a8a",
        linewidth=0.7,
        hatch="///",
        label="Tukey-filtered (mean)",
    )
    for r, v in zip(b1, all_folds):
        ax1.text(
            r.get_x() + r.get_width() / 2 - 0.03,
            v + 0.14,
            f"{v:.2f}x",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
        )
    for r, v in zip(b2, flt_means):
        ax1.text(
            r.get_x() + r.get_width() / 2 + 0.03,
            v + 0.14,
            f"{v:.2f}x",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color="#1e3a8a",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(mats, fontsize=9.2)
    ax1.set_ylim(0, 7.9)
    ax1.set_ylabel("Between-Lab CV Fold-Reduction")
    ax1.set_title("A. SRM 1950 Recalibration", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.0)

    fc_labels = [
        "hTAG Cer 24:0\n(n=34)",
        "hTAG Cer 16:0\n(n=32)",
        "DB Cer 18:0\n(n=31)",
        "DB Cer 16:0\n(n=33)",
        "YAA Cer 16:0\n(n=32)",
    ]
    fc_vals = [
        metrics["htag_vs_srm_cer24_0_matched_fc"],
        metrics["htag_vs_srm_cer16_0_matched_fc"],
        metrics["db_vs_srm_cer18_0_matched_fc"],
        metrics["db_vs_srm_cer16_0_matched_fc"],
        metrics["yaa_vs_srm_cer16_0_matched_fc"],
    ]
    y2 = np.arange(len(fc_labels))[::-1]
    cols2 = ["#0f766e", "#14b8a6", "#d97706", "#b45309", "#2563eb"]
    markers2 = ["o", "s", "D", "^", "v"]
    ax2.axvline(1.0, color="#334155", linestyle=":", linewidth=1.1)
    for yi, v, col, mk in zip(y2, fc_vals, cols2, markers2):
        ax2.hlines(yi, 1.0, v, color=col, linewidth=2.6, alpha=0.85)
        ax2.scatter([v], [yi], s=70, color=col, marker=mk, edgecolor="#0f172a", linewidth=0.6, zorder=4)
        off = 0.05 if v >= 1.0 else -0.05
        ha = "left" if v >= 1.0 else "right"
        ax2.text(
            v + off,
            yi,
            f"{v:.2f}x",
            va="center",
            ha=ha,
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(fc_labels, fontsize=9.0)
    ax2.set_xlim(0.18, 1.98)
    ax2.set_xticks([0.4, 0.7, 1.0, 1.3, 1.6])
    ax2.set_ylim(-0.55, 4.55)
    ax2.set_xlabel("Matched Fold Change (restricted axis)")
    ax2.set_title("B. Matched Fold Changes", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Authentic Standards Kept SRM 1950 Variability at 8.3%–13.7%",
        "caption": "Across 39 active workbooks (34 distinct laboratories before analyte-specific Tukey filtering; 29–34 retained workbooks and 27–30 unique laboratories per analyte), authentic isotope-labeled internal standards yield 8.33%–13.69% between-laboratory variability (CV) in the NIST SRM 1950 reference pool. Specifically for Cer 24:0 across 34 retained workbooks, normalizing with non-authentic D7-Cer 16:0 increases variability 5.16-fold from 11.29% to 58.28%.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_recal_and_foldchange.png",
        "title": "Figure 2 · SRM 1950 Recalibration & Matched Biological Fold Changes",
        "caption": "Left: Rescaling RM 8231 materials by shared SRM 1950 cuts mean between-laboratory CV 6.23x (DB), 2.66x (hTAG), and 2.12x (YAA) across all 39 workbooks, and 2.85x (DB), 2.02x (hTAG), and 2.06x (YAA) as arithmetic means across the four analytes after Tukey filtering. Right: Matched paired intersections (paired workbook counts shown) confirm hTAG elevation (up to 1.55x) and YAA depletion (0.60x), plus modest DB shifts for Cer 16:0 (0.89x) and Cer 18:0 (1.15x).",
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
