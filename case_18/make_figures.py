#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for Wave 2 case_18 (Beale et al., GigaScience 2021)."""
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
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): MEND read fraction across weighting & sensitivity checks."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "All Datasets (Dataset-Weighted)\nN = 2,179 across 48 cohorts (IQR 30.4%–61.3%)",
        "Count-Vector Dedup Sensitivity\nN = 2,170 (9 exact count ties removed)",
        "Excluding Outlier Cohort 4\nN = 2,052 (drops 72 >98%-dup libraries)",
        "Cohort-Equal Weighting\nk = 48 cohort medians (IQR 41.0%–63.2%)",
    ]
    vals = [
        metrics["dataset_weighted_mend_median_pct"],
        metrics["count_vector_dedup_mend_median_pct"],
        metrics["excl_cohort4_mend_median_pct"],
        metrics["cohort_weighted_mend_median_pct"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0d9488", "#2563eb", "#475569"]
    ax.barh(y, vals, color=colors, height=0.56)
    ax.axvline(50.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.2,
            yi,
            f"{v:.2f}%",
            va="center",
            fontweight="bold",
            fontsize=9.0,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 75)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70])
    ax.set_xlabel("Median Mapped Exonic Nonduplicate (MEND) Fraction (%)")
    return fig


def plot_layer2_composition_and_encode(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Read-loss breakdown & ENCODE threshold / depth-duplicate checks."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.6, 4.1), gridspec_kw={"width_ratios": [1.38, 1.0]}, constrained_layout=True
    )

    cats = ["Unmapped\n(% Total)", "Duplicate\n(% Mapped)", "Non-Exonic\n(% MND)", "MEND\n(% Total)"]
    ds_vals = [
        metrics["dataset_weighted_unmap_median_pct"],
        metrics["dataset_weighted_dup_median_pct"],
        metrics["dataset_weighted_nonex_median_pct"],
        metrics["dataset_weighted_mend_median_pct"],
    ]
    coh_vals = [
        metrics["cohort_weighted_unmap_median_pct"],
        metrics["cohort_weighted_dup_median_pct"],
        metrics["cohort_weighted_nonex_median_pct"],
        metrics["cohort_weighted_mend_median_pct"],
    ]
    x1 = np.arange(len(cats))
    w = 0.35
    b1 = ax1.bar(x1 - w / 2, ds_vals, width=w, color="#0f766e", label="Dataset-weighted (N=2,179)")
    b2 = ax1.bar(x1 + w / 2, coh_vals, width=w, color="#64748b", hatch="//", edgecolor="#334155", linewidth=0.5, label="Cohort-weighted (k=48)")
    for r, v in zip(b1, ds_vals):
        ax1.text(r.get_x() + r.get_width() / 2 - 0.05, v + 1.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f172a")
    for r, v in zip(b2, coh_vals):
        ax1.text(r.get_x() + r.get_width() / 2 + 0.05, v + 1.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.0, color="#334155")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(cats, fontsize=9.0)
    ax1.set_ylim(0, 78)
    ax1.set_ylabel("Median Read Fraction (%)")
    ax1.set_title("A. Composition (Dataset vs Cohort)", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper left", fontsize=9.0)

    enc_labels = [
        "Mapped >30M\n<25% MEND",
        "Mapped >30M (No C4)\n<25% MEND",
        "Total >31M &\nMEND ≤15.5M",
        "Mapped >30M\n<50% MEND",
    ]
    enc_vals = [
        metrics["encode_mapped_gt30m_lt25_mend_pct"],
        metrics["encode_mapped_gt30m_excl_c4_lt25_mend_pct"],
        metrics["rmd_total_gt31m_le155m_mend_pct"],
        metrics["encode_mapped_gt30m_lt50_mend_pct"],
    ]
    y2 = np.arange(len(enc_labels))[::-1]
    cols2 = ["#0f766e", "#2563eb", "#d97706", "#64748b"]
    ax2.barh(y2, enc_vals, color=cols2, height=0.56)
    for yi, v in zip(y2, enc_vals):
        ax2.text(
            v + 1.2,
            yi,
            f"{v:.1f}%",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(enc_labels, fontsize=9.0)
    ax2.set_xlim(0, 68)
    ax2.set_xlabel("Share of Qualifying Datasets (%)")
    ax2.set_title("B. ENCODE Depth Thresholds", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Median Mapped Exonic Nonduplicate (MEND) Read Share",
        "caption": "Across 2,179 bulk RNA-seq datasets from 48 cohorts, the median mapped exonic nonduplicate (MEND) read fraction is 50.22% (IQR 30.44%–61.27%), remaining stable under count-vector deduplication (50.21%), Cohort 4 exclusion (52.06%), and cohort-equal weighting (58.91%).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_composition_and_encode.png",
        "title": "Figure 2 · Read-Type Composition & ENCODE Guideline Audit",
        "caption": "Left: Dataset-weighted (N=2,179) vs cohort-weighted (k=48) medians using sequential denominators—unmapped (% of total), duplicate (% of mapped), non-exonic (% of mapped nonduplicate, MND), and MEND (% of total); disjoint counts add to total reads, whereas sequential percentages do not sum to 100%. Right: Among 2,078 libraries meeting Mapped >30M, 339/2,078 (16.31%) have <25% MEND (237/1,951 = 12.15% excluding Cohort 4; conversely, 339/355 = 95.49% of <25% MEND libraries pass Mapped >30M) and 1,042/2,078 (50.14%) have <50% MEND—distinct in both numerator and denominator from the 261/2,083 (12.53%) subset under Total_reads >31M and MEND <=15.5M (manuscript reports 13% [261]).",
        "func": "plot_layer2_composition_and_encode",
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
