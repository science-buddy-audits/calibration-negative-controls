#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_20 (Bhatia et al., Microorganisms 2025)."""
from __future__ import annotations

import json
import math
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
    """Layer 1 (Plain-English): Separating date-only repair from RNA log10 scaling in 2021 LME."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    kf = metrics["key_factorial_specs"]
    rows = [
        ("Author Faithful Spec (Raw RNA, N=209)", kf["author_faithful_raw"]["lme_p"], "#64748b"),
        ("Date-Only Repair (Raw RNA, N=191)", kf["date_only_repair_raw"]["lme_p"], "#64748b"),
        ("Rev. 1 Multi-Change, Raw RNA (N=59)", kf["rev1_profiled_reml_raw"]["lme_p"], "#d97706"),
        ("Rev. 1 Multi-Change, log10 RNA (N=59)", kf["rev1_profiled_reml_log10"]["lme_p"], "#2563eb"),
        ("Author Dates + log10 RNA Only (N=209)", kf["author_scale_only_log10"]["lme_p"], "#0d9488"),
        ("Repaired Dates + log10 RNA (N=191)", kf["date_and_scale_log10"]["lme_p"], "#0f766e"),
    ]
    labels = [r[0] for r in rows]
    pvals = [r[1] for r in rows]
    vals = [-math.log10(max(p, 1e-10)) for p in pvals]
    cols = [r[2] for r in rows]

    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=cols, height=0.58)
    for bar, h in zip(ax.patches, ["//", "//", "..", "", "", ""]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax.axvline(-math.log10(0.05), color="#334155", linestyle=":", linewidth=1.1, label="p = 0.05 threshold")

    for yi, v, p in zip(y, vals, pvals):
        ptxt = f"p = {p:.1e}" if p < 0.001 else f"p = {p:.4f}"
        ax.text(
            v + 0.12,
            yi,
            ptxt,
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 7.6)
    ax.set_xlabel("2021 Dormitory Clinical Cases ~ RNA LME Strength: -log10(p-value)")
    ax.legend(frameon=False, loc="upper right", fontsize=9.0)
    return fig


def plot_layer2_factorial_and_seasons(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): 32-spec 2^5 factorial matrix & Jan-Apr / May-Jul seasonal shift."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.0), constrained_layout=True)

    mat = metrics["factorial_matrix"]
    groups = [
        ("Raw\nAuthor", [r for r in mat if r["rna_scale"] == "raw" and r["date_mode"] == "author"], "#94a3b8"),
        ("Raw\nRepaired", [r for r in mat if r["rna_scale"] == "raw" and r["date_mode"] == "repaired"], "#d97706"),
        ("log10\nAuthor", [r for r in mat if r["rna_scale"] == "log10" and r["date_mode"] == "author"], "#2563eb"),
        ("log10\nRepaired", [r for r in mat if r["rna_scale"] == "log10" and r["date_mode"] == "repaired"], "#0f766e"),
    ]
    ax1.axhline(-math.log10(0.05), color="#334155", linestyle=":", linewidth=1.0)
    rng = np.random.default_rng(42)
    markers = ["o", "s", "^", "D"]
    for idx, ((lbl, rows, col), mk) in enumerate(zip(groups, markers)):
        ys = [-math.log10(max(r["lme_p"], 1e-10)) for r in rows]
        xs = idx + rng.uniform(-0.16, 0.16, size=len(ys))
        ax1.scatter(xs, ys, color=col, marker=mk, s=46, alpha=0.9, edgecolor="white", linewidth=0.5, zorder=3)
    ax1.set_xticks(range(len(groups)))
    ax1.set_xticklabels([g[0] for g in groups], fontsize=9.0)
    ax1.set_ylim(-0.2, 7.0)
    ax1.set_ylabel("Profiled REML LME -log10(p)")
    ax1.set_title("A. 32-Spec 2^5 Factorial Matrix", fontweight="bold", pad=8)
    ax1.text(0.03, 0.95, "All 16 raw: p > 0.09\nAll 16 log10: p < 0.008", transform=ax1.transAxes,
             va="top", fontsize=9.0, bbox=dict(facecolor="white", edgecolor="#cbd5e1", pad=2.5))

    sems = metrics["seasonal_and_year_shift"]["semester_summaries_jan_apr"]
    order_pairs = [(2021, "Spring"), (2021, "Summer"), (2021, "Fall"), (2022, "Spring"), (2022, "Summer"), (2022, "Fall"), (2023, "Spring")]
    lookup = {(r["year"], r["semester"]): r for r in sems}
    s_labels = [f"{s[:2]}\n'{str(y)[2:]}" for y, s in order_pairs]
    s_vals = [lookup[p]["mean_log10"] for p in order_pairs]
    s_cols = ["#94a3b8" if y == 2021 else ("#0f766e" if y == 2022 else "#2563eb") for y, _ in order_pairs]

    x2 = np.arange(len(order_pairs))
    bars = ax2.bar(x2, s_vals, color=s_cols, width=0.62)
    for bar, (y_yr, _) in zip(bars, order_pairs):
        if y_yr == 2021:
            bar.set_hatch("//")
            bar.set_edgecolor("#475569")
            bar.set_linewidth(0.5)
    for bar, v in zip(bars, s_vals):
        ax2.text(bar.get_x() + bar.get_width() / 2, v + 0.14, f"{v:.1f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(s_labels, fontsize=9.0)
    ax2.set_ylim(0, 11.0)
    ax2.set_ylabel("Mean log10(Positive RNA copies/L)")
    ax2.set_title("B. Geometric-Mean Positive Load", fontweight="bold", pad=8)
    ax2.text(0.03, 0.95, "2021: CFX Connect | 2022-23: CFX96\nSp '22 (n=183) vs '21 (n=91): 214x", transform=ax2.transAxes,
             va="top", fontsize=9.0, bbox=dict(facecolor="white", edgecolor="#cbd5e1", pad=2.5))
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Date-Only Repair Preserves Author Null; log10 Scale Drives Reversal",
        "caption": "Repairing the 48/148 mixed-format dates alone (209 -> 191 dorm-weeks) preserves the authors' raw-scale profiled REML null (p = 0.7046 -> 0.7147). Switching RNA from raw to log10 scale—even on the authors' unfixed dates (p = 0.000009; repaired-log p = 0.000002)—is what drives statistical significance, exposing a multi-change error in the Rev. 1 automated verifier.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_factorial_and_seasons.png",
        "title": "Figure 2 · 32-Specification Factorial Sensitivity Matrix & Manuscript-Aligned Seasonal Shift",
        "caption": "Left: Across all 32 combinations of date parsing, week binning, aggregation, NA handling, and RNA scale, every raw-scale LME is non-significant (p > 0.09) while every log10-scale LME is significant (p < 0.008). Right: Across sampling methods on repaired dates (Jan–Apr Spring, May–Jul Summer), Spring 2022 geometric-mean positive readings (6,718,326.18, N = 183) are +2.3304 log10 (214x) higher than Spring 2021 (31,391.45, N = 91), conflicting with a prose sentence and coinciding with the CFX Connect to CFX96 Touch instrument switch.",
        "func": "plot_layer2_factorial_and_seasons",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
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
