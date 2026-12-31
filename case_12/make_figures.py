#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_12 (Brick et al., RSOS 2020)."""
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
    """Layer 1 (Plain-English): Comprehension (H1, H3) holds strongly; 6-week recall (H2) is small & fragile."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)

    labels = [
        "H1: Baseline Comprehension\n(T1, N=2,305; Flu item 8 fixed)",
        "H3: 6-Week Comprehension\n(T2, N=1,666; Flu item 8 fixed)",
        "H2: 6-Week Recall (Recalc. CI)\n(T2, N=1,666; pooled-SD Wald, 3.2× wider)",
        "H2: 6-Week Recall (Published CI)\n(Reported 0.09–0.15 in paper)",
    ]
    ds = [
        metrics["h1_d_fix"],
        metrics["h3_d_fix"],
        metrics["h2_d_fix"],
        0.12,
    ]
    lows = [
        metrics["h1_ci_low_fix"],
        metrics["h3_ci_low_fix"],
        metrics["h2_ci_low_fix"],
        0.09,
    ]
    highs = [
        metrics["h1_ci_high_fix"],
        metrics["h3_ci_high_fix"],
        metrics["h2_ci_high_fix"],
        0.15,
    ]
    colors = ["#0f766e", "#0d9488", "#d97706", "#94a3b8"]
    y = np.arange(len(labels))[::-1]

    ax.axvline(0.0, color="#334155", linewidth=0.9)
    ax.axvline(0.20, color="#dc2626", linestyle=":", linewidth=1.2, label="Preregistered SESOI (d = 0.20)")
    for yi, d, lo, hi, col in zip(y, ds, lows, highs, colors):
        ax.hlines(yi, lo, hi, color=col, linewidth=3.0)
        ax.plot(d, yi, "o", color=col, markersize=7.5, zorder=4)
        ax.text(
            hi + 0.015,
            yi,
            f"d = {d:.3f} [{lo:.3f}, {hi:.3f}]",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a" if col != "#94a3b8" else "#475569",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(-0.02, 0.78)
    ax.set_xlabel("Standardized Effect Size: Fact Box vs. Text (Cohen's d, 95% CI)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)
    return fig


def plot_layer2_bug_and_h2_sensitivity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Flu item 8 scoring bug impact & H2 recall specification fragility."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Unfixed OSF vs Repaired vs Paper Reported Cohen's d
    cats = ["H1 Baseline\nComprehension", "H3 Follow-Up\nComprehension", "H2 6-Week\nRecall"]
    unfixed = [metrics["h1_d_orig"], metrics["h3_d_orig"], metrics["h2_d_orig"]]
    fixed = [metrics["h1_d_fix"], metrics["h3_d_fix"], metrics["h2_d_fix"]]
    paper = [0.39, 0.43, 0.12]
    x1 = np.arange(len(cats))
    w = 0.25
    b1 = ax1.bar(x1 - w, unfixed, width=w, color="#dc2626", alpha=0.85, label="Unfixed OSF (Flu Q8 bug)")
    b2 = ax1.bar(x1, fixed, width=w, color="#0f766e", label="Repaired OSF")
    b3 = ax1.bar(x1 + w, paper, width=w, color="#64748b", label="Paper Reported")
    for bars in (b1, b2, b3):
        for r in bars:
            v = r.get_height()
            ax1.text(
                r.get_x() + r.get_width() / 2,
                v + 0.012,
                f"{v:.2f}",
                ha="center",
                va="bottom",
                fontsize=7.8,
                fontweight="bold",
            )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(cats, fontsize=8.5)
    ax1.set_ylim(0, 0.58)
    ax1.set_ylabel("Cohen's d (Fact Box vs. Text)")
    ax1.set_title("A. Flu Item 8 Bug (172 T1 / 112 T2 Text '62'→0)", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=7.8)

    # Panel B: H2 6-Week Recall p-values across specifications (-log10 p)
    specs = [
        "Archived R: format*comp\n(Type I, archived scores)",
        "Archived R: format*comp\n(Type II, repaired scores)",
        "MS Additive: +topic+comp\n(Type I, repaired scores)",
        "MS Additive: +topic+comp\n(Type II, repaired scores)",
        "Unweighted Total Effect\n(repaired, no T1 cov)",
        "YouGov W8 Total Effect\n(+1.62 pp, survey-weighted)",
        "YouGov W8 ANCOVA\n(−1.59 pp, post-tx T1 cov)",
        "IPAW ANCOVA\n(−1.20 pp, post-tx T1 cov)",
    ]
    pvals = [
        metrics["h2_type1_orig_p"],
        metrics["h2_arch_type2_fix_p"],
        metrics["h2_ms_type1_fix_p"],
        metrics["h2_type2_fix_p"],
        metrics["h2_tot_p_fix"],
        metrics["h2_w8_tot_p"],
        metrics["h2_w8_anc_p"],
        metrics["h2_ipaw_anc_p"],
    ]
    neglogp = [-np.log10(p) for p in pvals]
    cols = ["#0f766e" if p < 0.05 else "#d97706" for p in pvals]
    y2 = np.arange(len(specs))[::-1]
    ax2.barh(y2, neglogp, color=cols, height=0.62)
    ax2.axvline(-np.log10(0.05), color="#dc2626", linestyle="--", linewidth=1.1, label="p = 0.05")
    for yi, nl, p in zip(y2, neglogp, pvals):
        ax2.text(
            nl + 0.06,
            yi,
            f"p = {p:.3f}",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(specs, fontsize=7.4)
    ax2.set_xlim(0, 3.3)
    ax2.set_xlabel("Evidence Strength (−log₁₀ p; dashed = p = 0.05)")
    ax2.set_title("B. H2 Recall Specification & Weighting Decomposition", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=7.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile",
        "caption": "After repairing the Flu item 8 scoring bug, Fact boxes strongly improve baseline (H1, d = 0.392, 95% CI [0.310, 0.475]) and 6-week comprehension (H3, d = 0.425). By contrast, 6-week recall (H2, d = 0.127) falls below the preregistered 0.20 benchmark and has a recalculated participant-level 95% CI (pooled-SD Wald: 0.031–0.223) 3.2× wider than published (0.09–0.15).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_bug_and_h2_sensitivity.png",
        "title": "Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity",
        "caption": "Left: Unfixed OSF data inflate H1 (d = 0.447) and H3 (d = 0.470) because 172 T1 and 112 T2 Text responses of '62' were scored 0; repair restores published estimates. Right: H2 recall varies sharply across identical-formula Type I vs. Type II ANCOVA (both archived format*comp and manuscript additive +topic+comp), unadjusted total effect (p = 0.010), YouGov W8 survey weighting (total p = 0.097; ANCOVA p = 0.055), and IPAW ANCOVA (p = 0.115).",
        "func": "plot_layer2_bug_and_h2_sensitivity",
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
