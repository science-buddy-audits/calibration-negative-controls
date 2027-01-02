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
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Comprehension (H1, H3) holds strongly; 6-week recall (H2) is small & fragile."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "H1: Baseline Comprehension\n(N=2,305; 79.6% vs 69.7%, fixed)",
        "H3: 6-Week Open-Book Comp.\n(N=1,666 respondents, fixed)",
        "H2: 6-Week Recall (Approx. CI)\n(N=1,666; 3.21× as wide, crosses 0.20)",
        "H2: 6-Week Recall (Published CI)\n(Reported 0.09–0.15, width 0.06)",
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
    markers = ["o", "s", "D", "^"]
    y = np.arange(len(labels))[::-1]

    ax.axvline(0.0, color="#334155", linewidth=0.9)
    ax.axvline(0.20, color="#dc2626", linestyle=":", linewidth=1.2, label="Preregistered benchmark (d = 0.20)")
    for yi, d, lo, hi, col, mk in zip(y, ds, lows, highs, colors, markers):
        ax.hlines(yi, lo, hi, color=col, linewidth=3.0)
        ax.plot(d, yi, mk, color=col, ms=7.5, zorder=4)
        ax.text(
            hi + 0.015,
            yi,
            f"d = {d:.3f} [{lo:.3f}, {hi:.3f}]",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a" if col != "#94a3b8" else "#475569",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_ylim(-0.6, 3.65)
    ax.set_xlim(-0.02, 0.88)
    ax.set_xlabel("Standardized Effect Size: Fact Box vs. Text (Cohen's d, 95% CI)")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.02), fontsize=9.0)
    return fig


def plot_layer2_bug_and_h2_sensitivity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Flu item 8 scoring bug impact & H2 recall specification fragility."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.7), gridspec_kw={"width_ratios": [1.0, 1.35]}, constrained_layout=True)

    # Panel A: Unfixed OSF vs Repaired vs Paper Reported Cohen's d
    cats = ["H1 Base.\nComp.", "H3 6-Wk\nComp.", "H2 6-Wk\nRecall"]
    unfixed = [metrics["h1_d_orig"], metrics["h3_d_orig"], metrics["h2_d_orig"]]
    fixed = [metrics["h1_d_fix"], metrics["h3_d_fix"], metrics["h2_d_fix"]]
    paper = [0.39, 0.43, 0.12]
    x1 = np.arange(len(cats)) * 1.25
    w = 0.30
    b1 = ax1.bar(x1 - w, unfixed, width=w, color="#dc2626", edgecolor="#0f172a", linewidth=0.6, hatch="//", alpha=0.85, label="Unfixed OSF")
    b2 = ax1.bar(x1, fixed, width=w, color="#0f766e", edgecolor="#0f172a", linewidth=0.6, label="Repaired OSF")
    b3 = ax1.bar(x1 + w, paper, width=w, color="#64748b", edgecolor="#0f172a", linewidth=0.6, hatch="..", label="Paper Reported")
    for bars in (b1, b2, b3):
        for r in bars:
            v = r.get_height()
            ax1.text(
                r.get_x() + r.get_width() / 2,
                v + 0.015,
                f"{v:.2f}",
                ha="center",
                va="bottom",
                rotation=90,
                fontsize=9.0,
                fontweight="bold",
            )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(cats, fontsize=9.0)
    ax1.set_ylim(0, 0.78)
    ax1.set_ylabel("Cohen's d (Fact Box vs. Text)")
    ax1.set_title("A. Flu Item 8 Bug Impact", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.8)

    # Panel B: H2 6-Week Recall p-values across matched scoring pairs & weighting (-log10 p)
    specs = [
        "Arch. fmt*comp (Type I, unfixed)",
        "Arch. fmt*comp (Type II, unfixed)",
        "Arch. fmt*comp (Type I, repaired)",
        "Arch. fmt*comp (Type II, repaired)",
        "MS +topic+comp (Type I, repaired)",
        "MS +topic+comp (Type II, repaired)",
        "Unweighted Total (repaired)",
        "IPAW Attrition Total (repaired)",
        "YouGov W8 Total (repaired)",
        "YouGov W8 ANCOVA (repaired)",
        "IPAW ANCOVA (repaired)",
    ]
    pvals = [
        metrics["h2_type1_orig_p"],
        metrics["h2_arch_type2_orig_p"],
        metrics["h2_type1_fix_p"],
        metrics["h2_arch_type2_fix_p"],
        metrics["h2_ms_type1_fix_p"],
        metrics["h2_type2_fix_p"],
        metrics["h2_tot_p_fix"],
        metrics["h2_ipaw_tot_p"],
        metrics["h2_w8_tot_p"],
        metrics["h2_w8_anc_p"],
        metrics["h2_ipaw_anc_p"],
    ]
    neglogp = [-np.log10(p) for p in pvals]
    cols = ["#0f766e" if p < 0.05 else "#d97706" for p in pvals]
    y2 = np.arange(len(specs))[::-1]
    bars2 = ax2.barh(y2, neglogp, color=cols, edgecolor="#0f172a", linewidth=0.6, height=0.64)
    for bar, p in zip(bars2, pvals):
        if p >= 0.05:
            bar.set_hatch("//")
    ax2.axvline(-np.log10(0.05), color="#dc2626", linestyle="--", linewidth=1.1, label="p = 0.05")
    for yi, nl, p in zip(y2, neglogp, pvals):
        ax2.text(
            nl + 0.06,
            yi,
            f"p={p:.3f}",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(specs, fontsize=8.8)
    ax2.set_xlim(0, 3.85)
    ax2.set_xlabel("Evidence Strength (−log₁₀ p)")
    ax2.set_title("B. H2 Recall Spec Sensitivity", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=8.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile",
        "caption": "After repairing Text Flu item 8, fact boxes strongly improve baseline comprehension (H1: 79.64% vs. 69.67%, d = 0.392, 95% CI [0.310, 0.475]) and 6-week open-book comprehension among returning respondents (H3: d = 0.425). By contrast, 6-week closed-book recall (H2: d = 0.127) has a reconstructed approximate pooled-SD 95% CI (0.031–0.223) 3.21× as wide as published (0.09–0.15) that crosses the 0.20 benchmark.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_bug_and_h2_sensitivity.png",
        "title": "Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity",
        "caption": "Left: Unfixed OSF data inflate H1 (d = 0.447) and H3 (d = 0.470) because 172/552 baseline and 112/382 follow-up open-book Text '62' responses were scored 0 (4 and 5 false credits removed; recall: 0 new 62s, 12 false '1' credits removed). Right: H2 recall paired under identical scoring conditions—unrepaired archived Type I vs. Type II (0.006 vs. 0.101), repaired archived Type I vs. Type II (0.004 vs. 0.290), and repaired manuscript additive Type I vs. Type II (0.003 vs. 0.151)—plus unweighted total (0.010), IPAW attrition total (0.015), YouGov W8 total (0.097), and weighted ANCOVAs.",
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
