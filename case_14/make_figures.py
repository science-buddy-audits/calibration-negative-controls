#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_14 (Wolfe, Sirota, & Clarke, RSOS 2021)."""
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
    """Layer 1 (Plain-English): Age->risk-taking indirect effects across numeracy & DOSPERT specifications."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    rows = [
        ("Single Math Question (Published Headline)", "med_h2c_numeracy3", "#2563eb"),
        ("Full 11-Item Math Score (Disclosed by Authors)", "med_h2c_numeracy_total_11item", "#d97706"),
        ("11-Item Math First Principal Component", "med_h2c_numeracy_pca1", "#64748b"),
        ("Single Math Question (Sex, Ed. & Income Adj.)", "med_h2c_numeracy3_sei", "#64748b"),
        ("DOSPERT Health/Safety Perception (Sep. Model)", "med_dospert_perception", "#0d9488"),
        ("DOSPERT Health/Safety Likelihood (Sep. Model)", "med_dospert_likelihood", "#0f766e"),
    ]
    y = np.arange(len(rows))[::-1]
    ax.axvline(0.0, color="#334155", linestyle=":", linewidth=1.1)

    for yi, (lbl, pref, col) in zip(y, rows):
        ab = metrics[f"{pref}_ab"]
        lo = metrics[f"{pref}_ci_low"]
        hi = metrics[f"{pref}_ci_high"]
        sig = metrics[f"{pref}_sig_95"]
        mk = "D" if sig else "o"
        ax.hlines(yi, lo, hi, color=col, linewidth=2.2, zorder=3)
        ax.vlines([lo, hi], yi - 0.14, yi + 0.14, color=col, linewidth=1.4, zorder=3)
        ax.scatter([ab], [yi], color=col, marker=mk, s=46, edgecolor="#0f172a", linewidth=0.6, zorder=4)
        ax.text(
            0.015,
            yi,
            f"ab = {ab:+.4f} [{lo:+.3f}, {hi:+.3f}]",
            va="center",
            fontsize=9.0,
            fontweight="bold" if sig else "normal",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.0)
    ax.set_xlim(-0.175, 0.185)
    ax.set_xlabel("Indirect Effect (ab) of Older Age on COVID-19 Risk-Taking (95% Bootstrap CI)")
    return fig


def plot_layer2_items_and_decomposition(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Per-item numeracy mediation (1/11 sig) & OLS main-effect decomposition."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.1), constrained_layout=True)

    abs_l = metrics["num_items_ab"]
    los_l = metrics["num_items_ci_low"]
    his_l = metrics["num_items_ci_high"]
    sigs_l = metrics["num_items_sig_95"]
    y1 = np.arange(len(abs_l))[::-1]
    ax1.axvline(0.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, ab, lo, hi, sig in zip(y1, abs_l, los_l, his_l, sigs_l):
        col = "#2563eb" if sig else "#94a3b8"
        mk = "D" if sig else "o"
        ax1.hlines(yi, lo, hi, color=col, linewidth=1.8, zorder=3)
        ax1.vlines([lo, hi], yi - 0.18, yi + 0.18, color=col, linewidth=1.2, zorder=3)
        ax1.scatter([ab], [yi], color=col, marker=mk, s=34, edgecolor="#0f172a", linewidth=0.5, zorder=4)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([f"numeracy{i}" for i in range(1, len(abs_l) + 1)], fontsize=9.0)
    ax1.set_xlim(-0.055, 0.032)
    ax1.set_xlabel("Parallel Mediation Indirect Effect ab")
    ax1.set_title(
        f"A. 11 Numeracy Items ({metrics['numeracy_items_sig_of_11']}/11 Sig)",
        fontweight="bold",
        pad=8,
    )

    ols_rows = [
        ("H1a: Age (Unadj.)", metrics["h1a_age_b"], metrics["h1a_age_se"], "#0f766e"),
        ("H1a: Age (SEI Adj.)", metrics["h1a_sei_adjusted_b"], metrics["h1a_sei_adjusted_se"], "#0d9488"),
        ("H1d: Num3 (Unadj.)", metrics["h1d_numeracy3_b"], metrics["h1d_numeracy3_se"], "#2563eb"),
        ("H1d: Num3 (Full)", metrics["h1d_numeracy3_full_b"], metrics["h1d_numeracy3_full_se"], "#3b82f6"),
        ("H1b: ObjRisk Total", metrics["h1b_objrisk_total_b"], metrics["h1b_objrisk_total_se"], "#d97706"),
        ("H1b: Age Points", metrics["h1b_embedded_age_pts_b"], metrics["h1b_embedded_age_pts_se"], "#b45309"),
        ("H1b: Non-Age Pts", metrics["h1b_nonage_pts_b"], metrics["h1b_nonage_pts_se"], "#94a3b8"),
        ("H1c: DOSPERT Beta", metrics["h1c_dospert_beta_b"], metrics["h1c_dospert_beta_se"], "#94a3b8"),
    ]
    y2 = np.arange(len(ols_rows))[::-1]
    ax2.axvline(0.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, (_, b, se, col) in zip(y2, ols_rows):
        lo, hi = b - 1.96 * se, b + 1.96 * se
        mk = "s" if col != "#94a3b8" else "o"
        ax2.hlines(yi, lo, hi, color=col, linewidth=1.8, zorder=3)
        ax2.vlines([lo, hi], yi - 0.18, yi + 0.18, color=col, linewidth=1.2, zorder=3)
        ax2.scatter([b], [yi], color=col, marker=mk, s=34, edgecolor="#0f172a", linewidth=0.5, zorder=4)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in ols_rows], fontsize=9.0)
    ax2.set_xlim(-0.30, 0.34)
    ax2.set_xlabel("Deterministic OLS Slope B (95% CI)")
    ax2.set_title("B. Direct Effects & Decomposition", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations",
        "caption": "The single math question yields ab = -0.0236 (95% CI [-0.0454, -0.0061], 13.9% indirect-to-total ratio; 1/11 items without multiplicity correction), whereas the full 11-item math score (ab = -0.0136, CI [-0.0301, +0.0026], already disclosed by the authors), first principal component (ab = -0.0090), and demographic-adjusted single item (ab = -0.0079, CI [-0.0241, +0.0054]) cross zero. Separate DOSPERT health/safety models yield 24.79% (perception) and 63.4% (likelihood) ratios—not additive or proven causal shares.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_items_and_decomposition.png",
        "title": "Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition",
        "caption": "Left: Across all 11 objective numeracy items (KR-20 = 0.658), only numeracy3 shows a 95% bootstrap interval excluding zero (without multiplicity correction). Right: Observational associations for older age (H1a) and numeracy3 (H1d) persist under adjustment; in separate regressions, embedded age points associate with self-reported risk-taking (B = -0.0554, p = 0.000186) while non-age points (B = +0.0148, p = 0.448) are non-significant.",
        "func": "plot_layer2_items_and_decomposition",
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
