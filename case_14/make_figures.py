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
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.6,
            "ytick.labelsize": 8.6,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Age->risk-taking indirect effects across numeracy & DOSPERT specifications."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.4), constrained_layout=True)

    rows = [
        ("Single-Item numeracy3 (Published Headline)", metrics["med_h2c_numeracy3"], "#2563eb"),
        ("Full 11-Item Numeracy (Disclosed by Authors)", metrics["med_h2c_numeracy_total_11item"], "#d97706"),
        ("11-Item Numeracy First Principal Component", metrics["med_h2c_numeracy_pca1"], "#64748b"),
        ("numeracy3 Adjusted for Sex, Ed. & Income", metrics["med_h2c_numeracy3_sei"], "#64748b"),
        ("DOSPERT Health/Safety Perception Subscale", metrics["med_dospert_perception"], "#0d9488"),
        ("DOSPERT Health/Safety Likelihood Subscale", metrics["med_dospert_likelihood"], "#0f766e"),
    ]
    y = np.arange(len(rows))[::-1]
    ax.axvline(0.0, color="#334155", linestyle=":", linewidth=1.1)

    for yi, (lbl, m, col) in zip(y, rows):
        ab, lo, hi = m["ab"], m["ci_low"], m["ci_high"]
        ax.errorbar(
            ab,
            yi,
            xerr=[[ab - lo], [hi - ab]],
            fmt="o",
            color=col,
            ecolor=col,
            elinewidth=2.0,
            capsize=4,
            markersize=6.5,
            zorder=4,
        )
        ax.text(
            0.015,
            yi,
            f"ab = {ab:+.4f} [{lo:+.3f}, {hi:+.3f}]",
            va="center",
            fontsize=8.3,
            fontweight="bold" if m["sig_95"] else "normal",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.4)
    ax.set_xlim(-0.175, 0.145)
    ax.set_xlabel("Indirect Effect (ab) of Older Age on COVID-19 Risk-Taking (95% Bootstrap CI)")
    return fig


def plot_layer2_items_and_decomposition(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Per-item numeracy mediation (1/11 sig) & OLS main-effect decomposition."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    items = metrics["per_item_numeracy_mediation"]
    y1 = np.arange(len(items))[::-1]
    ax1.axvline(0.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, row in zip(y1, items):
        col = "#2563eb" if row["sig_95"] else "#94a3b8"
        ab, lo, hi = row["ab"], row["ci_low"], row["ci_high"]
        ax1.errorbar(
            ab,
            yi,
            xerr=[[ab - lo], [hi - ab]],
            fmt="o",
            color=col,
            ecolor=col,
            elinewidth=1.6,
            capsize=3,
            markersize=5.2,
        )
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r["item"] for r in items], fontsize=8.0)
    ax1.set_xlim(-0.055, 0.032)
    ax1.set_xlabel("Parallel Mediation Indirect Effect ab (95% CI)")
    ax1.set_title(
        f"A. All 11 Numeracy Items ({metrics['numeracy_items_sig_of_11']}/11 Sig; KR-20={metrics['numeracy_kr20']:.2f})",
        fontweight="bold",
        pad=8,
    )

    ols_rows = [
        ("H1a: Age (Unadj.)", metrics["h1a_age"]["B"], metrics["h1a_age"]["SE"], "#0f766e"),
        ("H1a: Age (SEI Adj.)", metrics["h1a_sei_adjusted"]["B"], metrics["h1a_sei_adjusted"]["SE"], "#0d9488"),
        ("H1d: Num3 (Unadj.)", metrics["h1d_numeracy3"]["B"], metrics["h1d_numeracy3"]["SE"], "#2563eb"),
        ("H1d: Num3 (Full Adj.)", metrics["h1d_numeracy3_full"]["B"], metrics["h1d_numeracy3_full"]["SE"], "#3b82f6"),
        ("H1b: ObjRisk Total", metrics["h1b_objrisk_total"]["B"], metrics["h1b_objrisk_total"]["SE"], "#d97706"),
        ("H1b: Embedded Age Pts", metrics["h1b_embedded_age_pts"]["B"], metrics["h1b_embedded_age_pts"]["SE"], "#b45309"),
        ("H1b: Non-Age Pts", metrics["h1b_nonage_pts"]["B"], metrics["h1b_nonage_pts"]["SE"], "#94a3b8"),
        ("H1c: DOSPERT Beta", metrics["h1c_dospert_beta"]["B"], metrics["h1c_dospert_beta"]["SE"], "#94a3b8"),
    ]
    y2 = np.arange(len(ols_rows))[::-1]
    ax2.axvline(0.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, (_, b, se, col) in zip(y2, ols_rows):
        ax2.errorbar(
            b,
            yi,
            xerr=1.96 * se,
            fmt="s",
            color=col,
            ecolor=col,
            elinewidth=1.7,
            capsize=3.2,
            markersize=5.2,
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in ols_rows], fontsize=8.0)
    ax2.set_xlim(-0.30, 0.34)
    ax2.set_xlabel("Deterministic OLS Slope B (95% CI)")
    ax2.set_title("B. Direct Effects & Objective-Risk Decomposition", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations",
        "caption": "Single-item numeracy3 mediates 13.9% of the age effect (ab = -0.0236), whereas the full 11-item numeracy score (ab = -0.0136, already disclosed by the authors in the manuscript), PCA1 (ab = -0.0090), and SEI-adjusted numeracy3 (ab = -0.0079) cross zero. Standard DOSPERT health/safety subscales mediate 24.8% (perception) and 63.4% (likelihood) of the age difference.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_items_and_decomposition.png",
        "title": "Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition",
        "caption": "Left: Across all 11 objective numeracy items (KR-20 = 0.658), only numeracy3 shows a significant 95% bootstrap indirect effect. Right: Direct effects of older age (H1a) and higher numeracy3 (H1d) remain robust under covariate adjustment, while H1b objective-risk prediction is carried by embedded age points rather than non-age points.",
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
