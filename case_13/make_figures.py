#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_13 (Willis et al., Brain Communications 2024)."""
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
    """Layer 1 (Plain-English): Distal FA inference spans pseudoreplicated LMM vs valid participant tests."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    fa = metrics["exploratory_distal_trained_5_metrics"]["fa"]
    did = metrics["full_cohort_did_fa"]
    perm = metrics["exact_sign_permutation_fa_26nodes"]
    disp = metrics["displacement_sensitivity_coord_units"]

    items = [
        ("Paper LMM (N=16, cond.-indep. 26-node)", fa["lmm_p"], "#b91c1c"),
        ("Full-Cohort Blind vs. Sighted DiD (N=16)", did["p_value"], "#0f766e"),
        ("Exact 65,536-Perm Cluster-Mass (26 FA)", perm["exact_max_cluster_mass_p"], "#0d9488"),
        ("Exact 65,536-Perm Max-|t| FWER (26 FA)", perm["exact_max_abs_t_fwer_p"], "#2563eb"),
        ("Participant-Level Paired t-Test (N=16)", fa["paired_p"], "#d97706"),
        ("Sensitivity: <10 Coord. Units (N=13)", disp["lt10_fa_paired_p"], "#64748b"),
    ]
    labels = [x[0] for x in items]
    pvals = [x[1] for x in items]
    vals = [-math.log10(max(p, 1e-12)) for p in pvals]
    cols = [x[2] for x in items]

    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=cols, edgecolor="#0f172a", linewidth=0.6, height=0.58)
    bars[0].set_hatch("//")
    ax.axvline(-math.log10(0.05), color="#334155", linestyle=":", linewidth=1.1)
    ax.text(
        -math.log10(0.05) + 0.14,
        5.42,
        "p = 0.05",
        fontsize=9.0,
        color="#334155",
        fontweight="bold",
        va="bottom",
    )
    for yi, v, p in zip(y, vals, pvals):
        ptxt = f"p = {p:.2e}" if p < 0.001 else f"p = {p:.4f}"
        ax.text(
            v + 0.16,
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
    ax.set_xlim(0, 12.2)
    ax.set_ylim(-0.6, 5.85)
    ax.set_xlabel("Statistical Strength: -log10(p-value) for Exploratory Distal dLGN-hMT+ FA")
    return fig


def plot_layer2_pseudoreplication_and_displacement(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): SE inflation across 5 diffusion metrics & coordinate-unit displacement."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.0), constrained_layout=True)

    m5 = metrics["exploratory_distal_trained_5_metrics"]
    order = ["fa", "ndi", "odi", "md", "isovf"]
    names = [k.upper() for k in order]
    ratios = [m5[k]["se_inflation_ratio"] for k in order]
    acs = [m5[k]["lmm_resid_lag1_ac"] for k in order]
    cols = ["#b91c1c" if k in ("fa", "ndi", "odi") else "#64748b" for k in order]

    x1 = np.arange(len(order))
    bars = ax1.bar(x1, ratios, color=cols, edgecolor="#0f172a", linewidth=0.6, width=0.58)
    for bar, k in zip(bars, order):
        if k not in ("fa", "ndi", "odi"):
            bar.set_hatch("//")
    ax1.axhline(1.0, color="#334155", linestyle=":", linewidth=1.0)
    for bar, r, ac in zip(bars, ratios, acs):
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            r + 0.10,
            f"{r:.2f}x\n(r={ac:.2f})",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(names, fontsize=9.0)
    ax1.set_ylim(0, 5.4)
    ax1.set_ylabel("Participant SE / Paper LMM SE")
    ax1.set_title("A. Empirical SE Ratios (N=16)", fontweight="bold", pad=8)

    disp = metrics["displacement_sensitivity_coord_units"]
    loo = disp["leave_one_out"]
    dx = np.array([row["displacement_coord_units"] for row in loo], dtype=float)
    dy = np.array([row["subject_fa_change"] for row in loo], dtype=float)
    subs = [row["dropped_subject"] for row in loo]

    hi_mask = dx >= 10.0
    ax2.scatter(dx[~hi_mask], dy[~hi_mask], color="#0f766e", marker="o", s=46, label="Shift < 10 units (n=13)", zorder=3)
    ax2.scatter(dx[hi_mask], dy[hi_mask], color="#d97706", marker="D", edgecolor="#7c2d12", s=64, label="Shift >= 10 units (n=3)", zorder=4)

    xm = float(np.mean(dx))
    ym = float(np.mean(dy))
    slope = round(float(np.sum((dx - xm) * (dy - ym)) / np.sum((dx - xm) ** 2)), 8)
    intercept = round(ym - slope * xm, 8)
    x_max = round(float(np.max(dx) * 1.05), 6)
    xs = np.array([0.0, x_max], dtype=float)
    ys = np.array([intercept, round(slope * x_max + intercept, 8)], dtype=float)
    ax2.plot(xs, ys, color="#475569", linestyle="--", linewidth=1.1, zorder=2)
    ax2.axhline(0.0, color="#94a3b8", linestyle=":", linewidth=0.9)

    offsets = {"R013": (-1.5, -0.019), "R017": (-3.6, 0.011), "R023": (0.8, -0.016)}
    for s, xv, yv in zip(subs, dx, dy):
        if s in offsets:
            ox, oy = offsets[s]
            ax2.text(xv + ox, yv + oy, s, fontsize=9.0, fontweight="bold", color="#7c2d12")

    ax2.text(
        0.04,
        0.90,
        f"r = +{disp['r_disp_vs_fa_change']:.3f} (R² = {disp['r2_disp_vs_fa_change']:.3f})",
        transform=ax2.transAxes,
        fontsize=9.0,
        fontweight="bold",
        color="#0f172a",
        bbox=dict(facecolor="white", edgecolor="#cbd5e1", pad=2.2),
    )
    ax2.set_xlabel("Centroid Shift (Supplied CSV Units)")
    ax2.set_ylabel("Participant Mean Distal FA Change")
    ax2.set_xlim(-0.5, 25.5)
    ax2.set_ylim(-0.06, 0.16)
    ax2.set_title("B. Centroid Shift vs. FA Change", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=9.0)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Exploratory Distal FA Inference Across Statistical Methods",
        "caption": "Assuming conditionally independent residuals across 26 contiguous tract nodes given a subject random intercept yields p = 5.68e-10, whereas a participant-level paired t-test is non-significant (p = 0.0806). Full-cohort blind-vs-sighted DiD (p = 0.0166) and exact 65,536-pattern FA sign-flip permutations (26 distal FA nodes only: max-stat FWER p = 0.032745, cluster-mass p = 0.028198) remain below 0.05 at N = 16; a sensitivity exclusion of 3 participants with >=10 supplied coordinate-unit shifts yields N = 13, paired p = 0.5105.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_pseudoreplication_and_displacement.png",
        "title": "Figure 2 · Empirical SE Ratios Across 5 Diffusion Metrics & Centroid Displacement Sensitivity",
        "caption": "Left: Across all 5 diffusion metrics (FA, NDI, ODI, MD, ISOVF), high within-scan lag-1 residual autocorrelation (r = 0.93–0.97) coincides with empirically observed participant-level paired-test SEs that are 3.05x–4.10x larger than the random-intercept LMM SEs. Right: Euclidean centroid shift in supplied CSV coordinate units strongly correlates with participant distal FA change (r = +0.903), with three subjects (R013, R017, R023) exceeding 10 coordinate units.",
        "func": "plot_layer2_pseudoreplication_and_displacement",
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
