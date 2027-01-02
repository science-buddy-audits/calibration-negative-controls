#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_15 (Yonemitsu et al., RSOS 2020)."""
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
    """Layer 1 (Plain-English): Primary RCT null holds; secondary PVD bug reverses Perceived Infectability."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    labels = [
        "Perceived Infectability (PVD-PI)\nAuthor bug (un-reversed PVD.after)",
        "Perceived Infectability (PVD-PI)\nCorrected reverse-scoring",
        "Germ Aversion (PVD-GA)\nAuthor bug (un-reversed PVD.after)",
        "Germ Aversion (PVD-GA)\nCorrected reverse-scoring",
    ]
    vals = [
        metrics["pvd_pi_bug_d"],
        metrics["pvd_pi_corr_d"],
        metrics["pvd_ga_bug_d"],
        metrics["pvd_ga_corr_d"],
    ]
    cols = ["#dc2626", "#0f766e", "#f59e0b", "#0d9488"]
    y = np.arange(len(labels))[::-1]

    ax.barh(y, vals, color=cols, height=0.55)
    for bar, h in zip(ax.patches, ["//", "", "//", ""]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax.axvline(0.0, color="#334155", linewidth=1.0)
    for yi, v in zip(y, vals):
        if v >= 0:
            ax.text(
                v + 0.025,
                yi,
                f"d = {v:+.3f}",
                va="center",
                ha="left",
                fontsize=9.2,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
            )
        else:
            ax.text(
                v - 0.025,
                yi,
                f"d = {v:+.3f}",
                va="center",
                ha="right",
                fontsize=9.2,
                fontweight="bold",
                color="#991b1b",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
            )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(-0.58, 1.05)
    ax.set_xlabel("During-COVID Minus Pre-COVID Effect Size (Cohen's d, df = 2,684)")
    ax.text(
        0.98,
        0.94,
        "Primary RCT Null & TOST (±0.5)\nHOLD Cleanly (N = 1,104; F = 0.72 / 0.51)",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9.0,
        fontweight="bold",
        color="#0f766e",
        bbox=dict(facecolor="#f0fdfa", edgecolor="#99f6e4", boxstyle="round,pad=0.35"),
    )
    return fig


def plot_layer2_tost_and_pvd_alpha(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Planned vs post-hoc TOST bounds and PVD Cronbach's alpha proof."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.1), constrained_layout=True, gridspec_kw={"width_ratios": [1.18, 1.0]})

    # Panel A: Horizontal grouped bar chart separating Planned pair from Worst of 3 pairs across margins
    groups = [
        "±0.50 Prereg.\nPlanned",
        "±0.50 Prereg.\nWorst of 3*",
        "±0.32 Power\nPlanned",
        "±0.32 Power\nWorst of 3*",
        "±0.17 Post-Hoc\nPlanned",
        "±0.17 Post-Hoc\nWorst of 3*",
    ]
    raw_i = [
        metrics["ip_intention_tost50_spreading_vs_control_p"],
        metrics["ip_intention_tost50_worst_p"],
        metrics["ip_intention_tost32_spreading_vs_control_p"],
        metrics["ip_intention_tost32_worst_p"],
        metrics["ip_intention_tost17_spreading_vs_control_p"],
        metrics["ip_intention_tost17_worst_p"],
    ]
    raw_b = [
        metrics["ip_behaviour_tost50_spreading_vs_control_p"],
        metrics["ip_behaviour_tost50_worst_p"],
        metrics["ip_behaviour_tost32_spreading_vs_control_p"],
        metrics["ip_behaviour_tost32_worst_p"],
        metrics["ip_behaviour_tost17_spreading_vs_control_p"],
        metrics["ip_behaviour_tost17_worst_p"],
    ]
    pi_p = [-np.log10(p) for p in raw_i]
    pb_p = [-np.log10(p) for p in raw_b]
    y1 = np.arange(len(groups))[::-1]
    h = 0.36
    ax1.barh(y1 + h / 2, pi_p, height=h, color="#0f766e", label="IP-Intention")
    ax1.barh(y1 - h / 2, pb_p, height=h, color="#2563eb", hatch="//", edgecolor="#1e3a8a", linewidth=0.5, label="IP-Behaviour")
    ax1.axvline(-np.log10(0.05), color="#dc2626", linestyle="--", linewidth=1.1, label="p = 0.05")
    for yi, p_i, p_b, ni, nb in zip(y1, raw_i, raw_b, pi_p, pb_p):
        li = f"{p_i:.1e}" if p_i < 0.001 else f"{p_i:.3f}"
        lb = f"{p_b:.1e}" if p_b < 0.001 else f"{p_b:.3f}"
        ax1.text(ni + 0.16, yi + h / 2, li, va="center", fontsize=9.0, fontweight="bold", color="#0f766e", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
        ax1.text(nb + 0.16, yi - h / 2, lb, va="center", fontsize=9.0, fontweight="bold", color="#1d4ed8", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(groups, fontsize=9.0)
    ax1.set_xlim(0, 13.0)
    ax1.set_xlabel("TOST Evidence (−log₁₀ p; *incl. 2 post-hoc)")
    ax1.set_title("A. TOST: Pair vs. Margin Status", fontweight="bold", pad=22)
    ax1.legend(frameon=False, loc="lower right", fontsize=9.0)

    # Panel B: During-COVID PVD Cronbach's alpha (Bugged vs Corrected)
    subscales = ["Perceived\nInfectability\n(7 items)", "Germ\nAversion\n(8 items)"]
    bug_a = [metrics["pvd_pi_bug_alpha"], metrics["pvd_ga_bug_alpha"]]
    cor_a = [metrics["pvd_pi_corr_alpha"], metrics["pvd_ga_corr_alpha"]]
    x2 = np.arange(len(subscales))
    w = 0.34
    b3 = ax2.bar(x2 - w / 2, bug_a, width=w, color="#dc2626", alpha=0.85, hatch="//", edgecolor="#7f1d1d", linewidth=0.5, label="Un-reversed (L333)")
    b4 = ax2.bar(x2 + w / 2, cor_a, width=w, color="#0f766e", label="Corrected (PVDchange)")
    ax2.axhline(0.0, color="#334155", linewidth=0.9)
    for r, v in zip(b3, bug_a):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v - 0.04,
            f"α = {v:.3f}",
            ha="center",
            va="top",
            fontsize=9.0,
            fontweight="bold",
            color="#991b1b",
        )
    for r, v in zip(b4, cor_a):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v + 0.03,
            f"α = {v:.3f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color="#0f766e",
        )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(subscales, fontsize=9.0)
    ax2.set_ylim(-0.32, 1.00)
    ax2.set_yticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_ylabel("During-COVID Cronbach's α (n = 1,304)")
    ax2.set_title("B. Secondary PVD Bug: Reliability", fontweight="bold", pad=22)
    ax2.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.48, 1.01),
        ncol=2,
        fontsize=8.5,
        columnspacing=0.6,
        handletextpad=0.3,
    )
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Primary RCT Null Holds While Secondary PVD Reverses",
        "caption": "Primary messaging null findings and preregistered TOST (±0.5) hold cleanly (N = 1,104). In the secondary pre- vs. during-COVID PVD comparison (df = 2,684), fixing the analysis.R L325–338 reverse-scoring omission flips Perceived Infectability from d = −0.287 to +0.200 and raises Germ Aversion from d = +0.042 (NS) to +0.760.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_tost_and_pvd_alpha.png",
        "title": "Figure 2 · Primary TOST (Pair Status vs. Margin Status) & Secondary PVD Reliability Evidence",
        "caption": "Left: Separates the planned comparison (spreading vs. control) from worst-of-3-pair summaries (which include post-hoc spreading vs. spreader and spreader vs. control) across preregistered ±0.50, power-implied ±0.32, and post-hoc literature ±0.17 margins. Right: Bypassing reverse-coding in PVD.after produces negative Cronbach's α (−0.098, −0.025); applying PVDchange.after markedly improves internal consistency (0.860, 0.769).",
        "func": "plot_layer2_tost_and_pvd_alpha",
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
