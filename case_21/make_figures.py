#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for Wave 2 case_21 (Santos et al., JAMA Network Open 2021)."""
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
    """Layer 1 (Plain-English): 3-day vaccine appointment registration rates by RCT arm."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        f"Reframing Risks Email (B1)\n{metrics['reframing_risks_k']} / {metrics['reframing_risks_n']:,} employees",
        f"Social Norms Email (A1)\n{metrics['social_norms_k']} / {metrics['social_norms_n']:,} employees",
        f"Delayed Control\n{metrics['delay_k']} / {metrics['delay_n']:,} employees",
    ]
    vals = [
        metrics["reframing_risks_rate_pct"],
        metrics["social_norms_rate_pct"],
        metrics["delay_rate_pct"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0d9488", "#64748b"]
    ax.barh(y, vals, color=colors, height=0.54)
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.18,
            yi,
            f"{v:.2f}%",
            va="center",
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8)
    ax.set_xlim(0, 8.8)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_xlabel("3-Day COVID-19 Vaccine Appointment Registration Rate (%)")
    return fig


def plot_layer2_sensitivity_and_crossover(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cutoff & ITT sensitivity odds ratios + Phase 1 vs Phase 2 framing."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    specs = [
        "Published Cutoff\n(16:40, N=9,566)",
        "Job-Family Adjusted\n(N=9,566)",
        "Exact 72h Cutoff\n(16:55, N=9,566)",
        "Manski Worst-Case\nITT (N=9,723)",
    ]
    or_a = [
        metrics["pub_cutoff_or_A_vs_delay"],
        metrics["jfg_adj_or_A_vs_delay"],
        metrics["exact72h_or_A_vs_delay"],
        metrics["itt_manski_or_A_vs_delay"],
    ]
    or_b = [
        metrics["pub_cutoff_or_B_vs_delay"],
        metrics["jfg_adj_or_B_vs_delay"],
        metrics["exact72h_or_B_vs_delay"],
        metrics["itt_manski_or_B_vs_delay"],
    ]
    y1 = np.arange(len(specs))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, or_a, height=h, color="#0d9488", label="Social Norms (A1) vs Delay")
    ax1.barh(y1 - h / 2, or_b, height=h, color="#2563eb", label="Reframing Risks (B1) vs Delay")
    ax1.axvline(1.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, va, vb in zip(y1, or_a, or_b):
        ax1.text(va + 0.05, yi + h / 2, f"{va:.2f}", va="center", fontsize=8.5, fontweight="bold", color="#0f172a")
        ax1.text(vb + 0.05, yi - h / 2, f"{vb:.2f}", va="center", fontsize=8.5, fontweight="bold", color="#1e3a8a")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(specs, fontsize=8.5)
    ax1.set_xlim(0.7, 2.85)
    ax1.set_ylim(-0.55, 4.35)
    ax1.set_xlabel("3-Day Registration Odds Ratio vs Delayed Control")
    ax1.set_title("A. Primary Effect Across Sensitivity Bounds", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper left", fontsize=8.0)

    p2_labels = [
        "Phase 1: B1 vs A1\n(p=0.498, n=6,388)",
        "Phase 2: A2 vs B2\n(p=0.0097, n=3,077)",
        "Cumulative regFull\nEarly vs Delay (p=0.018)",
    ]
    p2_vals = [
        metrics["pub_cutoff_or_B_vs_A"],
        metrics["phase2_or_A2_vs_B2"],
        metrics["regfull_or_early_vs_delay"],
    ]
    y2 = np.arange(len(p2_labels))[::-1]
    cols2 = ["#64748b", "#d97706", "#475569"]
    ax2.barh(y2, p2_vals, height=0.50, color=cols2)
    ax2.axvline(1.0, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y2, p2_vals):
        ax2.text(
            v + 0.04,
            yi,
            f"OR {v:.2f}",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p2_labels, fontsize=8.5)
    ax2.set_xlim(0.5, 1.85)
    ax2.set_xlabel("Odds Ratio (1.0 = No Difference)")
    ax2.set_title("B. Secondary Framing & Crossover Checks", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations",
        "caption": "In the deposited OSF RCT cohort (N=9,566), 3-day vaccine appointment registration rates more than doubled from 3.18% (101/3,178) in Delayed Control to 6.47% (207/3,198) with Social Norms and 6.90% (220/3,190) with Reframing Risks.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_sensitivity_and_crossover.png",
        "title": "Figure 2 · Cutoff & ITT Sensitivity Bounds Alongside Secondary Crossover Checks",
        "caption": "Left: Both behavioral emails remain significantly above OR = 1.0 across the published 16:40 cutoff, job-family adjustment, exact 72-hour 16:55 cutoff, and worst-case Manski ITT bounds on all 9,723 randomized employees. Right: Phase 1 showed no framing difference (OR 1.07), whereas the Phase 2 delayed crossover favored Social Norms (OR 1.40, p=0.0097).",
        "func": "plot_layer2_sensitivity_and_crossover",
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
