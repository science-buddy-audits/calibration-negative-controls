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
    """Layer 1 (Plain-English): 3-day vaccine appointment registration rates by RCT arm."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)

    labels = [
        f"Reframing Risks Email (B1)\n{metrics['reframing_risks_k']} / {metrics['reframing_risks_n']:,} employees",
        f"Social Norms Email (A1)\n{metrics['social_norms_k']} / {metrics['social_norms_n']:,} employees",
        f"Delayed Control (C1)\n{metrics['delay_k']} / {metrics['delay_n']:,} employees",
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
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 8.8)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_xlabel("3-Day COVID-19 Vaccine Appointment Registration Rate (%)")
    return fig


def plot_layer2_sensitivity_and_crossover(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cutoff & ITT sensitivity odds ratios + consistent-direction secondary checks."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.2), constrained_layout=True)

    specs = [
        "Published Window\n(16:40, N=9,566)",
        "Job-Family Adj.\n(N=9,566)",
        "Exact 72h Window\n(16:55, N=9,566)",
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
    off = 0.16
    ax1.axvline(1.0, color="#334155", linestyle=":", linewidth=1.1)
    for yi, va, vb in zip(y1, or_a, or_b):
        ax1.hlines(yi + off, 1.0, va, color="#0d9488", linewidth=2.2, alpha=0.85)
        ax1.hlines(yi - off, 1.0, vb, color="#2563eb", linewidth=2.2, alpha=0.85)
        ax1.text(va + 0.06, yi + off, f"{va:.2f}", va="center", fontsize=9.0, fontweight="bold", color="#0f172a")
        ax1.text(vb + 0.06, yi - off, f"{vb:.2f}", va="center", fontsize=9.0, fontweight="bold", color="#1e3a8a")
    ax1.scatter(or_a, y1 + off, s=55, marker="o", color="#0d9488", zorder=4, label="Social Norms (A1)")
    ax1.scatter(or_b, y1 - off, s=55, marker="s", color="#2563eb", zorder=4, label="Reframing Risks (B1)")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(specs, fontsize=9.0)
    ax1.set_xlim(0.75, 2.95)
    ax1.set_ylim(-0.55, 4.45)
    ax1.set_xlabel("Odds Ratio vs. Control (restricted axis)")
    ax1.set_title("A. Primary Sensitivity Bounds", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper left", fontsize=9.0)

    # Panel B: Consistent framing direction (Social Norms vs. Reframing Risks in both Phase 1 & Phase 2)
    # plus clearly separated cumulative registration contrast (Early vs. Delayed).
    or_a1_vs_b1 = 1.0 / metrics["pub_cutoff_or_B_vs_A"]
    p2_labels = [
        "Phase 1: A1 vs. B1\n(Norms vs. Risks;\np=0.498, n=6,388)",
        "Phase 2: A2 vs. B2\n(Norms vs. Risks;\np=0.0097; 1,542/1,535)",
        "Cumulative Uptake\nEarly vs. Delayed\n(p=0.0178)",
    ]
    p2_vals = [
        or_a1_vs_b1,
        metrics["phase2_or_A2_vs_B2"],
        metrics["regfull_or_early_vs_delay"],
    ]
    y2 = np.array([2.2, 1.1, -0.15])
    cols2 = ["#64748b", "#d97706", "#475569"]
    markers2 = ["o", "D", "s"]
    ax2.axvline(1.0, color="#334155", linestyle=":", linewidth=1.1)
    ax2.axhline(0.45, color="#cbd5e1", linestyle="-", linewidth=0.9)
    for yi, v, col, mk in zip(y2, p2_vals, cols2, markers2):
        ax2.hlines(yi, 1.0, v, color=col, linewidth=2.6, alpha=0.85)
        ax2.scatter([v], [yi], s=65, marker=mk, color=col, zorder=4)
        if v >= 1.0:
            ax2.text(
                v + 0.05, yi, f"OR {v:.2f}", va="center", ha="left",
                fontsize=9.0, fontweight="bold", color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
            )
        else:
            ax2.text(
                v - 0.05, yi, f"OR {v:.2f}", va="center", ha="right",
                fontsize=9.0, fontweight="bold", color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
            )
    ax2.text(0.95, 2.80, "← Favors 2nd", fontsize=9.0, color="#475569", ha="right", va="center")
    ax2.text(1.05, 2.80, "Favors 1st →", fontsize=9.0, color="#475569", ha="left", va="center")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p2_labels, fontsize=9.0)
    ax2.set_xlim(0.28, 2.02)
    ax2.set_xticks([0.5, 1.0, 1.5, 2.0])
    ax2.set_ylim(-0.75, 3.05)
    ax2.set_xlabel("Odds Ratio (1.0 = null)")
    ax2.set_title("B. Secondary Contrasts", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations",
        "caption": "In the deposited OSF RCT cohort (N=9,566), 3-day vaccine appointment registration rates more than doubled from 3.18% (101/3,178) in Delayed Control (C1) to 6.47% (207/3,198) with Social Norms (A1) and 6.90% (220/3,190) with Reframing Risks (B1), a pooled risk difference of +3.51 percentage points.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_sensitivity_and_crossover.png",
        "title": "Figure 2 · Analysis-Window & ITT Sensitivity Bounds Alongside Secondary Checks",
        "caption": "Left: Both behavioral emails remain above OR = 1.0 across the published 16:40 window, job-family adjustment, exact 72-hour 16:55 window (at reduced magnitude, OR 1.91 & 2.01), and worst-case Manski ITT bounds on all 9,723 randomized employees (OR 1.28 & 1.37). Right: Both framing rows orient Social Norms vs. Reframing Risks consistently (Phase 1 A1 vs. B1 OR 0.93 [B1 vs. A1 OR 1.07, p=0.498]; Phase 2 A2 vs. B2 OR 1.40, p=0.0097; 1,542 vs. 1,535), separated from cumulative full-period registration (Early 635/6,388 vs. Delayed 366/3,178, OR 0.85, p=0.0178).",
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
