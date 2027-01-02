#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_16 (Tabandeh et al., npj BTS 2026)."""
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
    """Layer 1 (Plain-English): Spread-vs-center holds, but car-pool bug inflates two rules' medians."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    rows = [
        ("Unrestricted Pooled\n(all 63 obs/slot)", metrics["orig_unrestricted_med_lxh"], metrics["orig_unrestricted_p25_lxh"], metrics["orig_unrestricted_p975_lxh"], "#64748b", "TAT>1k: 5.0h"),
        ("Exact-Slot Matched\n(same 30-min bin)", metrics["orig_exact_slot_med_lxh"], metrics["orig_exact_slot_p25_lxh"], metrics["orig_exact_slot_p975_lxh"], "#2563eb", "TAT>1k: 5.0h"),
        ("Broad-Context (Author)\n(car obs leaked to Home)", metrics["orig_broad_context_med_lxh"], metrics["orig_broad_context_p25_lxh"], metrics["orig_broad_context_p975_lxh"], "#dc2626", "TAT>1k: 5.5h"),
        ("Broad-Context (Fixed)\n(car obs in Commute)", metrics["fix_broad_context_med_lxh"], metrics["fix_broad_context_p25_lxh"], metrics["fix_broad_context_p975_lxh"], "#0f766e", "TAT>1k: 5.0h"),
        ("Activity-Block (Author)\n(car obs leaked to MH)", metrics["orig_activity_block_med_lxh"], metrics["orig_activity_block_p25_lxh"], metrics["orig_activity_block_p975_lxh"], "#f59e0b", "TAT>1k: 5.5h"),
        ("Activity-Block (Fixed)\n(car obs in MC)", metrics["fix_activity_block_med_lxh"], metrics["fix_activity_block_p25_lxh"], metrics["fix_activity_block_p975_lxh"], "#0d9488", "TAT>1k: 5.0h"),
    ]
    y = np.arange(len(rows))[::-1]
    obs_mean = metrics["t1_mean_observed_dose_lxh"] / 1000.0
    ax.axvline(obs_mean, color="#334155", linestyle=":", linewidth=1.2, label=f"3-Day Observed Mean ({obs_mean:.1f}k lx·h)")

    markers = ["o", "D", "s", "o", "s", "o"]
    for yi, (_, med, p25, p975, col, tat), mk in zip(y, rows, markers):
        ax.hlines(yi, p25 / 1000.0, p975 / 1000.0, color=col, linewidth=2.6, alpha=0.85)
        ax.plot(med / 1000.0, yi, mk, color=col, ms=7.0, zorder=4)
        ax.text(
            p975 / 1000.0 + 1.2,
            yi,
            f"{med/1000.0:.1f}k ({tat})",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
        )

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.0)
    ax.set_xlim(18, 105)
    ax.set_ylim(-0.6, 5.95)
    ax.set_xlabel("Independent Simulation Daily Dose (thousands of lx·h; median & 95% span)")
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.03), fontsize=9.0)
    return fig


def plot_layer2_car_bug_and_confounding(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cell 34 car-pool inflation and cross-day office/smoke confounding."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.0), constrained_layout=True)

    # Panel A: Home pool mean MEDI (Fixed vs Author Bug) as log-scale paired dot plot (avoids non-zero bar baseline)
    pools = ["Morning Home (MH)\n34.1× Inflation", "Broad Home (H)\n24.2× Inflation"]
    fixed_m = [metrics["mh_fix_mean_lx"], metrics["h_fix_mean_lx"]]
    orig_m = [metrics["mh_orig_mean_lx"], metrics["h_orig_mean_lx"]]
    x1 = np.arange(len(pools))
    for xi, fm, om in zip(x1, fixed_m, orig_m):
        ax1.plot([xi, xi], [fm, om], color="#94a3b8", linewidth=2.2, zorder=2)
    ax1.scatter(x1, fixed_m, s=75, marker="o", color="#0f766e", zorder=4, label="Fixed (Home only)")
    ax1.scatter(x1, orig_m, s=75, marker="s", color="#dc2626", zorder=4, label="Author Cell 34 (+2 car)")
    ax1.set_yscale("log")
    for xi, fm, om in zip(x1, fixed_m, orig_m):
        ax1.text(xi, fm * 0.68, f"{fm:.1f} lx", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#0f766e")
        ax1.text(xi, om * 1.25, f"{om:,.0f} lx", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#991b1b")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(pools, fontsize=9.0)
    ax1.set_xlim(-0.5, 1.5)
    ax1.set_ylim(12, 11000)
    ax1.set_ylabel("Pool Mean Melanopic EDI (lx, log scale)")
    ax1.set_title("A. Cell 34 Car-Leakage (Log Dot Plot)", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.0)

    # Panel B: Cross-day Office Mean MEDI & Wildfire Smoke Confounding as log-scale dot plot
    days = ["June 14\n(Smoke)", "June 16\n(Mixed)", "June 19\n(Clear)"]
    off_vals = [
        metrics["office_medi_20230614_lx"],
        metrics["office_medi_20230616_lx"],
        metrics["office_medi_20230619_lx"],
    ]
    cols = ["#f59e0b", "#64748b", "#2563eb"]
    x2 = np.arange(len(days))
    ax2.plot(x2, off_vals, color="#cbd5e1", linewidth=1.8, linestyle="--", zorder=2)
    ax2.scatter(x2, off_vals, s=85, c=cols, zorder=4)
    ax2.set_yscale("log")
    for xi, v in zip(x2, off_vals):
        ax2.text(xi, v * 1.28, f"{v:,.1f} lx", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f172a")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(days, fontsize=9.0)
    ax2.set_xlim(-0.5, 2.5)
    ax2.set_ylim(40, 32000)
    ax2.set_ylabel("Office Mean Melanopic EDI (lx, log scale)")
    ax2.set_title("B. 3-Day Confounding (56.46× Ratio)", fontweight="bold", pad=8)
    ax2.text(
        0.04,
        0.95,
        "26/63 obs flagged 'wildfire smoke'\n(absent from text; −35.5% assoc.)",
        transform=ax2.transAxes,
        ha="left",
        va="top",
        fontsize=9.0,
        color="#92400e",
        bbox=dict(facecolor="#fffbeb", edgecolor="#fde68a", boxstyle="round,pad=0.3"),
    )
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Mixed-Rule Spread Holds While Car-Pool Bug Shifts Medians",
        "caption": "Independent simulation medians and central 95% daily dose spans (lx·h; 100,000 profiles/rule across 6 original + 2 corrected runs = 800,000 successive RNG draws, not replayed profiles) for the four mixed indoor/outdoor rules (excluding outdoor-only 119,890.9 and indoor-only 16,557.7 lx·h). Independent medians closely match published Table 2 (45,483.9 vs. 45,559; 44,367.1 vs. 44,257; 48,444.1 vs. 48,337; 47,176.7 vs. 47,188 lx·h), and the 1.8623× unrestricted-vs-exact span ratio holds. Fixing Cell 34 car-commute leakage reduces broad-context (−3,503.2 lx·h) and activity-block (−3,277.9 lx·h) medians near the 44,508.55 lx·h 3-day observed mean and lowers median TAT > 1,000 lx from 5.5 h to 5.0 h.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_car_bug_and_confounding.png",
        "title": "Figure 2 · Cell 34 Home-Pool Illuminance Inflation & 3-Day Environmental Confounding",
        "caption": "Left: Misassigning two Indoor (car) illuminance observations (7,474.6 & 6,155.2 lx) into Home inflates Morning Home mean illuminance 34.12× (51.05 to 1,742.01 lx) and Broad Home mean illuminance 24.20× (38.95 to 942.41 lx). Right: Across the 3 observed Ottawa days, office mean illuminance (MEDI) varies 56.46× and 26/63 observations carry 'wildfire smoke' flags in staged metadata absent from manuscript discussion (a descriptive, potentially confounded −35.51% outdoor MEDI difference, not a causal estimate).",
        "func": "plot_layer2_car_bug_and_confounding",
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
