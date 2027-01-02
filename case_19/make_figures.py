#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for Wave 2 case_19 (Geady et al., Scientific Reports 2025)."""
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
    """Layer 1 (Plain-English): LMS MaxCos log-rank p-value across the 3 bug-fix stages."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)

    labels = [
        f"Author Upstream Code\n13 feats, max |rho_vol|={metrics['surv_author_max_vol_rho']:.2f} (FDR={metrics['surv_author_lms_maxcos_fdr8']:.3f})",
        f"Fix 1: Column-Index Alignment\n9 feats, max |rho_vol|={metrics['surv_unshifted_signed_max_vol_rho']:.2f} (FDR={metrics['surv_unshifted_signed_lms_maxcos_fdr8']:.3f})",
        f"Fix 1+2: Index + |rho_vol|<=0.10\n5 feats, max |rho_vol|={metrics['surv_unshifted_abs_max_vol_rho']:.3f} (FDR={metrics['surv_unshifted_abs_lms_maxcos_fdr8']:.3f})",
    ]
    vals = [
        metrics["surv_author_lms_maxcos_lr_p"],
        metrics["surv_unshifted_signed_lms_maxcos_lr_p"],
        metrics["surv_unshifted_abs_lms_maxcos_lr_p"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#d97706", "#b91c1c"]
    ax.barh(y, vals, color=colors, height=0.52)
    for bar, h in zip(ax.patches, ["", "..", "//"]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax.axvline(0.05, color="#334155", linestyle=":", linewidth=1.1, label="p = 0.05 threshold")
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.005,
            yi,
            f"p = {v:.4f}",
            va="center",
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 0.23)
    ax.set_xticks([0.00, 0.05, 0.10, 0.15, 0.20])
    ax.set_xlabel("LMS Overall Survival Median-Split Log-Rank p-value (n = 165)")
    ax.legend(frameon=False, loc="upper right", fontsize=9.0)
    return fig


def plot_layer2_endpoints_and_volume(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Volume-leakage audit & 4-row ctDNA decomposition (Original vs Corrected)."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.0), constrained_layout=True)

    # Panel A: Volume-Decorrelation Audit
    cohorts = ["Survival\n(n=397)", "Lung TSRC\n(n=85)", "ctDNA\n(n=53)"]
    v_auth = [
        metrics["surv_author_max_vol_rho"],
        metrics["lung_author_max_vol_rho"],
        metrics["liqb_author_max_vol_rho"],
    ]
    v_fix = [
        metrics["surv_unshifted_abs_max_vol_rho"],
        metrics["lung_unshifted_abs_max_vol_rho"],
        metrics["liqb_unshifted_abs_max_vol_rho"],
    ]
    x1 = np.arange(len(cohorts))
    w = 0.35
    b1 = ax1.bar(x1 - w / 2, v_auth, width=w, color="#b91c1c", hatch="//", edgecolor="#7f1d1d", linewidth=0.5, label="Author code (buggy)")
    b2 = ax1.bar(x1 + w / 2, v_fix, width=w, color="#0f766e", label="Fixed |rho|<=0.10")
    ax1.axhline(0.10, color="#334155", linestyle=":", linewidth=1.0, label="Stated <=0.10 cap")
    for r, v in zip(b1, v_auth):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#991b1b")
    for r, v in zip(b2, v_fix):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.02, f"{v:.3f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f766e")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(cohorts, fontsize=9.0)
    ax1.set_ylim(0, 1.00)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("Max |Spearman rho| with VoxelVolume")
    ax1.set_title("A. Volume-Decorrelation Audit", fontweight="bold", pad=7)
    ax1.legend(frameon=False, loc="upper left", fontsize=9.0)

    # Panel B: 4-Row ctDNA Decomposition (Original vs Corrected; Unadjusted df=51 vs Partial |K df=50)
    ct_labels = [
        "MaxCos\nUnadj. (df=51)",
        "MaxCos\nPartial |K (df=50)",
        "MaxEuc\nUnadj. (df=51)",
        "MaxEuc\nPartial |K (df=50)",
    ]
    p_orig = [
        metrics["liqb_author_maxcos_ctdna_p"],
        metrics["liqb_author_maxcos_ctdna_partial_k_p_dfn3"],
        metrics["liqb_author_maxeuc_ctdna_p"],
        metrics["liqb_author_maxeuc_ctdna_partial_k_p_dfn3"],
    ]
    p_fix = [
        metrics["liqb_unshifted_abs_maxcos_ctdna_p"],
        metrics["liqb_unshifted_abs_maxcos_ctdna_partial_k_p_dfn3"],
        metrics["liqb_unshifted_abs_maxeuc_ctdna_p"],
        metrics["liqb_unshifted_abs_maxeuc_ctdna_partial_k_p_dfn3"],
    ]
    y2 = np.arange(len(ct_labels))[::-1]
    h = 0.34
    ax2.barh(y2 + h / 2, [-np.log10(p) for p in p_orig], height=h, color="#64748b", hatch="//", edgecolor="#334155", linewidth=0.5, label="Original (author)")
    ax2.barh(y2 - h / 2, [-np.log10(p) for p in p_fix], height=h, color="#0f766e", label="Corrected (fixed)")
    ax2.axvline(-np.log10(0.05), color="#dc2626", linestyle="--", linewidth=1.1, label="p = 0.05")
    for yi, po, pf in zip(y2, p_orig, p_fix):
        ax2.text(-np.log10(po) + 0.07, yi + h / 2, f"p={po:.3f}", va="center", fontsize=9.0, fontweight="bold", color="#334155", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
        ax2.text(-np.log10(pf) + 0.07, yi - h / 2, f"p={pf:.3f}", va="center", fontsize=9.0, fontweight="bold", color="#0f766e", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ct_labels, fontsize=9.0)
    ax2.set_xlim(0, 4.8)
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_xlabel("ctDNA Strength (−log₁₀ p, n = 53)")
    ax2.set_title("B. 4-Row ctDNA Decomposition", fontweight="bold", pad=7)
    ax2.legend(frameon=False, loc="lower right", fontsize=9.0, handlelength=1.4, handletextpad=0.4, borderaxespad=0.2)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Fixing Two Feature-Selection Bugs Weakens Nominal LMS Survival Evidence",
        "caption": "In leiomyosarcoma (n = 165 of 397), the upstream MIRV MaxCos log-rank nominal association (p = 0.0072; 8-test adjusted 0.0580, already above the 5% threshold) weakens to p = 0.0400 (adjusted 0.3204) after fixing column-index misalignment and to p = 0.1682 (adjusted 0.2691) after enforcing the stated |rho| <= 0.10 volume filter.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_endpoints_and_volume.png",
        "title": "Figure 2 · Volume-Leakage Audit & 4-Row ctDNA Decomposition (Original vs. Corrected)",
        "caption": "Left: Upstream code retained volume-correlated features (max |rho| 0.65–0.74 vs. stated <=0.10 cap); both fixes restore compliance (<=0.10; actual max 0.092). Right (n = 53 blood tests, 13 positive): Marginal Spearman tests (df = 51) weaken for MaxCos (p = 0.0074 → 0.3792) while MaxEuc stays nominally significant (p = 0.0169 → 0.0191); partial |K tests (df = 50) are non-significant in both pipelines (Original p = 0.1510 / 0.0895; Corrected p = 0.6049 / 0.1378), though non-significance alone does not establish that lesion count explains the associations. In lung (n = 85), the three primary partial |K endpoints (df = 82; MaxCos TSRC, MaxCos Vrange, MaxEuc TSRC) hold at p <= 0.0047 (separate from AvgCos TSRC p = 0.008770).",
        "func": "plot_layer2_endpoints_and_volume",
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
