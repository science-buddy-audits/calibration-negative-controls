#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for Wave 2 case_17 (Sinha et al., Cancer Research 2022)."""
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
    """Layer 1 (Plain-English): Reconstructed non-nested LOOCV vs nested LOOCV & TMB sensitivity."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    labels = [
        "Reconstructed Non-Nested LOOCV\nRecovered M1 + RDC (13 OS cancers)",
        "Fixed NSCLC Bug (LUAD+LUSC)\nNon-nested M1 + RDC (13 cancers)",
        "TCGA PanImmune Means\nRecomputed M1 + RDC (13 cancers)",
        "Reconstructed Nested LOOCV (0 Leak)\nOS+PFS+ORR selection inside fold",
        "Continuous log1p(TMB)\nFixed M1 + RDC (13 cancers)",
        "Within-Cancer Top-20% TMB\nFixed M1 + RDC (13 cancers)",
    ]
    vals = [
        metrics["faithful_obs_loocv_rho"],
        metrics["fixed2_fix_nsclc_loocv_rho"],
        metrics["panimmune_mean_loocv_rho"],
        metrics["faithful_nested_loocv_rho"],
        metrics["continuous_log1p_tmb_loocv_rho"],
        metrics["top20_incancer_loocv_rho"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#0f766e", "#0d9488", "#d97706", "#ea580c", "#b91c1c", "#991b1b"]
    ax.barh(y, vals, color=colors, height=0.58)
    for bar, h in zip(ax.patches, ["", "", "..", "//", "xx", "xx"]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax.axvline(0.0, color="#334155", linewidth=1.0)
    for yi, v in zip(y, vals):
        offset = 0.03 if v >= 0 else -0.03
        ha = "left" if v >= 0 else "right"
        ax.text(
            v + offset,
            yi,
            f"{v:+.2f}",
            va="center",
            ha=ha,
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(-1.00, 1.00)
    ax.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax.set_xlabel("LOOCV Spearman Correlation (rho) Predicting OS TMB Power (1/HR)")
    return fig


def plot_layer2_selection_and_sensitivity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Non-nested fit & matched selection null vs nested CV & stress tests."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.2), constrained_layout=True)

    # Visually separate Non-Nested models + Matched Selection Null (top 4) from Nested CV (bottom 2)
    m1_labels = [
        "Non-Nested\nM1 + RDC",
        "Adjusted Cox\n(non-nested)",
        "IV-WLS -log(HR)\n(in-sample fit)",
        "Matched Null\n(non-nested)",
        "Nested LOOCV\n(0 Leak)",
        "OS-Only\nNested CV",
    ]
    r2_vals = [
        metrics["faithful_obs_loocv_r2"],
        metrics["fixed2_adj_cox_loocv_r2"],
        metrics["wls_iv_nloghr_r2"],
        metrics["faithful_perm2000_null_median_r2"],
        metrics["faithful_nested_loocv_r2"],
        metrics["os_only_sensitivity_nested_loocv_r2"],
    ]
    # Insert a visual gap between the non-nested + matched-null block and the nested-CV block
    y1 = np.array([5.6, 4.6, 3.6, 2.6, 1.1, 0.1])
    c1 = ["#0f766e", "#0d9488", "#2563eb", "#64748b", "#ea580c", "#b91c1c"]
    ax1.barh(y1, r2_vals, height=0.58, color=c1)
    for bar, h in zip(ax1.patches, ["", "", "", "..", "//", "xx"]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax1.axvline(0.0, color="#334155", linewidth=1.0)
    ax1.axhline(1.85, color="#475569", linestyle=":", linewidth=1.1)
    ax1.text(
        0.0,
        1.94,
        "Above: non-nested & matched null",
        fontsize=9.0,
        color="#334155",
        va="bottom",
        ha="center",
        style="italic",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
    )
    ax1.text(
        0.0,
        1.74,
        "Below: nested CV (separate)",
        fontsize=9.0,
        color="#9a3412",
        va="top",
        ha="center",
        style="italic",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
    )
    for yi, v in zip(y1, r2_vals):
        off = 0.04 if v >= 0 else -0.04
        ha = "left" if v >= 0 else "right"
        ax1.text(
            v + off,
            yi,
            f"{v:+.2f}",
            va="center",
            ha=ha,
            fontsize=9.0,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
        )
    ax1.set_yticks(y1)
    ax1.set_yticklabels(m1_labels, fontsize=9.0)
    ax1.set_ylim(-0.55, 6.25)
    ax1.set_xlim(-1.08, 1.00)
    ax1.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax1.set_xlabel("Cross-Validated R² or In-Sample Fit R²")
    ax1.set_title("A. Non-Nested / In-Sample vs Nested CV", fontweight="bold", pad=8)

    # Visually separate Single-Marker (M1 alone) correlations (top 2) from 2-Feature Model LOOCV predictions (bottom 3)
    s_labels = [
        "M1 Alone\n(13 OS types)",
        "M1 Alone\n(n_hi>=10, N=7)",
        "TCGA Means\n(M1+RDC model)",
        "TCGA Absolute\n(M1+RDC model)",
        "Top-20% TMB\n(M1+RDC model)",
    ]
    s_vals = [
        metrics["m1_os_spearman_rho"],
        metrics["well_powered_m1_rho"],
        metrics["panimmune_mean_loocv_rho"],
        metrics["panimmune_abs_loocv_rho"],
        metrics["top20_incancer_loocv_rho"],
    ]
    y2 = np.array([4.6, 3.6, 2.1, 1.1, 0.1])
    c2 = ["#0f766e", "#b91c1c", "#d97706", "#d97706", "#991b1b"]
    ax2.barh(y2, s_vals, height=0.56, color=c2)
    for bar, h in zip(ax2.patches, ["", "//", "..", "..", "xx"]):
        if h:
            bar.set_hatch(h)
            bar.set_edgecolor("#0f172a")
            bar.set_linewidth(0.5)
    ax2.axvline(0.0, color="#334155", linewidth=1.0)
    ax2.axhline(2.85, color="#475569", linestyle=":", linewidth=1.1)
    ax2.text(
        -0.05,
        2.94,
        "Above: single-marker (M1 alone)",
        fontsize=9.0,
        color="#334155",
        va="bottom",
        ha="center",
        style="italic",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
    )
    ax2.text(
        -0.05,
        2.74,
        "Below: 2-feature model LOOCV",
        fontsize=9.0,
        color="#9a3412",
        va="top",
        ha="center",
        style="italic",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
    )
    for yi, v in zip(y2, s_vals):
        if v < -0.60:
            ax2.text(
                v + 0.04,
                yi,
                f"{v:+.2f}",
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
            )
        else:
            off = 0.03 if v >= 0 else -0.03
            ha = "left" if v >= 0 else "right"
            ax2.text(
                v + off,
                yi,
                f"{v:+.2f}",
                va="center",
                ha=ha,
                fontsize=9.0,
                fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
            )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(s_labels, fontsize=9.0)
    ax2.set_ylim(-0.55, 5.25)
    ax2.set_xlim(-1.00, 1.00)
    ax2.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax2.set_xlabel("Spearman Correlation (rho)")
    ax2.set_title("B. Single-Marker vs Model", fontweight="bold", pad=8)
    return fig


def build_figure_specs(metrics: dict[str, Any]) -> list[dict[str, Any]]:
    """Build figure specs with captions formatted dynamically from audit_metrics.json."""
    return [
        {
            "layer": 1,
            "filename": "fig1_layer1_plain_english.png",
            "title": "Figure 1 · Plain-English Summary: Headline Fit Attenuates Under Reconstructed Nested CV & Breaks Under Alternate TMB Cutoffs",
            "caption": (
                f"A manuscript-aligned reconstruction of the multi-endpoint selection recovers M1+RDC "
                f"(non-nested rho = {metrics['faithful_obs_loocv_rho']:+.2f}) and survives fixing the NSCLC LUAD+LUAD bug "
                f"({metrics['fixed2_fix_nsclc_loocv_rho']:+.2f}), but attenuates to rho = {metrics['faithful_nested_loocv_rho']:+.2f} "
                f"(nominal p = {metrics['faithful_nested_loocv_p']:.2f}, R² = {metrics['faithful_nested_loocv_r2']:+.2f}) under "
                f"genuinely nested LOOCV and reverses to {metrics['top20_incancer_loocv_rho']:+.2f} under within-cancer top-20% TMB."
            ),
            "func": "plot_layer1_plain_english",
        },
        {
            "layer": 2,
            "filename": "fig2_layer2_selection_and_sensitivity.png",
            "title": "Figure 2 · Non-Nested Fit & Matched Selection Null vs Nested CV R² Drop & Specification Sensitivity (13 OS Cancers)",
            "caption": (
                f"Left (above dotted line): Reconstructed non-nested LOOCV R² ({metrics['faithful_obs_loocv_r2']:+.2f}), "
                f"covariate-adjusted Cox LOOCV R² ({metrics['fixed2_adj_cox_loocv_r2']:+.2f}), and an in-sample weighted fit on −log(HR) "
                f"(IV-WLS R² = {metrics['wls_iv_nloghr_r2']:+.2f}, separate from cross-validated results), alongside the matched "
                f"B={metrics['faithful_perm2000_n_draws']:,} selection null testing the selected NON-NESTED model "
                f"(null median R² = {metrics['faithful_perm2000_null_median_r2']:+.2f}, R² p = {metrics['faithful_perm2000_matched_r2_p']:.4f}; "
                f"non-nested rho p = {metrics['faithful_perm2000_matched_rho_p']:.4f}). "
                f"Left (below dotted line): Separately, genuinely nested multi-endpoint LOOCV yields negative out-of-sample R² "
                f"({metrics['faithful_nested_loocv_r2']:+.2f}; OS-only sensitivity nested R² = {metrics['os_only_sensitivity_nested_loocv_r2']:+.2f}). "
                f"Right: Single-marker M1 alone correlations (top: 13 OS types {metrics['m1_os_spearman_rho']:+.2f}; "
                f"7 well-powered types {metrics['well_powered_m1_rho']:.2f}) are separated from two-feature M1+RDC model LOOCV predictions "
                f"(bottom: TCGA means {metrics['panimmune_mean_loocv_rho']:+.2f}, absolute abundance {metrics['panimmune_abs_loocv_rho']:+.2f}, "
                f"top-20% TMB {metrics['top20_incancer_loocv_rho']:+.2f}; on the 7 well-powered types, the 2-feature model gives "
                f"rho = {metrics['well_powered_loocv_rho']:+.2f}, R² = {metrics['well_powered_loocv_r2']:+.2f})."
            ),
            "func": "plot_layer2_selection_and_sensitivity",
        },
    ]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    specs = build_figure_specs(metrics)
    manifest: list[dict[str, Any]] = []
    for spec in specs:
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
