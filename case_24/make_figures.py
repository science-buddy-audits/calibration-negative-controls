#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_24 (Al-Zaiti et al., Nature Medicine 2023)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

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
    """Layer 1 (Plain-English): Zero-baseline external AUROC comparing reconstructed vs. exploratory models."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 4.0), constrained_layout=True)

    ml = metrics["multilead_signal_comparison"]
    ed = metrics["external_distribution_sign_discrepancy"]
    nb = metrics["notebook_rf_external_val"]

    rows = [
        ("HistGB + Isotonic (Exploratory, 70 Unshifted)", ml["histgb_70_unshifted_ext"]["auroc"], "#0f766e", "//"),
        ("300-Tree RF + Sigmoid (Exploratory, 70 Unshifted)", ml["rf300_70_unshifted_ext"]["auroc"], "#0d9488", "//"),
        ("Reconstructed RF (Drop TrelAmp, 73 Feat.)", ed["notebook_rf_drop_trelamp_ext_auroc"], "#2563eb", ".."),
        ("Reconstructed Published RF (All 74 Feat.)", nb["auroc"], "#1d4ed8", ""),
        ("L2 LogReg (Exploratory, 70 Unshifted)", ed["logreg_70_unshifted_ext_auroc"], "#64748b", "//"),
        ("ST80-Only Baseline (10 ST80 Feat.)", ml["st80_only_logreg_ext_auroc"], "#d97706", "\\\\"),
        ("L2 LogReg (All 74 Feat., Frozen Scaler)", ed["logreg_74_frozen_scaler_ext_auroc"], "#b91c1c", "xx"),
    ]
    labels = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    cols = [r[2] for r in rows]
    hatches = [r[3] for r in rows]

    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=cols, edgecolor="#0f172a", linewidth=0.6, height=0.58)
    for bar, h in zip(bars, hatches):
        if h:
            bar.set_hatch(h)

    ax.axvline(0.50, color="#334155", linestyle=":", linewidth=1.1)
    ax.text(0.51, -0.58, "Chance (0.50)", fontsize=9.0, color="#334155", va="bottom", ha="left")

    for yi, v in zip(y, vals):
        ax.text(
            v - 0.018,
            yi,
            f"{v:.3f}",
            va="center",
            ha="right",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.9, alpha=0.92),
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0.0, 1.00)
    ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax.set_xlabel("External Validation AUROC (n = 3,287; 209 OMI Cases)")

    legend_handles = [
        Patch(facecolor="#1d4ed8", edgecolor="#0f172a", label="Published / Reconstructed"),
        Patch(facecolor="#0f766e", edgecolor="#0f172a", hatch="//", label="Exploratory (70 Unshifted)"),
        Patch(facecolor="#d97706", edgecolor="#0f172a", hatch="\\\\", label="ST80 Baseline"),
        Patch(facecolor="#b91c1c", edgecolor="#0f172a", hatch="xx", label="Shift-Sensitive (74 Feat.)"),
    ]
    ax.legend(
        handles=legend_handles,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.45, 1.02),
        ncol=2,
        fontsize=9.0,
        columnspacing=1.0,
    )
    return fig


def plot_layer2_thresholds_and_subgroups(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Matched single-threshold vs 3-tier sensitivity & zero-baseline subgroup AUROC."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.6, 4.1), gridspec_kw={"width_ratios": [1.28, 1.0]}, constrained_layout=True
    )

    nb = metrics["notebook_rf_external_val"]
    hgb = metrics["multilead_signal_comparison"]["histgb_70_unshifted_ext"]
    sg = metrics["subgroups_external_notebook_rf"]

    # Panel A: Matched Single-Threshold vs 2-Threshold (3-tier) separation (in %)
    cats = ["Spec=0.93\n(vs. Clin.)", "Spec=0.80\n(vs. DXL)", "3-Tier Low<5\n(Rule-Out)"]
    x = np.arange(len(cats))
    w = 0.27
    ref_vals = [58.0, 79.0]
    nb_vals = [nb["sens_at_spec93"] * 100, nb["sens_at_spec80"] * 100, nb["ro_sens"] * 100]
    hgb_vals = [hgb["sens_at_spec93"] * 100, hgb["sens_at_spec80"] * 100, hgb["ro_sens"] * 100]

    b_ref = ax1.bar(
        x[:2] - w, ref_vals, width=w, color="#94a3b8", edgecolor="#0f172a", linewidth=0.6, hatch="..", label="Ref."
    )
    b_nb = ax1.bar(
        x, nb_vals, width=w, color="#2563eb", edgecolor="#0f172a", linewidth=0.6, label="RF (74)"
    )
    b_hgb = ax1.bar(
        x + w, hgb_vals, width=w, color="#0f766e", edgecolor="#0f172a", linewidth=0.6, hatch="//", label="HistGB (70)"
    )

    x_nudges = [(-0.08, -0.07), (0.04, 0.03, -0.04), (0.06, 0.05, 0.05)]
    for s_idx, bars in enumerate((b_ref, b_nb, b_hgb)):
        for b_idx, r in enumerate(bars):
            h = r.get_height()
            if h >= 80.0:
                y_in = h - 10.5 if s_idx == 2 else h - 3.5
                ax1.text(
                    r.get_x() + r.get_width() / 2,
                    y_in,
                    f"{h:.0f}%",
                    ha="center",
                    va="top",
                    fontsize=9.0,
                    fontweight="bold",
                    color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
                )
            else:
                dx = x_nudges[s_idx][b_idx]
                ax1.text(
                    r.get_x() + r.get_width() / 2 + dx,
                    h + 1.8,
                    f"{h:.0f}%",
                    ha="center",
                    va="bottom",
                    fontsize=9.0,
                    fontweight="bold",
                )

    ax1.axvline(1.5, color="#475569", linestyle="--", linewidth=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=9.0)
    ax1.set_ylim(0.0, 100.0)
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_ylabel("External Sensitivity (%)")
    ax1.set_title("A. Single-Threshold vs. 3-Tier", fontweight="bold", pad=26)
    ax1.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=3,
        fontsize=9.0,
        columnspacing=0.6,
        handletextpad=0.3,
    )

    # Panel B: Zero-baseline Subgroup External AUROC (Reconstructed Notebook RF)
    sg_rows = [
        ("All External (n=3,287)", nb["auroc"], "#2563eb", ""),
        ("Narrow QRS (<120 ms)", sg["narrow_qrs_lt120"]["auroc"], "#0f766e", ""),
        ("Wide QRS (≥120 ms)", sg["wide_qrs_ge120"]["auroc"], "#d97706", "//"),
        ("Contig. ST80 Flagged", sg["contiguous_st80_flagged"]["auroc"], "#0d9488", ""),
        ("Non-Flagged ST80", sg["contiguous_st80_nonflagged"]["auroc"], "#b91c1c", "xx"),
    ]
    y2 = np.arange(len(sg_rows))[::-1]
    bars2 = ax2.barh(
        y2, [r[1] for r in sg_rows], color=[r[2] for r in sg_rows], edgecolor="#0f172a", linewidth=0.6, height=0.58
    )
    for bar, r in zip(bars2, sg_rows):
        if r[3]:
            bar.set_hatch(r[3])

    ax2.axvline(0.50, color="#334155", linestyle=":", linewidth=1.1, zorder=5)
    ax2.text(
        0.50,
        4.52,
        "Chance (0.50)",
        fontsize=9.0,
        color="#334155",
        va="bottom",
        ha="center",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
    )
    for yi, (_, v, _, _) in zip(y2, sg_rows):
        ax2.text(
            v - 0.025,
            yi,
            f"{v:.3f}",
            va="center",
            ha="right",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in sg_rows], fontsize=9.0)
    ax2.set_ylim(-0.6, 5.05)
    ax2.set_xlim(0.0, 1.00)
    ax2.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax2.set_xlabel("Reconstructed RF External AUROC")
    ax2.set_title("B. Subgroup Heterogeneity", fontweight="bold", pad=26)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Multi-Lead ECG Ranking Performance & TrelAmp Shift Sensitivity",
        "caption": (
            "External pairwise ranking performance (AUROC, 0–1 scale) across reconstructed and exploratory models. "
            "Exploratory models trained on the 70 unshifted ECG features "
            "(HistGB {hgb_auroc:.3f}, 300-tree RF {rf300_auroc:.3f}, L2 LogReg {lr70_auroc:.3f}) "
            "and the reconstructed published RF ({nb_auroc:.3f}) strongly outperform the ST80-only baseline ({st80_auroc:.3f}), "
            "confirming genuine multi-lead diagnostic signal. Under frozen z-score scaling on all 74 features, the external TrelAmp "
            "sign/distribution discrepancy ({trel_neg:,}/{n_ext:,} negative values) drops linear LogReg to AUROC {lr74_auroc:.3f}."
        ),
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_thresholds_and_subgroups.png",
        "title": "Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity",
        "caption": (
            "Left: Separating matched single-threshold comparisons from the 2-threshold (3-tier) Low<5 rule-out shows that "
            "interpolated Reconstructed RF sensitivity is similar to the fixed clinician reference at Spec=0.93 ({nb_s93:.3f} vs. 0.58) "
            "and lower than the fixed Philips DXL reference at Spec=0.80 ({nb_s80:.3f} vs. 0.79), whereas exploratory 70-feature HistGB "
            "shows higher observed sensitivity (0.665 and 0.833). Right (0–1 scale): External Reconstructed RF ranking performance "
            "declines in wide-QRS (≥120 ms, AUROC {wide_qrs_auroc:.3f}) and non-contiguous-ST80 ECGs (AUROC {nonflagged_st80_auroc:.3f})."
        ),
        "func": "plot_layer2_thresholds_and_subgroups",
    },
]


def _caption_context(metrics: dict[str, Any]) -> dict[str, Any]:
    ml = metrics["multilead_signal_comparison"]
    ed = metrics["external_distribution_sign_discrepancy"]
    nb = metrics["notebook_rf_external_val"]
    sg = metrics["subgroups_external_notebook_rf"]
    return {
        "hgb_auroc": ml["histgb_70_unshifted_ext"]["auroc"],
        "rf300_auroc": ml["rf300_70_unshifted_ext"]["auroc"],
        "lr70_auroc": ed["logreg_70_unshifted_ext_auroc"],
        "nb_auroc": nb["auroc"],
        "st80_auroc": ml["st80_only_logreg_ext_auroc"],
        "trel_neg": ed["trelamp_negative_count_external"],
        "n_ext": metrics["n_external"],
        "lr74_auroc": ed["logreg_74_frozen_scaler_ext_auroc"],
        "nb_s93": nb["sens_at_spec93"],
        "nb_s80": nb["sens_at_spec80"],
        "wide_qrs_auroc": sg["wide_qrs_ge120"]["auroc"],
        "nonflagged_st80_auroc": sg["contiguous_st80_nonflagged"]["auroc"],
    }


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    ctx = _caption_context(metrics)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
        out = FIGURES_DIR / spec["filename"]
        fig.savefig(out, dpi=300)
        plt.close(fig)
        manifest.append(
            {
                "layer": spec["layer"],
                "filename": spec["filename"],
                "title": spec["title"],
                "caption": spec["caption"].format(**ctx),
                "func": spec["func"],
            }
        )
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} figures -> {FIGURES_DIR}")


if __name__ == "__main__":
    main()
