#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for nc_v2 case_24 (Al-Zaiti et al., Nature Medicine 2023)."""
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
    """Layer 1 (Plain-English): External OMI AUROC confirms multi-lead ECG signal & TrelAmp shift sensitivity."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.4), constrained_layout=True)

    ml = metrics["multilead_signal_comparison"]
    ed = metrics["external_distribution_sign_discrepancy"]
    nb = metrics["notebook_rf_external_val"]

    rows = [
        ("HistGB + Isotonic (70 Unshifted Features)", ml["histgb_70_unshifted_ext"]["auroc"], "#0f766e"),
        ("300-Tree RF + Sigmoid (70 Unshifted Features)", ml["rf300_70_unshifted_ext"]["auroc"], "#0d9488"),
        ("Notebook 20-Tree RF (Drop TrelAmp, 73 Feat.)", ed["notebook_rf_drop_trelamp_ext_auroc"], "#2563eb"),
        ("Published Notebook RF (main.ipynb, 74 Feat.)", nb["auroc"], "#3b82f6"),
        ("L2 Logistic Regression (70 Unshifted Feat.)", ed["logreg_70_unshifted_ext_auroc"], "#64748b"),
        ("ST80-Only Baseline (10 ST80 Features)", ml["st80_only_logreg_ext_auroc"], "#d97706"),
        ("L2 LogReg (All 74 Feat., Frozen Scaler)", ed["logreg_74_frozen_scaler_ext_auroc"], "#b91c1c"),
    ]
    labels = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    cols = [r[2] for r in rows]

    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=cols, height=0.58)
    ax.axvline(0.50, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.015,
            yi,
            f"AUROC {v:.3f}",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(0.25, 1.06)
    ax.set_xlabel("External Validation AUROC (n = 3,287; 209 OMI Cases)")
    return fig


def plot_layer2_thresholds_and_subgroups(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Matched single-threshold vs 3-tier triage & subgroup external AUROC."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    nb = metrics["notebook_rf_external_val"]
    hgb = metrics["multilead_signal_comparison"]["histgb_70_unshifted_ext"]
    sg = metrics["subgroups_external_notebook_rf"]

    # Panel A: Matched Single-Threshold vs 2-Threshold (3-tier) separation
    cats = ["Matched\nSpec=0.93\n(vs Clin.)", "Matched\nSpec=0.80\n(vs DXL)", "3-Tier Low<5\n(2-Thresh.\nRule-Out)"]
    x = np.arange(len(cats))
    w = 0.25
    ref_vals = [0.58, 0.79, np.nan]
    nb_vals = [nb["sens_at_spec93"], nb["sens_at_spec80"], nb["ro_sens"]]
    hgb_vals = [hgb["sens_at_spec93"], hgb["sens_at_spec80"], hgb["ro_sens"]]

    b_ref = ax1.bar(x[:2] - w, ref_vals[:2], width=w, color="#94a3b8", label="Published Ref. (Clin/DXL)")
    b_nb = ax1.bar(x, nb_vals, width=w, color="#2563eb", label="Notebook RF (74 feat.)")
    b_hgb = ax1.bar(x + w, hgb_vals, width=w, color="#0f766e", label="HistGB (70 unshifted)")

    for bars in (b_ref, b_nb, b_hgb):
        for r in bars:
            h = r.get_height()
            ax1.text(r.get_x() + r.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    ax1.axvline(1.5, color="#475569", linestyle="--", linewidth=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.0)
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel("External Sensitivity")
    ax1.set_title("A. Single-Threshold vs. 3-Tier Triage", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper left", fontsize=7.4)

    # Panel B: Subgroup External AUROC (Notebook RF)
    sg_rows = [
        ("All External (n=3,287)", nb["auroc"], "#2563eb"),
        ("Narrow QRS <120ms", sg["narrow_qrs_lt120"]["auroc"], "#0f766e"),
        ("Wide QRS >=120ms", sg["wide_qrs_ge120"]["auroc"], "#d97706"),
        ("Contig. ST80 Flagged", sg["contiguous_st80_flagged"]["auroc"], "#0d9488"),
        ("Non-Flagged ST80", sg["contiguous_st80_nonflagged"]["auroc"], "#b91c1c"),
    ]
    y2 = np.arange(len(sg_rows))[::-1]
    ax2.barh(y2, [r[1] for r in sg_rows], color=[r[2] for r in sg_rows], height=0.56)
    for yi, (_, v, _) in zip(y2, sg_rows):
        ax2.text(v + 0.012, yi, f"{v:.3f}", va="center", fontsize=8.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in sg_rows], fontsize=8.2)
    ax2.set_xlim(0.55, 0.99)
    ax2.set_xlabel("Notebook RF External AUROC")
    ax2.set_title("B. External Subgroup Heterogeneity", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Multi-Lead ECG Signal Holds Despite External TrelAmp Shift",
        "caption": (
            "Models trained on the 70 unshifted ECG features "
            "(HistGB AUROC {hgb_auroc:.3f}, 300-tree RF {rf300_auroc:.3f}, L2 LogReg {lr70_auroc:.3f}) "
            "strongly outperform the ST80-only baseline ({st80_auroc:.3f}), confirming genuine multi-lead diagnostic signal. "
            "Under frozen z-score scaling on all 74 features, the external TrelAmp sign/distribution discrepancy "
            "({trel_neg:,}/{n_ext:,} negative values) collapses linear LogReg to AUROC {lr74_auroc:.3f}."
        ),
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_thresholds_and_subgroups.png",
        "title": "Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity",
        "caption": (
            "Left: Separating matched single-threshold comparisons from the 2-threshold (3-tier) Low<5 rule-out shows that "
            "Notebook RF ties reported clinicians at Spec=0.93 ({nb_s93:.3f} vs 0.58) and trails Philips DXL at Spec=0.80 "
            "({nb_s80:.3f} vs 0.79), whereas 70-feature HistGB outperforms both. Right: External Notebook RF discrimination "
            "declines in wide-QRS (>=120 ms, AUROC {wide_qrs_auroc:.3f}) and non-contiguous-ST80 ECGs "
            "(AUROC {nonflagged_st80_auroc:.3f})."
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
        fig.savefig(out, dpi=300, bbox_inches="tight")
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
