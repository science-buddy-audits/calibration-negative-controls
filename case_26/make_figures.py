#!/usr/bin/env python3
"""Generate tiered 300-DPI figures for Case 26 (Abel et al., 2024)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
METRICS_PATH = HERE / "audit_metrics.json"
FIG_DIR = HERE / "figures"


def _load_metrics() -> dict[str, Any]:
    return json.loads(METRICS_PATH.read_text(encoding="utf-8"))


def make_fig1_brca_survival(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()

    rows = [
        ("Published median split\n(binary: high vs. low, unstrat.)", "author_median_split", "#1f4e79", "o"),
        ("TSS-stratified median split\n(binary: high vs. low, 33 sites)", "tss_strata_median_split", "#b7791f", "s"),
        ("Published continuous score\n(per robust-z unit, unstrat.)", "author_cont_rz", "#2b6cb0", "o"),
        ("TSS-stratified continuous\n(per robust-z unit, 33 sites)", "tss_strata_cont_rz", "#c53030", "s"),
        ("Exploratory fib/lymph ratio\n(TSS-strat., per robust-z unit)", "tss_strata_fib_lymph_ratio", "#2f855a", "D"),
        ("Jointly adjusted model\n(TSS + lymph + PAM50 + stain)", "tss_all_adj_lymph_pam50_stain", "#2c7a7b", "D"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.45), sharey=True, constrained_layout=True)
    y_pos = np.array([5.4, 4.4, 3.0, 2.0, 1.0, 0.0])

    for ax, (ep, panel_title) in zip(
        axes,
        [
            ("pfs", f"A. PFS ({m['brca_pfs_events']} events, N = {m['n_brca_survival']})"),
            ("os", f"B. OS ({m['brca_os_events']} events, N = {m['n_brca_survival']})"),
        ],
    ):
        ax.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
        ax.axhline(3.7, color="#cbd5e0", linestyle="-", linewidth=0.9, zorder=1)
        for idx, (_label, key_prefix, color, marker) in enumerate(rows):
            pfx = f"c5_{key_prefix}_{ep}"
            y = y_pos[idx]
            hr, lo, hi, pv = m[f"{pfx}_hr"], m[f"{pfx}_ci_lo"], m[f"{pfx}_ci_hi"], m[f"{pfx}_p"]
            ax.errorbar(
                hr,
                y,
                xerr=[[hr - lo], [hi - hr]],
                fmt=marker,
                color=color,
                ecolor=color,
                elinewidth=1.7,
                capsize=3.2,
                markersize=5.8,
                zorder=3,
            )
            p_str = f"p={pv:.4f}" if pv >= 0.001 else f"p={pv:.1e}"
            ax.text(
                hi + 0.05,
                y,
                f"{hr:.2f} ({p_str})",
                va="center",
                ha="left",
                fontsize=7.9,
                color="#222222",
            )
        ax.set_title(panel_title, fontsize=9.3, fontweight="bold", loc="left", pad=6)
        ax.set_xlabel("Hazard Ratio (95% CI)", fontsize=8.8)
        ax.set_xlim(0.70, 3.60)
        ax.set_ylim(-0.6, 6.0)
        ax.grid(axis="x", linestyle=":", alpha=0.45)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="both", labelsize=8.3)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([r[0] for r in rows], fontsize=8.1)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_ablations_and_confounding(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.45), constrained_layout=True)

    # Panel A: Feature ablations (AUROC, truthful 0 to 1 axis; matched N=1,272 for BRCA vs PRAD)
    labels_a = [
        "BRCA vs PRAD\nLymph Morph14\n(N=1,272)",
        "BRCA vs PRAD\nMorph14 ex.\nSTD_SOLIDITY",
        "BRCA vs PRAD\nLymph MEAN7\n(matched)",
        "BRCA WGD\nAll30 (N=770)",
        "BRCA WGD\nMorph14",
        "PRAD WGD\nStain16 (29+)",
        "PRAD WGD\nMorph14 (29+)",
    ]
    vals_a = [
        m["c1_bp_lymph_morph14_auc"],
        m["c1_bp_lymph_morph14_no_std_sol_matched_auc"],
        m["c1_bp_lymph_mean7_matched_auc"],
        m["c3_brca_wgd_all30_auc"],
        m["c3_brca_wgd_morph14_auc"],
        m["c3_prad_wgd_stain16_auc"],
        m["c3_prad_wgd_morph14_auc"],
    ]
    colors_a = ["#1f4e79", "#3182ce", "#c53030", "#2f855a", "#38a169", "#d69e2e", "#c53030"]
    hatches_a = ["", "\\\\", "//", "", "", "..", "//"]
    y_a = np.arange(len(labels_a))[::-1]

    bars = ax1.barh(y_a, vals_a, height=0.64, color=colors_a, edgecolor="#222222", linewidth=0.7)
    for bar, h in zip(bars, hatches_a):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0.5, color="#666666", linestyle="--", linewidth=0.9)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.015, y, f"{v:.3f}", va="center", ha="left", fontsize=8.1, fontweight="bold")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=7.6)
    ax1.set_xlim(0.0, 1.13)
    ax1.set_xlabel("Cross-Validated AUROC (0–1 scale)", fontsize=8.6)
    ax1.set_title("A. Classifier Feature-Family Ablations", fontsize=9.2, fontweight="bold", loc="left", pad=6)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="x", labelsize=8.1)

    # Panel B: Genomic instability Spearman r (pooled vs adjusted, effective-rank df)
    groups_b = [
        f"Pan-cancer\npooled\n(N={m['c2_n_pancancer']:,})",
        f"Pan-cancer\nfull adj.\n(df={m['c2_pan_adj_df']:,})",
        f"LUAD\nmean-area adj.\n(N={m['c2_n_luad']})",
    ]
    aneu_vals = [m["c2_pan_aneu_r"], m["c2_pan_aneu_adj_r"], m["c2_luad_aneu_meanadj_r"]]
    hrd_vals = [m["c2_pan_hrd_r"], m["c2_pan_hrd_adj_r"], m["c2_luad_hrd_meanadj_r"]]
    x_b = np.arange(len(groups_b))
    w = 0.34

    b1 = ax2.bar(x_b - w / 2, aneu_vals, width=w, label="Aneuploidy score", color="#1f4e79", edgecolor="#222222", linewidth=0.7)
    b2 = ax2.bar(x_b + w / 2, hrd_vals, width=w, label="HRD score", color="#dd6b20", hatch="//", edgecolor="#222222", linewidth=0.7)
    ax2.axhline(0.0, color="#444444", linewidth=0.8)
    for rect, p_val in zip(b1, [m["c2_pan_aneu_p"], m["c2_pan_aneu_adj_p"], m["c2_luad_aneu_meanadj_p"]]):
        val = rect.get_height()
        tag = "ns" if p_val >= 0.05 else ""
        ax2.text(rect.get_x() + rect.get_width() / 2, val + 0.014, f"{val:.3f}\n{tag}".strip(), ha="center", va="bottom", fontsize=7.6)
    for rect, p_val in zip(b2, [m["c2_pan_hrd_p"], m["c2_pan_hrd_adj_p"], m["c2_luad_hrd_meanadj_p"]]):
        val = rect.get_height()
        tag = "ns" if p_val >= 0.05 else ""
        ax2.text(rect.get_x() + rect.get_width() / 2, val + 0.014, f"{val:.3f}\n{tag}".strip(), ha="center", va="bottom", fontsize=7.6)

    ax2.set_xticks(x_b)
    ax2.set_xticklabels(groups_b, fontsize=7.9)
    ax2.set_ylim(0.0, 0.58)
    ax2.set_ylabel("Spearman / Partial Spearman r", fontsize=8.6)
    ax2.set_title("B. Cancer Area STD vs. Instability", fontsize=9.2, fontweight="bold", loc="left", pad=6)
    ax2.legend(frameon=False, fontsize=7.9, loc="upper right")
    ax2.grid(axis="y", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="y", labelsize=8.1)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "section_id": "layer-1",
        "filename": "fig1_brca_survival_batch_calibration.png",
        "title": "Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Tissue-Source-Site Stratification and Exploratory Ratio Adjustment",
        "caption": (
            "Multivariable Cox proportional hazards ratios (with 95% confidence intervals) in TCGA breast cancer "
            "(N = 869 patients across 33 tissue-source sites; 161 progression-free survival [PFS] events across 20 sites, "
            "119 overall survival [OS] events across 18 sites). Top two rows (above divider) report binary median-split HRs "
            "(above vs. below median fibroblast nuclear area); bottom four rows report continuous HRs per 1 robust-z unit "
            "(IQR-scaled). Binary and continuous HRs are on different scales and should only be compared within scale. "
            "Under TSS stratification, median-split PFS remains nominally significant (HR 1.49, p = 0.031) while continuous "
            "PFS (HR 1.09, p = 0.326) and both OS models are non-significant; both an exploratory fibroblast-to-lymphocyte "
            "nuclear area ratio and a jointly adjusted multivariable model retain significant TSS-stratified associations."
        ),
        "func": make_fig1_brca_survival,
    },
    {
        "layer": 2,
        "section_id": "layer-2",
        "filename": "fig2_ablations_and_confounding.png",
        "title": "Figure 2 · Matched-Sample Feature-Family Ablations and Genomic Instability Partial Correlations",
        "caption": (
            "Panel A: Cross-validated AUROC (0 to 1 scale; dashed line = 0.50 chance; hatched bars = sensitivity ablations; "
            "dotted bar = color/intensity features). Inter-cancer BRCA vs. PRAD lymphocyte ablations evaluate identical "
            "MPP-matched slides (0.245–0.255 MPP, N = 1,272) and identical 5-fold CV splits: Morph14 (0.973), Morph14 "
            "excluding STD_SOLIDITY alone (0.941), and MEAN7 excluding all 7 dispersion features (0.713). BRCA WGD "
            "(N = 770, 335 WGD+) remains strong with pure size/shape features (0.782 vs. All30 0.786), whereas separately "
            "trained PRAD WGD models (N = 366, 29 WGD+, 5x5 repeated CV) achieve 0.683 with Stain16 color/intensity features "
            "versus 0.567 with Morph14 size/shape features. Panel B: Pooled Spearman and covariate-adjusted partial Spearman "
            "correlations (effective-rank df t-test) between cancer nuclear area STD and aneuploidy (solid) or HRD (hatched); "
            "ns denotes p >= 0.05."
        ),
        "func": make_fig2_ablations_and_confounding,
    },
]


def main() -> None:
    os.environ["MPLBACKEND"] = "Agg"
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    manifest_entries = []
    for fig in FIGURES:
        out_path = FIG_DIR / fig["filename"]
        fig["func"](out_path)
        manifest_entries.append(
            {
                "layer": fig["layer"],
                "section_id": fig["section_id"],
                "filename": fig["filename"],
                "title": fig["title"],
                "caption": fig["caption"],
            }
        )
    (FIG_DIR / "manifest.json").write_text(
        json.dumps({"figures": manifest_entries}, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Generated {len(manifest_entries)} figures in {FIG_DIR}")


if __name__ == "__main__":
    main()
