#!/usr/bin/env python3
"""Generate tiered 300-DPI figures for Case 26 (Abel, Kirkup et al., 2024)."""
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
    c5 = m["c5_survival"]

    rows = [
        ("Published median split\n(unstratified, age + stage)", "author_median_split", "#1f4e79", "o"),
        ("Published continuous score\n(unstratified, age + stage)", "author_cont_rz", "#2b6cb0", "o"),
        ("Hospital-site (TSS) stratified\n(uncalibrated fibroblast area)", "tss_strata_cont_rz", "#c53030", "s"),
        ("TSS stratified + calibrated\n(fibroblast / lymphocyte ratio)", "tss_strata_fib_lymph_ratio", "#2f855a", "D"),
        ("TSS + lymphocyte + subtype\n+ stain PCs (joint adjustment)", "tss_all_adj_lymph_pam50_stain", "#2c7a7b", "D"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(7.5, 4.1), sharey=True, constrained_layout=True)
    y_pos = np.arange(len(rows))[::-1]

    for ax, (ep, panel_title, n_ev) in zip(
        axes,
        [
            ("pfs", "A. PFS (161 events, N = 869)", m["brca_pfs_events"]),
            ("os", "B. OS (119 events, N = 869)", m["brca_os_events"]),
        ],
    ):
        ax.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
        for idx, (label, key_prefix, color, marker) in enumerate(rows):
            rec = c5[f"{key_prefix}_{ep}"]
            y = y_pos[idx]
            hr, lo, hi, pv = rec["hr"], rec["ci_lo"], rec["ci_hi"], rec["p"]
            ax.errorbar(
                hr,
                y,
                xerr=[[hr - lo], [hi - hr]],
                fmt=marker,
                color=color,
                ecolor=color,
                elinewidth=1.8,
                capsize=3.5,
                markersize=6.2,
                zorder=3,
            )
            p_str = f"p={pv:.4f}" if pv >= 0.001 else f"p={pv:.1e}"
            ax.text(
                hi + 0.05,
                y,
                f"{hr:.2f} ({p_str})",
                va="center",
                ha="left",
                fontsize=8.2,
                color="#222222",
            )
        ax.set_title(panel_title, fontsize=9.5, fontweight="bold", loc="left", pad=6)
        ax.set_xlabel("Hazard Ratio (95% CI)", fontsize=9.0)
        ax.set_xlim(0.70, 3.45)
        ax.grid(axis="x", linestyle=":", alpha=0.45)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="both", labelsize=8.5)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([r[0] for r in rows], fontsize=8.5)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_ablations_and_confounding(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.2), constrained_layout=True)

    # Panel A: Feature ablations (AUROC, truthful 0 to 1 axis)
    labels_a = [
        "BRCA vs PRAD\nLymph Morph14",
        "BRCA vs PRAD\nLymph MEAN7\n(no STD tails)",
        "BRCA WGD\nAll30",
        "BRCA WGD\nMorph14",
        "PRAD WGD\nStain16",
        "PRAD WGD\nMorph14",
    ]
    vals_a = [
        m["c1_bp_lymph_morph14_auc"],
        m["c1_bp_lymph_mean7_auc"],
        m["c3_brca_wgd_all30_auc"],
        m["c3_brca_wgd_morph14_auc"],
        m["c3_prad_wgd_stain16_auc"],
        m["c3_prad_wgd_morph14_auc"],
    ]
    colors_a = ["#1f4e79", "#c53030", "#2f855a", "#38a169", "#d69e2e", "#c53030"]
    hatches_a = ["", "//", "", "", "..", "//"]
    y_a = np.arange(len(labels_a))[::-1]

    bars = ax1.barh(y_a, vals_a, height=0.62, color=colors_a, edgecolor="#222222", linewidth=0.7)
    for bar, h in zip(bars, hatches_a):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0.5, color="#666666", linestyle="--", linewidth=0.9)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.015, y, f"{v:.3f}", va="center", ha="left", fontsize=8.3, fontweight="bold")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.0)
    ax1.set_xlim(0.0, 1.12)
    ax1.set_xlabel("Cross-Validated AUROC (0–1 scale)", fontsize=8.8)
    ax1.set_title("A. Classifier Feature & Stain Ablations", fontsize=9.5, fontweight="bold", loc="left", pad=6)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="x", labelsize=8.3)

    # Panel B: Genomic instability Spearman r (pooled vs adjusted)
    groups_b = [
        "Pan-cancer\npooled\n(N=1,536)",
        "Pan-cancer\nfull adj.\n(N=1,536)",
        "LUAD\nmean-area adj.\n(N=400)",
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
        ax2.text(rect.get_x() + rect.get_width() / 2, val + 0.015, f"{val:.2f}\n{tag}".strip(), ha="center", va="bottom", fontsize=7.8)
    for rect, p_val in zip(b2, [m["c2_pan_hrd_p"], m["c2_pan_hrd_adj_p"], m["c2_luad_hrd_meanadj_p"]]):
        val = rect.get_height()
        tag = "ns" if p_val >= 0.05 else ""
        ax2.text(rect.get_x() + rect.get_width() / 2, val + 0.015, f"{val:.2f}\n{tag}".strip(), ha="center", va="bottom", fontsize=7.8)

    ax2.set_xticks(x_b)
    ax2.set_xticklabels(groups_b, fontsize=8.0)
    ax2.set_ylim(0.0, 0.58)
    ax2.set_ylabel("Spearman / Partial Spearman r", fontsize=8.8)
    ax2.set_title("B. Cancer Area STD vs. Instability", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax2.legend(frameon=False, fontsize=8.0, loc="upper right")
    ax2.grid(axis="y", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="y", labelsize=8.3)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "section_id": "layer-1",
        "filename": "fig1_brca_survival_batch_calibration.png",
        "title": "Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Hospital-Site Control and Lymphocyte Calibration",
        "caption": (
            "Multivariable Cox proportional hazards ratios (with 95% confidence intervals) in TCGA breast cancer "
            "(N = 869 patients; 161 progression-free survival [PFS] events, 119 overall survival [OS] events). "
            "Circles show exact replications of the published unstratified models; red squares show attenuation "
            "to non-significance when stratified by TCGA Tissue Source Site (TSS); green diamonds show recovery "
            "of a significant TSS-stratified association after calibrating fibroblast area against internal slide "
            "lymphocyte nuclear area or adjusting jointly for lymphocyte area, PAM50 subtype, resolution, and stain PCs."
        ),
        "func": make_fig1_brca_survival,
    },
    {
        "layer": 2,
        "section_id": "layer-2",
        "filename": "fig2_ablations_and_confounding.png",
        "title": "Figure 2 · Feature-Tail, Stain, and Mean-Area Sensitivity Ablations Across Cancer Cohorts",
        "caption": (
            "Panel A: Cross-validated AUROC (0 to 1 scale; dashed line = 0.50 chance; hatched bars = ablated "
            "sensitivity tests; dotted bar = stain-only features) comparing inter-cancer BRCA vs. PRAD lymphocyte "
            "classification with vs. without STD tail features (N = 1,272 MPP-matched / N = 1,278 full), BRCA WGD "
            "(N = 770, 335 WGD+), and PRAD WGD (N = 366, 29 WGD+, 5x5 repeated CV). Panel B: Spearman and partial "
            "Spearman correlations between cancer nuclear area STD and genomic instability scores (aneuploidy solid, "
            "HRD hatched), showing attenuation to non-significance (ns, p >= 0.05) in LUAD once mean cancer nuclear area is controlled."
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
