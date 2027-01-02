#!/usr/bin/env python3
"""Generate tiered 300-DPI figures for Case 29 (Saltz et al., Cell Reports 2018)."""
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


def make_fig1_survival_sensitivity(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(7.5, 4.1),
        gridspec_kw={"width_ratios": [0.95, 1.30]},
        constrained_layout=True,
    )

    # Panel A: BH-FDR < 0.05 counts across 52 tests
    labels_a = [
        "Paper\n(age/sex)",
        "Table S1\nbase",
        "Winsor\n1%-99%",
        "Resid.\n(til+area)",
    ]
    counts_a = [
        m["paper_reported_bh_sig_count"],
        m["base_bh_sig_count"],
        m["winsor_bh_sig_count"],
        m["nl_area_bh_sig_count"],
    ]
    colors_a = ["#4a5568", "#2b6cb0", "#d69e2e", "#c53030"]
    hatches_a = ["..", "", "//", "xx"]
    x_a = np.arange(len(labels_a))

    bars = ax1.bar(x_a, counts_a, width=0.58, color=colors_a, edgecolor="#222222", linewidth=0.8)
    for bar, h in zip(bars, hatches_a):
        if h:
            bar.set_hatch(h)
    for x, c in zip(x_a, counts_a):
        ax1.text(x, c + 0.16, f"{c}/52", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#222222")

    ax1.set_xticks(x_a)
    ax1.set_xticklabels(labels_a, fontsize=7.6)
    ax1.set_ylim(0, 6.2)
    ax1.set_yticks([0, 1, 2, 3, 4, 5, 6])
    ax1.set_ylabel("Significant Cox Tests (BH < 0.05)", fontsize=8.6)
    ax1.set_title("A. FDR-Significant Tests (of 52)", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="y", labelsize=8.2)

    # Panel B: Forest plot of BRCA Ball_Hall & SKCM Banfeld_Raftery vs simple log_til
    def _rec(pfx: str) -> dict[str, Any]:
        return {"hr": m[f"{pfx}_hr"], "ci_lo": m[f"{pfx}_ci_lo"], "ci_hi": m[f"{pfx}_ci_hi"], "p": m[f"{pfx}_p"]}

    rows_b = [
        ("BRCA Ball_Hall_Adj (base)", _rec("brca_base"), "#2b6cb0", "o"),
        ("BRCA Ball_Hall (log_til+area)", _rec("brca_nl"), "#c53030", "s"),
        ("BRCA Ball_Hall_Adj (TSS strata)", _rec("brca_tss"), "#c53030", "s"),
        ("BRCA simple log_til", _rec("brca_log_til"), "#2f855a", "D"),
        ("SKCM Banfeld_R_Adj (base)", _rec("skcm_base"), "#2b6cb0", "o"),
        ("SKCM Banfeld_R (log_til+area)", _rec("skcm_nl"), "#d69e2e", "s"),
        ("SKCM Banfeld_R_Adj (TSS strata)", _rec("skcm_tss"), "#2b6cb0", "s"),
        ("SKCM simple log_til", _rec("skcm_log_til"), "#2f855a", "D"),
    ]
    # Leave a visual gap between BRCA (top 4) and SKCM (bottom 4)
    y_pos = np.array([8.0, 7.0, 6.0, 5.0, 3.5, 2.5, 1.5, 0.5])

    ax2.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
    ax2.axhline(4.25, color="#cbd5e0", linestyle="-", linewidth=0.9, zorder=1)

    for y, (lbl, rec, color, marker) in zip(y_pos, rows_b):
        hr, lo, hi, pv = rec["hr"], rec["ci_lo"], rec["ci_hi"], rec["p"]
        ax2.errorbar(
            hr,
            y,
            xerr=[[hr - lo], [hi - hr]],
            fmt=marker,
            color=color,
            ecolor=color,
            elinewidth=1.6,
            capsize=3.0,
            markersize=5.6,
            zorder=3,
        )
        p_str = f"p={pv:.3f}" if pv >= 0.001 else f"p={pv:.1e}"
        ax2.text(
            hi + 0.03,
            y,
            f"{hr:.2f} ({p_str})",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#222222",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([r[0] for r in rows_b], fontsize=7.9)
    ax2.set_xlim(0.50, 1.72)
    ax2.set_ylim(-0.2, 8.8)
    ax2.set_xlabel("Overall Survival Hazard Ratio per 1-SD (95% CI)", fontsize=8.4)
    ax2.set_title("B. BRCA & SKCM Survival HRs", fontsize=9.2, fontweight="bold", loc="left", pad=6)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="x", labelsize=8.2)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_forensics_and_descriptive(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig = plt.figure(figsize=(7.5, 4.1), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.0], height_ratios=[1.0, 1.0])

    ax_a = fig.add_subplot(gs[:, 0])
    ax_b1 = fig.add_subplot(gs[0, 1])
    ax_b2 = fig.add_subplot(gs[1, 1])

    # Panel A: Residualization forensics (Spearman rho and Variance Explained R^2)
    labels_a = [
        "SKCM Banfeld_R_Adj\nvs. tissue area (rho)",
        "BRCA Ball_Hall_Adj\nvs. tissue area (rho)",
        "BRCA Ball_Hall_Adj\nvs. til_pct (rho)",
        "BRCA TSS -> log_area\nvariance (R^2)",
        "Pooled ANCOVA fit\nBall_Hall diff (R^2)",
    ]
    vals_a = [
        m["skcm_br_adj_area_rho"],
        m["brca_bh_adj_area_rho"],
        m["brca_bh_adj_til_rho"],
        m["brca_tss_log_area_r2"],
        m["ancova_r2_bh"],
    ]
    colors_a = ["#c53030", "#dd6b20", "#c53030", "#805ad5", "#2b6cb0"]
    hatches_a = ["", "", "//", "..", ".."]
    y_a = np.arange(len(labels_a))[::-1]

    bars_a = ax_a.barh(y_a, vals_a, height=0.58, color=colors_a, edgecolor="#222222", linewidth=0.7)
    for bar, h in zip(bars_a, hatches_a):
        if h:
            bar.set_hatch(h)
    ax_a.axvline(0.0, color="#444444", linewidth=0.9)

    for y, v in zip(y_a, vals_a):
        if v >= 0:
            ax_a.text(v + 0.03, y, f"{v:+.3f}" if y >= 2 else f"{v:.3f}", va="center", ha="left", fontsize=8.0, fontweight="bold")
        else:
            ax_a.text(v - 0.03, y, f"{v:+.3f}", va="center", ha="right", fontsize=8.0, fontweight="bold")

    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels(labels_a, fontsize=7.9)
    ax_a.set_xlim(-0.92, 1.32)
    ax_a.set_xlabel("Spearman rho (solid/hatch) or R^2 (dotted)", fontsize=8.3)
    ax_a.set_title("A. Residualization & Site-Area Forensics", fontsize=9.2, fontweight="bold", loc="left", pad=6)
    ax_a.grid(axis="x", linestyle=":", alpha=0.45)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.tick_params(axis="x", labelsize=8.0)

    # Panel B (top): Replicated Pan-Cancer Mean Spatial TIL %
    til_studies = ["STAD", "READ", "LUSC", "SKCM", "BRCA", "UVM"]
    til_vals = [m[f"{st.lower()}_til_mean"] for st in til_studies]
    til_colors = ["#2b6cb0", "#2b6cb0", "#2b6cb0", "#3182ce", "#63b3ed", "#718096"]
    x_b1 = np.arange(len(til_studies))
    b1 = ax_b1.bar(x_b1, til_vals, width=0.62, color=til_colors, edgecolor="#222222", linewidth=0.7)
    b1[-1].set_hatch("//")
    for x, v in zip(x_b1, til_vals):
        lbl = f"{v:.2f}%" if v < 1.0 else f"{v:.1f}%"
        ax_b1.text(x, v + 0.5, lbl, ha="center", va="bottom", fontsize=7.4, fontweight="bold")
    ax_b1.set_xticks(x_b1)
    ax_b1.set_xticklabels(til_studies, fontsize=7.8)
    ax_b1.set_ylim(0, 18.5)
    ax_b1.set_ylabel("Mean TIL %", fontsize=8.2)
    ax_b1.set_title("B. Replicated TIL % & Patterns", fontsize=9.0, fontweight="bold", loc="left", pad=5)
    ax_b1.grid(axis="y", linestyle=":", alpha=0.45)
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    ax_b1.tick_params(axis="y", labelsize=7.8)

    # Panel B (bottom): Replicated Global Structural Pattern Counts (N = 5,202 slides)
    pat_order = [
        ("pat_count_brisk_diffuse", "Brisk Diffuse"),
        ("pat_count_brisk_band_like", "Brisk Band"),
        ("pat_count_non_brisk_multifocal", "Non-Brisk Multi"),
        ("pat_count_non_brisk_focal", "Non-Brisk Focal"),
        ("pat_count_none", "None"),
        ("pat_count_indeterminate", "Indeterminate"),
    ]
    pat_counts = [m[k] for k, _ in pat_order]
    pat_labels = [short for _, short in pat_order]
    y_b2 = np.arange(len(pat_labels))[::-1]
    pat_colors = ["#2f855a", "#38a169", "#3182ce", "#63b3ed", "#a0aec0", "#cbd5e0"]
    ax_b2.barh(y_b2, pat_counts, height=0.62, color=pat_colors, edgecolor="#222222", linewidth=0.7)
    for y, c in zip(y_b2, pat_counts):
        ax_b2.text(c + 35, y, f"{c:,}", va="center", ha="left", fontsize=7.5, fontweight="bold")
    ax_b2.set_yticks(y_b2)
    ax_b2.set_yticklabels(pat_labels, fontsize=7.5)
    ax_b2.set_xlim(0, 2280)
    ax_b2.set_xlabel("Slide Count (N = 5,202 slides)", fontsize=8.2)
    ax_b2.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.tick_params(axis="x", labelsize=7.8)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "section_id": "layer-1",
        "filename": "fig1_survival_fdr_and_hr_sensitivity.png",
        "title": "Figure 1 · Pan-Cancer Survival FDR Counts and BRCA/SKCM Hazard Ratio Sensitivity",
        "caption": (
            "Panel A: Count of Benjamini-Hochberg FDR < 0.05 overall-survival Cox associations out of 52 "
            "(4 clustering indices across 13 TCGA tumor types), comparing the published count with age/sex "
            "(5/52, dotted), Table S1 baseline without age/sex (1/52, solid), 1%-99% winsorized indices "
            "(2/52, hatched), and within-cancer log_til + log_area residualized indices (0/52, cross-hatched). "
            "Panel B: Overall survival hazard ratios per 1-SD (with 95% confidence intervals) for BRCA "
            "Ball_Hall (N = 919, 130 events; TSS-stratified N = 873) and SKCM Banfeld_Raftery (N = 368, "
            "177 events; TSS-stratified N = 357) compared against a matched simple log_til density baseline "
            "(BRCA N = 942; SKCM N = 370)."
        ),
        "func": make_fig1_survival_sensitivity,
    },
    {
        "layer": 2,
        "section_id": "layer-2",
        "filename": "fig2_forensics_and_descriptive_replication.png",
        "title": "Figure 2 · Residualization Forensics and Replicated Pan-Cancer Descriptive Metrics",
        "caption": (
            "Panel A: Residualization and hospital-site forensics on Table S1 (N = 4,612 participants), showing "
            "Spearman correlations of published adjusted clustering indices with slide tissue area (total_patches) "
            "and nonlinear TIL density (til_percentage) in SKCM (N = 382) and BRCA (N = 921), alongside TCGA "
            "Tissue Source Site variance explained in BRCA log_area (R^2 = 0.687, N = 924) and pooled linear "
            "ANCOVA reverse-engineering fit for Ball_Hall adjustment (R^2 = 0.993, N = 4,507). Panel B: Exact "
            "replications of pan-cancer mean spatial TIL percentage across representative tumor types (top, "
            "including UVM negative control hatched at 0.16%) and global histopathological structural pattern "
            "counts across all N = 5,202 slides in TIL-Pattern-Labels.csv (bottom)."
        ),
        "func": make_fig2_forensics_and_descriptive,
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
