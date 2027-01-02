#!/usr/bin/env python3
"""Generate tiered 300-DPI figures for Case 28 (Vanguri et al., Nature Cancer 2022)."""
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


def make_fig1_model_auc_comparison(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np

    m = _load_metrics()
    hm = m["headline_models"]
    pc = m["paired_comparisons"]
    tb = m["tabular_baselines"]

    rows = [
        (
            "DyAM Rad+IHC-A+Gen+PDL1 (N=247)",
            hm["DyAM Rad+IHC-A+Gen+PDL1"]["auc"],
            hm["DyAM Rad+IHC-A+Gen+PDL1"]["ci_lo"],
            hm["DyAM Rad+IHC-A+Gen+PDL1"]["ci_hi"],
            "#1f4e79",
            "o",
            "Primary (ref.)",
        ),
        (
            "DyAM Rad+IHC-G+Gen [auto] (N=247)",
            hm["DyAM Rad+IHC-G+Gen"]["auc"],
            hm["DyAM Rad+IHC-G+Gen"]["ci_lo"],
            hm["DyAM Rad+IHC-G+Gen"]["ci_hi"],
            "#2b6cb0",
            "o",
            "Published auto",
        ),
        (
            "DyAM Rad+Gen [bimodal] (N=247)",
            hm["DyAM Rad+Gen"]["auc"],
            hm["DyAM Rad+Gen"]["ci_lo"],
            hm["DyAM Rad+Gen"]["ci_hi"],
            "#2f855a",
            "D",
            f"p={pc['DyAM Rad+Gen']['p']:.3f} (ns)",
        ),
        (
            "10-fold LR Stack (no miss) (N=247)",
            tb["Stack(Rad+TPS+IHC+Gen,nomiss)"]["auc"],
            tb["Stack(Rad+TPS+IHC+Gen,nomiss)"]["ci_lo"],
            tb["Stack(Rad+TPS+IHC+Gen,nomiss)"]["ci_hi"],
            "#2c7a7b",
            "D",
            f"p={tb['Stack(Rad+TPS+IHC+Gen,nomiss)']['p']:.3f} (ns)",
        ),
        (
            "Raw PD-L1 Score (N=201)",
            pc["Raw PD-L1 Score"]["comp_auc"],
            pc["Raw PD-L1 Score"]["comp_ci_lo"],
            pc["Raw PD-L1 Score"]["comp_ci_hi"],
            "#2f855a",
            "s",
            f"p={pc['Raw PD-L1 Score']['p']:.3f} (ns)",
        ),
        (
            "10-fold LR Raw TPS+TMB (N=247)",
            tb["Raw(TPS+miss+pos+TMB,same10F)"]["auc"],
            tb["Raw(TPS+miss+pos+TMB,same10F)"]["ci_lo"],
            tb["Raw(TPS+miss+pos+TMB,same10F)"]["ci_hi"],
            "#2c7a7b",
            "D",
            f"p={tb['Raw(TPS+miss+pos+TMB,same10F)']['p']:.3f} (ns)",
        ),
        (
            "LR PD-L1 TPS (N=201)",
            hm["LR PDL1-TPS"]["auc"],
            hm["LR PDL1-TPS"]["ci_lo"],
            hm["LR PDL1-TPS"]["ci_hi"],
            "#2f855a",
            "s",
            f"p={pc['LR PDL1-TPS']['p']:.3f} (ns)",
        ),
        (
            "LR Multimodal-Average (N=247)",
            hm["LR Multimodal-Average"]["auc"],
            hm["LR Multimodal-Average"]["ci_lo"],
            hm["LR Multimodal-Average"]["ci_hi"],
            "#b7791f",
            "^",
            f"p={pc['LR Multimodal-Average']['p']:.3f}",
        ),
        (
            "Binary IHC Mask (~has_ihc) (N=247)",
            m["mask_ihc_auc"],
            m["mask_ihc_ci_lo"],
            m["mask_ihc_ci_hi"],
            "#c53030",
            "X",
            f"Fisher p={m['mask_ihc_fisher_p']:.1e}",
        ),
        (
            "LR Rad-Average (N=187)",
            hm["LR Rad-Average"]["auc"],
            hm["LR Rad-Average"]["ci_lo"],
            hm["LR Rad-Average"]["ci_hi"],
            "#b7791f",
            "^",
            f"p={pc['LR Rad-Average']['p']:.4f}",
        ),
        (
            "LR Gen-Only-TMB (N=247)",
            hm["LR Gen-Only-TMB"]["auc"],
            hm["LR Gen-Only-TMB"]["ci_lo"],
            hm["LR Gen-Only-TMB"]["ci_hi"],
            "#b7791f",
            "^",
            f"p={pc['LR Gen-Only-TMB']['p']:.1e}",
        ),
    ]

    fig, ax = plt.subplots(figsize=(7.5, 4.1), constrained_layout=True)
    y_pos = np.arange(len(rows))[::-1]

    ax.axvline(0.50, color="#777777", linestyle="--", linewidth=0.9, zorder=1)
    ax.axvline(m["dyam_auc"], color="#1f4e79", linestyle=":", linewidth=1.0, alpha=0.65, zorder=1)

    for idx, (label, auc, lo, hi, color, marker, note) in enumerate(rows):
        y = y_pos[idx]
        ax.errorbar(
            auc,
            y,
            xerr=[[auc - lo], [hi - auc]],
            fmt=marker,
            color=color,
            ecolor=color,
            elinewidth=1.6,
            capsize=3.0,
            markersize=5.8,
            zorder=3,
        )
        ax.text(
            hi + 0.010,
            y,
            f"{auc:.3f}  [{note}]",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#222222",
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.1)
    ax.set_xlim(0.47, 1.07)
    ax.set_xlabel("Pooled 10-Fold CV ROC-AUC with 95% DeLong CI (restricted axis: 0.47–1.07)", fontsize=8.6)
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="x", labelsize=8.3)

    legend_handles = [
        Line2D([0], [0], marker="o", color="#1f4e79", lw=1.4, markersize=5.5, label="Published DyAM"),
        Line2D([0], [0], marker="D", color="#2f855a", lw=1.4, markersize=5.2, label="Non-sig. vs. DyAM (p >= 0.05)"),
        Line2D([0], [0], marker="^", color="#b7791f", lw=1.4, markersize=5.5, label="Sig. lower than DyAM (p < 0.05)"),
        Line2D([0], [0], marker="X", color="#c53030", lw=1.4, markersize=5.8, label="Missingness mask alone"),
    ]
    ax.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.48, 1.01),
        ncol=2,
        frameon=False,
        fontsize=7.8,
        columnspacing=1.2,
    )

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_missingness_and_discrepancies(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.1), constrained_layout=True)

    # Panel A: Informative IHC missingness & subgroup comparison (truthful 0-1 axis)
    x_mask = 0.0
    x_miss = 1.15
    x_pres = 2.30
    w = 0.34

    # Binary mask bar
    mask_val = m["mask_ihc_auc"]
    mask_err = [[mask_val - m["mask_ihc_ci_lo"]], [m["mask_ihc_ci_hi"] - mask_val]]
    ax1.bar(
        x_mask,
        mask_val,
        width=w * 1.1,
        color="#c53030",
        hatch="xx",
        edgecolor="#222222",
        linewidth=0.7,
        label="Binary IHC mask (~has_ihc)",
        zorder=3,
    )
    ax1.errorbar(
        x_mask, mask_val, yerr=mask_err, fmt="none", ecolor="#222222", elinewidth=1.2, capsize=3.0, zorder=4
    )
    ax1.text(x_mask, m["mask_ihc_ci_hi"] + 0.025, f"{mask_val:.3f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    # Subgroup bars: IHC-G vs Rad+Gen
    ihcg_vals = [m["ihc_neg_ihcg_auc"], m["ihc_pos_ihcg_auc"]]
    ihcg_err = [
        [m["ihc_neg_ihcg_auc"] - m["ihc_neg_ihcg_ci_lo"], m["ihc_pos_ihcg_auc"] - m["ihc_pos_ihcg_ci_lo"]],
        [m["ihc_neg_ihcg_ci_hi"] - m["ihc_neg_ihcg_auc"], m["ihc_pos_ihcg_ci_hi"] - m["ihc_pos_ihcg_auc"]],
    ]
    rg_vals = [m["ihc_neg_radgen_auc"], m["ihc_pos_radgen_auc"]]
    rg_err = [
        [m["ihc_neg_radgen_auc"] - m["ihc_neg_radgen_ci_lo"], m["ihc_pos_radgen_auc"] - m["ihc_pos_radgen_ci_lo"]],
        [m["ihc_neg_radgen_ci_hi"] - m["ihc_neg_radgen_auc"], m["ihc_pos_radgen_ci_hi"] - m["ihc_pos_radgen_auc"]],
    ]
    xs_sub = np.array([x_miss, x_pres])

    ax1.bar(
        xs_sub - w / 2,
        ihcg_vals,
        width=w,
        color="#dd6b20",
        hatch="//",
        edgecolor="#222222",
        linewidth=0.7,
        label="DyAM Rad+IHC-G+Gen",
        zorder=3,
    )
    ax1.errorbar(
        xs_sub - w / 2, ihcg_vals, yerr=ihcg_err, fmt="none", ecolor="#222222", elinewidth=1.2, capsize=3.0, zorder=4
    )
    ax1.bar(
        xs_sub + w / 2,
        rg_vals,
        width=w,
        color="#1f4e79",
        edgecolor="#222222",
        linewidth=0.7,
        label="DyAM Rad+Gen",
        zorder=3,
    )
    ax1.errorbar(
        xs_sub + w / 2, rg_vals, yerr=rg_err, fmt="none", ecolor="#222222", elinewidth=1.2, capsize=3.0, zorder=4
    )

    for xv, val, hi in zip(xs_sub - w / 2, ihcg_vals, [m["ihc_neg_ihcg_ci_hi"], m["ihc_pos_ihcg_ci_hi"]]):
        ax1.text(xv, hi + 0.02, f"{val:.3f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    for xv, val, hi in zip(xs_sub + w / 2, rg_vals, [m["ihc_neg_radgen_ci_hi"], m["ihc_pos_radgen_ci_hi"]]):
        ax1.text(xv, hi + 0.02, f"{val:.3f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    ax1.text(x_miss, 1.10, "dAUC = -0.061\n(p = 0.049)", ha="center", va="top", fontsize=7.3, color="#9b2c2c", fontweight="bold")
    ax1.text(x_pres, 1.10, "dAUC = +0.047\n(p = 0.239, ns)", ha="center", va="top", fontsize=7.3, color="#444444")

    ax1.axhline(0.50, color="#777777", linestyle="--", linewidth=0.9, zorder=1)
    ax1.set_xticks([x_mask, x_miss, x_pres])
    ax1.set_xticklabels(
        [
            "Mask Only\n(N=247)\n40% vs 14% R",
            "IHC-Missing\n(N=142)\n0% IHC+",
            "IHC-Present\n(N=105)\n105/105 PD-L1>0",
        ],
        fontsize=7.5,
    )
    ax1.set_ylim(0.0, 1.32)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("ROC-AUC with 95% DeLong CI (0–1 scale)", fontsize=8.4)
    ax1.set_title("A. IHC Missingness & Subgroups", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax1.legend(frameon=False, fontsize=7.2, loc="upper left", ncol=1)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="y", labelsize=8.2)

    # Panel B: Prose vs. Source Data Discrepancies
    labels_b = [
        "EGFR aHR\n(Fig. 4a)",
        "STK11 aHR\n(Fig. 4a)",
        "TMB aHR\n(Fig. 4a)",
        "4-mo PFS\nRatio (6b)",
    ]
    prose_vals = [2.14, 2.53, 0.14, 3.80]
    source_vals = [
        m["cox_egfr_hr"],
        m["cox_stk11_hr"],
        m["cox_tmb_hr"],
        m["pfs_4mo_ratio_dyam"],
    ]
    x_b = np.arange(len(labels_b))
    wb = 0.35

    b_p = ax2.bar(
        x_b - wb / 2,
        prose_vals,
        width=wb,
        color="#2b6cb0",
        edgecolor="#222222",
        linewidth=0.7,
        label="Manuscript prose",
        zorder=3,
    )
    b_s = ax2.bar(
        x_b + wb / 2,
        source_vals,
        width=wb,
        color="#c53030",
        hatch="//",
        edgecolor="#222222",
        linewidth=0.7,
        label="Nature Source Data",
        zorder=3,
    )

    # Add 95% CI whisker on the 4-month PFS ratios to highlight the CI discrepancy
    pfs_d = m["pfs_4mo_dyam"]
    ax2.errorbar(
        x_b[-1] - wb / 2,
        3.80,
        yerr=[[3.80 - 3.70], [4.00 - 3.80]],
        fmt="none",
        ecolor="#111111",
        elinewidth=1.2,
        capsize=3.0,
        zorder=4,
    )
    ax2.errorbar(
        x_b[-1] + wb / 2,
        pfs_d["ratio"],
        yerr=[[pfs_d["ratio"] - pfs_d["binom_ci_lo"]], [pfs_d["binom_ci_hi"] - pfs_d["ratio"]]],
        fmt="none",
        ecolor="#111111",
        elinewidth=1.2,
        capsize=3.0,
        zorder=4,
    )

    for idx, (rp, rs) in enumerate(zip(b_p, b_s)):
        vp = rp.get_height()
        vs = rs.get_height()
        if idx < 3:
            ax2.text(rp.get_x() + rp.get_width() / 2, vp + 0.08, f"{vp:.2f}", ha="center", va="bottom", fontsize=7.8)
            ax2.text(rs.get_x() + rs.get_width() / 2, vs + 0.08, f"{vs:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
        else:
            ax2.text(rp.get_x() + rp.get_width() / 2, 4.08, "3.80\n[3.7–4.0]", ha="center", va="bottom", fontsize=7.3)
            ax2.text(rs.get_x() + rs.get_width() / 2, pfs_d["binom_ci_hi"] + 0.08, "3.11\n[2.0–4.8]", ha="center", va="bottom", fontsize=7.3, fontweight="bold")

    ax2.axhline(1.0, color="#777777", linestyle="--", linewidth=0.9, zorder=1)
    ax2.set_xticks(x_b)
    ax2.set_xticklabels(labels_b, fontsize=7.9)
    ax2.set_ylim(0.0, 5.75)
    ax2.set_ylabel("Hazard Ratio or 4-Month Risk Ratio", fontsize=8.4)
    ax2.set_title("B. Prose vs. Source Data Mismatches", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax2.legend(frameon=False, fontsize=7.8, loc="upper left")
    ax2.grid(axis="y", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="y", labelsize=8.2)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "section_id": "layer-1",
        "filename": "fig1_model_auc_comparison.png",
        "title": "Figure 1 · Pooled 10-Fold Cross-Validated ROC-AUC Comparison Against Clinical, Bimodal, and Tabular Baselines",
        "caption": (
            "Pooled out-of-fold ROC-AUC with 95% DeLong confidence intervals recomputed from Nature Cancer "
            "Source Data (MOESM17 and MOESM3; N = 247 NSCLC patients total, N = 201 with recorded PD-L1 TPS, "
            "N = 187 with segmented CT lesions). Vertical dashed line = 0.50 chance; dotted line = 0.798 primary "
            "DyAM reference. Brackets report two-sided paired DeLong p-values versus DyAM Rad+IHC-A+Gen+PDL1 on "
            "matched patient denominators (ns = p >= 0.05), except the binary IHC missingness mask alone, which "
            "reports its two-sided Fisher exact p-value against response."
        ),
        "func": make_fig1_model_auc_comparison,
    },
    {
        "layer": 2,
        "section_id": "layer-2",
        "filename": "fig2_missingness_and_discrepancies.png",
        "title": "Figure 2 · Informative IHC Missingness Confounding and Manuscript-Versus-Source-Data Discrepancies",
        "caption": (
            "Panel A: ROC-AUC (truthful 0 to 1 scale with 95% DeLong CIs) for the binary IHC presence mask alone "
            "(cross-hatched red; 40% vs. 14% responder rate across IHC-present vs. IHC-missing patients, N = 247) "
            "and subgroup comparisons of automated DyAM Rad+IHC-G+Gen (hatched orange) versus bimodal DyAM Rad+Gen "
            "(solid navy) inside IHC-missing (N = 142, paired DeLong p = 0.049) and IHC-present (N = 105, all "
            "105/105 with PD-L1 > 0, p = 0.239) patients. Panel B: Direct comparison of manuscript prose values "
            "(solid blue) against released Nature Cancer Source Data (hatched red) for Fig. 4a multivariable Cox "
            "adjusted hazard ratios (MOESM6 4A, N = 247) and the Fig. 6b 4-month PFS progression risk ratio "
            "(Q4 vs. Q1, N = 62 per quartile; whiskers show reported 95% CI [3.7, 4.0] versus recomputed binomial "
            "95% CI [2.00, 4.83] from MOESM8 6B-DyAM)."
        ),
        "func": make_fig2_missingness_and_discrepancies,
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
