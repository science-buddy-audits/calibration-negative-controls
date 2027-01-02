#!/usr/bin/env python3
"""Generate tiered 300-DPI figures for Case 27 (AbdulJabbar et al., Nature Medicine 2020)."""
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


def _fmt_p(p: float) -> str:
    if p < 0.001:
        return f"p={p:.1e}"
    return f"p={p:.3f}"


def make_fig1_survival_hr_reversal(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()

    def _rec(pfx: str) -> dict[str, Any]:
        return {"hr": m[f"{pfx}_hr"], "ci_lo": m[f"{pfx}_ci_lo"], "ci_hi": m[f"{pfx}_ci_hi"], "p": m[f"{pfx}_p"]}

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.5, 4.1), constrained_layout=True, gridspec_kw={"width_ratios": [1.0, 1.12]}
    )

    # Panel A: TRACERx DFS
    rows_tx = [
        ("Unadjusted n_cold\n(TX-1, N=85)", _rec("tx1"), "#1f4e79", "o"),
        ("Adjusted n_cold\n(TX-4, N=78)", _rec("tx4"), "#2b6cb0", "o"),
        ("Adj. joint: n_cold\n(TX-6, N=78)", _rec("tx6_cold"), "#2f855a", "D"),
        ("Adj. joint: mean lym %\n(TX-6, N=78)", _rec("tx6_lym"), "#718096", "s"),
    ]
    y1 = np.arange(len(rows_tx))[::-1]
    ax1.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
    for y, (_, rec, color, marker) in zip(y1, rows_tx):
        hr, lo, hi, pv = rec["hr"], rec["ci_lo"], rec["ci_hi"], rec["p"]
        ax1.errorbar(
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
        ax1.text(
            hi + 0.06,
            y,
            f"{hr:.2f} ({_fmt_p(pv)})",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#222222",
        )
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r[0] for r in rows_tx], fontsize=8.0)
    ax1.set_xlim(0.85, 3.35)
    ax1.set_ylim(-0.55, len(rows_tx) - 0.45)
    ax1.set_xlabel("DFS Hazard Ratio (95% CI)", fontsize=8.8)
    ax1.set_title("A. TRACERx DFS (n_cold Persists)", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="x", labelsize=8.2)

    # Panel B: LATTICe-A RFS
    rows_la = [
        ("Unadj. n_cold\n(LA-1, N=970)", _rec("la1"), "#1f4e79", "o"),
        ("Adj. single: n_cold\n(LA-4, N=827)", _rec("la4"), "#2b6cb0", "o"),
        ("Adj. single: mean lym %\n(LA-5, N=827)", _rec("la5"), "#2f855a", "D"),
        ("Adj. joint: n_cold\n(LA-6, N=827)", _rec("la6_cold"), "#c53030", "s"),
        ("Adj. joint: mean lym %\n(LA-6, N=827)", _rec("la6_lym"), "#2f855a", "D"),
        ("Adj. joint: n_cold\n(LA-9 MissInd, N=970)", _rec("la9_cold"), "#c53030", "s"),
    ]
    y2 = np.arange(len(rows_la))[::-1]
    ax2.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
    for y, (_, rec, color, marker) in zip(y2, rows_la):
        hr, lo, hi, pv = rec["hr"], rec["ci_lo"], rec["ci_hi"], rec["p"]
        ax2.errorbar(
            hr,
            y,
            xerr=[[hr - lo], [hi - hr]],
            fmt=marker,
            color=color,
            ecolor=color,
            elinewidth=1.7,
            capsize=3.2,
            markersize=5.6,
            zorder=3,
        )
        hr_fmt = f"{hr:.3f}" if hr < 1.0 else f"{hr:.2f}"
        ax2.text(
            hi + 0.012,
            y,
            f"{hr_fmt} ({_fmt_p(pv)})",
            va="center",
            ha="left",
            fontsize=7.6,
            color="#222222",
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in rows_la], fontsize=7.8)
    ax2.set_xlim(0.92, 1.38)
    ax2.set_ylim(-0.55, len(rows_la) - 0.45)
    ax2.set_xlabel("RFS Hazard Ratio (95% CI)", fontsize=8.8)
    ax2.set_title("B. LATTICe-A RFS (Joint Reversal)", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="x", labelsize=8.2)

    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_validation_and_missingness(out_path: Path) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    m = _load_metrics()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 4.1), constrained_layout=True)

    # Panel A: Single-cell validation accuracy (truthful 0-1 scale)
    metrics_labels = ["Overall\nAccuracy\n(Computed)", "Macro Bal.\nAccuracy\n(Computed)", "Balanced\nAccuracy\n(Reported)"]
    tx_vals = [m["s2_overall_acc"], m["s2_macro_ba"], m["s2_reported_ba"]]
    la_vals = [m["s3_overall_acc"], m["s3_macro_ba"], m["s3_reported_ba"]]

    x1 = np.arange(len(metrics_labels))
    w = 0.34
    b1 = ax1.bar(
        x1 - w / 2,
        tx_vals,
        width=w,
        label=f"TRACERx S2 (N={m['s2_n']:,})",
        color="#1f4e79",
        edgecolor="#222222",
        linewidth=0.7,
    )
    b2 = ax1.bar(
        x1 + w / 2,
        la_vals,
        width=w,
        label=f"LATTICe-A S3 (N={m['s3_n']:,})",
        color="#2c7a7b",
        hatch="//",
        edgecolor="#222222",
        linewidth=0.7,
    )
    for rect in list(b1) + list(b2):
        val = rect.get_height()
        ax1.text(
            rect.get_x() + rect.get_width() / 2,
            val + 0.015,
            f"{val:.3f}",
            ha="center",
            va="bottom",
            fontsize=7.8,
            fontweight="bold",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(metrics_labels, fontsize=8.0)
    ax1.set_ylim(0.0, 1.24)
    ax1.set_ylabel("Classification Score (0–1 scale)", fontsize=8.6)
    ax1.set_title("A. Single-Cell Validation (S2 & S3)", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax1.legend(frameon=False, fontsize=7.8, loc="upper center", ncol=1)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(axis="y", labelsize=8.2)

    # Panel B: LATTICe-A Informative Missingness (Observed vs. Missing Median RFS)
    cov_labels = [
        f"Smoking pack-years\n(Obs N={m['la_n_pack_years_nonna']} vs Miss N={m['la_n_pack_years_missing']})",
        f"Pathological stage\n(Obs N={m['la_n_stage_complete']} vs Miss N={m['la_n_stage_missing']})",
    ]
    obs_rfs = [m["la_pk_obs_med_rfs"], m["la_stage_obs_med_rfs"]]
    miss_rfs = [m["la_pk_miss_med_rfs"], m["la_stage_miss_med_rfs"]]
    lr_ps = [m["missing_pack_years_lr_p"], m["missing_stage_lr_p"]]

    x2 = np.arange(len(cov_labels))
    b3 = ax2.bar(
        x2 - w / 2,
        obs_rfs,
        width=w,
        label="Covariate observed",
        color="#2b6cb0",
        edgecolor="#222222",
        linewidth=0.7,
    )
    b4 = ax2.bar(
        x2 + w / 2,
        miss_rfs,
        width=w,
        label="Covariate missing",
        color="#c53030",
        hatch="//",
        edgecolor="#222222",
        linewidth=0.7,
    )
    for rect in list(b3) + list(b4):
        val = rect.get_height()
        lbl = f"{val:.1f} d" if val % 1 != 0 else f"{val:.0f} d"
        ax2.text(
            rect.get_x() + rect.get_width() / 2,
            val + 18,
            lbl,
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
        )
    for idx, pv in enumerate(lr_ps):
        top_y = max(obs_rfs[idx], miss_rfs[idx]) + 95
        ax2.plot([idx - w / 2, idx + w / 2], [top_y, top_y], color="#333333", linewidth=0.9)
        ax2.text(
            idx,
            top_y + 18,
            f"Log-rank {_fmt_p(pv)}",
            ha="center",
            va="bottom",
            fontsize=7.9,
            fontweight="bold",
            color="#9b2c2c",
        )

    ax2.set_xticks(x2)
    ax2.set_xticklabels(cov_labels, fontsize=7.8)
    ax2.set_ylim(0, 1060)
    ax2.set_ylabel("Median Relapse-Free Survival (days)", fontsize=8.6)
    ax2.set_title("B. LATTICe-A Informative Missingness", fontsize=9.3, fontweight="bold", loc="left", pad=6)
    ax2.legend(frameon=False, fontsize=7.8, loc="upper right")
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
        "filename": "fig1_survival_hr_reversal.png",
        "title": "Figure 1 · TRACERx vs. LATTICe-A Survival Hazard Ratios Across Unadjusted, Adjusted, and Joint Models",
        "caption": (
            "Cox proportional hazards ratios (with 95% confidence intervals) for immune cold region/sample count "
            "(per cold region/sample) and mean lymphocyte percentage (per 1% increase). Panel A (TRACERx disease-free "
            "survival, Table S4; N = 85 regional patients [39 events] unadjusted, N = 78 LUAD+LUSC complete cases "
            "[34 events] adjusted): n_cold_regions remains statistically significant across unadjusted (TX-1), "
            "single-feature adjusted (TX-4), and joint adjusted (TX-6) models while mean lymphocyte percentage is "
            "non-significant. Panel B (LATTICe-A relapse-free survival, Table S5; N = 970 [512 events] unadjusted, "
            "N = 827 complete-stage [427 events] adjusted): while unadjusted (LA-1) and single-feature adjusted (LA-4) "
            "n_cold_samples are significant, single-feature adjusted mean lymphocyte percentage (LA-5) yields a smaller "
            "p-value, and in joint adjusted models (LA-6, LA-9) n_cold_samples attenuates to non-significance (red squares) "
            "whereas mean lymphocyte percentage remains significant in LA-6 (green diamond)."
        ),
        "func": make_fig1_survival_hr_reversal,
    },
    {
        "layer": 2,
        "section_id": "layer-2",
        "filename": "fig2_validation_and_missingness.png",
        "title": "Figure 2 · Single-Cell Classification Replication and LATTICe-A Informative Covariate Missingness",
        "caption": (
            "Panel A: Recomputed overall accuracy and macro balanced accuracy (0 to 1 scale) from the published 4-class "
            "confusion matrices in TRACERx Table S2 (N = 5,951 annotated cells; solid blue) and LATTICe-A Table S3 "
            "(N = 5,082 annotated cells; hatched teal), confirming exact agreement with paper-reported balanced accuracy "
            "(0.932 and 0.913) while distinguishing overall accuracy (0.907 and 0.898). Panel B: Median relapse-free "
            "survival (days) in LATTICe-A (Table S5, N = 970; 512 events) comparing patients with observed (solid blue) "
            "versus missing (hatched red) smoking pack-years (N = 758 vs. 212; log-rank p = 1.2e-4) and pathological "
            "stage (N = 827 vs. 143; log-rank p = 0.019), demonstrating informative covariate missingness."
        ),
        "func": make_fig2_validation_and_missingness,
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
