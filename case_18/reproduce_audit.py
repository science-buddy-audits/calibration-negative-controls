#!/usr/bin/env python3
"""Independent offline audit reproduction script for Wave 2 case_18.

Audits Beale et al., GigaScience (2021) (PMC7955155, UCSC-Treehouse/MEND_qc_survey).
Reads staged public survey data from DATA_DIR (default: `../data/case_18`) and writes
deterministic flat metrics to `audit_metrics.json` and safe aggregate summaries to
`intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

CASE_ID = "case_18"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_18 data directory respecting env overrides and fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("SCIENCE_BUDDY_DATA_DIR") or os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [
        CASE_DIR.parent / "data" / CASE_ID,
    ]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _r2_oneway(y: np.ndarray, grp: np.ndarray) -> float:
    y_arr = np.asarray(y, dtype=float)
    ss_tot = float(np.sum((y_arr - y_arr.mean()) ** 2))
    means = pd.Series(y_arr).groupby(np.asarray(grp)).transform("mean").to_numpy()
    return float(1.0 - np.sum((y_arr - means) ** 2) / ss_tot)


def _load_case18_df(data_dir: Path | None = None) -> pd.DataFrame:
    d = resolve_data_dir(data_dir)
    base = d / "MEND_qc_survey"
    df = pd.read_csv(
        base / "inputs" / "survey_data.2020-12-24_13.49.16.txt",
        sep="\t",
        low_memory=False,
    )
    df["Unmap_reads"] = df["Total_reads"] - df["Mapped"]
    df["Dup_reads"] = df["Mapped"] - df["MND"]
    df["NonExonic_reads"] = df["MND"] - df["MEND"]
    df["pct_unmap"] = df["Unmap_reads"] / df["Total_reads"]
    df["pct_dup"] = df["Dup_reads"] / df["Mapped"]
    df["pct_nonex"] = df["NonExonic_reads"] / df["MND"]
    df["pct_mend"] = df["MEND"] / df["Total_reads"]
    return df


def audit_compositional_survey(
    data_dir: Path | None = None,
    _df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Audit 2,179-dataset compositional accounting, cluster bootstrap CIs, and weighting/outlier sensitivity."""
    warnings.filterwarnings("ignore")
    df = _df.copy() if _df is not None else _load_case18_df(data_dir)
    n_all = int(len(df))
    n_cohorts = int(df["cohort_code"].nunique())

    prod_err = float(
        np.max(
            np.abs(
                (1.0 - df["pct_unmap"]) * (1.0 - df["pct_dup"]) * (1.0 - df["pct_nonex"])
                - df["pct_mend"]
            )
        )
    )

    q_all = {
        c: [float(v) for v in np.quantile(df[c], [0.0, 0.25, 0.5, 0.75, 1.0])]
        for c in ["pct_unmap", "pct_dup", "pct_nonex", "pct_mend"]
    }
    tot_q = [float(v / 1e6) for v in np.quantile(df["Total_reads"], [0.0, 0.25, 0.5, 0.75, 1.0])]
    n_unmap25 = int((df["pct_unmap"] > 0.25).sum())
    n_dup50 = int((df["pct_dup"] > 0.50).sum())
    n_nonex50 = int((df["pct_nonex"] > 0.50).sum())

    rng = np.random.default_rng(42)
    cohs = df["cohort_code"].unique()
    c_arrs = {
        c: df.loc[df["cohort_code"] == c, ["pct_unmap", "pct_dup", "pct_nonex", "pct_mend"]].to_numpy()
        for c in cohs
    }
    boot = np.vstack(
        [
            np.median(np.vstack([c_arrs[c] for c in rng.choice(cohs, size=len(cohs), replace=True)]), axis=0)
            for _ in range(1000)
        ]
    )
    boot_ci = {
        col: [float(np.quantile(boot[:, i], 0.025)), float(np.quantile(boot[:, i], 0.975))]
        for i, col in enumerate(["pct_unmap", "pct_dup", "pct_nonex", "pct_mend"])
    }

    dedup = df.drop_duplicates(subset=["Total_reads", "Mapped", "MND", "MEND"], keep="first").copy()
    no_c4 = df[df["cohort_code"] != "Cohort_4"].copy()
    c4 = df[df["cohort_code"] == "Cohort_4"]
    coh_meds = df.groupby("cohort_code")[["pct_unmap", "pct_dup", "pct_nonex", "pct_mend"]].median()
    coh_q_mend = [float(v) for v in np.quantile(coh_meds["pct_mend"], [0.25, 0.5, 0.75])]

    disp = [
        (
            g["pct_mend"].quantile(0.75) - g["pct_mend"].quantile(0.25),
            g["pct_mend"].max() - g["pct_mend"].min(),
            g["pct_dup"].quantile(0.75) - g["pct_dup"].quantile(0.25),
        )
        for _, g in df.groupby("cohort_code")
        if len(g) >= 10
    ]
    med_w_iqr_mend = float(np.median([x[0] for x in disp]))
    med_w_rng_mend = float(np.median([x[1] for x in disp]))
    med_w_iqr_dup = float(np.median([x[2] for x in disp]))
    fe_r2 = {c: _r2_oneway(df[c].to_numpy(), df["cohort_code"].to_numpy()) for c in ["pct_unmap", "pct_dup", "pct_nonex", "pct_mend"]}

    return {
        "n_datasets": n_all,
        "n_cohorts": n_cohorts,
        "n_count_vector_dedup_sensitivity": int(len(dedup)),
        "n_count_vector_exact_ties_removed": int(n_all - len(dedup)),
        "n_excl_cohort4": int(len(no_c4)),
        "n_cohort4": int(len(c4)),
        "max_accounting_error": prod_err,
        "total_reads_median_m": round(tot_q[2], 6),
        "total_reads_iqr_low_m": round(tot_q[1], 6),
        "total_reads_iqr_high_m": round(tot_q[3], 6),
        "dataset_weighted_unmap_median_pct": round(q_all["pct_unmap"][2] * 100.0, 6),
        "dataset_weighted_dup_median_pct": round(q_all["pct_dup"][2] * 100.0, 6),
        "dataset_weighted_nonex_median_pct": round(q_all["pct_nonex"][2] * 100.0, 6),
        "dataset_weighted_mend_median_pct": round(q_all["pct_mend"][2] * 100.0, 6),
        "dataset_weighted_mend_iqr_low_pct": round(q_all["pct_mend"][1] * 100.0, 6),
        "dataset_weighted_mend_iqr_high_pct": round(q_all["pct_mend"][3] * 100.0, 6),
        "dataset_weighted_mend_cluster_ci_low_pct": round(boot_ci["pct_mend"][0] * 100.0, 6),
        "dataset_weighted_mend_cluster_ci_high_pct": round(boot_ci["pct_mend"][1] * 100.0, 6),
        "cohort_weighted_mend_median_pct": round(coh_q_mend[1] * 100.0, 6),
        "cohort_weighted_mend_iqr_low_pct": round(coh_q_mend[0] * 100.0, 6),
        "cohort_weighted_mend_iqr_high_pct": round(coh_q_mend[2] * 100.0, 6),
        "cohort_weighted_unmap_median_pct": round(float(coh_meds["pct_unmap"].median()) * 100.0, 6),
        "cohort_weighted_dup_median_pct": round(float(coh_meds["pct_dup"].median()) * 100.0, 6),
        "cohort_weighted_nonex_median_pct": round(float(coh_meds["pct_nonex"].median()) * 100.0, 6),
        "count_vector_dedup_mend_median_pct": round(float(dedup["pct_mend"].median()) * 100.0, 6),
        "excl_cohort4_mend_median_pct": round(float(no_c4["pct_mend"].median()) * 100.0, 6),
        "within_cohort_k_ge10": int(len(disp)),
        "within_cohort_median_mend_iqr_pp": round(med_w_iqr_mend * 100.0, 6),
        "within_cohort_median_mend_range_pp": round(med_w_rng_mend * 100.0, 6),
        "within_cohort_median_dup_iqr_pp": round(med_w_iqr_dup * 100.0, 6),
        "cohort_fe_r2_unmap": round(fe_r2["pct_unmap"], 6),
        "cohort_fe_r2_dup": round(fe_r2["pct_dup"], 6),
        "cohort_fe_r2_nonex": round(fe_r2["pct_nonex"], 6),
        "cohort_fe_r2_mend": round(fe_r2["pct_mend"], 6),
        "tail_unmap_gt25_n": n_unmap25,
        "tail_dup_gt50_n": n_dup50,
        "tail_nonex_gt50_n": n_nonex50,
    }


def audit_depth_dup_and_encode(
    data_dir: Path | None = None,
    _df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Audit depth-duplicate attenuation, Cohort 4 outliers, and ENCODE >30M / Rmd >31M thresholds."""
    warnings.filterwarnings("ignore")
    df = _df.copy() if _df is not None else _load_case18_df(data_dir)
    no_c4 = df[df["cohort_code"] != "Cohort_4"].copy()
    c4 = df[df["cohort_code"] == "Cohort_4"]

    rho_all, p_rho_all = stats.spearmanr(df["Total_reads"], df["pct_dup"])
    rho_noc4, _ = stats.spearmanr(no_c4["Total_reads"], no_c4["pct_dup"])
    w_rhos = [
        float(stats.spearmanr(g["Total_reads"], g["pct_dup"])[0])
        for _, g in df.groupby("cohort_code")
        if len(g) >= 5 and g["Total_reads"].nunique() > 1 and g["pct_dup"].nunique() > 1
    ]
    med_w_rho = float(np.median(w_rhos))
    rx = df["Total_reads"].rank() - df["Total_reads"].rank().groupby(df["cohort_code"]).transform("mean")
    ry = df["pct_dup"].rank() - df["pct_dup"].rank().groupby(df["cohort_code"]).transform("mean")
    fe_rank_r, fe_rank_p = stats.pearsonr(rx, ry)

    df["log_tot"] = np.log10(df["Total_reads"])
    d_coh_all = pd.get_dummies(df["cohort_code"].astype(str), drop_first=True, dtype=float)
    d_len_all = pd.get_dummies(df["seq_length"].astype(str), drop_first=True, dtype=float)
    fit_dup_fe = sm.OLS(df["pct_dup"], sm.add_constant(pd.concat([df[["log_tot"]], d_coh_all], axis=1))).fit(
        cov_type="cluster", cov_kwds={"groups": df["cohort_code"]}
    )
    fit_dup_len = sm.OLS(df["pct_dup"], sm.add_constant(pd.concat([df[["log_tot"]], d_len_all], axis=1))).fit(
        cov_type="cluster", cov_kwds={"groups": df["cohort_code"]}
    )

    c4_dup98 = int((c4["pct_dup"] > 0.98).sum())
    c4_dup98_maxg = int(c4.loc[c4["pct_dup"] > 0.98, "genes_with_at_least_1_count"].max())
    c4_lt100g = int((c4["genes_with_at_least_1_count"] < 100).sum())
    non_c4_lt1000g = int((no_c4["genes_with_at_least_1_count"] < 1000).sum())

    m30 = df[df["Mapped"] > 30e6]
    m30_noc4 = no_c4[no_c4["Mapped"] > 30e6]
    low_mend = df[df["pct_mend"] < 0.25]
    t31 = df[df["Total_reads"] > 31e6]

    return {
        "spearman_depth_dup_pooled": round(float(rho_all), 6),
        "spearman_depth_dup_pooled_p": float(f"{float(p_rho_all):.6e}"),
        "spearman_depth_dup_excl_c4": round(float(rho_noc4), 6),
        "within_cohort_k_depth_dup": int(len(w_rhos)),
        "within_cohort_median_spearman_depth_dup": round(med_w_rho, 6),
        "cohort_fe_rank_partial_r_depth_dup": round(float(fe_rank_r), 6),
        "cohort_fe_rank_partial_p_depth_dup": float(f"{float(fe_rank_p):.6e}"),
        "ols_dup_logtot_seqlen_beta": round(float(fit_dup_len.params["log_tot"]), 6),
        "ols_dup_logtot_seqlen_p": float(f"{float(fit_dup_len.pvalues['log_tot']):.6e}"),
        "ols_dup_logtot_cohortfe_beta": round(float(fit_dup_fe.params["log_tot"]), 6),
        "ols_dup_logtot_cohortfe_p": round(float(fit_dup_fe.pvalues["log_tot"]), 6),
        "cohort4_dup_gt98_n": c4_dup98,
        "cohort4_dup_gt98_max_genes": c4_dup98_maxg,
        "cohort4_lt100_genes_n": c4_lt100g,
        "non_cohort4_lt1000_genes_n": non_c4_lt1000g,
        "encode_mapped_gt30m_n": int(len(m30)),
        "encode_mapped_gt30m_lt25_mend_n": int((m30["pct_mend"] < 0.25).sum()),
        "encode_mapped_gt30m_lt25_mend_pct": round(float((m30["pct_mend"] < 0.25).mean()) * 100.0, 6),
        "encode_mapped_gt30m_excl_c4_n": int(len(m30_noc4)),
        "encode_mapped_gt30m_excl_c4_lt25_mend_n": int((m30_noc4["pct_mend"] < 0.25).sum()),
        "encode_mapped_gt30m_excl_c4_lt25_mend_pct": round(float((m30_noc4["pct_mend"] < 0.25).mean()) * 100.0, 6),
        "low_mend_lt25_n": int(len(low_mend)),
        "low_mend_lt25_mapped_gt30m_pct": round(float((low_mend["Mapped"] > 30e6).mean()) * 100.0, 6),
        "encode_mapped_gt30m_lt50_mend_n": int((m30["pct_mend"] < 0.50).sum()),
        "encode_mapped_gt30m_lt50_mend_pct": round(float((m30["pct_mend"] < 0.50).mean()) * 100.0, 6),
        "encode_mapped_gt30m_le155m_mend_pct": round(float((m30["MEND"] <= 15.5e6).mean()) * 100.0, 6),
        "rmd_total_gt31m_n": int(len(t31)),
        "rmd_total_gt31m_le155m_mend_n": int((t31["MEND"] <= 15.5e6).sum()),
        "rmd_total_gt31m_le155m_mend_pct": round(float((t31["MEND"] <= 15.5e6).mean()) * 100.0, 6),
        "rmd_total_gt31m_lt10_mend_n": int((t31["pct_mend"] < 0.10).sum()),
        "rmd_total_gt31m_lt10_mend_pct": round(float((t31["pct_mend"] < 0.10).mean()) * 100.0, 6),
    }


def audit_gene_proxy_and_runtime(
    data_dir: Path | None = None,
    _df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Audit normal-QC gene-detection proxy, MEND vs expression runtime ratios, and age metadata."""
    warnings.filterwarnings("ignore")
    df = _df.copy() if _df is not None else _load_case18_df(data_dir)

    norm = df[(df["genes_with_at_least_1_count"] >= 1000) & (df["pct_dup"] <= 0.90)].copy()
    for c in ["MEND", "NonExonic_reads", "Dup_reads", "Unmap_reads", "MND", "Mapped", "Total_reads"]:
        norm["log_" + c] = np.log10(np.maximum(norm[c], 1.0))
    w_eval = [
        (
            stats.spearmanr(g["MEND"], g["genes_with_at_least_1_count"])[0],
            stats.spearmanr(g["NonExonic_reads"], g["genes_with_at_least_1_count"])[0],
            stats.spearmanr(g["MND"], g["genes_with_at_least_1_count"])[0],
        )
        for _, g in norm.groupby("cohort_code")
        if len(g) >= 10
    ]
    k_eval = len(w_eval)
    med_r_mend = float(np.median([x[0] for x in w_eval]))
    med_r_nonex = float(np.median([x[1] for x in w_eval]))
    med_r_mnd = float(np.median([x[2] for x in w_eval]))
    win_nonex_mend = int(sum(x[1] > x[0] for x in w_eval))
    p_win_nonex = float(stats.binomtest(win_nonex_mend, k_eval).pvalue)

    cols4 = ["log_MEND", "log_NonExonic_reads", "log_Dup_reads", "log_Unmap_reads"]
    X4 = (norm[cols4] - norm[cols4].mean()) / norm[cols4].std()
    d_norm = pd.get_dummies(norm["cohort_code"], drop_first=True, dtype=float)
    y_g = norm["genes_with_at_least_1_count"]
    base_r2 = float(sm.OLS(y_g, sm.add_constant(d_norm)).fit().rsquared)
    fit_g4 = sm.OLS(y_g, sm.add_constant(pd.concat([X4, d_norm], axis=1))).fit(cov_type="HC3")
    inc_r2 = {
        m: float(sm.OLS(y_g, sm.add_constant(pd.concat([norm[["log_" + m]], d_norm], axis=1))).fit().rsquared - base_r2)
        for m in ["Total_reads", "Mapped", "MND", "MEND", "NonExonic_reads"]
    }
    p_res = norm["pct_nonex"] - norm.groupby("cohort_code")["pct_nonex"].transform("mean")
    m_res = norm["log_MEND"] - norm.groupby("cohort_code")["log_MEND"].transform("mean")
    g_res = y_g - norm.groupby("cohort_code")["genes_with_at_least_1_count"].transform("mean")
    g_r2 = g_res - np.polyval(np.polyfit(m_res, g_res, 1), m_res)
    p_r2 = p_res - np.polyval(np.polyfit(m_res, p_res, 1), m_res)
    part_r_nonex, part_p_nonex = stats.pearsonr(p_r2, g_r2)

    dur_n_expr = int(df["duration_of_expression"].notna().sum())
    dur_n_mend = int(df["duration_of_mend"].notna().sum())
    sub_dur = df[(df["Total_reads"] >= 51e6) & (df["Total_reads"] <= 71e6) & df["duration_of_expression"].notna()]
    sub_dur_mend = df[(df["Total_reads"] >= 51e6) & (df["Total_reads"] <= 71e6) & df["duration_of_mend"].notna()]
    sub_dur_paired = df[
        (df["Total_reads"] >= 51e6)
        & (df["Total_reads"] <= 71e6)
        & df["duration_of_expression"].notna()
        & df["duration_of_mend"].notna()
    ]
    med_dur_expr = float(sub_dur["duration_of_expression"].median())
    med_dur_mend = float(sub_dur_mend["duration_of_mend"].median())
    med_dur_paired_expr = float(sub_dur_paired["duration_of_expression"].median())
    med_dur_paired_mend = float(sub_dur_paired["duration_of_mend"].median())
    med_dur_paired_ratio_51_71 = float(
        (sub_dur_paired["duration_of_mend"] / sub_dur_paired["duration_of_expression"]).median()
    )
    both_dur = df[df["duration_of_expression"].notna() & df["duration_of_mend"].notna()]
    med_dur_ratio = float((both_dur["duration_of_mend"] / both_dur["duration_of_expression"]).median())

    return {
        "n_norm_qc": int(len(norm)),
        "proxy_norm_qc_k_cohorts": k_eval,
        "proxy_norm_qc_med_rho_nonex": round(med_r_nonex, 6),
        "proxy_norm_qc_med_rho_mnd": round(med_r_mnd, 6),
        "proxy_norm_qc_med_rho_mend": round(med_r_mend, 6),
        "proxy_norm_qc_nonex_gt_mend_cohorts": win_nonex_mend,
        "proxy_norm_qc_nonex_gt_mend_p": float(f"{p_win_nonex:.6e}"),
        "proxy_norm_qc_ols_beta_nonex": round(float(fit_g4.params["log_NonExonic_reads"]), 4),
        "proxy_norm_qc_ols_p_nonex": float(f"{float(fit_g4.pvalues['log_NonExonic_reads']):.6e}"),
        "proxy_norm_qc_ols_beta_mend": round(float(fit_g4.params["log_MEND"]), 4),
        "proxy_norm_qc_ols_p_mend": round(float(fit_g4.pvalues["log_MEND"]), 6),
        "proxy_norm_qc_inc_r2_nonex": round(inc_r2["NonExonic_reads"], 6),
        "proxy_norm_qc_inc_r2_mend": round(inc_r2["MEND"], 6),
        "proxy_norm_qc_partial_r_nonex": round(float(part_r_nonex), 6),
        "proxy_norm_qc_partial_p_nonex": float(f"{float(part_p_nonex):.6e}"),
        "runtime_n_expr": dur_n_expr,
        "runtime_n_mend": dur_n_mend,
        "runtime_paired_n": int(len(both_dur)),
        "runtime_51_71m_n": int(len(sub_dur)),
        "runtime_51_71m_n_expr": int(len(sub_dur)),
        "runtime_51_71m_n_mend": int(len(sub_dur_mend)),
        "runtime_51_71m_med_expr_min": round(med_dur_expr, 4),
        "runtime_51_71m_med_mend_min": round(med_dur_mend, 4),
        "runtime_51_71m_paired_n": int(len(sub_dur_paired)),
        "runtime_51_71m_paired_med_expr_min": round(med_dur_paired_expr, 4),
        "runtime_51_71m_paired_med_mend_min": round(med_dur_paired_mend, 4),
        "runtime_51_71m_paired_ratio": round(med_dur_paired_ratio_51_71, 6),
        "runtime_paired_ratio": round(med_dur_ratio, 6),
        "age_staged_pedaya_n": int((df["pedaya"] == "Yes, age < 30 years").sum()),
        "age_staged_adult_n": int((df["pedaya"] == "No").sum()),
        "age_staged_unknown_n": int(df["pedaya"].isna().sum()),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    df = _load_case18_df(data_dir)
    c1 = audit_compositional_survey(_df=df)
    c2 = audit_depth_dup_and_encode(_df=df)
    c3 = audit_gene_proxy_and_runtime(_df=df)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c3):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "all_datasets_48cohorts": {
                "eligible_n": c1["n_datasets"],
                "evaluated_n": c1["n_datasets"],
                "note": "All 2,179 public bulk RNA-seq datasets across 48 cancer cohorts in survey_data.2020-12-24_13.49.16.txt.",
            },
            "encode_mapped_gt30m": {
                "eligible_n": c1["n_datasets"],
                "evaluated_n": c2["encode_mapped_gt30m_n"],
                "events": c2["encode_mapped_gt30m_lt25_mend_n"],
                "non_events": c2["encode_mapped_gt30m_n"] - c2["encode_mapped_gt30m_lt25_mend_n"],
                "note": "2,078 datasets meeting the ENCODE >30M mapped-read threshold; 339 (16.31%) have <25% MEND reads.",
            },
            "normal_qc_gene_proxy": {
                "eligible_n": c1["n_datasets"],
                "evaluated_n": c3["n_norm_qc"],
                "note": "2,081 normal-QC datasets (>=1,000 detected genes and <=90% duplicates) across 35 cohorts with n>=10.",
            },
            "runtime_paired_all_depth": {
                "eligible_n": c3["runtime_n_expr"],
                "evaluated_n": c3["runtime_paired_n"],
                "note": "297 paired MEND and full-expression runtime records (out of 382 expression timings); 191 paired in the 51-71M read band.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_bootstrap": 1000,
            "alpha": 0.05,
            "estimator": "Exact compositional accounting, 1,000-draw cohort-clustered bootstrap 95% CIs (default_rng(42)), Spearman rank correlations, cohort-clustered OLS, and HC3 cohort-FE OLS",
            "notes": "Sequential loss fractions use shrinking denominators ((1-unmap)*(1-dup)*(1-nonex)=mend to 2.22e-16).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_MEND_COUNT_VECTOR_DEDUP",
                "label": "Median MEND %: All 2,179 datasets vs count-vector deduplicated (n=2,170)",
                "assumption_changed": "Drop 9 exact numeric count-vector ties across (Total_reads, Mapped, MND, MEND)",
                "baseline_value": c1["dataset_weighted_mend_median_pct"],
                "perturbed_value": c1["count_vector_dedup_mend_median_pct"],
                "delta": round(c1["count_vector_dedup_mend_median_pct"] - c1["dataset_weighted_mend_median_pct"], 6),
                "baseline_metric_key": "dataset_weighted_mend_median_pct",
                "perturbed_metric_key": "count_vector_dedup_mend_median_pct",
                "p_value": None,
                "n_evaluated": c1["n_count_vector_dedup_sensitivity"],
                "direction_preserved": True,
                "note": "Deduplication leaves median MEND virtually unchanged (50.22% -> 50.21%).",
            },
            {
                "check_id": "S2_MEND_EXCL_COHORT4",
                "label": "Median MEND %: All 2,179 datasets vs excluding outlier Cohort 4 (n=2,052)",
                "assumption_changed": "Exclude Cohort 4 (n=127, containing 72 libraries with >98% duplicates)",
                "baseline_value": c1["dataset_weighted_mend_median_pct"],
                "perturbed_value": c1["excl_cohort4_mend_median_pct"],
                "delta": round(c1["excl_cohort4_mend_median_pct"] - c1["dataset_weighted_mend_median_pct"], 6),
                "baseline_metric_key": "dataset_weighted_mend_median_pct",
                "perturbed_metric_key": "excl_cohort4_mend_median_pct",
                "p_value": None,
                "n_evaluated": c1["n_excl_cohort4"],
                "direction_preserved": True,
                "note": "Excluding Cohort 4 shifts median MEND modestly from 50.22% to 52.06% (+1.83 pp).",
            },
            {
                "check_id": "S3_MEND_COHORT_EQUAL_WEIGHTING",
                "label": "Median MEND %: Dataset-weighted (n=2,179) vs equal cohort weighting (k=48)",
                "assumption_changed": "Weight each of the 48 cohorts equally instead of weighting each dataset equally",
                "baseline_value": c1["dataset_weighted_mend_median_pct"],
                "perturbed_value": c1["cohort_weighted_mend_median_pct"],
                "delta": round(c1["cohort_weighted_mend_median_pct"] - c1["dataset_weighted_mend_median_pct"], 6),
                "baseline_metric_key": "dataset_weighted_mend_median_pct",
                "perturbed_metric_key": "cohort_weighted_mend_median_pct",
                "p_value": None,
                "n_evaluated": c1["n_cohorts"],
                "direction_preserved": True,
                "note": "Equal cohort weighting yields median MEND 58.91% (IQR 40.95%-63.23%), still confirming ~41% non-MEND loss.",
            },
            {
                "check_id": "S4_DEPTH_DUP_POOLED_TO_WITHIN_COHORT",
                "label": "Depth vs duplicate Spearman rho: Pooled (N=2,179) vs median within-cohort (k=45)",
                "assumption_changed": "Compute Spearman correlation strictly within each cohort rather than pooling across cohorts",
                "baseline_value": c2["spearman_depth_dup_pooled"],
                "perturbed_value": c2["within_cohort_median_spearman_depth_dup"],
                "delta": round(c2["within_cohort_median_spearman_depth_dup"] - c2["spearman_depth_dup_pooled"], 6),
                "baseline_metric_key": "spearman_depth_dup_pooled",
                "perturbed_metric_key": "within_cohort_median_spearman_depth_dup",
                "p_value": None,
                "n_evaluated": c2["within_cohort_k_depth_dup"],
                "direction_preserved": True,
                "note": "Pooled Spearman 0.5161 attenuates to median within-cohort 0.2199, consistent with between-cohort confounding.",
            },
            {
                "check_id": "S5_ENCODE_LT25_EXCL_COHORT4",
                "label": "ENCODE >30M mapped with <25% MEND: All cohorts vs excluding Cohort 4",
                "assumption_changed": "Remove outlier Cohort 4 from the ENCODE Mapped > 30M qualifying subset",
                "baseline_value": c2["encode_mapped_gt30m_lt25_mend_pct"],
                "perturbed_value": c2["encode_mapped_gt30m_excl_c4_lt25_mend_pct"],
                "delta": round(c2["encode_mapped_gt30m_excl_c4_lt25_mend_pct"] - c2["encode_mapped_gt30m_lt25_mend_pct"], 6),
                "baseline_metric_key": "encode_mapped_gt30m_lt25_mend_pct",
                "perturbed_metric_key": "encode_mapped_gt30m_excl_c4_lt25_mend_pct",
                "p_value": None,
                "n_evaluated": c2["encode_mapped_gt30m_excl_c4_n"],
                "direction_preserved": True,
                "note": "Even excluding Cohort 4, 237/1,951 (12.15%) of ENCODE-qualifying libraries still have <25% MEND.",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the deterministic offline audit for case_18 and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    (CASE_DIR / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    (CASE_DIR / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json for {CASE_ID}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
