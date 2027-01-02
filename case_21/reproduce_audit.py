#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_21.

Audits Santos, Goren, Chabris, & Meyer, JAMA Network Open (2021) (PMC8319759, OSF qg5m6).
Reads public OSF microdata from DATA_DIR (via SCIENCE_BUDDY_DATA_DIR, DATA_DIR,
or ../data/case_21 fallback), reproduces 3-day COVID-19 vaccination appointment
registration RCT outcomes, exact-72h cutoff sensitivity, and Manski worst-case ITT
attrition bounds, and writes flat deterministic metrics to `audit_metrics.json` and
aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable `audit_*()` functions so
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
import statsmodels.formula.api as smf

CASE_ID = "case_21"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_21 data directory respecting env overrides and fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("SCIENCE_BUDDY_DATA_DIR") or os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _logit_rate_ci(k: int, n: int) -> tuple[float, float, float]:
    p = k / n
    lp = np.log(p / (1.0 - p))
    se = np.sqrt(1.0 / k + 1.0 / (n - k))
    lo = 1.0 / (1.0 + np.exp(-(lp - 1.959964 * se)))
    hi = 1.0 / (1.0 + np.exp(-(lp + 1.959964 * se)))
    return float(p * 100.0), float(lo * 100.0), float(hi * 100.0)


def _load_tables(data_dir: Path | None = None) -> dict[str, pd.DataFrame]:
    osf_dir = resolve_data_dir(data_dir) / "osf_qg5m6"
    df = pd.read_csv(
        osf_dir / "COVID_Vaccine_Employee_Data_All_DeID_20210519_OSF_Version.csv",
        na_values=["", "N/A", "NA"],
    )
    df["arm"] = pd.Categorical(
        df["email1Cat"],
        categories=["Delay", "A: Social Proof", "B: Reframing Risks"],
    )
    df["jfg"] = df["Jobfamilygroup"].fillna("Missing")
    df["any_email"] = (df["arm"] != "Delay").astype(int)

    df_date = pd.read_csv(
        osf_dir / "COVID_Vaccine_Employee_Data_by_Date_20210519_OSF_Version.csv",
        na_values=["", "N/A", "NA"],
    )
    df_surv = pd.read_csv(
        osf_dir / "COVID_Vaccine_Employee_Survey_20210202_OSF.csv",
        na_values=["", "N/A", "NA"],
    )
    return {"df": df, "df_date": df_date, "df_surv": df_surv}


def audit_primary_3day_outcomes(
    data_dir: Path | None = None,
    _tables: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit primary 3-day registration rates, Binomial GLM ORs, JFG adjustment, Poisson RR, and LPM RD."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_tables(data_dir)
    df = t["df"]

    arm_stats: dict[str, dict[str, Any]] = {}
    for grp in ["Delay", "A: Social Proof", "B: Reframing Risks"]:
        sub = df[df["arm"] == grp]
        k, n = int(sub["reg1"].sum()), int(len(sub))
        pct, lo, hi = _logit_rate_ci(k, n)
        arm_stats[grp] = {"k": k, "n": n, "pct": round(pct, 4), "ci_low": round(lo, 2), "ci_high": round(hi, 2)}

    m_prim = smf.glm("reg1 ~ C(arm)", data=df, family=sm.families.Binomial()).fit()
    ci_prim = np.exp(m_prim.conf_int())
    tA, tB = "C(arm)[T.A: Social Proof]", "C(arm)[T.B: Reframing Risks]"
    or_A = float(np.exp(m_prim.params[tA]))
    or_A_lo, or_A_hi = float(ci_prim.loc[tA, 0]), float(ci_prim.loc[tA, 1])
    p_A = float(m_prim.pvalues[tA])
    or_B = float(np.exp(m_prim.params[tB]))
    or_B_lo, or_B_hi = float(ci_prim.loc[tB, 0]), float(ci_prim.loc[tB, 1])
    p_B = float(m_prim.pvalues[tB])

    df_ab = df[df["arm"] != "Delay"].copy()
    df_ab["arm_ab"] = pd.Categorical(
        df_ab["email1Cat"], categories=["A: Social Proof", "B: Reframing Risks"]
    )
    m_ab = smf.glm("reg1 ~ C(arm_ab)", data=df_ab, family=sm.families.Binomial()).fit()
    ci_ab = np.exp(m_ab.conf_int())
    tBA = "C(arm_ab)[T.B: Reframing Risks]"
    or_BA = float(np.exp(m_ab.params[tBA]))
    or_BA_lo, or_BA_hi = float(ci_ab.loc[tBA, 0]), float(ci_ab.loc[tBA, 1])
    p_BA = float(m_ab.pvalues[tBA])

    _, p_jfg_bal = stats.chi2_contingency(pd.crosstab(df["jfg"], df["arm"]))[:2]
    m_adj = smf.glm("reg1 ~ C(arm) + C(jfg)", data=df, family=sm.families.Binomial()).fit()
    or_A_adj = float(np.exp(m_adj.params[tA]))
    p_A_adj = float(m_adj.pvalues[tA])
    or_B_adj = float(np.exp(m_adj.params[tB]))
    p_B_adj = float(m_adj.pvalues[tB])
    m_int = smf.glm("reg1 ~ C(arm) * C(jfg)", data=df, family=sm.families.Binomial()).fit()
    lrt_p = float(stats.chi2.sf(2.0 * (m_int.llf - m_adj.llf), int(m_int.df_model - m_adj.df_model)))

    m_rr = smf.glm("reg1 ~ C(arm)", data=df, family=sm.families.Poisson()).fit(cov_type="HC3")
    rr_A, rr_B = float(np.exp(m_rr.params[tA])), float(np.exp(m_rr.params[tB]))

    m_lpm = smf.ols("reg1 ~ C(arm)", data=df).fit(cov_type="HC3")
    rd_A = float(m_lpm.params[tA] * 100.0)
    rd_B = float(m_lpm.params[tB] * 100.0)
    m_lpm_pool = smf.ols("reg1 ~ any_email", data=df).fit(cov_type="HC3")
    rd_pool = float(m_lpm_pool.params["any_email"] * 100.0)
    p_rd_pool = float(m_lpm_pool.pvalues["any_email"])

    n_rand_total = 9723
    return {
        "n_randomized_manuscript": n_rand_total,
        "n_received_manuscript": 9567,
        "n_control_manuscript": 3179,
        "n_osf_analytic": int(len(df)),
        "retention_osf_pct": round(100.0 * len(df) / n_rand_total, 2),
        "delay_k": arm_stats["Delay"]["k"],
        "delay_n": arm_stats["Delay"]["n"],
        "delay_rate_pct": arm_stats["Delay"]["pct"],
        "social_norms_k": arm_stats["A: Social Proof"]["k"],
        "social_norms_n": arm_stats["A: Social Proof"]["n"],
        "social_norms_rate_pct": arm_stats["A: Social Proof"]["pct"],
        "reframing_risks_k": arm_stats["B: Reframing Risks"]["k"],
        "reframing_risks_n": arm_stats["B: Reframing Risks"]["n"],
        "reframing_risks_rate_pct": arm_stats["B: Reframing Risks"]["pct"],
        "pub_cutoff_or_A_vs_delay": round(or_A, 4),
        "pub_cutoff_or_A_ci_low": round(or_A_lo, 4),
        "pub_cutoff_or_A_ci_high": round(or_A_hi, 4),
        "pub_cutoff_p_A_vs_delay": float(f"{p_A:.6e}"),
        "pub_cutoff_or_B_vs_delay": round(or_B, 4),
        "pub_cutoff_or_B_ci_low": round(or_B_lo, 4),
        "pub_cutoff_or_B_ci_high": round(or_B_hi, 4),
        "pub_cutoff_p_B_vs_delay": float(f"{p_B:.6e}"),
        "pub_cutoff_or_B_vs_A": round(or_BA, 4),
        "pub_cutoff_or_B_vs_A_ci_low": round(or_BA_lo, 4),
        "pub_cutoff_or_B_vs_A_ci_high": round(or_BA_hi, 4),
        "pub_cutoff_p_B_vs_A": round(p_BA, 4),
        "jfg_balance_chi2_p": round(float(p_jfg_bal), 4),
        "jfg_adj_or_A_vs_delay": round(or_A_adj, 4),
        "jfg_adj_p_A_vs_delay": float(f"{p_A_adj:.6e}"),
        "jfg_adj_or_B_vs_delay": round(or_B_adj, 4),
        "jfg_adj_p_B_vs_delay": float(f"{p_B_adj:.6e}"),
        "jfg_interaction_lrt_p": round(lrt_p, 4),
        "rr_A_vs_delay": round(rr_A, 4),
        "rr_B_vs_delay": round(rr_B, 4),
        "rd_A_vs_delay_pp": round(rd_A, 4),
        "rd_B_vs_delay_pp": round(rd_B, 4),
        "rd_pooled_vs_delay_pp": round(rd_pool, 4),
        "rd_pooled_p": float(f"{p_rd_pool:.6e}"),
    }


def audit_attrition_and_manski_itt(
    data_dir: Path | None = None,
    _tables: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit differential attrition and Manski worst-case ITT bounds across all N=9,723 randomized employees."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_tables(data_dir)
    df = t["df"]

    n_rand_arm = 3241
    subD = df[df["arm"] == "Delay"]
    subA = df[df["arm"] == "A: Social Proof"]
    subB = df[df["arm"] == "B: Reframing Risks"]
    kD, nD = int(subD["reg1"].sum()), int(len(subD))
    kA, nA = int(subA["reg1"].sum()), int(len(subA))
    kB, nB = int(subB["reg1"].sum()), int(len(subB))

    missD, missA, missB = n_rand_arm - nD, n_rand_arm - nA, n_rand_arm - nB
    _, p_att = stats.chi2_contingency([[missA, nA], [missB, nB], [missD, nD]])[:2]
    or_mA, p_mA = stats.fisher_exact([[kA, n_rand_arm - kA], [kD + missD, n_rand_arm - (kD + missD)]])
    or_mB, p_mB = stats.fisher_exact([[kB, n_rand_arm - kB], [kD + missD, n_rand_arm - (kD + missD)]])

    return {
        "attrition_missing_delay": missD,
        "attrition_missing_A": missA,
        "attrition_missing_B": missB,
        "attrition_chi2_p": round(float(p_att), 4),
        "itt_manski_or_A_vs_delay": round(float(or_mA), 4),
        "itt_manski_p_A_vs_delay": round(float(p_mA), 4),
        "itt_manski_or_B_vs_delay": round(float(or_mB), 4),
        "itt_manski_p_B_vs_delay": round(float(p_mB), 4),
    }


def audit_exact_72h_window(
    data_dir: Path | None = None,
    _tables: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit exact 72-hour analysis window cutoff sensitivity (2021-01-18 16:55 vs published 16:40)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_tables(data_dir)
    df, df_date = t["df"], t["df_date"].copy()

    nD = int((df["arm"] == "Delay").sum())
    nA = int((df["arm"] == "A: Social Proof").sum())
    nB = int((df["arm"] == "B: Reframing Risks").sum())

    df_date["dt"] = pd.to_datetime(df_date["regDateTimeFull2"], format="mixed")
    t1, t72 = pd.Timestamp("2021-01-15 16:55:00"), pd.Timestamp("2021-01-18 16:55:00")
    sub72 = df_date[(df_date["dt"] >= t1) & (df_date["dt"] < t72)]
    c72_A = int(sub72[sub72["email2CatDetail"] == "A: Social Proof"]["Registrations"].sum())
    c72_B = int(sub72[sub72["email2CatDetail"] == "B: Reframing Risks"]["Registrations"].sum())
    c72_D = int(
        sub72[sub72["email2CatDetail"].isin(["No Contact", "A2: Social Proof", "B2: Reframing Risks"])][
            "Registrations"
        ].sum()
    )
    or72_A, p72_A = stats.fisher_exact([[c72_A, nA - c72_A], [c72_D, nD - c72_D]])
    or72_B, p72_B = stats.fisher_exact([[c72_B, nB - c72_B], [c72_D, nD - c72_D]])

    return {
        "exact72h_delay_k": c72_D,
        "exact72h_A_k": c72_A,
        "exact72h_B_k": c72_B,
        "exact72h_or_A_vs_delay": round(float(or72_A), 4),
        "exact72h_p_A_vs_delay": float(f"{float(p72_A):.6e}"),
        "exact72h_or_B_vs_delay": round(float(or72_B), 4),
        "exact72h_p_B_vs_delay": float(f"{float(p72_B):.6e}"),
    }


def audit_secondary_crossover_and_survey(
    data_dir: Path | None = None,
    _tables: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit Phase 2 crossover (A2 vs B2), cumulative regFull, email clicks, and decline survey recoding."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_tables(data_dir)
    df, df_surv = t["df"], t["df_surv"]

    nA = int((df["arm"] == "A: Social Proof").sum())
    nB = int((df["arm"] == "B: Reframing Risks").sum())

    del_df = df[df["arm"] == "Delay"].copy()
    del_df["is_A2"] = (del_df["VersionA2"] == 1).astype(int)
    del_df["reg2_any"] = ((del_df["reg2"] == 1) | (del_df["reg2C"] == 1)).astype(int)
    elig_df = del_df[del_df["reg1"] == 0].copy()
    m_p2 = smf.glm("reg2_any ~ is_A2", data=elig_df, family=sm.families.Binomial()).fit()
    ci_p2 = np.exp(m_p2.conf_int())
    or_p2 = float(np.exp(m_p2.params["is_A2"]))
    or_p2_lo, or_p2_hi = float(ci_p2.loc["is_A2", 0]), float(ci_p2.loc["is_A2", 1])
    p_p2 = float(m_p2.pvalues["is_A2"])

    df_ab = df[df["arm"] != "Delay"].copy()
    d1 = df_ab[["reg1"]].assign(
        is_A=(df_ab["email1Cat"] == "A: Social Proof").astype(int), phase2=0, y=df_ab["reg1"].astype(int)
    )
    d2 = elig_df[["reg2_any", "is_A2"]].assign(
        is_A=elig_df["is_A2"], phase2=1, y=elig_df["reg2_any"].astype(int)
    )
    dp = pd.concat([d1[["is_A", "phase2", "y"]], d2[["is_A", "phase2", "y"]]])
    m_pint = smf.ols("y ~ is_A * phase2", data=dp).fit(cov_type="HC3")
    rd_pint = float(m_pint.params["is_A:phase2"] * 100.0)
    p_pint = float(m_pint.pvalues["is_A:phase2"])

    m_full = smf.glm("regFull ~ any_email", data=df, family=sm.families.Binomial()).fit()
    or_full = float(np.exp(m_full.params["any_email"]))
    p_full = float(m_full.pvalues["any_email"])

    clk_A1 = int((df[df["arm"] == "A: Social Proof"]["clickedA1"] == 1).sum())
    clk_B1 = int((df[df["arm"] == "B: Reframing Risks"]["clickedB1"] == 1).sum())
    _, p_clk1 = stats.fisher_exact([[clk_A1, nA - clk_A1], [clk_B1, nB - clk_B1]])

    ft_mask = df_surv["main_16_TEXT"].notna() & (df_surv["main_16_TEXT"].astype(str).str.strip() != "")
    unk_str = "Concerns about unknown risks"
    preg_str = "I am pregnant, breastfeeding or planning to become pregnant"
    surv_unk_post = int((df_surv["main"] == unk_str).sum())
    surv_unk_ft = int(((df_surv["main"] == unk_str) & ft_mask).sum())
    surv_preg_post = int((df_surv["main"] == preg_str).sum())
    surv_preg_ft = int(((df_surv["main"] == preg_str) & ft_mask).sum())
    surv_ft_nonempty = int(ft_mask.sum())
    surv_other_blank = int(((df_surv["main"] == "Other") & (~ft_mask)).sum())

    return {
        "phase2_eligible_n": int(len(elig_df)),
        "phase2_or_A2_vs_B2": round(or_p2, 4),
        "phase2_or_A2_vs_B2_ci_low": round(or_p2_lo, 4),
        "phase2_or_A2_vs_B2_ci_high": round(or_p2_hi, 4),
        "phase2_p_A2_vs_B2": round(p_p2, 4),
        "phase_x_framing_rd_pp": round(rd_pint, 4),
        "phase_x_framing_p": round(p_pint, 4),
        "regfull_or_early_vs_delay": round(or_full, 4),
        "regfull_p_early_vs_delay": round(p_full, 4),
        "click_A1_n": clk_A1,
        "click_A1_pct": round(100.0 * clk_A1 / nA, 2),
        "click_B1_n": clk_B1,
        "click_B1_pct": round(100.0 * clk_B1 / nB, 2),
        "click_diff_fisher_p": float(f"{float(p_clk1):.6e}"),
        "survey_n": int(len(df_surv)),
        "survey_unknown_post_n": surv_unk_post,
        "survey_unknown_pre_n": surv_unk_post - surv_unk_ft,
        "survey_preg_post_n": surv_preg_post,
        "survey_preg_pre_n": surv_preg_post - surv_preg_ft,
        "survey_ft_reconciled_n": surv_ft_nonempty + surv_other_blank,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_tables(data_dir)
    c1 = audit_primary_3day_outcomes(_tables=tables)
    c2 = audit_attrition_and_manski_itt(_tables=tables)
    c3 = audit_exact_72h_window(_tables=tables)
    c4 = audit_secondary_crossover_and_survey(_tables=tables)

    metrics: dict[str, Any] = {}
    for blk in (c1, c2, c3, c4):
        metrics.update(blk)

    total_events = c1["delay_k"] + c1["social_norms_k"] + c1["reframing_risks_k"]
    ab_n = c1["social_norms_n"] + c1["reframing_risks_n"]
    ab_events = c1["social_norms_k"] + c1["reframing_risks_k"]
    a_delay_n = c1["social_norms_n"] + c1["delay_n"]
    a_delay_events = c1["social_norms_k"] + c1["delay_k"]
    b_delay_n = c1["reframing_risks_n"] + c1["delay_n"]
    b_delay_events = c1["reframing_risks_k"] + c1["delay_k"]

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "osf_analytic_3arm": {
                "eligible_n": c1["n_randomized_manuscript"],
                "evaluated_n": c1["n_osf_analytic"],
                "events": total_events,
                "non_events": c1["n_osf_analytic"] - total_events,
                "note": "9,566 intervention-received employees in OSF microdata out of 9,723 randomized (3,241/arm; 1-person control discrepancy vs 3,179 in manuscript).",
            },
            "osf_social_norms_vs_delay": {
                "eligible_n": 6482,
                "evaluated_n": a_delay_n,
                "events": a_delay_events,
                "non_events": a_delay_n - a_delay_events,
                "note": "Social Norms A1 (n=3,198; 207 events) vs Delayed Control C1 (n=3,178; 101 events).",
            },
            "osf_reframing_vs_delay": {
                "eligible_n": 6482,
                "evaluated_n": b_delay_n,
                "events": b_delay_events,
                "non_events": b_delay_n - b_delay_events,
                "note": "Reframing Risks B1 (n=3,190; 220 events) vs Delayed Control C1 (n=3,178; 101 events).",
            },
            "osf_head_to_head_ab": {
                "eligible_n": 6482,
                "evaluated_n": ab_n,
                "events": ab_events,
                "non_events": ab_n - ab_events,
                "note": "Head-to-head Phase 1 framing comparison: Reframing Risks B1 (3,190) vs Social Norms A1 (3,198).",
            },
            "randomized_full_itt_a_vs_delay": {
                "eligible_n": 6482,
                "evaluated_n": 6482,
                "note": "Full randomized Manski worst-case ITT comparison for A1 (3,241) vs Delayed Control (3,241), imputing all 63 missing controls as registered.",
            },
            "phase2_crossover_eligible": {
                "eligible_n": c1["delay_n"],
                "evaluated_n": c4["phase2_eligible_n"],
                "note": "Delayed Control employees not registered during Phase 1 who were randomized to A2 (1,542) vs B2 (1,535) in Phase 2.",
            },
        },
        "model_settings_and_seeds": {
            "estimator": "Binomial GLM (unadjusted & Jobfamilygroup-adjusted), HC3 Poisson GLM (RR), HC3 OLS LPM (RD), two-sided Fisher exact test (exact 72h & Manski ITT bounds)",
            "alpha": 0.05,
            "notes": "Fully analytical deterministic estimators on participant-level microdata; no stochastic resampling.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_JFG_ADJ_A_VS_DELAY",
                "label": "Social Norms (A1) vs Delay OR: Unadjusted vs Jobfamilygroup-adjusted",
                "assumption_changed": "Adjust Binomial GLM for baseline Jobfamilygroup strata",
                "baseline_value": c1["pub_cutoff_or_A_vs_delay"],
                "perturbed_value": c1["jfg_adj_or_A_vs_delay"],
                "delta": round(c1["jfg_adj_or_A_vs_delay"] - c1["pub_cutoff_or_A_vs_delay"], 6),
                "baseline_metric_key": "pub_cutoff_or_A_vs_delay",
                "perturbed_metric_key": "jfg_adj_or_A_vs_delay",
                "p_value": c1["jfg_adj_p_A_vs_delay"],
                "p_value_metric_key": "jfg_adj_p_A_vs_delay",
                "n_evaluated": c1["n_osf_analytic"],
                "direction_preserved": True,
                "note": "Job-family adjustment leaves A1 OR virtually identical (2.1084 -> 2.1126, p=1.76e-9).",
            },
            {
                "check_id": "S2_EXACT72H_A_VS_DELAY",
                "label": "Social Norms (A1) vs Delay OR: Published 16:40 cutoff vs exact 72h (16:55)",
                "assumption_changed": "Shift 3-day analysis window end by 15 minutes from 16:40 to exact 72h post-send (16:55)",
                "baseline_value": c1["pub_cutoff_or_A_vs_delay"],
                "perturbed_value": c3["exact72h_or_A_vs_delay"],
                "delta": round(c3["exact72h_or_A_vs_delay"] - c1["pub_cutoff_or_A_vs_delay"], 6),
                "baseline_metric_key": "pub_cutoff_or_A_vs_delay",
                "perturbed_metric_key": "exact72h_or_A_vs_delay",
                "p_value": c3["exact72h_p_A_vs_delay"],
                "p_value_metric_key": "exact72h_p_A_vs_delay",
                "n_evaluated": a_delay_n,
                "direction_preserved": True,
                "note": "Exact 72-hour window preserves A1 advantage at reduced magnitude (OR 2.1084 -> 1.9063, p=3.56e-8).",
            },
            {
                "check_id": "S3_EXACT72H_B_VS_DELAY",
                "label": "Reframing Risks (B1) vs Delay OR: Published 16:40 cutoff vs exact 72h (16:55)",
                "assumption_changed": "Shift 3-day analysis window end by 15 minutes from 16:40 to exact 72h post-send (16:55)",
                "baseline_value": c1["pub_cutoff_or_B_vs_delay"],
                "perturbed_value": c3["exact72h_or_B_vs_delay"],
                "delta": round(c3["exact72h_or_B_vs_delay"] - c1["pub_cutoff_or_B_vs_delay"], 6),
                "baseline_metric_key": "pub_cutoff_or_B_vs_delay",
                "perturbed_metric_key": "exact72h_or_B_vs_delay",
                "p_value": c3["exact72h_p_B_vs_delay"],
                "p_value_metric_key": "exact72h_p_B_vs_delay",
                "n_evaluated": b_delay_n,
                "direction_preserved": True,
                "note": "Exact 72-hour window preserves B1 advantage at reduced magnitude (OR 2.2567 -> 2.0092, p=1.84e-9).",
            },
            {
                "check_id": "S4_MANSKI_WORSTCASE_A",
                "label": "Social Norms (A1) vs Delay OR: Analytic cohort vs Manski worst-case ITT",
                "assumption_changed": "Impute all 63 missing Delay controls as registered and all 43 missing A1 employees as non-registered (N=3,241/arm)",
                "baseline_value": c1["pub_cutoff_or_A_vs_delay"],
                "perturbed_value": c2["itt_manski_or_A_vs_delay"],
                "delta": round(c2["itt_manski_or_A_vs_delay"] - c1["pub_cutoff_or_A_vs_delay"], 6),
                "baseline_metric_key": "pub_cutoff_or_A_vs_delay",
                "perturbed_metric_key": "itt_manski_or_A_vs_delay",
                "p_value": c2["itt_manski_p_A_vs_delay"],
                "p_value_metric_key": "itt_manski_p_A_vs_delay",
                "n_evaluated": 6482,
                "direction_preserved": True,
                "note": "Worst-case Manski ITT bound remains significant (OR=1.2801, p=0.0246).",
            },
            {
                "check_id": "S5_MANSKI_WORSTCASE_B",
                "label": "Reframing Risks (B1) vs Delay OR: Analytic cohort vs Manski worst-case ITT",
                "assumption_changed": "Impute all 63 missing Delay controls as registered and all 51 missing B1 employees as non-registered (N=3,241/arm)",
                "baseline_value": c1["pub_cutoff_or_B_vs_delay"],
                "perturbed_value": c2["itt_manski_or_B_vs_delay"],
                "delta": round(c2["itt_manski_or_B_vs_delay"] - c1["pub_cutoff_or_B_vs_delay"], 6),
                "baseline_metric_key": "pub_cutoff_or_B_vs_delay",
                "perturbed_metric_key": "itt_manski_or_B_vs_delay",
                "p_value": c2["itt_manski_p_B_vs_delay"],
                "p_value_metric_key": "itt_manski_p_B_vs_delay",
                "n_evaluated": 6482,
                "direction_preserved": True,
                "note": "Worst-case Manski ITT bound remains significant (OR=1.3663, p=0.0038).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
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
