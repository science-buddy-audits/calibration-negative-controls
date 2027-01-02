#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 Wave 2 case_14.

Audits Wolfe, Sirota, & Clarke, Royal Society Open Science (2021) (`PMC8479338`;
Stage 2 Registered Report). Reads public OSF datasets from DATA_DIR (default:
../data/case_14) and writes flat deterministic metrics to `audit_metrics.json`
and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

CASE_ID = "case_14"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_14 data directory from explicit argument, env vars, or local fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            p = Path(env_val)
            if (p / "osf_u6exb").is_dir():
                return p
            if (p / CASE_ID / "osf_u6exb").is_dir():
                return p / CASE_ID
            return p
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _cronbach_alpha(X: np.ndarray, standardized: bool = False) -> float:
    k = X.shape[1]
    if standardized:
        rbar = (np.corrcoef(X, rowvar=False).sum() - k) / (k * (k - 1))
        return float((k * rbar) / (1.0 + (k - 1) * rbar))
    return float((k / (k - 1)) * (1.0 - X.var(axis=0, ddof=1).sum() / X.sum(axis=1).var(ddof=1)))


def _ols_est(df: pd.DataFrame, formula: str, target: str) -> dict[str, Any]:
    m = smf.ols(formula, data=df).fit()
    return {
        "b": round(float(m.params[target]), 6),
        "se": round(float(m.bse[target]), 6),
        "t": round(float(m.tvalues[target]), 4),
        "p": float(m.pvalues[target]),
        "n": int(m.nobs),
        "r2": round(float(m.rsquared), 6),
    }


def _flatten_ols(prefix: str, res: dict[str, Any]) -> dict[str, Any]:
    return {f"{prefix}_{k}": v for k, v in res.items()}


def _boot_med(
    data: pd.DataFrame,
    x: str,
    m: str,
    y: str,
    b_extra: list[str] | None = None,
    covs: list[str] | None = None,
    n_boot: int = 5000,
    seed: int = 42,
) -> dict[str, Any]:
    covs = covs or []
    b_extra = b_extra or []
    cols = list(dict.fromkeys([x, m, y] + b_extra + covs))
    sub = data[cols].dropna().reset_index(drop=True)
    Xa = sm.add_constant(sub[[x] + covs]).to_numpy(dtype=float)
    Xb = sm.add_constant(sub[[x, m] + b_extra + covs]).to_numpy(dtype=float)
    m_np = sub[m].to_numpy(dtype=float)
    y_np = sub[y].to_numpy(dtype=float)
    a = float(np.linalg.lstsq(Xa, m_np, rcond=None)[0][1])
    bb = np.linalg.lstsq(Xb, y_np, rcond=None)[0]
    cp, b = float(bb[1]), float(bb[2])
    ab = a * b
    rng = np.random.default_rng(seed)
    n = len(sub)
    abs_b = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        ai = np.linalg.lstsq(Xa[idx], m_np[idx], rcond=None)[0][1]
        bi = np.linalg.lstsq(Xb[idx], y_np[idx], rcond=None)[0][2]
        abs_b[i] = ai * bi
    lo, hi = np.percentile(abs_b, [2.5, 97.5])
    p_boot = float(max(2.0 * min((abs_b >= 0).mean(), (abs_b <= 0).mean()), 1.0 / (n_boot + 1)))
    return {
        "n": n,
        "a": round(a, 6),
        "b": round(b, 6),
        "c_prime": round(cp, 6),
        "ab": round(ab, 6),
        "ci_low": round(float(lo), 6),
        "ci_high": round(float(hi), 6),
        "p_boot": round(p_boot, 6),
        "sig_95": bool(lo > 0 or hi < 0),
    }


def _flatten_med(prefix: str, res: dict[str, Any]) -> dict[str, Any]:
    return {f"{prefix}_{k}": v for k, v in res.items()}


def _load_survey_data(data_dir: Path | None = None) -> dict[str, Any]:
    base = resolve_data_dir(data_dir) / "osf_u6exb" / "Analysis" / "Data"
    y_raw = pd.read_csv(base / "youngeradults.csv").rename(columns={"duration(in seconds)": "duration"})
    o_raw = pd.read_csv(base / "olderadults.csv")
    df_an = pd.read_csv(base / "data_analysis.csv")
    raw = pd.concat([y_raw, o_raw], ignore_index=True)

    mask = (
        (raw["progress"] == 100)
        & (raw["cognitiveimpairment"] == 5)
        & (raw["covid_diagnosis"] != 1)
        & (raw["attention_check"] == 4)
        & (((raw["objectiverisk_age"] >= 18) & (raw["objectiverisk_age"] <= 35)) | (raw["objectiverisk_age"] >= 65))
    )
    df = raw.loc[mask].copy().reset_index(drop=True)
    assert len(df) == len(df_an) == 469, f"Cohort mismatch: {len(df)} vs {len(df_an)}"
    expected_agegroup = np.where(df["objectiverisk_age"] >= 65, "older", "younger")
    assert (expected_agegroup == df_an["agegroup"].to_numpy()).all(), (
        "Row-alignment mismatch on agegroup between filtered raw data and data_analysis.csv"
    )
    for shared_col in ("covid_numbers", "policies_UK"):
        assert df[shared_col].notna().all() and df_an[shared_col].notna().all(), (
            f"Unexpected missing values in shared alignment column {shared_col}"
        )
        assert np.array_equal(
            df[shared_col].to_numpy(dtype=int), df_an[shared_col].to_numpy(dtype=int)
        ), f"Row-alignment mismatch on {shared_col} between filtered raw data and data_analysis.csv"
    for c in df_an.columns:
        if c != "Unnamed: 0":
            df["an_" + c] = df_an[c].values

    df["age_bin"] = (df["objectiverisk_age"] >= 65).astype(int)
    df["male"] = (df["objectiverisk_gender"] == 1).astype(int)
    df["high_ed"] = (df["educationlevel"] >= 4).astype(int)

    ans_key = {1: 500, 2: 10, 3: 0.1, 4: 3, 5: 2, 6: 2, 7: 2, 8: 10, 9: 100, 10: 20, 11: 5}
    num_cols: list[str] = []
    for k, v in ans_key.items():
        col = f"n{k}"
        df[col] = (pd.to_numeric(df[f"numeracy{k}"], errors="coerce") == v).astype(float)
        num_cols.append(col)

    X_num = df[num_cols].to_numpy(dtype=float)
    alpha_kr20 = _cronbach_alpha(X_num, standardized=False)
    alpha_std = _cronbach_alpha(X_num, standardized=True)
    num_z = (df[num_cols] - df[num_cols].mean()) / df[num_cols].std()
    u, s, _ = np.linalg.svd(num_z.to_numpy(dtype=float), full_matrices=False)
    pc1 = u[:, 0] * s[0]
    df["num_pc1"] = pc1 if np.corrcoef(pc1, df["an_numeracy_total"])[0, 1] >= 0 else -pc1

    rt_cols = [
        "risktaking_handsanitizer", "risktaking_touchface", "risktaking_handwashing",
        "risktaking_crowdedspaces", "risktaking_cleaning", "risktaking_facemaskshops",
        "risktaking_facemasktransport", "risktaking_meetingindoors", "risktaking_meterdistance",
        "risktaking_deliveries",
    ]
    rt_df = df[rt_cols].replace(6, np.nan).copy()
    for c in ["risktaking_touchface", "risktaking_meetingindoors"]:
        rt_df[c] = 6 - rt_df[c]
    df["rt_no_transport"] = rt_df.drop(columns=["risktaking_facemasktransport"]).mean(axis=1)

    dos_items = ["sex", "drinking", "seatbelt", "helmet", "sunscreen", "unsafearea"]
    df["dos_lik"] = df[["doslikelihood_" + i for i in dos_items]].mean(axis=1)
    df["dos_per"] = df[["dosperception_" + i for i in dos_items]].mean(axis=1)
    df["dos_ben"] = df[["dosbenefit_" + i for i in dos_items]].mean(axis=1)

    age = df["objectiverisk_age"]
    df["obj_age_pts"] = np.select([age > 80, age > 70, age > 60, age > 50], [6, 4, 2, 1], default=0)
    df["obj_nonage_pts"] = df["an_objectiverisk_totalscore"] - df["obj_age_pts"]
    df["obj_sex_pts"] = (df["objectiverisk_gender"] == 1).astype(int)
    df["obj_eth_pts"] = np.select(
        [df["objectiverisk_ethnicity"].isin([5, 7, 9]), df["objectiverisk_ethnicity"] == 8], [1, 2], default=0
    )
    df["obj_comorb_pts"] = df["obj_nonage_pts"] - df["obj_sex_pts"] - df["obj_eth_pts"]

    df_d = pd.get_dummies(
        df[
            [
                "age_bin", "objectiverisk_age", "an_numeracy3", "an_numeracy_total", "num_pc1",
                "an_objectiverisk_totalscore", "an_risktaking_mean", "male", "educationlevel",
                "householdincome", "employmentstatus", "obj_comorb_pts",
            ]
        ],
        columns=["educationlevel", "householdincome", "employmentstatus"],
        drop_first=True,
        dtype=float,
    )
    cov_sei = ["male"] + [
        c for c in df_d.columns if c.startswith("educationlevel_") or c.startswith("householdincome_")
    ]
    return {
        "raw": raw,
        "df": df,
        "df_d": df_d,
        "cov_sei": cov_sei,
        "num_cols": num_cols,
        "alpha_kr20": alpha_kr20,
        "alpha_std": alpha_std,
    }


def audit_cohort_and_direct_ols(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit cohort filtering (489 -> 469) and all deterministic OLS regressions (H1a-H1d, decompositions)."""
    t = _tables if _tables is not None else _load_survey_data(data_dir)
    raw, df = t["raw"], t["df"]

    vif_sei = float(
        1.0 / (1.0 - smf.ols("age_bin ~ an_numeracy3 + male + C(educationlevel) + C(householdincome)", data=df).fit().rsquared)
    )
    vif_emp = float(
        1.0
        / (
            1.0
            - smf.ols(
                "age_bin ~ an_numeracy3 + male + C(educationlevel) + C(householdincome) + C(employmentstatus)",
                data=df,
            )
            .fit()
            .rsquared
        )
    )

    out: dict[str, Any] = {
        "authors_already_disclosed_11item_nonmediation": True,
        "n_raw": int(len(raw)),
        "n_analytic": int(len(df)),
        "n_younger": int((df["age_bin"] == 0).sum()),
        "n_older": int((df["age_bin"] == 1).sum()),
        "retention_pct": round(100.0 * len(df) / len(raw), 2),
        "numeracy_kr20": round(t["alpha_kr20"], 4),
        "numeracy_std_alpha": round(t["alpha_std"], 4),
        "vif_age_sei": round(vif_sei, 2),
        "vif_age_employment": round(vif_emp, 2),
    }

    ols_specs = [
        ("h1a_age", "an_risktaking_mean ~ age_bin", "age_bin"),
        ("h1a_no_transport_mask", "rt_no_transport ~ age_bin", "age_bin"),
        ("h1a_sei_adjusted", "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome)", "age_bin"),
        ("h1a_sei_employment", "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome) + C(employmentstatus)", "age_bin"),
        ("h1b_objrisk_total", "an_risktaking_mean ~ an_objectiverisk_totalscore", "an_objectiverisk_totalscore"),
        ("h1b_embedded_age_pts", "an_risktaking_mean ~ obj_age_pts", "obj_age_pts"),
        ("h1b_nonage_pts", "an_risktaking_mean ~ obj_nonage_pts", "obj_nonage_pts"),
        ("h1b_comorb_age_male_adj", "an_risktaking_mean ~ age_bin + male + obj_comorb_pts", "obj_comorb_pts"),
        ("h1c_dospert_beta", "an_risktaking_mean ~ an_dospert_beta", "an_dospert_beta"),
        ("dospert_likelihood_biv", "an_risktaking_mean ~ dos_lik", "dos_lik"),
        ("dospert_perception_biv", "an_risktaking_mean ~ dos_per", "dos_per"),
        ("h1d_numeracy3", "an_risktaking_mean ~ an_numeracy3", "an_numeracy3"),
        ("h1d_numeracy3_sei", "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome)", "an_numeracy3"),
        ("h1d_numeracy3_full", "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome) + dos_per + dos_lik + an_rp_mean_norm", "an_numeracy3"),
        ("a_path_age_to_num3_sei", "an_numeracy3 ~ age_bin + male + C(educationlevel) + C(householdincome)", "age_bin"),
        ("age_by_education_interaction_num3", "an_numeracy3 ~ age_bin * high_ed", "age_bin:high_ed"),
    ]
    for prefix, formula, target in ols_specs:
        out.update(_flatten_ols(prefix, _ols_est(df, formula, target)))
    return out


def audit_numeracy_mediation(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit parallel mediation for H2a (obj risk), H2c (numeracy3, 11-item, PCA1, SEI, exact age), and 11 items."""
    t = _tables if _tables is not None else _load_survey_data(data_dir)
    df, df_d, cov_sei, num_cols = t["df"], t["df_d"], t["cov_sei"], t["num_cols"]
    h1a_b = _ols_est(df, "an_risktaking_mean ~ age_bin", "age_bin")["b"]

    med_h2a = _boot_med(df, "age_bin", "an_objectiverisk_totalscore", "an_risktaking_mean", b_extra=["an_numeracy3"])
    med_h2c_n3 = _boot_med(df, "age_bin", "an_numeracy3", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_h2c_nt = _boot_med(df, "age_bin", "an_numeracy_total", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_h2c_pc1 = _boot_med(df, "age_bin", "num_pc1", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_n3_sei = _boot_med(df_d, "age_bin", "an_numeracy3", "an_risktaking_mean", covs=cov_sei)
    med_nt_exact_unadj = _boot_med(df_d, "objectiverisk_age", "an_numeracy_total", "an_risktaking_mean")
    med_nt_exact_sei = _boot_med(df_d, "objectiverisk_age", "an_numeracy_total", "an_risktaking_mean", covs=cov_sei)

    items_ab, items_lo, items_hi, items_sig = [], [], [], []
    for k, col in enumerate(num_cols, 1):
        res_k = _boot_med(df, "age_bin", col, "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"], n_boot=2000, seed=42 + k)
        items_ab.append(res_k["ab"])
        items_lo.append(res_k["ci_low"])
        items_hi.append(res_k["ci_high"])
        items_sig.append(res_k["sig_95"])

    out: dict[str, Any] = {
        "numeracy_items_sig_of_11": int(sum(1 for s in items_sig if s)),
        "med_h2c_numeracy3_prop_mediated": round(med_h2c_n3["ab"] / h1a_b, 4),
        "num_items_ab": items_ab,
        "num_items_ci_low": items_lo,
        "num_items_ci_high": items_hi,
        "num_items_sig_95": items_sig,
    }
    for prefix, res in (
        ("med_h2a_objrisk", med_h2a),
        ("med_h2c_numeracy3", med_h2c_n3),
        ("med_h2c_numeracy_total_11item", med_h2c_nt),
        ("med_h2c_numeracy_pca1", med_h2c_pc1),
        ("med_h2c_numeracy3_sei", med_n3_sei),
        ("med_h2c_exact_age_numtotal_unadj", med_nt_exact_unadj),
        ("med_h2c_exact_age_numtotal_sei", med_nt_exact_sei),
    ):
        out.update(_flatten_med(prefix, res))
    return out


def audit_dospert_and_exploratory_mediation(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit standard DOSPERT health/safety subscales and exploratory COVID-19 risk-perception mediation."""
    t = _tables if _tables is not None else _load_survey_data(data_dir)
    df = t["df"]
    h1a_b = _ols_est(df, "an_risktaking_mean ~ age_bin", "age_bin")["b"]

    med_dos_lik = _boot_med(df, "age_bin", "dos_lik", "an_risktaking_mean")
    med_dos_per = _boot_med(df, "age_bin", "dos_per", "an_risktaking_mean")
    med_rp_self = _boot_med(df, "age_bin", "an_rp_individual_mean", "an_risktaking_mean")
    med_rp_oth = _boot_med(df, "age_bin", "an_rp_other_mean", "an_risktaking_mean")

    out: dict[str, Any] = {
        "med_dospert_likelihood_prop_mediated": round(med_dos_lik["ab"] / h1a_b, 4),
        "med_dospert_perception_prop_mediated": round(med_dos_per["ab"] / h1a_b, 4),
    }
    for prefix, res in (
        ("med_dospert_likelihood", med_dos_lik),
        ("med_dospert_perception", med_dos_per),
        ("med_expl_rp_self", med_rp_self),
        ("med_expl_rp_others", med_rp_oth),
    ):
        out.update(_flatten_med(prefix, res))
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_survey_data(data_dir)
    c_ols = audit_cohort_and_direct_ols(_tables=tables)
    c_num = audit_numeracy_mediation(_tables=tables)
    c_dos = audit_dospert_and_exploratory_mediation(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c_ols, c_num, c_dos):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "analytic_cohort": {
                "eligible_n": c_ols["n_raw"],
                "evaluated_n": c_ols["n_analytic"],
                "note": "UK online survey cohort filtered from 489 raw responses to 469 analytic participants (232 younger 18-35, 237 older >=65; 95.91% retention).",
            },
            "dospert_beta_subset": {
                "eligible_n": c_ols["n_analytic"],
                "evaluated_n": c_ols["h1c_dospert_beta_n"],
                "note": "Participants with non-missing within-person DOSPERT risk-benefit slope dospert_beta (441/469 = 94.0%).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_bootstrap": 5000,
            "alpha": 0.05,
            "estimator": "Exact OLS regressions and seeded 5,000-rep percentile bootstrap mediation (2,000-rep seeded per-item numeracy checks)",
            "notes": "Authors' R script used unseeded psych::mediate(n.iter=500); OLS point estimates a, b, c', and ab are exact and deterministic.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_H1A_UNADJ_VS_SEI_ADJ",
                "label": "H1a Age -> COVID-19 risk-taking B: unadjusted vs sex/education/income (SEI) adjusted",
                "assumption_changed": "Adjust age-group regression for numeracy3, sex, education level, and household income",
                "baseline_value": c_ols["h1a_age_b"],
                "perturbed_value": c_ols["h1a_sei_adjusted_b"],
                "delta": round(c_ols["h1a_sei_adjusted_b"] - c_ols["h1a_age_b"], 6),
                "baseline_metric_key": "h1a_age_b",
                "perturbed_metric_key": "h1a_sei_adjusted_b",
                "p_value": c_ols["h1a_sei_adjusted_p"],
                "p_value_metric_key": "h1a_sei_adjusted_p",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": True,
                "note": "Older adults still report significantly lower risk-taking after SEI adjustment (B=-0.146202, p=0.00141, VIF=1.12).",
            },
            {
                "check_id": "S2_H2C_NUM3_VS_11ITEM_TOTAL",
                "label": "H2c Numeracy mediation ab: single-item numeracy3 vs full 11-item total (disclosed by authors)",
                "assumption_changed": "Replace single-item numeracy3 with full 11-item numeracy_total score in parallel mediation",
                "baseline_value": c_num["med_h2c_numeracy3_ab"],
                "perturbed_value": c_num["med_h2c_numeracy_total_11item_ab"],
                "delta": round(c_num["med_h2c_numeracy_total_11item_ab"] - c_num["med_h2c_numeracy3_ab"], 6),
                "baseline_metric_key": "med_h2c_numeracy3_ab",
                "perturbed_metric_key": "med_h2c_numeracy_total_11item_ab",
                "p_value": c_num["med_h2c_numeracy_total_11item_p_boot"],
                "p_value_metric_key": "med_h2c_numeracy_total_11item_p_boot",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": True,
                "note": "11-item total mediation crosses zero (ab=-0.013571, 95% CI [-0.030114, +0.002631]); already disclosed by the authors.",
            },
            {
                "check_id": "S3_H2C_NUM3_VS_SEI_ADJUSTED",
                "label": "H2c Single-item numeracy3 mediation ab: unadjusted vs SEI-adjusted",
                "assumption_changed": "Adjust numeracy3 mediation for sex, education level, and household income",
                "baseline_value": c_num["med_h2c_numeracy3_ab"],
                "perturbed_value": c_num["med_h2c_numeracy3_sei_ab"],
                "delta": round(c_num["med_h2c_numeracy3_sei_ab"] - c_num["med_h2c_numeracy3_ab"], 6),
                "baseline_metric_key": "med_h2c_numeracy3_ab",
                "perturbed_metric_key": "med_h2c_numeracy3_sei_ab",
                "p_value": c_num["med_h2c_numeracy3_sei_p_boot"],
                "p_value_metric_key": "med_h2c_numeracy3_sei_p_boot",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": True,
                "note": "SEI adjustment attenuates numeracy3 mediation to non-significance (ab=-0.007852, p_boot=0.2572).",
            },
            {
                "check_id": "S4_H1B_AGE_PTS_VS_NONAGE_PTS",
                "label": "H1b Objective risk decomposition: embedded age points vs non-age points",
                "assumption_changed": "Separate embedded age points (>50/+1..>80/+6) from non-age sex/ethnicity/comorbidity points",
                "baseline_value": c_ols["h1b_embedded_age_pts_b"],
                "perturbed_value": c_ols["h1b_nonage_pts_b"],
                "delta": round(c_ols["h1b_nonage_pts_b"] - c_ols["h1b_embedded_age_pts_b"], 6),
                "baseline_metric_key": "h1b_embedded_age_pts_b",
                "perturbed_metric_key": "h1b_nonage_pts_b",
                "p_value": c_ols["h1b_nonage_pts_p"],
                "p_value_metric_key": "h1b_nonage_pts_p",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": False,
                "note": "Embedded age points associate strongly (B=-0.055357, p=0.000186) while non-age points are null (B=+0.014788, p=0.448).",
            },
            {
                "check_id": "S5_H1C_DOSPERT_BETA_VS_LIKELIHOOD",
                "label": "H1c DOSPERT risk attitude B: per-person slope dospert_beta vs standard likelihood subscale",
                "assumption_changed": "Use standard DOSPERT health/safety likelihood subscale mean instead of per-person slope dospert_beta",
                "baseline_value": c_ols["h1c_dospert_beta_b"],
                "perturbed_value": c_ols["dospert_likelihood_biv_b"],
                "delta": round(c_ols["dospert_likelihood_biv_b"] - c_ols["h1c_dospert_beta_b"], 6),
                "baseline_metric_key": "h1c_dospert_beta_b",
                "perturbed_metric_key": "dospert_likelihood_biv_b",
                "p_value": c_ols["dospert_likelihood_biv_p"],
                "p_value_metric_key": "dospert_likelihood_biv_p",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": False,
                "note": "While dospert_beta is null (p=0.8636), standard DOSPERT likelihood strongly predicts risk-taking (B=+0.198767, p=1.36e-20).",
            },
            {
                "check_id": "S6_H1D_NUM3_UNADJ_VS_FULL_ADJ",
                "label": "H1d Numeracy3 -> COVID-19 risk-taking B: bivariate vs full demographic & attitude adjustment",
                "assumption_changed": "Adjust H1d regression for age, sex, education, income, DOSPERT subscales, and COVID-19 risk perception",
                "baseline_value": c_ols["h1d_numeracy3_b"],
                "perturbed_value": c_ols["h1d_numeracy3_full_b"],
                "delta": round(c_ols["h1d_numeracy3_full_b"] - c_ols["h1d_numeracy3_b"], 6),
                "baseline_metric_key": "h1d_numeracy3_b",
                "perturbed_metric_key": "h1d_numeracy3_full_b",
                "p_value": c_ols["h1d_numeracy3_full_p"],
                "p_value_metric_key": "h1d_numeracy3_full_p",
                "n_evaluated": c_ols["n_analytic"],
                "direction_preserved": True,
                "note": "Unexpected positive numeracy3 -> risk-taking association survives full adjustment (B=+0.124933, p=0.002581).",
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
