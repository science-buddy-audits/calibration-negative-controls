#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_14.

Audits Wolfe, Sirota, & Clarke, Royal Society Open Science (2021) (PMC8479338;
Stage 2 Registered Report). Reads public OSF datasets from DATA_DIR (via
SCIENCE_BUDDY_DATA_DIR, DATA_DIR, or local fallback) and writes deterministic
metrics to `audit_metrics.json`.

Key calibration guardrails enforced:
  1. Exact deterministic OLS reproduction of H1a-H1d and cohort exclusions (N=469 of 489).
  2. Parallel mediation reproduction for single-item numeracy3 and full 11-item numeracy_total
     (seeded 5,000-rep bootstrap vs author unseeded psych::mediate n.iter=500).
  3. Explicit documentation that the authors ALREADY disclosed the 11-item numeracy
     non-mediation in the manuscript (calibration materiality review, not undisclosed error).
  4. Operationalization sensitivity for DOSPERT subscales vs dospert_beta and objective-risk
     decomposition (embedded age points vs non-age / comorbidity points).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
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
        "B": round(float(m.params[target]), 6),
        "SE": round(float(m.bse[target]), 6),
        "t": round(float(m.tvalues[target]), 4),
        "p": float(m.pvalues[target]),
        "n": int(m.nobs),
        "r2": round(float(m.rsquared), 6),
    }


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


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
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

    # Headline OLS models (deterministic)
    h1a = _ols_est(df, "an_risktaking_mean ~ age_bin", "age_bin")
    h1a_notrans = _ols_est(df, "rt_no_transport ~ age_bin", "age_bin")
    h1a_sei = _ols_est(
        df, "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome)", "age_bin"
    )
    h1a_emp = _ols_est(
        df,
        "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome) + C(employmentstatus)",
        "age_bin",
    )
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

    h1b = _ols_est(df, "an_risktaking_mean ~ an_objectiverisk_totalscore", "an_objectiverisk_totalscore")
    h1b_agepts = _ols_est(df, "an_risktaking_mean ~ obj_age_pts", "obj_age_pts")
    h1b_nonage = _ols_est(df, "an_risktaking_mean ~ obj_nonage_pts", "obj_nonage_pts")
    h1b_comorb_adj = _ols_est(df, "an_risktaking_mean ~ age_bin + male + obj_comorb_pts", "obj_comorb_pts")

    h1c = _ols_est(df, "an_risktaking_mean ~ an_dospert_beta", "an_dospert_beta")
    dos_lik_biv = _ols_est(df, "an_risktaking_mean ~ dos_lik", "dos_lik")
    dos_per_biv = _ols_est(df, "an_risktaking_mean ~ dos_per", "dos_per")

    h1d_n3 = _ols_est(df, "an_risktaking_mean ~ an_numeracy3", "an_numeracy3")
    h1d_n3_sei = _ols_est(
        df, "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome)", "an_numeracy3"
    )
    h1d_n3_full = _ols_est(
        df,
        "an_risktaking_mean ~ age_bin + an_numeracy3 + male + C(educationlevel) + C(householdincome) + dos_per + dos_lik + an_rp_mean_norm",
        "an_numeracy3",
    )

    # Mediation models (deterministic OLS ab point estimates + seeded 5,000-rep bootstrap)
    med_h2a = _boot_med(df, "age_bin", "an_objectiverisk_totalscore", "an_risktaking_mean", b_extra=["an_numeracy3"])
    med_h2c_n3 = _boot_med(df, "age_bin", "an_numeracy3", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_h2c_nt = _boot_med(df, "age_bin", "an_numeracy_total", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_h2c_pc1 = _boot_med(df, "age_bin", "num_pc1", "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"])
    med_n3_sei = _boot_med(df_d, "age_bin", "an_numeracy3", "an_risktaking_mean", covs=cov_sei)
    med_nt_exact_unadj = _boot_med(df_d, "objectiverisk_age", "an_numeracy_total", "an_risktaking_mean")
    med_nt_exact_sei = _boot_med(df_d, "objectiverisk_age", "an_numeracy_total", "an_risktaking_mean", covs=cov_sei)

    item_med_rows = []
    for k, col in enumerate(num_cols, 1):
        res_k = _boot_med(df, "age_bin", col, "an_risktaking_mean", b_extra=["an_objectiverisk_totalscore"], n_boot=2000, seed=42 + k)
        item_med_rows.append({"item": f"numeracy{k}", "ab": res_k["ab"], "ci_low": res_k["ci_low"], "ci_high": res_k["ci_high"], "sig_95": res_k["sig_95"]})
    item_sig_count = sum(1 for r in item_med_rows if r["sig_95"])

    med_dos_lik = _boot_med(df, "age_bin", "dos_lik", "an_risktaking_mean")
    med_dos_per = _boot_med(df, "age_bin", "dos_per", "an_risktaking_mean")
    med_rp_self = _boot_med(df, "age_bin", "an_rp_individual_mean", "an_risktaking_mean")
    med_rp_oth = _boot_med(df, "age_bin", "an_rp_other_mean", "an_risktaking_mean")

    a_n3_sei = _ols_est(df, "an_numeracy3 ~ age_bin + male + C(educationlevel) + C(householdincome)", "age_bin")
    inter_n3_ed = _ols_est(df, "an_numeracy3 ~ age_bin * high_ed", "age_bin:high_ed")

    return {
        "case_id": CASE_ID,
        "rev1_automated_verdict": "fragile",
        "post_execution_review_note": (
            "Critical calibration case: the authors ALREADY disclosed in the manuscript that the full 11-item "
            "numeracy score does not mediate the age-risk-taking link. Framed as a disclosed measurement limitation "
            "and materiality review rather than an undisclosed author error; author script uses unseeded "
            "psych::mediate(n.iter=500) whereas OLS point estimates are deterministic."
        ),
        "authors_already_disclosed_11item_nonmediation": True,
        "n_raw": int(len(raw)),
        "n_analytic": int(len(df)),
        "n_younger": int((df["age_bin"] == 0).sum()),
        "n_older": int((df["age_bin"] == 1).sum()),
        "retention_pct": round(100.0 * len(df) / len(raw), 2),
        "numeracy_kr20": round(alpha_kr20, 4),
        "numeracy_std_alpha": round(alpha_std, 4),
        "numeracy_items_sig_of_11": int(item_sig_count),
        "h1a_age": h1a,
        "h1a_no_transport_mask": h1a_notrans,
        "h1a_sei_adjusted": h1a_sei,
        "h1a_sei_employment": h1a_emp,
        "vif_age_sei": round(vif_sei, 2),
        "vif_age_employment": round(vif_emp, 2),
        "h1b_objrisk_total": h1b,
        "h1b_embedded_age_pts": h1b_agepts,
        "h1b_nonage_pts": h1b_nonage,
        "h1b_comorb_age_male_adj": h1b_comorb_adj,
        "h1c_dospert_beta": h1c,
        "dospert_likelihood_biv": dos_lik_biv,
        "dospert_perception_biv": dos_per_biv,
        "h1d_numeracy3": h1d_n3,
        "h1d_numeracy3_sei": h1d_n3_sei,
        "h1d_numeracy3_full": h1d_n3_full,
        "med_h2a_objrisk": med_h2a,
        "med_h2c_numeracy3": med_h2c_n3,
        "med_h2c_numeracy3_prop_mediated": round(med_h2c_n3["ab"] / h1a["B"], 4),
        "med_h2c_numeracy_total_11item": med_h2c_nt,
        "med_h2c_numeracy_pca1": med_h2c_pc1,
        "med_h2c_numeracy3_sei": med_n3_sei,
        "med_h2c_exact_age_numtotal_unadj": med_nt_exact_unadj,
        "med_h2c_exact_age_numtotal_sei": med_nt_exact_sei,
        "a_path_age_to_num3_sei": a_n3_sei,
        "age_by_education_interaction_num3": inter_n3_ed,
        "med_dospert_likelihood": med_dos_lik,
        "med_dospert_likelihood_prop_mediated": round(med_dos_lik["ab"] / h1a["B"], 4),
        "med_dospert_perception": med_dos_per,
        "med_dospert_perception_prop_mediated": round(med_dos_per["ab"] / h1a["B"], 4),
        "med_expl_rp_self": med_rp_self,
        "med_expl_rp_others": med_rp_oth,
        "per_item_numeracy_mediation": item_med_rows,
    }


def main() -> None:
    metrics = run_audit()
    out_path = CASE_DIR / "audit_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path.name} for {CASE_ID}")
    print(
        f"H1a B={metrics['h1a_age']['B']:.4f} (p={metrics['h1a_age']['p']:.2e}) | "
        f"H2c num3 ab={metrics['med_h2c_numeracy3']['ab']:.4f} vs 11-item ab={metrics['med_h2c_numeracy_total_11item']['ab']:.4f} "
        f"(disclosed by authors) | DOSPERT lik ab={metrics['med_dospert_likelihood']['ab']:.4f}"
    )


if __name__ == "__main__":
    main()
