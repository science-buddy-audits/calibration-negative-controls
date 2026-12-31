#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 Wave 2 case_12.

Audits Brick, McDowell, & Freeman, Royal Society Open Science (2020) (`PMC7137953`).
Reads the archived OSF trial dataset from DATA_DIR and writes flat deterministic
metrics to `audit_metrics.json`.

Separates:
  1. Asymmetric Flu item 8 open-response scoring bug (172 T1 / 112 T2 Text responses of 62 scored 0)
  2. Repaired primary comprehension outcomes (H1 baseline & H3 6-week follow-up)
  3. Co-primary 6-week recall (H2): total effect, ~3x too-narrow published CI,
     sequential Type I vs adjusted Type II ANCOVA (noting T1 comprehension is post-treatment)
  4. Survey-weighted (YouGov W8) and inverse-probability-of-attrition weighted (IPAW) analyses
  5. Secondary outcomes (H4, H5, H7, Trust, H8, H9, T2 treatment decision, moderation)
"""
from __future__ import annotations

import json
import os
import tempfile
import warnings
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyreadr
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

CASE_ID = "case_12"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_12 data directory from argument, environment, or local defaults."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            return Path(env_val)
    candidates = [
        CASE_DIR.parent / "data" / CASE_ID,
        Path(__file__).resolve().parent.parent.parent.joinpath("benchmarks", "nc_v2_pack", "cases", CASE_ID, "data"),
    ]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _cohens_d_ci(x1: np.ndarray, x0: np.ndarray) -> tuple[float, float, float]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    n1, n0 = len(a), len(b)
    sp = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n0 - 1) * b.var(ddof=1)) / (n1 + n0 - 2))
    d = (a.mean() - b.mean()) / sp
    se = np.sqrt((n1 + n0) / (n1 * n0) + d**2 / (2.0 * (n1 + n0)))
    z = stats.norm.ppf(0.975)
    return float(d), float(d - z * se), float(d + z * se)


def _tost_ind(x1: np.ndarray, x0: np.ndarray, bound: float = 0.2, alpha: float = 0.01) -> tuple[float, float, float, bool]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    n1, n0 = len(a), len(b)
    s1, s0 = a.var(ddof=1), b.var(ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / (n1 + n0 - 2))
    se = np.sqrt(s1 / n1 + s0 / n0)
    df = (s1 / n1 + s0 / n0) ** 2 / ((s1 / n1) ** 2 / (n1 - 1) + (s0 / n0) ** 2 / (n0 - 1))
    diff = a.mean() - b.mean()
    p1_t = 1.0 - stats.t.cdf((diff + bound * sp) / se, df)
    p2_t = stats.t.cdf((diff - bound * sp) / se, df)
    p_nhst = 2.0 * (1.0 - stats.t.cdf(abs(diff / se), df))
    p_max = float(max(p1_t, p2_t))
    return float(diff / sp), float(p_nhst), p_max, bool(p_max < alpha)


def load_trial_tables(data_dir: Path | None = None) -> dict[str, Any]:
    """Load fb3_tidy.rda from the archived OSF zip and construct T1/T2 participant tables."""
    d = resolve_data_dir(data_dir)
    zip_path = d / "osf_n3r5g" / "data.zip"
    with tempfile.TemporaryDirectory() as tmpdir:
        rda_path = Path(tmpdir) / "fb3_tidy.rda"
        with zipfile.ZipFile(zip_path, "r") as zf:
            rda_path.write_bytes(zf.read("data/fb3_tidy.rda"))
        fb3 = list(pyreadr.read_r(str(rda_path)).values())[0]

    fb3["item_i"] = fb3["item"].astype(int)
    t1_l = fb3[fb3["timepoint"] == 1].copy()
    t2_l = fb3[fb3["timepoint"] == 2].copy()

    # Flu item 8 scoring bug: Text raw 62 was compared against == 1
    m1 = (t1_l["topic"] == "Flu") & (t1_l["item_i"] == 8) & (t1_l["format"] == "Text")
    m2 = (t2_l["topic"] == "Flu") & (t2_l["item_i"] == 8) & (t2_l["format"] == "Text")
    flu8_t1_62_wrong = int(((t1_l.loc[m1, "response"] == 62) & (t1_l.loc[m1, "correct"] == 0)).sum())
    flu8_t2_62_wrong = int(((t2_l.loc[m2, "compT2"] == 62) & (t2_l.loc[m2, "correct2"] == 0)).sum())

    t1_l["correct_fix"] = t1_l["correct"].copy()
    t1_l.loc[m1, "correct_fix"] = (t1_l.loc[m1, "response"] == 62).astype(float)
    t2_l["correct2_fix"] = t2_l["correct2"].copy()
    t2_l.loc[m2, "correct2_fix"] = (t2_l.loc[m2, "compT2"] == 62).astype(float)
    t2_l["recall_fix"] = t2_l["correct_recall"].copy()
    t2_l.loc[m2, "recall_fix"] = (t2_l.loc[m2, "recall"] == 62).astype(float)
    t2_l["is_exact"] = t2_l["item_i"].isin({1, 8, 9, 10})

    p1 = (
        t1_l.groupby("ID")
        .agg(
            comp_orig=("correct", "sum"),
            comp_fix=("correct_fix", "sum"),
            format=("format", "first"),
            topic=("topic", "first"),
            obj_num_n=("obj_num_n", "first"),
            edu=("edu", "first"),
            edu_n=("edu_n", "first"),
            age=("age", "first"),
            gender=("gender", "first"),
            W8=("W8", "first"),
            surveytime=("surveytime", "first"),
            decision=("decision", "first"),
            decision_treatment=("decision_treatment", "first"),
            inform=("inform", "first"),
            engage=("engage", "first"),
            trust=("trust", "first"),
        )
        .reset_index()
    )
    p1["comp_orig_p"] = p1["comp_orig"] / 12.0 * 100.0
    p1["comp_fix_p"] = p1["comp_fix"] / 12.0 * 100.0
    p1["k_fix"] = p1["comp_fix"].astype(int)
    p1["n_fail"] = 12 - p1["k_fix"]

    p2 = (
        t2_l.groupby("ID")
        .agg(
            rec_orig=("correct_recall", "sum"),
            rec_fix=("recall_fix", "sum"),
            rec_mc=("recall_fix", lambda s: s[~t2_l.loc[s.index, "is_exact"]].sum()),
            rec_ex=("recall_fix", lambda s: s[t2_l.loc[s.index, "is_exact"]].sum()),
            comp2_orig=("correct2", "sum"),
            comp2_fix=("correct2_fix", "sum"),
            decision_t2=("decision", "first"),
            dec_tr_t2=("decision_treatment", "first"),
            engage_t2=("engage", "first"),
            trust_t2=("trust", "first"),
        )
        .reset_index()
    )
    p2["rec_orig_p"] = p2["rec_orig"] / 12.0 * 100.0
    p2["rec_fix_p"] = p2["rec_fix"] / 12.0 * 100.0
    p2["comp2_orig_p"] = p2["comp2_orig"] / 12.0 * 100.0
    p2["comp2_fix_p"] = p2["comp2_fix"] / 12.0 * 100.0

    merged = p1.merge(p2, on="ID", how="left")
    merged["retained"] = merged["rec_orig"].notna().astype(int)
    ret = merged[merged["retained"] == 1].copy()

    # Inverse-probability-of-attrition weights (IPAW)
    att_cols = ["obj_num_n", "edu", "age", "gender", "engage", "trust", "surveytime", "comp_fix_p"]
    att_m = smf.logit(
        "retained ~ C(format) + C(topic) + comp_fix_p + C(obj_num_n) + C(edu) + age + C(gender) + engage + trust + surveytime",
        data=merged,
    ).fit(disp=False)
    m_sub = merged.dropna(subset=att_cols).copy()
    m_sub["ps"] = att_m.predict(m_sub)
    ret_ip = m_sub[m_sub["retained"] == 1].copy()
    ret_ip["ipaw"] = 1.0 / np.clip(ret_ip["ps"], 0.1, 1.0)

    return {
        "p1": p1,
        "ret": ret,
        "ret_ip": ret_ip,
        "flu8_t1_62_wrong": flu8_t1_62_wrong,
        "flu8_t2_62_wrong": flu8_t2_62_wrong,
    }


def audit_case_12(data_dir: Path | None = None) -> dict[str, Any]:
    """Run all deterministic audit checks for case_12 and return flat metrics."""
    warnings.filterwarnings("ignore")
    t = load_trial_tables(data_dir)
    p1, ret, ret_ip = t["p1"], t["ret"], t["ret_ip"]

    fb1, tx1 = p1["format"] == "Fact box", p1["format"] == "Text"
    fb2, tx2 = ret["format"] == "Fact box", ret["format"] == "Text"

    # H1: Baseline comprehension (Fixed vs Unfixed, W8, GLM, Mann-Whitney)
    d_h1_fix, l_h1_fix, u_h1_fix = _cohens_d_ci(p1.loc[fb1, "comp_fix_p"], p1.loc[tx1, "comp_fix_p"])
    d_h1_orig, l_h1_orig, u_h1_orig = _cohens_d_ci(p1.loc[fb1, "comp_orig_p"], p1.loc[tx1, "comp_orig_p"])
    a_h1_fix = anova_lm(smf.ols("comp_fix_p ~ C(format) + C(topic)", data=p1).fit(), typ=2)
    a_h1_orig = anova_lm(smf.ols("comp_orig_p ~ C(format) + C(topic)", data=p1).fit(), typ=2)
    w_h1 = smf.wls("comp_fix_p ~ C(format) + C(topic)", data=p1, weights=p1["W8"]).fit(cov_type="HC3")
    glm_h1 = smf.glm("k_fix + n_fail ~ C(format) + C(topic)", data=p1, family=sm.families.Binomial()).fit(
        cov_type="HC3"
    )
    p_mw_h1 = float(stats.mannwhitneyu(p1.loc[fb1, "comp_fix_p"], p1.loc[tx1, "comp_fix_p"])[1])

    # H2: 6-week recall (7-way decomposition: reported, archived R formula T1/T2 on orig & fix,
    # manuscript additive formula T1/T2 on orig & fix, unadjusted total, basecov, W8, IPAW, MC8/Exact4)
    d_h2_fix, l_h2_fix, u_h2_fix = _cohens_d_ci(ret.loc[fb2, "rec_fix_p"], ret.loc[tx2, "rec_fix_p"])
    d_h2_orig, l_h2_orig, u_h2_orig = _cohens_d_ci(ret.loc[fb2, "rec_orig_p"], ret.loc[tx2, "rec_orig_p"])
    a_h2_tot_orig = anova_lm(smf.ols("rec_orig_p ~ C(format) + C(topic)", data=ret).fit(), typ=2)
    a_h2_tot = anova_lm(smf.ols("rec_fix_p ~ C(format) + C(topic)", data=ret).fit(), typ=2)
    a_h2_bcov = anova_lm(smf.ols("rec_fix_p ~ C(format) + C(topic) + C(obj_num_n) + C(edu)", data=ret).fit(), typ=2)
    # Archived R-code formula: aov(comp_recall ~ format * comp)
    m_h2_arch_orig = smf.ols("rec_orig_p ~ C(format) * comp_orig_p", data=ret).fit()
    m_h2_arch_fix = smf.ols("rec_fix_p ~ C(format) * comp_fix_p", data=ret).fit()
    a_h2_t1_orig = anova_lm(m_h2_arch_orig, typ=1)
    a_h2_arch_t2_orig = anova_lm(m_h2_arch_orig, typ=2)
    a_h2_t1_fix = anova_lm(m_h2_arch_fix, typ=1)
    a_h2_arch_t2_fix = anova_lm(m_h2_arch_fix, typ=2)
    # Manuscript-described additive formula: rec ~ C(format) + C(topic) + comp
    m_h2_ms_orig = smf.ols("rec_orig_p ~ C(format) + C(topic) + comp_orig_p", data=ret).fit()
    m_h2_ms_fix = smf.ols("rec_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret).fit()
    a_h2_ms_t1_orig = anova_lm(m_h2_ms_orig, typ=1)
    a_h2_t2_orig = anova_lm(m_h2_ms_orig, typ=2)
    a_h2_ms_t1_fix = anova_lm(m_h2_ms_fix, typ=1)
    a_h2_t2_fix = anova_lm(m_h2_ms_fix, typ=2)
    w_h2_tot = smf.wls("rec_fix_p ~ C(format) + C(topic)", data=ret, weights=ret["W8"]).fit(cov_type="HC3")
    w_h2_anc = smf.wls("rec_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret, weights=ret["W8"]).fit(
        cov_type="HC3"
    )
    ip_h2_tot = smf.wls("rec_fix_p ~ C(format) + C(topic)", data=ret_ip, weights=ret_ip["ipaw"]).fit(cov_type="HC3")
    ip_h2_anc = smf.wls("rec_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret_ip, weights=ret_ip["ipaw"]).fit(
        cov_type="HC3"
    )
    d_h2_mc, _, _ = _cohens_d_ci(ret.loc[fb2, "rec_mc"], ret.loc[tx2, "rec_mc"])
    d_h2_ex, _, _ = _cohens_d_ci(ret.loc[fb2, "rec_ex"], ret.loc[tx2, "rec_ex"])

    # H3: T2 comprehension (Fixed vs Unfixed, Total ANOVA, Type II ANCOVA, W8, IPAW)
    d_h3_fix, l_h3_fix, u_h3_fix = _cohens_d_ci(ret.loc[fb2, "comp2_fix_p"], ret.loc[tx2, "comp2_fix_p"])
    d_h3_orig, _, _ = _cohens_d_ci(ret.loc[fb2, "comp2_orig_p"], ret.loc[tx2, "comp2_orig_p"])
    a_h3_tot = anova_lm(smf.ols("comp2_fix_p ~ C(format) + C(topic)", data=ret).fit(), typ=2)
    a_h3_t2 = anova_lm(smf.ols("comp2_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret).fit(), typ=2)
    w_h3_tot = smf.wls("comp2_fix_p ~ C(format) + C(topic)", data=ret, weights=ret["W8"]).fit(cov_type="HC3")
    w_h3_anc = smf.wls("comp2_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret, weights=ret["W8"]).fit(
        cov_type="HC3"
    )
    ip_h3_anc = smf.wls("comp2_fix_p ~ C(format) + C(topic) + comp_fix_p", data=ret_ip, weights=ret_ip["ipaw"]).fit(
        cov_type="HC3"
    )

    # Secondary outcomes (H4, H5, H7, Trust, H8, H9, T2 decision, Moderation)
    a_h4 = anova_lm(smf.ols("inform ~ C(format) + C(topic)", data=p1).fit(), typ=2)
    a_tr = anova_lm(smf.ols("trust ~ C(format) + C(topic)", data=p1).fit(), typ=2)
    a_h7 = anova_lm(smf.ols("engage ~ C(format) + C(topic)", data=p1).fit(), typ=2)
    d_h7, _, _ = _cohens_d_ci(p1.loc[fb1, "engage"], p1.loc[tx1, "engage"])
    d_h5, p_h5_nhst, p_h5_tost, eq_h5 = _tost_ind(
        p1.loc[fb1, "decision_treatment"], p1.loc[tx1, "decision_treatment"]
    )
    diff_dec_t2 = float((ret.loc[fb2, "dec_tr_t2"].mean() - ret.loc[tx2, "dec_tr_t2"].mean()) * 100.0)
    p_dec_t2 = float(stats.ttest_ind(ret.loc[fb2, "dec_tr_t2"], ret.loc[tx2, "dec_tr_t2"], equal_var=False)[1])
    m_h9 = smf.ols("comp_fix_p ~ C(obj_num_n)", data=p1).fit()
    a_int_edu = anova_lm(smf.ols("comp_fix_p ~ C(format) * C(edu) + C(topic)", data=p1).fit(), typ=2)
    a_int_num = anova_lm(smf.ols("comp_fix_p ~ C(format) * C(obj_num_n) + C(topic)", data=p1).fit(), typ=2)
    g_num = p1.dropna(subset=["obj_num_n"]).copy()
    mg_num = smf.glm(
        "k_fix + n_fail ~ C(format) * C(obj_num_n) + C(topic)", data=g_num, family=sm.families.Binomial()
    ).fit(cov_type="HC3")
    wt_num = mg_num.wald_test(
        ", ".join(f"{term} = 0" for term in mg_num.params.index if "format" in term and "obj_num_n" in term)
    )
    ret["dec_diff"] = ret["dec_tr_t2"] - ret["decision_treatment"]
    h8_pass = sum(
        _tost_ind(df_i.loc[df_i["topic"] == "Ear", col], df_i.loc[df_i["topic"] == "Flu", col])[3]
        for df_i, col in [
            (p1, "comp_fix_p"),
            (ret, "rec_fix_p"),
            (ret, "comp2_fix_p"),
            (p1, "inform"),
            (p1, "decision_treatment"),
            (ret, "dec_diff"),
        ]
    )

    h2_ci_width_true = u_h2_fix - l_h2_fix
    h2_ci_width_pub = 0.15 - 0.09

    return {
        "n_t1": int(len(p1)),
        "n_t1_factbox": int(fb1.sum()),
        "n_t1_text": int(tx1.sum()),
        "n_t2": int(len(ret)),
        "n_t2_factbox": int(fb2.sum()),
        "n_t2_text": int(tx2.sum()),
        "t2_retention_pct": round(100.0 * len(ret) / len(p1), 2),
        "flu8_t1_62_wrong": t["flu8_t1_62_wrong"],
        "flu8_t2_62_wrong": t["flu8_t2_62_wrong"],
        "h1_fb_mean_fix_pct": round(float(p1.loc[fb1, "comp_fix_p"].mean()), 2),
        "h1_txt_mean_fix_pct": round(float(p1.loc[tx1, "comp_fix_p"].mean()), 2),
        "h1_txt_mean_orig_pct": round(float(p1.loc[tx1, "comp_orig_p"].mean()), 2),
        "h1_d_fix": round(d_h1_fix, 6),
        "h1_ci_low_fix": round(l_h1_fix, 6),
        "h1_ci_high_fix": round(u_h1_fix, 6),
        "h1_d_orig": round(d_h1_orig, 4),
        "h1_ci_low_orig": round(l_h1_orig, 4),
        "h1_ci_high_orig": round(u_h1_orig, 4),
        "h1_f_fix": round(float(a_h1_fix.loc["C(format)", "F"]), 3),
        "h1_p_fix": float(f"{float(a_h1_fix.loc['C(format)', 'PR(>F)']):.4e}"),
        "h1_f_orig": round(float(a_h1_orig.loc["C(format)", "F"]), 3),
        "h1_p_orig": float(f"{float(a_h1_orig.loc['C(format)', 'PR(>F)']):.4e}"),
        "h1_w8_beta_pp": round(float(-w_h1.params["C(format)[T.Text]"]), 4),
        "h1_w8_p": float(f"{float(w_h1.pvalues['C(format)[T.Text]']):.4e}"),
        "h1_glm_or": round(float(np.exp(-glm_h1.params["C(format)[T.Text]"])), 4),
        "h1_mw_p": float(f"{p_mw_h1:.4e}"),
        "h3_d_fix": round(d_h3_fix, 4),
        "h3_ci_low_fix": round(l_h3_fix, 4),
        "h3_ci_high_fix": round(u_h3_fix, 4),
        "h3_d_orig": round(d_h3_orig, 4),
        "h3_tot_f_fix": round(float(a_h3_tot.loc["C(format)", "F"]), 3),
        "h3_tot_p_fix": float(f"{float(a_h3_tot.loc['C(format)', 'PR(>F)']):.4e}"),
        "h3_ancova_t2_f_fix": round(float(a_h3_t2.loc["C(format)", "F"]), 3),
        "h3_ancova_t2_p_fix": float(f"{float(a_h3_t2.loc['C(format)', 'PR(>F)']):.4e}"),
        "h3_w8_tot_beta_pp": round(float(-w_h3_tot.params["C(format)[T.Text]"]), 4),
        "h3_w8_tot_p": float(f"{float(w_h3_tot.pvalues['C(format)[T.Text]']):.4e}"),
        "h3_w8_anc_beta_pp": round(float(-w_h3_anc.params["C(format)[T.Text]"]), 4),
        "h3_w8_anc_p": round(float(w_h3_anc.pvalues["C(format)[T.Text]"]), 6),
        "h3_ipaw_anc_beta_pp": round(float(-ip_h3_anc.params["C(format)[T.Text]"]), 4),
        "h3_ipaw_anc_p": float(f"{float(ip_h3_anc.pvalues['C(format)[T.Text]']):.4e}"),
        "h2_d_fix": round(d_h2_fix, 4),
        "h2_ci_low_fix": round(l_h2_fix, 4),
        "h2_ci_high_fix": round(u_h2_fix, 4),
        "h2_ci_width_ratio_vs_pub": round(h2_ci_width_true / h2_ci_width_pub, 2),
        "h2_d_orig": round(d_h2_orig, 4),
        "h2_ci_low_orig": round(l_h2_orig, 4),
        "h2_ci_high_orig": round(u_h2_orig, 4),
        "h2_reported_f": 7.62,
        "h2_reported_p": 0.006,
        "h2_tot_f_orig": round(float(a_h2_tot_orig.loc["C(format)", "F"]), 3),
        "h2_tot_p_orig": round(float(a_h2_tot_orig.loc["C(format)", "PR(>F)"]), 6),
        "h2_tot_f_fix": round(float(a_h2_tot.loc["C(format)", "F"]), 3),
        "h2_tot_p_fix": round(float(a_h2_tot.loc["C(format)", "PR(>F)"]), 6),
        "h2_basecov_f_fix": round(float(a_h2_bcov.loc["C(format)", "F"]), 3),
        "h2_basecov_p_fix": round(float(a_h2_bcov.loc["C(format)", "PR(>F)"]), 6),
        "h2_type1_orig_f": round(float(a_h2_t1_orig.loc["C(format)", "F"]), 3),
        "h2_type1_orig_p": round(float(a_h2_t1_orig.loc["C(format)", "PR(>F)"]), 6),
        "h2_arch_type2_orig_f": round(float(a_h2_arch_t2_orig.loc["C(format)", "F"]), 3),
        "h2_arch_type2_orig_p": round(float(a_h2_arch_t2_orig.loc["C(format)", "PR(>F)"]), 6),
        "h2_type1_fix_f": round(float(a_h2_t1_fix.loc["C(format)", "F"]), 3),
        "h2_type1_fix_p": round(float(a_h2_t1_fix.loc["C(format)", "PR(>F)"]), 6),
        "h2_arch_type2_fix_f": round(float(a_h2_arch_t2_fix.loc["C(format)", "F"]), 3),
        "h2_arch_type2_fix_p": round(float(a_h2_arch_t2_fix.loc["C(format)", "PR(>F)"]), 6),
        "h2_ms_type1_orig_f": round(float(a_h2_ms_t1_orig.loc["C(format)", "F"]), 3),
        "h2_ms_type1_orig_p": round(float(a_h2_ms_t1_orig.loc["C(format)", "PR(>F)"]), 6),
        "h2_type2_orig_f": round(float(a_h2_t2_orig.loc["C(format)", "F"]), 3),
        "h2_type2_orig_p": round(float(a_h2_t2_orig.loc["C(format)", "PR(>F)"]), 6),
        "h2_ms_type1_fix_f": round(float(a_h2_ms_t1_fix.loc["C(format)", "F"]), 3),
        "h2_ms_type1_fix_p": round(float(a_h2_ms_t1_fix.loc["C(format)", "PR(>F)"]), 6),
        "h2_type2_fix_f": round(float(a_h2_t2_fix.loc["C(format)", "F"]), 3),
        "h2_type2_fix_p": round(float(a_h2_t2_fix.loc["C(format)", "PR(>F)"]), 6),
        "h2_w8_tot_beta_pp": round(float(-w_h2_tot.params["C(format)[T.Text]"]), 4),
        "h2_w8_tot_p": round(float(w_h2_tot.pvalues["C(format)[T.Text]"]), 6),
        "h2_w8_anc_beta_pp": round(float(-w_h2_anc.params["C(format)[T.Text]"]), 4),
        "h2_w8_anc_p": round(float(w_h2_anc.pvalues["C(format)[T.Text]"]), 6),
        "h2_ipaw_tot_beta_pp": round(float(-ip_h2_tot.params["C(format)[T.Text]"]), 4),
        "h2_ipaw_tot_p": round(float(ip_h2_tot.pvalues["C(format)[T.Text]"]), 6),
        "h2_ipaw_anc_beta_pp": round(float(-ip_h2_anc.params["C(format)[T.Text]"]), 4),
        "h2_ipaw_anc_p": round(float(ip_h2_anc.pvalues["C(format)[T.Text]"]), 6),
        "h2_mc8_d": round(d_h2_mc, 4),
        "h2_exact4_d": round(d_h2_ex, 4),
        "h7_engage_d": round(d_h7, 4),
        "h7_engage_p": float(f"{float(a_h7.loc['C(format)', 'PR(>F)']):.4e}"),
        "h4_inform_p": round(float(a_h4.loc["C(format)", "PR(>F)"]), 6),
        "trust_txt_mean": round(float(p1.loc[tx1, "trust"].mean()), 4),
        "trust_p": round(float(a_tr.loc["C(format)", "PR(>F)"]), 6),
        "h5_dec_d": round(d_h5, 4),
        "h5_dec_nhst_p": round(p_h5_nhst, 6),
        "h5_tost_max_p": round(p_h5_tost, 6),
        "h5_equiv_pass": eq_h5,
        "t2_dec_diff_pp": round(diff_dec_t2, 4),
        "t2_dec_p": round(p_dec_t2, 6),
        "h9_num_f_fix": round(float(m_h9.fvalue), 3),
        "h9_num_p_fix": float(f"{float(m_h9.f_pvalue):.4e}"),
        "h8_equiv_passed": int(h8_pass),
        "int_edu_ols_p": round(float(a_int_edu.loc["C(format):C(edu)", "PR(>F)"]), 6),
        "int_num_ols_p": round(float(a_int_num.loc["C(format):C(obj_num_n)", "PR(>F)"]), 6),
        "int_num_glm_p": round(float(wt_num.pvalue), 6),
    }


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json."""
    metrics = audit_case_12(data_dir)
    out_path = CASE_DIR / "audit_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) for {CASE_ID}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
