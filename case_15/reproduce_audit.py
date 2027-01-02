#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 Wave 2 case_15.

Audits Yonemitsu et al., Royal Society Open Science (2020) (`PMC7540770`).
Reads the archived OSF dataset (`COVID19_analysis.zip`) from DATA_DIR (default:
../data/case_15) and writes flat deterministic metrics to `audit_metrics.json`
and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import io
import json
import os
import warnings
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

CASE_ID = "case_15"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_15 data directory from argument, environment, or local defaults."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            return Path(env_val)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _tost_d(x1: np.ndarray, x2: np.ndarray, bound: float) -> dict[str, Any]:
    n1, n2 = len(x1), len(x2)
    s1, s2 = x1.std(ddof=1), x2.std(ddof=1)
    sp = np.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    se = sp * np.sqrt(1.0 / n1 + 1.0 / n2)
    df_t = n1 + n2 - 2
    diff = float(x1.mean() - x2.mean())
    t1 = (diff + bound * sp) / se
    p1 = 1.0 - stats.t.cdf(t1, df_t)
    t2 = (diff - bound * sp) / se
    p2 = stats.t.cdf(t2, df_t)
    p_tost = float(max(p1, p2))
    t_lim = float(t1 if p1 >= p2 else t2)
    return {
        "df": int(df_t),
        "diff": round(diff, 5),
        "d": round(float(diff / sp), 5),
        "t": round(float(abs(t_lim)), 3),
        "p": float(f"{p_tost:.4e}") if p_tost < 1e-3 else round(p_tost, 6),
        "p_raw": p_tost,
    }


def _psychometrics(mat: pd.DataFrame) -> tuple[float, float]:
    k = mat.shape[1]
    corr = mat.corr().to_numpy()
    mean_r = float(corr[np.triu_indices(k, 1)].mean())
    alpha = float((k / (k - 1)) * (1.0 - mat.var(ddof=1).sum() / mat.sum(axis=1).var(ddof=1)))
    return mean_r, alpha


def _pvd_compare(before_s: pd.Series, after_s: pd.Series) -> dict[str, Any]:
    t_s, p_s = stats.ttest_ind(after_s, before_s, equal_var=True)
    t_w, p_w = stats.ttest_ind(after_s, before_s, equal_var=False)
    _, p_u = stats.mannwhitneyu(after_s, before_s, alternative="two-sided")
    diff = float(after_s.mean() - before_s.mean())
    nb, na = len(before_s), len(after_s)
    sp = np.sqrt(((nb - 1) * before_s.var(ddof=1) + (na - 1) * after_s.var(ddof=1)) / (nb + na - 2))
    return {
        "m_before": float(before_s.mean()),
        "sd_before": float(before_s.std(ddof=1)),
        "m_after": float(after_s.mean()),
        "sd_after": float(after_s.std(ddof=1)),
        "diff": diff,
        "t_student": float(t_s),
        "p_student": float(p_s),
        "t_welch": float(t_w),
        "p_welch": float(p_w),
        "p_mwu": float(p_u),
        "cohens_d": float(diff / sp),
        "df": int(nb + na - 2),
        "n_total": int(nb + na),
    }


def _load_archive_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    zip_path = d / "osf_dc7rs" / "COVID19_analysis.zip"
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = [i.filename for i in zf.infolist() if not i.filename.endswith("/") and "__MACOSX" not in i.filename]
        df = pd.read_csv(io.BytesIO(zf.read([n for n in names if n.endswith("dataset.csv")][0])), encoding="utf-8-sig")
        pb = pd.read_csv(
            io.BytesIO(zf.read([n for n in names if n.endswith("PVD_before.csv")][0])), encoding="utf-8-sig"
        )
        pa = pd.read_csv(
            io.BytesIO(zf.read([n for n in names if n.endswith("PVD_after.csv")][0])), encoding="utf-8-sig"
        )
        r_text = zf.read([n for n in names if n.lower().endswith(".r")][0]).decode("utf-8-sig", errors="replace")

    i1_cols = [f"1st_intention{i}" for i in range(1, 10)]
    i2_cols = [f"2nd_intention{i}" for i in range(1, 10)]
    b1_cols = [f"1st_behaviour{i}" for i in range(1, 8)]
    b2_cols = [f"2nd_behaviour{i}" for i in range(1, 8)]
    df["i1"], df["i2"] = df[i1_cols].mean(axis=1), df[i2_cols].mean(axis=1)
    df["b1"], df["b2"] = df[b1_cols].mean(axis=1), df[b2_cols].mean(axis=1)
    df["di"], df["db"] = df["i2"] - df["i1"], df["b2"] - df["b1"]
    return {
        "df": df,
        "pb": pb,
        "pa": pa,
        "r_text": r_text,
        "i1_cols": i1_cols,
        "b1_cols": b1_cols,
    }


def audit_rct_randomization_and_anova(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit primary 3-arm RCT randomization balance, ANOVAs, ANCOVA, Kruskal-Wallis, and LMM checks."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_archive_tables(data_dir)
    df, i1_cols, b1_cols = t["df"], t["i1_cols"], t["b1_cols"]
    n_ip = int(len(df))
    cnt = df["IMC"].value_counts().to_dict()
    obs_cnt = np.array([cnt["spreader"], cnt["spreading"], cnt["control"]], dtype=float)
    chi_unif = stats.chisquare(obs_cnt, np.array([1.0 / 3, 1.0 / 3, 1.0 / 3]) * n_ip)
    chi_cal = stats.chisquare(obs_cnt, np.array([120.0, 120.0, 125.25]) / 365.25 * n_ip)

    def _run_anova_suite(col: str, c1: str, c2: str) -> dict[str, float]:
        gs = [df.loc[df["IMC"] == g, col].to_numpy() for g in ["control", "spreader", "spreading"]]
        f_val, p_val = stats.f_oneway(*gs)
        eta_p2 = float(2 * f_val / (2 * f_val + (n_ip - 3)))
        _, kw_p = stats.kruskal(*gs)
        anc = smf.ols(f'{c2} ~ C(IMC, Treatment("control")) + {c1}', data=df).fit()
        anc_f = anc.f_test('C(IMC, Treatment("control"))[T.spreader] = 0, C(IMC, Treatment("control"))[T.spreading] = 0')
        long = pd.concat(
            [
                pd.DataFrame({"ID": df["ID"], "IMC": df["IMC"], "wave": 0, "y": df[c1]}),
                pd.DataFrame({"ID": df["ID"], "IMC": df["IMC"], "wave": 1, "y": df[c2]}),
            ],
            ignore_index=True,
        )
        m1 = smf.mixedlm('y ~ C(IMC, Treatment("control")) * wave', long, groups=long["ID"]).fit(reml=False)
        m0 = smf.mixedlm('y ~ C(IMC, Treatment("control")) + wave', long, groups=long["ID"]).fit(reml=False)
        lmm_p = float(1.0 - stats.chi2.cdf(max(2.0 * (m1.llf - m0.llf), 0.0), df=2))
        return {
            "f": float(f_val),
            "p": float(p_val),
            "eta_p2": eta_p2,
            "kw_p": float(kw_p),
            "ancova_p": float(np.asarray(anc_f.pvalue).item()),
            "lmm_p": lmm_p,
        }

    res_i = _run_anova_suite("di", "i1", "i2")
    res_b = _run_anova_suite("db", "b1", "b2")
    _, p_b1 = stats.f_oneway(*[df.loc[df["IMC"] == g, "b1"].to_numpy() for g in ["control", "spreader", "spreading"]])
    _, p_i1 = stats.f_oneway(*[df.loc[df["IMC"] == g, "i1"].to_numpy() for g in ["control", "spreader", "spreading"]])
    nc_df = df[df["i1"] < 6.0]
    _, p_nc_i = stats.f_oneway(
        *[nc_df.loc[nc_df["IMC"] == g, "di"].to_numpy() for g in ["control", "spreader", "spreading"]]
    )
    _, alpha_b1 = _psychometrics(df[b1_cols])
    _, alpha_i1 = _psychometrics(df[i1_cols])

    return {
        "n_ip": n_ip,
        "n_control": int(cnt["control"]),
        "n_spreader": int(cnt["spreader"]),
        "n_spreading": int(cnt["spreading"]),
        "chi2_unif": round(float(chi_unif.statistic), 4),
        "chi2_unif_p": round(float(chi_unif.pvalue), 4),
        "chi2_calendar": round(float(chi_cal.statistic), 4),
        "chi2_calendar_p": round(float(chi_cal.pvalue), 4),
        "w1_intention_balance_p": round(float(p_i1), 4),
        "w1_behaviour_balance_p": round(float(p_b1), 4),
        "ip_intention_f": round(res_i["f"], 4),
        "ip_intention_p": round(res_i["p"], 4),
        "ip_intention_eta_p2": round(res_i["eta_p2"], 5),
        "ip_intention_ancova_p": round(res_i["ancova_p"], 4),
        "ip_intention_kw_p": round(res_i["kw_p"], 4),
        "ip_intention_lmm_p": round(res_i["lmm_p"], 4),
        "ip_intention_nonceiling_n": int(len(nc_df)),
        "ip_intention_nonceiling_p": round(float(p_nc_i), 4),
        "ip_intention_w1_alpha": round(alpha_i1, 4),
        "ip_behaviour_f": round(res_b["f"], 4),
        "ip_behaviour_p": round(res_b["p"], 4),
        "ip_behaviour_eta_p2": round(res_b["eta_p2"], 5),
        "ip_behaviour_ancova_p": round(res_b["ancova_p"], 4),
        "ip_behaviour_kw_p": round(res_b["kw_p"], 4),
        "ip_behaviour_lmm_p": round(res_b["lmm_p"], 4),
        "ip_behaviour_w1_alpha": round(alpha_b1, 4),
    }


def audit_rct_tost_margins(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit TOST equivalence tests across all 3 arm pairs and 3 margins (+/-0.50, +/-0.32, +/-0.17)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_archive_tables(data_dir)
    df = t["df"]
    pairs = [
        ("spreading", "control"),
        ("spreading", "spreader"),
        ("spreader", "control"),
    ]
    out: dict[str, Any] = {}
    for out_prefix, col in [("ip_intention", "di"), ("ip_behaviour", "db")]:
        tost_by_margin: dict[str, dict[str, dict[str, Any]]] = {}
        for m_key, bound in [("50", 0.50), ("32", 0.32), ("17", 0.17)]:
            tost_by_margin[m_key] = {}
            for a, b in pairs:
                res_pair = _tost_d(
                    df.loc[df["IMC"] == a, col].to_numpy(),
                    df.loc[df["IMC"] == b, col].to_numpy(),
                    bound,
                )
                tost_by_margin[m_key][f"{a}_vs_{b}"] = res_pair
                base_k = f"{out_prefix}_tost{m_key}_{a}_vs_{b}"
                out[f"{base_k}_df"] = res_pair["df"]
                out[f"{base_k}_diff"] = res_pair["diff"]
                out[f"{base_k}_d"] = res_pair["d"]
                out[f"{base_k}_t"] = res_pair["t"]
                out[f"{base_k}_p"] = res_pair["p"]
        tost_cs = tost_by_margin["50"]["spreading_vs_control"]
        out[f"{out_prefix}_tost50_ctrl_spdg_df"] = tost_cs["df"]
        out[f"{out_prefix}_tost50_ctrl_spdg_t"] = tost_cs["t"]
        out[f"{out_prefix}_tost50_ctrl_spdg_p"] = tost_cs["p"]
        p_tost50_max = float(max(v["p_raw"] for v in tost_by_margin["50"].values()))
        p_tost32_max = float(max(v["p_raw"] for v in tost_by_margin["32"].values()))
        p_tost17_max = float(max(v["p_raw"] for v in tost_by_margin["17"].values()))
        out[f"{out_prefix}_tost50_worst_p"] = float(f"{p_tost50_max:.4e}")
        out[f"{out_prefix}_tost32_worst_p"] = float(f"{p_tost32_max:.4e}")
        out[f"{out_prefix}_tost17_worst_p"] = round(p_tost17_max, 4)
    return out


def audit_secondary_pvd_coding_bug(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit secondary PVD reverse-scoring bug in analysis.R lines 325-338 and df discrepancy."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_archive_tables(data_dir)
    pb, pa, r_text = t["pb"], t["pa"], t["r_text"]
    bug_confirmed = ("PVDchange.after <- PVD.after" in r_text) and ("PVDa.sum <- PVD.after" in r_text)

    pb_rev = pb.copy()
    for q in ["Q3", "Q5", "Q11", "Q12", "Q13", "Q14"]:
        pb_rev[q] = 8 - pb_rev[q]
    pa_rev = pa.copy()
    for q in ["PVD2", "PVD4", "PVD5", "PVD10", "PVD12", "PVD15"]:
        pa_rev[q] = 8 - pa_rev[q]

    pi_b_cols = ["Q8", "Q12", "Q10", "Q5", "Q14", "Q2", "Q6"]
    ga_b_cols = ["Q7", "Q15", "Q3", "Q9", "Q11", "Q4", "Q1", "Q13"]
    pi_a_cols = [f"PVD{i}" for i in range(1, 8)]
    ga_a_cols = [f"PVD{i}" for i in range(8, 16)]

    r_pi_bug, a_pi_bug = _psychometrics(pa[pi_a_cols])
    r_ga_bug, a_ga_bug = _psychometrics(pa[ga_a_cols])
    r_pi_cor, a_pi_cor = _psychometrics(pa_rev[pi_a_cols])
    r_ga_cor, a_ga_cor = _psychometrics(pa_rev[ga_a_cols])

    pi_bug = _pvd_compare(pb_rev[pi_b_cols].mean(axis=1), pa[pi_a_cols].mean(axis=1))
    ga_bug = _pvd_compare(pb_rev[ga_b_cols].mean(axis=1), pa[ga_a_cols].mean(axis=1))
    pi_cor = _pvd_compare(pb_rev[pi_b_cols].mean(axis=1), pa_rev[pi_a_cols].mean(axis=1))
    ga_cor = _pvd_compare(pb_rev[ga_b_cols].mean(axis=1), pa_rev[ga_a_cols].mean(axis=1))

    pi_f_b, pi_r_b = pb[["Q8", "Q10", "Q2", "Q6"]].mean(axis=1), (8 - pb[["Q12", "Q5", "Q14"]]).mean(axis=1)
    pi_f_a, pi_r_a = pa[["PVD1", "PVD3", "PVD6", "PVD7"]].mean(axis=1), (8 - pa[["PVD2", "PVD4", "PVD5"]]).mean(axis=1)
    pi_bal = _pvd_compare(0.5 * (pi_f_b + pi_r_b), 0.5 * (pi_f_a + pi_r_a))
    pi_fwd = _pvd_compare(pi_f_b, pi_f_a)
    pi_rev_only = _pvd_compare(pi_r_b, pi_r_a)
    pb_fem = pb_rev[pb_rev["Sex"] == "female"]
    pi_fem = _pvd_compare(pb_fem[pi_b_cols].mean(axis=1), pa_rev[pi_a_cols].mean(axis=1))
    ga_fem = _pvd_compare(pb_fem[ga_b_cols].mean(axis=1), pa_rev[ga_a_cols].mean(axis=1))

    return {
        "n_pvd_before": int(len(pb)),
        "n_pvd_after": int(len(pa)),
        "df_pvd_archived": pi_cor["df"],
        "df_pvd_manuscript": 3177,
        "df_pvd_gap": 3177 - pi_cor["df"],
        "bug_confirmed_in_analysis_R": bool(bug_confirmed),
        "pvd_pi_m_before": round(pi_cor["m_before"], 4),
        "pvd_pi_bug_m_after": round(pi_bug["m_after"], 4),
        "pvd_pi_bug_d": round(pi_bug["cohens_d"], 4),
        "pvd_pi_bug_t": round(pi_bug["t_student"], 4),
        "pvd_pi_bug_p": float(f"{pi_bug['p_student']:.4e}"),
        "pvd_pi_bug_alpha": round(a_pi_bug, 4),
        "pvd_pi_bug_mean_r": round(r_pi_bug, 4),
        "pvd_pi_corr_m_after": round(pi_cor["m_after"], 4),
        "pvd_pi_corr_d": round(pi_cor["cohens_d"], 4),
        "pvd_pi_corr_t": round(pi_cor["t_student"], 4),
        "pvd_pi_corr_p": float(f"{pi_cor['p_student']:.4e}"),
        "pvd_pi_corr_alpha": round(a_pi_cor, 4),
        "pvd_pi_corr_mean_r": round(r_pi_cor, 4),
        "pvd_pi_d_shift": round(pi_cor["cohens_d"] - pi_bug["cohens_d"], 4),
        "pvd_pi_balanced_fr_d": round(pi_bal["cohens_d"], 4),
        "pvd_pi_balanced_fr_p": float(f"{pi_bal['p_student']:.4e}"),
        "pvd_pi_fwd_diff": round(pi_fwd["diff"], 4),
        "pvd_pi_fwd_p": round(pi_fwd["p_student"], 4),
        "pvd_pi_rev_diff": round(pi_rev_only["diff"], 4),
        "pvd_pi_rev_p": float(f"{pi_rev_only['p_student']:.4e}"),
        "pvd_pi_female_p": float(f"{pi_fem['p_student']:.4e}"),
        "pvd_ga_m_before": round(ga_cor["m_before"], 4),
        "pvd_ga_bug_m_after": round(ga_bug["m_after"], 4),
        "pvd_ga_bug_d": round(ga_bug["cohens_d"], 4),
        "pvd_ga_bug_t": round(ga_bug["t_student"], 4),
        "pvd_ga_bug_p": round(ga_bug["p_student"], 4),
        "pvd_ga_bug_alpha": round(a_ga_bug, 4),
        "pvd_ga_bug_mean_r": round(r_ga_bug, 4),
        "pvd_ga_corr_m_after": round(ga_cor["m_after"], 4),
        "pvd_ga_corr_d": round(ga_cor["cohens_d"], 4),
        "pvd_ga_corr_t": round(ga_cor["t_student"], 4),
        "pvd_ga_corr_p": float(f"{ga_cor['p_student']:.4e}"),
        "pvd_ga_corr_alpha": round(a_ga_cor, 4),
        "pvd_ga_corr_mean_r": round(r_ga_cor, 4),
        "pvd_ga_d_ratio": round(ga_cor["cohens_d"] / ga_bug["cohens_d"], 2),
        "pvd_ga_female_d": round(ga_fem["cohens_d"], 4),
        "pvd_ga_female_p": float(f"{ga_fem['p_student']:.4e}"),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_archive_tables(data_dir)
    c_rct = audit_rct_randomization_and_anova(_tables=tables)
    c_tost = audit_rct_tost_margins(_tables=tables)
    c_pvd = audit_secondary_pvd_coding_bug(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c_rct, c_tost, c_pvd):
        metrics.update(block)

    n_planned_pair = c_rct["n_spreading"] + c_rct["n_control"]
    n_pvd_total = c_pvd["n_pvd_before"] + c_pvd["n_pvd_after"]

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "rct_messaging": {
                "eligible_n": c_rct["n_ip"],
                "evaluated_n": c_rct["n_ip"],
                "note": "Primary 3-arm messaging RCT (control=409, spreader=355, spreading=340; N=1,104).",
            },
            "rct_planned_pair": {
                "eligible_n": n_planned_pair,
                "evaluated_n": n_planned_pair,
                "note": "Planned TOST equivalence pair: spreading (n=340) vs control (n=409), df=747.",
            },
            "pvd_cross_sectional": {
                "eligible_n": n_pvd_total,
                "evaluated_n": n_pvd_total,
                "note": "Archived PVD cross-sectional comparison: pre-pandemic N=1,382 vs during-pandemic N=1,304 (df=2,684 vs manuscript df=3,177).",
            },
        },
        "model_settings_and_seeds": {
            "alpha": 0.05,
            "estimator": "One-way ANOVA, ANCOVA, Kruskal-Wallis, ML Linear Mixed Model, Student pooled-SD TOST (+/-0.50, +/-0.32, +/-0.17), two-sample Student t",
            "notes": "Fully deterministic analytical estimators with zero stochastic resampling.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_TOST_INTENTION_50_VS_17",
                "label": "IP-Intention worst-of-3 TOST p-value: preregistered +/-0.50 vs post-hoc +/-0.17",
                "assumption_changed": "Tighten TOST equivalence margin from preregistered d=+/-0.50 to post-hoc literature benchmark d=+/-0.17",
                "baseline_value": c_tost["ip_intention_tost50_worst_p"],
                "perturbed_value": c_tost["ip_intention_tost17_worst_p"],
                "delta": round(c_tost["ip_intention_tost17_worst_p"] - c_tost["ip_intention_tost50_worst_p"], 6),
                "baseline_metric_key": "ip_intention_tost50_worst_p",
                "perturbed_metric_key": "ip_intention_tost17_worst_p",
                "p_value": None,
                "n_evaluated": c_rct["n_ip"],
                "direction_preserved": False,
                "note": "Passes decisively at +/-0.50 (p=1.25e-8) and +/-0.32 (p=7.66e-4), but fails equivalence at +/-0.17 (p=0.1281).",
            },
            {
                "check_id": "S2_TOST_BEHAVIOUR_50_VS_17",
                "label": "IP-Behaviour worst-of-3 TOST p-value: preregistered +/-0.50 vs post-hoc +/-0.17",
                "assumption_changed": "Tighten TOST equivalence margin from preregistered d=+/-0.50 to post-hoc literature benchmark d=+/-0.17",
                "baseline_value": c_tost["ip_behaviour_tost50_worst_p"],
                "perturbed_value": c_tost["ip_behaviour_tost17_worst_p"],
                "delta": round(c_tost["ip_behaviour_tost17_worst_p"] - c_tost["ip_behaviour_tost50_worst_p"], 6),
                "baseline_metric_key": "ip_behaviour_tost50_worst_p",
                "perturbed_metric_key": "ip_behaviour_tost17_worst_p",
                "p_value": None,
                "n_evaluated": c_rct["n_ip"],
                "direction_preserved": False,
                "note": "Passes decisively at +/-0.50 (p=1.99e-9) and +/-0.32 (p=2.72e-4), but is inconclusive at +/-0.17 (p=0.0801).",
            },
            {
                "check_id": "S3_PVD_PI_BUG_VS_CORRECTED",
                "label": "PVD Perceived Infectability d: bugged un-reversed PVD.after vs corrected PVDchange.after",
                "assumption_changed": "Use reverse-coded PVDchange.after instead of un-reversed PVD.after (fixing analysis.R lines 325-338)",
                "baseline_value": c_pvd["pvd_pi_bug_d"],
                "perturbed_value": c_pvd["pvd_pi_corr_d"],
                "delta": round(c_pvd["pvd_pi_corr_d"] - c_pvd["pvd_pi_bug_d"], 6),
                "baseline_metric_key": "pvd_pi_bug_d",
                "perturbed_metric_key": "pvd_pi_corr_d",
                "p_value": c_pvd["pvd_pi_corr_p"],
                "p_value_metric_key": "pvd_pi_corr_p",
                "n_evaluated": n_pvd_total,
                "direction_preserved": False,
                "note": "Fixing the reverse-scoring bug flips PVD-PI from -0.2873 to +0.2004 (+0.4877 d shift) and restores alpha from -0.0982 to 0.8601.",
            },
            {
                "check_id": "S4_PVD_GA_BUG_VS_CORRECTED",
                "label": "PVD Germ Aversion d: bugged un-reversed PVD.after vs corrected PVDchange.after",
                "assumption_changed": "Use reverse-coded PVDchange.after instead of un-reversed PVD.after (fixing analysis.R lines 325-338)",
                "baseline_value": c_pvd["pvd_ga_bug_d"],
                "perturbed_value": c_pvd["pvd_ga_corr_d"],
                "delta": round(c_pvd["pvd_ga_corr_d"] - c_pvd["pvd_ga_bug_d"], 6),
                "baseline_metric_key": "pvd_ga_bug_d",
                "perturbed_metric_key": "pvd_ga_corr_d",
                "p_value": c_pvd["pvd_ga_corr_p"],
                "p_value_metric_key": "pvd_ga_corr_p",
                "n_evaluated": n_pvd_total,
                "direction_preserved": True,
                "note": "Fixing the bug increases PVD-GA 18.28-fold from +0.0416 (p=0.2816) to +0.7603 (p=9.45e-81) and restores alpha from -0.0247 to 0.7686.",
            },
            {
                "check_id": "S5_PVD_PI_CORR_VS_BALANCED_FR",
                "label": "PVD Perceived Infectability corrected d: standard mean vs balanced forward/reverse estimator",
                "assumption_changed": "Weight forward-coded and reverse-coded items equally (0.5 each) to check keying asymmetry",
                "baseline_value": c_pvd["pvd_pi_corr_d"],
                "perturbed_value": c_pvd["pvd_pi_balanced_fr_d"],
                "delta": round(c_pvd["pvd_pi_balanced_fr_d"] - c_pvd["pvd_pi_corr_d"], 6),
                "baseline_metric_key": "pvd_pi_corr_d",
                "perturbed_metric_key": "pvd_pi_balanced_fr_d",
                "p_value": c_pvd["pvd_pi_balanced_fr_p"],
                "p_value_metric_key": "pvd_pi_balanced_fr_p",
                "n_evaluated": n_pvd_total,
                "direction_preserved": True,
                "note": "Corrected positive shift holds under balanced forward/reverse weighting (d=+0.2319, p=2.14e-9).",
            },
            {
                "check_id": "S6_PVD_GA_CORR_VS_FEMALE_ONLY",
                "label": "PVD Germ Aversion corrected d: full pre-pandemic baseline vs female-only baseline",
                "assumption_changed": "Restrict pre-pandemic baseline to female respondents to check sex composition sensitivity",
                "baseline_value": c_pvd["pvd_ga_corr_d"],
                "perturbed_value": c_pvd["pvd_ga_female_d"],
                "delta": round(c_pvd["pvd_ga_female_d"] - c_pvd["pvd_ga_corr_d"], 6),
                "baseline_metric_key": "pvd_ga_corr_d",
                "perturbed_metric_key": "pvd_ga_female_d",
                "p_value": c_pvd["pvd_ga_female_p"],
                "p_value_metric_key": "pvd_ga_female_p",
                "n_evaluated": n_pvd_total,
                "direction_preserved": True,
                "note": "Large positive Germ Aversion increase persists against female-only baseline (d=+0.5543, p=2.54e-26).",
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
