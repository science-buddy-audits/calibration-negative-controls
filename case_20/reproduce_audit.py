#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_20.

Audits Bhatia et al., Microorganisms (2025) (PMC12029416; Code Ocean Executable Capsule).
Reads public repository datasets from DATA_DIR (via SCIENCE_BUDDY_DATA_DIR, DATA_DIR,
or ../data/case_20 fallback) and writes flat deterministic metrics to `audit_metrics.json`
and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable `audit_*()` functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import itertools
import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

CASE_ID = "case_20"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_20 data directory from explicit argument, env vars, or local fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            p = Path(env_val)
            if (p / "SARS-CoV-2_wastewater_NCAT").is_dir():
                return p
            if (p / CASE_ID / "SARS-CoV-2_wastewater_NCAT").is_dir():
                return p / CASE_ID
            return p
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _lubridate_round_week(d: pd.Timestamp) -> pd.Timestamp:
    dow_sun = (d.weekday() + 1) % 7
    sun_floor = d - pd.Timedelta(days=dow_sun)
    sun_ceil = sun_floor + pd.Timedelta(days=7)
    return sun_ceil if (d - sun_floor) >= (sun_ceil - d) else sun_floor


def _lubridate_floor_week(d: pd.Timestamp) -> pd.Timestamp:
    dow_sun = (d.weekday() + 1) % 7
    return d - pd.Timedelta(days=dow_sun)


def _lubridate_round_month(d: pd.Timestamp) -> pd.Timestamp:
    m_floor = pd.Timestamp(year=d.year, month=d.month, day=1)
    m_ceil = (
        pd.Timestamp(year=d.year + 1, month=1, day=1)
        if d.month == 12
        else pd.Timestamp(year=d.year, month=d.month + 1, day=1)
    )
    return m_ceil if (d - m_floor) >= (m_ceil - d) else m_floor


def _parse_author_mdy(s: str) -> pd.Timestamp:
    parts = re.split(r"[-/]", str(s).strip())
    a, b, c = int(parts[0]), int(parts[1]), int(parts[2])
    y = 2000 + c if c < 100 else c
    return pd.Timestamp(year=y, month=a, day=b)


def _parse_repaired_date(s: str) -> pd.Timestamp:
    parts = re.split(r"[-/]", str(s).strip())
    a, b, c = int(parts[0]), int(parts[1]), int(parts[2])
    if c in (21, 22):
        return pd.Timestamp(year=2000 + c, month=b, day=a)
    y = 2000 + c if c < 100 else c
    return pd.Timestamp(year=y, month=a, day=b)


def _profiled_reml_lme(y: np.ndarray, x: np.ndarray, groups: np.ndarray) -> dict[str, Any]:
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    X = np.column_stack([np.ones(n), x])
    p = X.shape[1]
    uniq_g, g_idx = np.unique(groups, return_inverse=True)
    m = len(uniq_g)
    g_slices = [np.where(g_idx == k)[0] for k in range(m)]

    def neg_reml_loglik(log_lam: float) -> float:
        lam = np.exp(log_lam)
        XtViX = np.zeros((p, p))
        XtViy = np.zeros(p)
        logdet_V = 0.0
        for idx in g_slices:
            nk = len(idx)
            Xk, yk = X[idx], y[idx]
            c = lam / (1.0 + lam * nk)
            logdet_V += np.log1p(lam * nk)
            sX, sy = Xk.sum(axis=0), yk.sum()
            XtViX += Xk.T @ Xk - c * np.outer(sX, sX)
            XtViy += Xk.T @ yk - c * sX * sy
        beta = np.linalg.solve(XtViX, XtViy)
        r = y - X @ beta
        rtVir = 0.0
        for idx in g_slices:
            rk = r[idx]
            c = lam / (1.0 + lam * len(idx))
            sr = rk.sum()
            rtVir += float(rk @ rk - c * sr * sr)
        sigma2 = max(rtVir / (n - p), 1e-18)
        _, logdet_XtViX = np.linalg.slogdet(XtViX)
        return 0.5 * ((n - p) * np.log(sigma2) + logdet_V + logdet_XtViX)

    res = optimize.minimize_scalar(neg_reml_loglik, bounds=(-25.0, 15.0), method="bounded")
    lam_hat = float(np.exp(res.x)) if res.fun < neg_reml_loglik(-30.0) else 0.0

    XtViX = np.zeros((p, p))
    XtViy = np.zeros(p)
    for idx in g_slices:
        nk = len(idx)
        Xk, yk = X[idx], y[idx]
        c = lam_hat / (1.0 + lam_hat * nk)
        sX, sy = Xk.sum(axis=0), yk.sum()
        XtViX += Xk.T @ Xk - c * np.outer(sX, sX)
        XtViy += Xk.T @ yk - c * sX * sy
    beta = np.linalg.solve(XtViX, XtViy)
    r = y - X @ beta
    rtVir = 0.0
    for idx in g_slices:
        rk = r[idx]
        c = lam_hat / (1.0 + lam_hat * len(idx))
        sr = rk.sum()
        rtVir += float(rk @ rk - c * sr * sr)
    sigma2 = rtVir / (n - p)
    cov_beta = sigma2 * np.linalg.inv(XtViX)
    se = np.sqrt(np.diag(cov_beta))
    df_denom = int(n - m - 1)
    t_stat = float(beta[1] / se[1])
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df_denom))
    return {
        "n": int(n),
        "n_groups": int(m),
        "df_denom": df_denom,
        "coef": float(beta[1]),
        "se": float(se[1]),
        "t_stat": t_stat,
        "p_value": p_val,
    }


def _r_name(s: str) -> str:
    return s.replace(" ", ".").replace("-", ".")


def _load_tables(data_dir: Path | None = None) -> dict[str, Any]:
    inp = resolve_data_dir(data_dir) / "SARS-CoV-2_wastewater_NCAT" / "code" / "input" / "from_ncat"
    rna_raw = pd.read_csv(inp / "SARS-CoV-2_RNA-copies/RNA_copies_2021-2023.txt", sep="\t")
    ccd_raw = pd.read_csv(inp / "campus_clinical-cases/reported-pos-tests_all_2021_byWeek.txt", sep="\t")
    p22 = pd.read_csv(inp / "PMMoV/PMMoV_2022_by-dorm_2024-07-08.txt", sep="\t")
    p23 = pd.read_csv(inp / "PMMoV/PMMoV_2023_by-dorm_2024-07-08.txt", sep="\t")

    dorm_cols = [c for c in rna_raw.columns if c != "date"]
    raw_dates = rna_raw["date"].astype(str).str.strip().tolist()
    author_dates = [_parse_author_mdy(s) for s in raw_dates]
    repaired_dates = [_parse_repaired_date(s) for s in raw_dates]

    def build_rna_long(date_list: list[pd.Timestamp]) -> pd.DataFrame:
        df = rna_raw.copy()
        df["date"] = date_list
        long = df.melt(id_vars=["date"], value_vars=dorm_cols, var_name="dorm", value_name="RNA.copies")
        long["RNA.copies"] = pd.to_numeric(long["RNA.copies"], errors="coerce")
        return long.dropna(subset=["RNA.copies"]).copy()

    return {
        "rna_raw": rna_raw,
        "ccd_raw": ccd_raw,
        "p22": p22,
        "p23": p23,
        "dorm_cols": dorm_cols,
        "raw_dates": raw_dates,
        "author_dates": author_dates,
        "repaired_dates": repaired_dates,
        "rna_auth": build_rna_long(author_dates),
        "rna_rep": build_rna_long(repaired_dates),
    }


def audit_date_integrity(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit mixed-format DD/MM/YY date parsing, reversals, PMMoV overlap, and month-rounding shifts."""
    t = _tables if _tables is not None else _load_tables(data_dir)
    raw_dates = t["raw_dates"]
    author_dates = t["author_dates"]
    repaired_dates = t["repaired_dates"]
    p22 = t["p22"]
    rna_rep = t["rna_rep"]

    n_changed_dates = sum(1 for a, b in zip(author_dates, repaired_dates) if a != b)
    rev_author = sum(1 for i in range(1, len(author_dates)) if author_dates[i] < author_dates[i - 1])
    rev_repaired = sum(1 for i in range(1, len(repaired_dates)) if repaired_dates[i] < repaired_dates[i - 1])
    wkday_author = sum(1 for d in author_dates if d.weekday() < 5)
    wkday_repaired = sum(1 for d in repaired_dates if d.weekday() < 5)

    p22_dts = set(pd.to_datetime(p22["date"].astype(str).str.strip(), format="mixed", dayfirst=False))
    ov_author = len(p22_dts & {d for d in author_dates if d.year == 2022})
    ov_repaired = len(p22_dts & {d for d in repaired_dates if d.year == 2022})

    row_month_shifted = sum(1 for d in repaired_dates if _lubridate_round_month(d).month != d.month)
    obs_month_shifted = int(sum(1 for d in rna_rep["date"] if _lubridate_round_month(d).month != d.month))
    n_outliers_gt1e12 = int((rna_rep["RNA.copies"] > 1e12).sum())

    return {
        "total_date_rows": len(raw_dates),
        "dates_changed_by_repair": n_changed_dates,
        "chronological_reversals_author": rev_author,
        "chronological_reversals_repaired": rev_repaired,
        "weekday_consistency_author": wkday_author,
        "weekday_consistency_repaired": wkday_repaired,
        "pmmov22_overlap_author": ov_author,
        "pmmov22_overlap_repaired": ov_repaired,
        "row_weighted_month_round_shift_pct": round(100.0 * row_month_shifted / len(raw_dates), 2),
        "obs_weighted_month_round_shift_pct": round(100.0 * obs_month_shifted / len(rna_rep), 2),
        "n_rna_nonmissing_obs": int(len(rna_rep)),
        "outliers_gt_1e12": n_outliers_gt1e12,
    }


def audit_factorial_clinical_lme(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit the 32-spec 2^5 factorial decomposition of 2021 dormitory clinical cases vs wastewater RNA."""
    t = _tables if _tables is not None else _load_tables(data_dir)
    ccd_raw = t["ccd_raw"]
    rna_auth = t["rna_auth"]
    rna_rep = t["rna_rep"]

    ccd_dorms = set(ccd_raw["Residence"].astype(str))
    ccd_weeks = [c for c in ccd_raw.columns if c != "Residence"]

    def norm_dorm(s: str) -> str:
        s = str(s).strip()
        if s in ccd_dorms:
            return s
        s_dot = re.sub(r"[^A-Za-z0-9_]", ".", s)
        return s_dot if s_dot in ccd_dorms else s

    def build_ccd_long(zero_fill: bool) -> pd.DataFrame:
        df = ccd_raw.copy()
        if zero_fill:
            df[ccd_weeks] = df[ccd_weeks].fillna(0.0)
        long = df.melt(id_vars=["Residence"], value_vars=ccd_weeks, var_name="week", value_name="clinical.cases")
        long = long.rename(columns={"Residence": "dorm"})
        long["dorm"] = long["dorm"].astype(str).str.strip()
        long["week"] = pd.to_datetime(long["week"])
        long["clinical.cases"] = pd.to_numeric(long["clinical.cases"], errors="coerce")
        return long if zero_fill else long.dropna(subset=["clinical.cases"])

    ccd_zero = build_ccd_long(zero_fill=True)
    ccd_drop = build_ccd_long(zero_fill=False)

    matrix_results: list[dict[str, Any]] = []
    for date_mode, week_mode, agg_mode, zero_fill, scale_mode in itertools.product(
        ["author", "repaired"], ["round", "floor"], ["max", "mean"], [True, False], ["raw", "log10"]
    ):
        miss_lbl = "zero" if zero_fill else "drop"
        spec_id = f"{date_mode}_{week_mode}_{agg_mode}_{miss_lbl}_{scale_mode}"
        rna_df = (rna_auth if date_mode == "author" else rna_rep).copy()
        rna_df["dorm"] = rna_df["dorm"].map(norm_dorm)
        rna_df["week"] = rna_df["date"].map(_lubridate_round_week if week_mode == "round" else _lubridate_floor_week)
        wk = (
            rna_df.groupby(["dorm", "week"], as_index=False)["RNA.copies"].max()
            if agg_mode == "max"
            else rna_df.groupby(["dorm", "week"], as_index=False)["RNA.copies"].mean()
        )
        ccd_df = ccd_zero if zero_fill else ccd_drop
        m = wk.merge(ccd_df, on=["dorm", "week"], how="inner").dropna(subset=["RNA.copies", "clinical.cases"])
        if scale_mode == "log10":
            m = m[m["RNA.copies"] > 0].copy()
            x_val = np.log10(m["RNA.copies"].to_numpy(dtype=float))
        else:
            x_val = m["RNA.copies"].to_numpy(dtype=float)
        y_val = m["clinical.cases"].to_numpy(dtype=float)
        rho, sp_p = stats.spearmanr(x_val, y_val)
        lme = _profiled_reml_lme(y_val, x_val, m["dorm"].to_numpy())
        matrix_results.append(
            {
                "spec_id": spec_id,
                "date_mode": date_mode,
                "rna_scale": scale_mode,
                "n": lme["n"],
                "n_dorms": lme["n_groups"],
                "spearman_rho": round(float(rho), 6),
                "spearman_rho2": round(float(rho**2), 6),
                "spearman_p": float(sp_p),
                "lme_coef": lme["coef"],
                "lme_se": lme["se"],
                "lme_t": round(lme["t_stat"], 5),
                "lme_df": lme["df_denom"],
                "lme_p": round(lme["p_value"], 6),
            }
        )

    # Separate statsmodels MixedLM (REML asymptotic z) comparison on Rev. 1 spec
    sm_comp: dict[str, dict[str, Any]] = {}
    for scale_mode in ("raw", "log10"):
        rna_df = rna_rep.copy()
        rna_df["dorm"] = rna_df["dorm"].map(norm_dorm)
        rna_df["week"] = rna_df["date"].map(_lubridate_floor_week)
        wk = rna_df.groupby(["dorm", "week"], as_index=False)["RNA.copies"].mean()
        m = wk.merge(ccd_drop, on=["dorm", "week"], how="inner").dropna(subset=["RNA.copies", "clinical.cases"])
        if scale_mode == "log10":
            m = m[m["RNA.copies"] > 0].copy()
            m["x_var"] = np.log10(m["RNA.copies"])
        else:
            m["x_var"] = m["RNA.copies"]
        m["y_var"] = m["clinical.cases"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sm_fit = smf.mixedlm("y_var ~ x_var", data=m, groups=m["dorm"]).fit(reml=True)
        sm_comp[scale_mode] = {
            "n": int(len(m)),
            "converged": bool(sm_fit.converged),
            "coef": float(sm_fit.params["x_var"]),
            "se": float(sm_fit.bse["x_var"]),
            "z_stat": round(float(sm_fit.tvalues["x_var"]), 5),
            "p_value_z": round(float(sm_fit.pvalues["x_var"]), 6),
        }

    by_id = {r["spec_id"]: r for r in matrix_results}
    key_map = {
        "author_faithful_raw": "author_round_max_zero_raw",
        "date_only_repair_raw": "repaired_round_max_zero_raw",
        "author_scale_only_log10": "author_round_max_zero_log10",
        "date_and_scale_log10": "repaired_round_max_zero_log10",
        "rev1_profiled_reml_raw": "repaired_floor_mean_drop_raw",
        "rev1_profiled_reml_log10": "repaired_floor_mean_drop_log10",
    }

    out: dict[str, Any] = {
        "factorial_matrix_n_specs": len(matrix_results),
        "factorial_raw_min_lme_p": min(r["lme_p"] for r in matrix_results if r["rna_scale"] == "raw"),
        "factorial_raw_max_lme_p": max(r["lme_p"] for r in matrix_results if r["rna_scale"] == "raw"),
        "factorial_log10_min_lme_p": min(r["lme_p"] for r in matrix_results if r["rna_scale"] == "log10"),
        "factorial_log10_max_lme_p": max(r["lme_p"] for r in matrix_results if r["rna_scale"] == "log10"),
        "factorial_lme_p_raw_author": [r["lme_p"] for r in matrix_results if r["rna_scale"] == "raw" and r["date_mode"] == "author"],
        "factorial_lme_p_raw_repaired": [r["lme_p"] for r in matrix_results if r["rna_scale"] == "raw" and r["date_mode"] == "repaired"],
        "factorial_lme_p_log10_author": [r["lme_p"] for r in matrix_results if r["rna_scale"] == "log10" and r["date_mode"] == "author"],
        "factorial_lme_p_log10_repaired": [r["lme_p"] for r in matrix_results if r["rna_scale"] == "log10" and r["date_mode"] == "repaired"],
    }
    for prefix, sid in key_map.items():
        r = by_id[sid]
        out[f"{prefix}_n"] = r["n"]
        out[f"{prefix}_n_dorms"] = r["n_dorms"]
        out[f"{prefix}_spearman_rho"] = r["spearman_rho"]
        out[f"{prefix}_spearman_rho2"] = r["spearman_rho2"]
        out[f"{prefix}_spearman_p"] = r["spearman_p"]
        out[f"{prefix}_lme_coef"] = r["lme_coef"]
        out[f"{prefix}_lme_se"] = r["lme_se"]
        out[f"{prefix}_lme_t"] = r["lme_t"]
        out[f"{prefix}_lme_df"] = r["lme_df"]
        out[f"{prefix}_lme_p"] = r["lme_p"]

    for scale_mode in ("raw", "log10"):
        sc = sm_comp[scale_mode]
        out[f"rev1_sm_{scale_mode}_n"] = sc["n"]
        out[f"rev1_sm_{scale_mode}_converged"] = sc["converged"]
        out[f"rev1_sm_{scale_mode}_coef"] = sc["coef"]
        out[f"rev1_sm_{scale_mode}_z"] = sc["z_stat"]
        out[f"rev1_sm_{scale_mode}_p_z"] = sc["p_value_z"]
    return out


def audit_grab_vs_composite(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit Grab vs 24-h Composite wastewater SARS-CoV-2 concordance and PMMoV normalization."""
    t = _tables if _tables is not None else _load_tables(data_dir)
    rna_raw = t["rna_raw"]
    dorm_cols = t["dorm_cols"]
    repaired_dates = t["repaired_dates"]
    p22 = t["p22"]
    p23 = t["p23"]

    rna_w = rna_raw.copy()
    for c in dorm_cols:
        rna_w[c] = pd.to_numeric(rna_w[c], errors="coerce")
    rna_w = rna_w.rename(columns={c: _r_name(c) for c in dorm_cols})
    dorms_r = [_r_name(c) for c in dorm_cols]
    grab_dorms = [c for c in dorms_r if not c.endswith(".AS")]
    rna_w["dt_fix"] = repaired_dates

    p22_c = p22[[c for c in p22.columns if "Aggie.V6" not in c]].copy()
    p22_c.columns = [c.replace("-", ".") for c in p22_c.columns]
    p23_c = p23.copy()
    p23_c.columns = [c.replace("-", ".") for c in p23_c.columns]
    p_long = pd.concat([p22_c, p23_c], ignore_index=True).melt(id_vars="date", var_name="dr", value_name="val")
    p_long["val"] = pd.to_numeric(p_long["val"], errors="coerce")
    p_long["dt"] = pd.to_datetime(p_long["date"].astype(str).str.strip(), format="mixed", dayfirst=False)
    p_long["dorm"] = p_long["dr"].str.replace(r"\.rep[123]$", "", regex=True)
    pmm_w = (
        p_long.groupby(["dt", "dorm"], as_index=False)["val"]
        .median()
        .pivot(index="dt", columns="dorm", values="val")
        .reset_index()
    )

    out: dict[str, Any] = {}
    for slug, nm, g, a in [
        ("av4", "Aggie.V4", "Aggie.V4", "Aggie.V4.AS"),
        ("barbee", "Barbee", "Barbee", "Barbee.AS"),
    ]:
        other = [d for d in grab_dorms if d != nm]
        sub = rna_w[["dt_fix", g, a] + other].copy()
        sub["camp"] = np.log10(sub[other]).median(axis=1)
        sub = sub[["dt_fix", g, a, "camp"]].dropna()
        rho, p = stats.spearmanr(sub[g], sub[a])
        sub_no = sub[(sub[g] < 1e12) & (sub[a] < 1e12)]
        X = sm.add_constant(sub_no[["camp"]])
        pr, pp = stats.pearsonr(
            sm.OLS(np.log10(sub_no[g]), X).fit().resid, sm.OLS(np.log10(sub_no[a]), X).fit().resid
        )
        m_pm = (
            sub[["dt_fix", g, a]]
            .merge(pmm_w[["dt", g, a]], left_on="dt_fix", right_on="dt", suffixes=("_s", "_p"))
            .dropna()
        )
        rt, pt = stats.spearmanr(m_pm[g + "_s"] / m_pm[g + "_p"], m_pm[a + "_s"] / m_pm[a + "_p"])
        out[f"{slug}_n_raw"] = int(len(sub))
        out[f"{slug}_raw_rho"] = round(float(rho), 4)
        out[f"{slug}_raw_rho2"] = round(float(rho**2), 4)
        out[f"{slug}_raw_p"] = float(p)
        out[f"{slug}_n_partial_lt1e12"] = int(len(sub_no))
        out[f"{slug}_partial_r"] = round(float(pr), 4)
        out[f"{slug}_partial_p"] = float(pp)
        out[f"{slug}_n_pmmov_true_ratio"] = int(len(m_pm))
        out[f"{slug}_pmmov_true_ratio_rho2"] = round(float(rt**2), 4)
        out[f"{slug}_pmmov_true_ratio_p"] = float(pt)
    return out


def audit_dormitory_anova(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit unadjusted 1-way vs date-adjusted across-dormitory ANOVA on log10(RNA)."""
    t = _tables if _tables is not None else _load_tables(data_dir)
    rl_fix = t["rna_rep"].copy()
    rl_fix["dorm_r"] = rl_fix["dorm"].map(_r_name)
    rl_fix["log10"] = np.log10(rl_fix["RNA.copies"])
    rl_fix["dt_str"] = rl_fix["date"].dt.strftime("%Y-%m-%d")
    grab_all = rl_fix[~rl_fix["dorm_r"].str.endswith(".AS")].copy()
    f_1w, p_1w = stats.f_oneway(*[g["log10"].values for _, g in grab_all.groupby("dorm_r")])
    grab_no = grab_all[grab_all["RNA.copies"] < 1e12].copy()
    a_df_no = sm.stats.anova_lm(smf.ols("log10 ~ C(dt_str) + C(dorm_r)", data=grab_no).fit(), typ=1)
    return {
        "dorm_unadjusted_1way_f": round(float(f_1w), 4),
        "dorm_unadjusted_1way_p": round(float(p_1w), 4),
        "n_grab_all": int(len(grab_all)),
        "dorm_date_adjusted_lt1e12_f": round(float(a_df_no.loc["C(dorm_r)", "F"]), 4),
        "dorm_date_adjusted_lt1e12_p": float(a_df_no.loc["C(dorm_r)", "PR(>F)"]),
        "n_grab_lt1e12": int(len(grab_no)),
    }


def audit_seasonal_and_year_shift(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit manuscript-aligned Jan-Apr Spring / May-Jul Summer / Aug-Dec Fall shifts and 2021 vs 2022 jump."""
    t = _tables if _tables is not None else _load_tables(data_dir)
    rl_fix = t["rna_rep"].copy()
    rl_fix["log10"] = np.log10(rl_fix["RNA.copies"])

    def assign_sem(d: pd.Timestamp) -> str:
        if d.month <= 4:
            return "Spring"
        if d.month <= 7:
            return "Summer"
        return "Fall"

    rl_pos = rl_fix[rl_fix["RNA.copies"] > 0].copy()
    rl_pos["year"] = rl_pos["date"].dt.year
    rl_pos["semester"] = rl_pos["date"].map(assign_sem)

    out: dict[str, Any] = {}
    for (yr, sem), grp in rl_pos.groupby(["year", "semester"]):
        lvals = grp["log10"].to_numpy()
        key_base = f"sem_{int(yr)}_{sem.lower()}"
        out[f"{key_base}_n"] = int(len(lvals))
        out[f"{key_base}_geom_mean"] = round(float(10 ** np.mean(lvals)), 2)
        out[f"{key_base}_mean_log10"] = round(float(np.mean(lvals)), 4)

    x21, x22 = rl_pos[rl_pos["year"] == 2021]["log10"], rl_pos[rl_pos["year"] == 2022]["log10"]
    batch_diff = float(x22.mean() - x21.mean())
    batch_p = float(stats.mannwhitneyu(x21, x22).pvalue)
    sp21 = rl_pos[(rl_pos["year"] == 2021) & (rl_pos["semester"] == "Spring")]["log10"]
    sp22 = rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == "Spring")]["log10"]
    sp_shift = float(sp22.mean() - sp21.mean())
    sp_shift_p = float(stats.mannwhitneyu(sp21, sp22).pvalue)

    kw21 = stats.kruskal(
        *[rl_pos[(rl_pos["year"] == 2021) & (rl_pos["semester"] == s)]["log10"] for s in ("Spring", "Summer", "Fall")]
    )
    kw22 = stats.kruskal(
        *[rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == s)]["log10"] for s in ("Spring", "Summer", "Fall")]
    )
    p_sp_su_22 = float(
        stats.mannwhitneyu(
            rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == "Spring")]["log10"],
            rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == "Summer")]["log10"],
        ).pvalue
    )
    p_sp_fa_22 = float(
        stats.mannwhitneyu(
            rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == "Spring")]["log10"],
            rl_pos[(rl_pos["year"] == 2022) & (rl_pos["semester"] == "Fall")]["log10"],
        ).pvalue
    )

    out.update(
        {
            "overall_2022_minus_2021_log10": round(batch_diff, 4),
            "overall_2022_vs_2021_fold": round(float(10**batch_diff), 1),
            "overall_2022_vs_2021_p": batch_p,
            "spring_2022_minus_2021_log10": round(sp_shift, 4),
            "spring_2022_vs_2021_fold": round(float(10**sp_shift), 1),
            "spring_2022_vs_2021_p": sp_shift_p,
            "kw_2021_p": round(float(kw21.pvalue), 6),
            "kw_2022_p": float(kw22.pvalue),
            "mw_2022_spring_vs_summer_p": p_sp_su_22,
            "mw_2022_spring_vs_fall_p": round(p_sp_fa_22, 4),
        }
    )
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_tables(data_dir)
    c_date = audit_date_integrity(_tables=tables)
    c_lme = audit_factorial_clinical_lme(_tables=tables)
    c_grab = audit_grab_vs_composite(_tables=tables)
    c_dorm = audit_dormitory_anova(_tables=tables)
    c_seas = audit_seasonal_and_year_shift(_tables=tables)

    metrics: dict[str, Any] = {}
    for blk in (c_date, c_lme, c_grab, c_dorm, c_seas):
        metrics.update(blk)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "date_rows_2021_2023": {
                "eligible_n": c_date["total_date_rows"],
                "evaluated_n": c_date["total_date_rows"],
                "note": "148 sampling date rows in RNA_copies_2021-2023.txt (48 two-digit-year DD/MM/YY rows misparsed by lubridate::mdy()).",
            },
            "grab_vs_composite_av4": {
                "eligible_n": c_grab["av4_n_raw"],
                "evaluated_n": c_grab["av4_n_raw"],
                "note": "Paired Grab vs 24-h Composite sampling dates at Aggie Village 4 (62 dates <1e12 for partial r; 53 common PMMoV dates).",
            },
            "weekly_clinical_2021_repaired": {
                "eligible_n": c_lme["author_faithful_raw_n"],
                "evaluated_n": c_lme["date_only_repair_raw_n"],
                "note": "2021 weekly dormitory-case panel across 11 dormitories (209 author-date dorm-weeks; 191 after date-only repair; 59 under drop-NA floor-week mean).",
            },
            "dormitory_grab_observations": {
                "eligible_n": c_dorm["n_grab_all"],
                "evaluated_n": c_dorm["n_grab_lt1e12"],
                "note": "Grab-sample positive log10(RNA) observations across 11 dormitories (933 total; 921 excluding >=1e12 copies/L outliers).",
            },
            "spring_2021_vs_2022_positive": {
                "eligible_n": c_seas["sem_2021_spring_n"] + c_seas["sem_2022_spring_n"],
                "evaluated_n": c_seas["sem_2021_spring_n"] + c_seas["sem_2022_spring_n"],
                "note": "Positive SARS-CoV-2 wastewater readings across sampling methods in Jan-Apr Spring 2021 (n=91) vs Jan-Apr Spring 2022 (n=183).",
            },
        },
        "model_settings_and_seeds": {
            "estimator": "Exact 1D profiled REML random-intercept LME (df = N - n_dorms - 1), statsmodels MixedLM REML asymptotic z, Spearman rank correlation, Type-I date-adjusted ANOVA, Kruskal-Wallis / Mann-Whitney U",
            "alpha": 0.05,
            "notes": "Complete deterministic 32-specification (2^5) factorial grid over date_mode x week_binning x weekly_agg x missing_clinical x rna_scale; no stochastic resampling.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_DATE_REPAIR_REVERSALS",
                "label": "Chronological date reversals: Author mdy() vs repaired DD/MM/YY",
                "assumption_changed": "Repair 48 two-digit-year DD/MM/YY rows instead of applying lubridate::mdy() uniformly",
                "baseline_value": float(c_date["chronological_reversals_author"]),
                "perturbed_value": float(c_date["chronological_reversals_repaired"]),
                "delta": round(float(c_date["chronological_reversals_repaired"] - c_date["chronological_reversals_author"]), 6),
                "baseline_metric_key": "chronological_reversals_author",
                "perturbed_metric_key": "chronological_reversals_repaired",
                "p_value": None,
                "n_evaluated": c_date["total_date_rows"],
                "direction_preserved": False,
                "note": "Date repair eliminates all 29 chronological reversals (29 -> 0) and raises 2022 PMMoV overlap from 42 to 60.",
            },
            {
                "check_id": "S2_LME_DATE_ONLY_REPAIR_RAW",
                "label": "2021 LME raw-scale p-value: Author dates vs date-only repair",
                "assumption_changed": "Repair the 48 misparsed dates while holding week rounding, max aggregation, zero-fill, and raw RNA scale fixed",
                "baseline_value": c_lme["author_faithful_raw_lme_p"],
                "perturbed_value": c_lme["date_only_repair_raw_lme_p"],
                "delta": round(c_lme["date_only_repair_raw_lme_p"] - c_lme["author_faithful_raw_lme_p"], 6),
                "baseline_metric_key": "author_faithful_raw_lme_p",
                "perturbed_metric_key": "date_only_repair_raw_lme_p",
                "p_value": None,
                "n_evaluated": c_lme["date_only_repair_raw_n"],
                "direction_preserved": True,
                "note": "Date-only repair preserves the authors' raw-scale LME null (p = 0.704570 -> 0.714655).",
            },
            {
                "check_id": "S3_LME_RAW_TO_LOG10_SCALE",
                "label": "2021 LME p-value: Author raw scale vs log10 RNA scale (author dates)",
                "assumption_changed": "Transform predictor from raw RNA copies/L to log10(RNA copies/L) while keeping author dates and aggregation fixed",
                "baseline_value": c_lme["author_faithful_raw_lme_p"],
                "perturbed_value": c_lme["author_scale_only_log10_lme_p"],
                "delta": round(c_lme["author_scale_only_log10_lme_p"] - c_lme["author_faithful_raw_lme_p"], 6),
                "baseline_metric_key": "author_faithful_raw_lme_p",
                "perturbed_metric_key": "author_scale_only_log10_lme_p",
                "p_value": c_lme["author_scale_only_log10_lme_p"],
                "p_value_metric_key": "author_scale_only_log10_lme_p",
                "n_evaluated": c_lme["author_scale_only_log10_n"],
                "direction_preserved": False,
                "note": "Switching to log10(RNA) alone flips LME significance from p=0.704570 to p=9.0e-6 (and 2.0e-6 with repaired dates).",
            },
            {
                "check_id": "S4_GRAB_COMP_PMMOV_NORMALIZATION",
                "label": "Aggie Village 4 Grab vs Composite rho^2: Raw vs true SARS/PMMoV ratio",
                "assumption_changed": "Normalize SARS-CoV-2 RNA by PMMoV (true ratio on repaired dates) instead of raw concentration",
                "baseline_value": c_grab["av4_raw_rho2"],
                "perturbed_value": c_grab["av4_pmmov_true_ratio_rho2"],
                "delta": round(c_grab["av4_pmmov_true_ratio_rho2"] - c_grab["av4_raw_rho2"], 6),
                "baseline_metric_key": "av4_raw_rho2",
                "perturbed_metric_key": "av4_pmmov_true_ratio_rho2",
                "p_value": c_grab["av4_pmmov_true_ratio_p"],
                "p_value_metric_key": "av4_pmmov_true_ratio_p",
                "n_evaluated": c_grab["av4_n_pmmov_true_ratio"],
                "direction_preserved": True,
                "note": "True SARS/PMMoV normalization does not improve Grab-vs-Composite concordance (0.8466 -> 0.8153).",
            },
            {
                "check_id": "S5_DORM_ANOVA_DATE_ADJUSTMENT",
                "label": "Across-dormitory log10(RNA) ANOVA F-stat: Unadjusted vs date-adjusted (<1e12)",
                "assumption_changed": "Add sampling-date fixed effects and exclude >=1e12 copies/L outliers (N=933 -> 921)",
                "baseline_value": c_dorm["dorm_unadjusted_1way_f"],
                "perturbed_value": c_dorm["dorm_date_adjusted_lt1e12_f"],
                "delta": round(c_dorm["dorm_date_adjusted_lt1e12_f"] - c_dorm["dorm_unadjusted_1way_f"], 6),
                "baseline_metric_key": "dorm_unadjusted_1way_f",
                "perturbed_metric_key": "dorm_date_adjusted_lt1e12_f",
                "p_value": c_dorm["dorm_date_adjusted_lt1e12_p"],
                "p_value_metric_key": "dorm_date_adjusted_lt1e12_p",
                "n_evaluated": c_dorm["n_grab_lt1e12"],
                "direction_preserved": False,
                "note": "Controlling for sampling date and extreme outliers reveals highly significant across-dormitory heterogeneity (F=0.8614 -> 4.8256, p=9.26e-7).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    (CASE_DIR / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (CASE_DIR / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json for {CASE_ID}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
