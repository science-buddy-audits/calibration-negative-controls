#!/usr/bin/env python3
"""Independent offline audit reproduction script for Wave 2 case_17.

Audits Sinha et al., Cancer Research (2022) (PMC9177633, ruppinlab/Immune_determinant_for_power_of_TMB).
Reads staged public datasets from DATA_DIR (default: `../data/case_17`) and writes flat
deterministic numeric metrics to `audit_metrics.json` and safe aggregate summaries to
`intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

CASE_ID = "case_17"
CASE_DIR = Path(__file__).resolve().parent
COMBOS_15 = [cb for k in range(1, 5) for cb in combinations(range(4), k)]
TIE_DECIMALS = 12
EXCEEDANCE_TOL = 1e-12


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_17 data directory respecting env overrides and fallbacks."""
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


def _fit_cox_safe(df: pd.DataFrame, dcol: str, ecol: str, init_pen: float = 0.0) -> CoxPHFitter | None:
    for pen in list(dict.fromkeys([init_pen, 0.01, 0.1])):
        try:
            return CoxPHFitter(penalizer=pen).fit(df, duration_col=dcol, event_col=ecol)
        except Exception:
            continue
    return None


def _parse_age_ord(series: pd.Series) -> pd.Series:
    amap = {
        "<30": 25.0, "<31": 25.0, "31-50": 40.5, "50-60": 55.0,
        "51-60": 55.5, "61-70": 65.5, ">70": 75.0, ">71": 76.0,
    }

    def conv(v: Any) -> float:
        if pd.isna(v):
            return np.nan
        s = str(v).strip()
        if s in amap:
            return amap[s]
        try:
            return float(s)
        except Exception:
            return np.nan

    out = series.map(conv)
    return out.fillna(out.median() if out.notna().any() else 60.0)


def _load_joo(base: Path, msk: pd.DataFrame, fix_nsclc: bool = False) -> pd.DataFrame:
    raw = pd.read_csv(base / "data" / "immune_factors_response_joo_v2.csv", index_col=0).apply(
        pd.to_numeric, errors="coerce"
    )
    f1 = 18.0 / 49.0
    raw["COAD"] = raw["COAD_MSI"] * f1 + raw["COAD_MSS"] * (1.0 - f1)
    # Author script s0_Build_Immune_matrix.Rmd L83 uses 0.5*LUAD + 0.5*LUAD instead of LUAD+LUSC
    raw["NSCLC"] = 0.5 * (raw["LUAD"] + raw["LUSC"]) if fix_nsclc else raw["LUAD"]
    df = raw.T
    sex_ct = pd.crosstab(msk["Cancer_Type_acronym"], msk["Sex"])
    df["sex"] = np.nan
    for ct in sex_ct.index:
        if ct in df.index and sex_ct.loc[ct, "Female"] > 0:
            df.loc[ct, "sex"] = sex_ct.loc[ct, "Male"] / sex_ct.loc[ct, "Female"]
    if "ORR" in df.columns:
        df = df.drop(columns=["ORR"])
    keep = [c for c in df.columns if (df[c].fillna(0) != 0).sum() > 8]
    return df[keep]


def _compute_power(msk: pd.DataFrame, cutoff_fn: Any, adj: bool = False, continuous: bool = False) -> pd.DataFrame:
    df = msk.copy()
    df["tmb_x"] = cutoff_fn(df)
    rows = []
    for ct, g in df.groupby("Cancer_Type_acronym"):
        r: dict[str, Any] = {"ct": ct, "n": len(g)}
        for nm, dc, ec in [
            ("os", "Overall_survival_months", "Overall_survival_status"),
            ("pfs", "PFS_months", "PFS_status"),
        ]:
            cols = [dc, ec, "tmb_x"] + (["Age", "Sex", "stage", "year_in_ici"] if adj else [])
            sub = g[cols].dropna(subset=[dc, ec, "tmb_x"]).copy()
            r[f"{nm}_n"] = len(sub)
            r[f"{nm}_hi"] = int((sub["tmb_x"] == 1).sum()) if not continuous else len(sub)
            ok = (continuous and sub["tmb_x"].std() > 0 and sub[ec].sum() > 0) or (
                not continuous and sub["tmb_x"].nunique() == 2 and sub[ec].sum() > 0
            )
            if ok:
                if adj:
                    sub["age_ord"] = _parse_age_ord(sub["Age"])
                    sub["sex_m"] = (sub["Sex"] == "Male").astype(float)
                    sub["stg_iv"] = (sub["stage"] == "IV").astype(float)
                    sub["stg_na"] = sub["stage"].isna().astype(float)
                    yr = pd.get_dummies(sub["year_in_ici"].astype(str), drop_first=True, dtype=float)
                    X = pd.concat([sub[[dc, ec, "tmb_x", "age_ord", "sex_m", "stg_iv", "stg_na"]], yr], axis=1)
                    X = X.loc[:, X.nunique() > 1]
                else:
                    X = sub[[dc, ec, "tmb_x"]]
                cph = _fit_cox_safe(X, dc, ec, init_pen=0.01 if adj else 0.0)
                if cph is not None and "tmb_x" in cph.params_.index:
                    b = float(cph.params_["tmb_x"])
                    r[f"{nm}_hr"], r[f"{nm}_pot"], r[f"{nm}_nl"] = float(np.exp(b)), float(np.exp(-b)), -b
                    r[f"{nm}_se"] = float(cph.standard_errors_["tmb_x"])
                    r[f"{nm}_pwald"] = float(cph.summary.loc["tmb_x", "p"])
                else:
                    r[f"{nm}_hr"] = r[f"{nm}_pot"] = r[f"{nm}_nl"] = r[f"{nm}_se"] = r[f"{nm}_pwald"] = np.nan
                if not continuous:
                    g1, g0 = sub[sub["tmb_x"] == 1], sub[sub["tmb_x"] == 0]
                    r[f"{nm}_plr"] = float(logrank_test(g1[dc], g0[dc], g1[ec], g0[ec]).p_value)
            else:
                r[f"{nm}_hr"] = r[f"{nm}_pot"] = r[f"{nm}_nl"] = r[f"{nm}_se"] = r[f"{nm}_pwald"] = r[f"{nm}_plr"] = np.nan
        sub_o = g[["ORR", "tmb_x"]].dropna()
        if not continuous and len(sub_o) > 0 and sub_o["tmb_x"].nunique() == 2:
            a = int(((sub_o["tmb_x"] == 1) & (sub_o["ORR"] == "Yes")).sum())
            b = int(((sub_o["tmb_x"] == 1) & (sub_o["ORR"] == "No")).sum())
            c = int(((sub_o["tmb_x"] == 0) & (sub_o["ORR"] == "Yes")).sum())
            d_cnt = int(((sub_o["tmb_x"] == 0) & (sub_o["ORR"] == "No")).sum())
            orv, pf = stats.fisher_exact([[a, b], [c, d_cnt]])
            r["orr_or"], r["orr_p"] = float(orv), float(pf)
        else:
            r["orr_or"] = r["orr_p"] = np.nan
        rows.append(r)
    return pd.DataFrame(rows).set_index("ct")


def _loocv_ols(X: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    n = len(y)
    preds = np.zeros(n)
    for i in range(n):
        m = np.arange(n) != i
        Xm = np.column_stack([np.ones(m.sum()), X[m]])
        beta, _, _, _ = np.linalg.lstsq(Xm, y[m], rcond=None)
        preds[i] = float(np.concatenate([[1.0], X[i]]) @ beta)
    rho, ps = stats.spearmanr(preds, y)
    r2 = 1.0 - np.sum((y - preds) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(rho), float(ps), float(r2)


def _fast_loo_stats(Xs: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    Xd = np.column_stack([np.ones(len(y)), Xs])
    H = Xd @ np.linalg.pinv(Xd)
    eloo = (y - H @ y) / np.maximum(1.0 - np.diag(H), 1e-12)
    preds = y - eloo
    r2 = float(1.0 - np.sum(eloo**2) / np.sum((y - y.mean()) ** 2))
    if np.std(preds) == 0 or np.std(y) == 0:
        return 0.0, r2
    rho = stats.spearmanr(preds, y)[0]
    return (float(rho) if np.isfinite(rho) else 0.0), r2


def _faithful_author_select(
    X_sub: np.ndarray,
    ep_vals: dict[str, np.ndarray],
    tie_decimals: int | None = TIE_DECIMALS,
) -> tuple[np.ndarray, tuple[int, ...], float, float, int, int]:
    """Manuscript-aligned reconstruction of Sinha et al. (Cancer Research 2022) joint feature selection."""
    n_feat = X_sub.shape[1]
    active = np.array(
        [np.all(np.isfinite(X_sub[:, j])) and np.std(X_sub[:, j]) > 0 for j in range(n_feat)],
        dtype=bool,
    )
    rank_cols: list[np.ndarray] = []
    n_split_tie_entries = 0
    for nm in ("os", "pfs", "orr"):
        y_all = ep_vals[f"{nm}_pot"]
        p_all = ep_vals[f"{nm}_p"]
        idx_all = np.where(np.isfinite(y_all))[0]
        if len(idx_all) < 3:
            continue
        valid_p = np.isfinite(p_all[idx_all])
        if valid_p.all():
            qs = multipletests(p_all[idx_all], method="fdr_bh")[1]
            idx_sig = idx_all[qs < 0.1]
        else:
            idx_sig = np.array([], dtype=int)
        for idx in (idx_all, idx_sig):
            if len(idx) < 3:
                continue
            yv = y_all[idx]
            if np.std(yv) == 0:
                continue
            Xm = X_sub[idx]
            yr = stats.rankdata(yv)
            yr_c = yr - yr.mean()
            yr_n = yr_c / np.linalg.norm(yr_c)
            Xr = np.apply_along_axis(stats.rankdata, 0, Xm)
            Xr_c = Xr - Xr.mean(0)
            norms_s = np.linalg.norm(Xr_c, axis=0)
            corrs_s = np.where(
                active & (norms_s > 0),
                (Xr_c / np.where(norms_s > 0, norms_s, 1.0)).T @ yr_n,
                np.nan,
            )
            yc = yv - yv.mean()
            yn = yc / np.linalg.norm(yc)
            Xc = Xm - Xm.mean(0)
            norms_p = np.linalg.norm(Xc, axis=0)
            corrs_p = np.where(
                active & (norms_p > 0),
                (Xc / np.where(norms_p > 0, norms_p, 1.0)).T @ yn,
                np.nan,
            )
            for corrs in (corrs_s, corrs_p):
                valid = np.isfinite(corrs)
                r = np.full(n_feat, np.nan)
                if valid.any():
                    cv = corrs[valid]
                    if tie_decimals is not None:
                        cv_use = np.round(cv, tie_decimals)
                        r_raw = stats.rankdata(cv, method="average")
                        r_rnd = stats.rankdata(cv_use, method="average")
                        n_split_tie_entries += int(np.sum(r_raw != r_rnd))
                        r[valid] = r_rnd
                    else:
                        r[valid] = stats.rankdata(cv, method="average")
                rank_cols.append(r)

    if not rank_cols:
        raise ValueError("No valid endpoint correlation analyses available in fold.")
    rank_mat = np.vstack(rank_cols)
    avg_rank = np.full(n_feat, np.nan)
    for j in range(n_feat):
        col = rank_mat[:, j]
        if np.any(np.isfinite(col)):
            avg_rank[j] = float(np.nanmean(col))
    valid_idx = np.where(np.isfinite(avg_rank))[0]
    if len(valid_idx) < 4:
        raise ValueError("Fewer than 4 valid ranked immune features available.")
    avg_rank_key = np.round(avg_rank[valid_idx], tie_decimals) if tie_decimals is not None else avg_rank[valid_idx]
    order = valid_idx[np.argsort(-avg_rank_key, kind="mergesort")]
    sel4 = np.concatenate([order[:2], order[-2:][::-1]])

    idx_os = np.where(np.isfinite(ep_vals["os_pot"]))[0]
    if len(idx_os) < 6:
        raise ValueError("Insufficient eligible OS cancer types for 4-feature LOOCV.")
    y_os = ep_vals["os_pot"][idx_os]
    X4 = X_sub[np.ix_(idx_os, sel4)]
    best_rho, best_r2, best_cb = -2.0, -99.0, (0,)
    for cb in COMBOS_15:
        rr, r2v = _fast_loo_stats(X4[:, cb], y_os)
        cmp_rr = round(rr, tie_decimals) if tie_decimals is not None else rr
        cmp_best = round(best_rho, tie_decimals) if tie_decimals is not None else best_rho
        if cmp_rr > cmp_best:
            best_rho, best_r2, best_cb = rr, r2v, cb
    best_feat_idx = tuple(int(sel4[i]) for i in best_cb)
    return sel4, best_feat_idx, float(best_rho), float(best_r2), len(rank_cols), n_split_tie_entries


def _select_best15_os_only(Xmat: np.ndarray, Xr_n: np.ndarray, y: np.ndarray) -> tuple[float, float, float, tuple[int, ...]]:
    """OS-only sensitivity: 31 -> top-4 |Spearman| -> best-of-15 LOOCV selection."""
    yr = stats.rankdata(y)
    yr = (yr - yr.mean()) / np.linalg.norm(yr - yr.mean())
    ar = np.nan_to_num(np.abs(Xr_n.T @ yr), nan=0.0)
    max_abs_rho = float(ar.max())
    t4 = np.argsort(ar)[-4:]
    best_rho, best_r2, best_cb = -2.0, -99.0, (int(t4[-1]),)
    for k in range(1, 5):
        for cb in combinations(t4, k):
            rr, r2v = _fast_loo_stats(Xmat[:, cb], y)
            if rr > best_rho:
                best_rho, best_r2, best_cb = rr, r2v, tuple(int(c) for c in cb)
    return best_rho, best_r2, max_abs_rho, best_cb


def _corr_fdr_table(y_ser: pd.Series, feat_df: pd.DataFrame, cts: list[str]) -> pd.DataFrame:
    rows = []
    for col in feat_df.columns:
        x, y = feat_df.loc[cts, col], y_ser.loc[cts]
        m = x.notna() & y.notna() & np.isfinite(x) & np.isfinite(y)
        if m.sum() >= 4 and x[m].nunique() > 1 and y[m].nunique() > 1:
            rho, ps = stats.spearmanr(x[m], y[m])
            if np.isfinite(ps):
                rows.append((col, int(m.sum()), float(rho), float(ps)))
    d = pd.DataFrame(rows, columns=["feat", "n", "rho", "p"]).set_index("feat")
    d["q"] = multipletests(d["p"], method="fdr_bh")[1]
    return d


def _load_case17_context(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    base = d / "Immune_determinant_for_power_of_TMB"
    msk = pd.read_csv(base / "data" / "mskcc_combined_updated.csv")
    joo_auth = _load_joo(base, msk, fix_nsclc=False)
    joo_fix = _load_joo(base, msk, fix_nsclc=True)

    pow10 = _compute_power(msk, lambda df: (df["TMB"] >= 10).astype(int), adj=False)
    pow10_adj = _compute_power(msk, lambda df: (df["TMB"] >= 10).astype(int), adj=True)

    all_cts = sorted(msk["Cancer_Type_acronym"].unique())
    cts_os = [c for c in all_cts if c != "KIRC" and np.isfinite(pow10.loc[c, "os_pot"])]
    cts_pfs = [c for c in all_cts if c != "KIRC" and np.isfinite(pow10.loc[c, "pfs_pot"])]
    cts_orr_pos = [c for c in all_cts if np.isfinite(pow10.loc[c, "orr_or"]) and pow10.loc[c, "orr_or"] > 0]
    cts_orr_fin = [c for c in all_cts if np.isfinite(pow10.loc[c, "orr_or"])]
    pow10.loc[cts_os, "os_fdr"] = multipletests(pow10.loc[cts_os, "os_plr"], method="fdr_bh")[1]

    Xc_all = joo_auth.loc[all_cts].dropna(axis=1)
    Xc_all = Xc_all.loc[:, Xc_all.std() > 0]
    feat_names = list(Xc_all.columns)
    X_all_arr = Xc_all.values.astype(float)

    ep_df = pd.DataFrame(index=all_cts)
    ep_df["os_pot"] = pow10.loc[all_cts, "os_pot"].astype(float)
    ep_df["os_p"] = pow10.loc[all_cts, "os_pwald"].astype(float)
    ep_df["pfs_pot"] = pow10.loc[all_cts, "pfs_pot"].astype(float)
    ep_df["pfs_p"] = pow10.loc[all_cts, "pfs_pwald"].astype(float)
    ep_df["orr_pot"] = pow10.loc[all_cts, "orr_or"].astype(float)
    ep_df["orr_p"] = pow10.loc[all_cts, "orr_p"].astype(float)
    ep_df.loc["KIRC", ["os_pot", "os_p", "pfs_pot", "pfs_p"]] = np.nan
    ep_obs = {k: ep_df[k].values.astype(float) for k in ep_df.columns}

    return {
        "base": base,
        "msk": msk,
        "joo_auth": joo_auth,
        "joo_fix": joo_fix,
        "pow10": pow10,
        "pow10_adj": pow10_adj,
        "all_cts": all_cts,
        "cts_os": cts_os,
        "cts_pfs": cts_pfs,
        "cts_orr_pos": cts_orr_pos,
        "cts_orr_fin": cts_orr_fin,
        "Xc_all": Xc_all,
        "feat_names": feat_names,
        "X_all_arr": X_all_arr,
        "ep_obs": ep_obs,
    }


def audit_cohort_and_univariate(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit MSKCC cohort accounting, univariate BH-FDR multiplicity, and fixed 2-feature robustness."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _load_case17_context(data_dir)
    msk, joo_auth, joo_fix = ctx["msk"], ctx["joo_auth"], ctx["joo_fix"]
    pow10, pow10_adj = ctx["pow10"], ctx["pow10_adj"]
    all_cts, cts_os, cts_pfs = ctx["all_cts"], ctx["cts_os"], ctx["cts_pfs"]
    cts_orr_pos, cts_orr_fin = ctx["cts_orr_pos"], ctx["cts_orr_fin"]
    ep_obs = ctx["ep_obs"]

    n_sig_hr_lt1 = int(((pow10.loc[cts_os, "os_hr"] < 1) & (pow10.loc[cts_os, "os_fdr"] < 0.1)).sum())
    paad_fdr = float(pow10.loc["PAAD", "os_fdr"])

    sig_counts: dict[str, int] = {}
    for nm in ("os", "pfs", "orr"):
        idx_a = np.where(np.isfinite(ep_obs[f"{nm}_pot"]))[0]
        qs = multipletests(ep_obs[f"{nm}_p"][idx_a], method="fdr_bh")[1]
        sig_counts[nm] = int(np.sum(qs < 0.1))

    c_os = _corr_fdr_table(pow10["os_pot"], joo_auth, cts_os)
    c_pfs = _corr_fdr_table(pow10["pfs_pot"], joo_auth, cts_pfs)
    c_orr = _corr_fdr_table(pow10["orr_or"], joo_auth, cts_orr_pos)

    m1_rho, m1_p, m1_q = (
        float(c_os.loc["M1 macrophage", "rho"]),
        float(c_os.loc["M1 macrophage", "p"]),
        float(c_os.loc["M1 macrophage", "q"]),
    )
    rdc_rho, rdc_p, rdc_q = (
        float(c_os.loc["Resting dendritic cells", "rho"]),
        float(c_os.loc["Resting dendritic cells", "p"]),
        float(c_os.loc["Resting dendritic cells", "q"]),
    )

    y_os = pow10.loc[cts_os, "os_pot"].values
    y_nl = pow10.loc[cts_os, "os_nl"].values
    y_adj = pow10_adj.loc[cts_os, "os_pot"].values
    w_iv = 1.0 / (pow10.loc[cts_os, "os_se"].values ** 2)

    X2_auth = joo_auth.loc[cts_os, ["M1 macrophage", "Resting dendritic cells"]].values
    X2_fix = joo_fix.loc[cts_os, ["M1 macrophage", "Resting dendritic cells"]].values
    loo_auth_rho, loo_auth_p, loo_auth_r2 = _loocv_ols(X2_auth, y_os)
    loo_fix_rho, loo_fix_p, loo_fix_r2 = _loocv_ols(X2_fix, y_os)
    loo_adj_rho, loo_adj_p, loo_adj_r2 = _loocv_ols(X2_auth, y_adj)
    wls_fit = sm.WLS(y_nl, sm.add_constant(X2_auth), weights=w_iv).fit()
    wls_r2, wls_fp = float(wls_fit.rsquared), float(wls_fit.f_pvalue)

    return {
        "n_patients_mskcc": int(len(msk)),
        "n_cancer_types_total": int(len(all_cts)),
        "n_cancer_types_os_analyzable": int(len(cts_os)),
        "n_cancer_types_pfs_analyzable": int(len(cts_pfs)),
        "n_cancer_types_orr_analyzable": int(len(cts_orr_pos)),
        "n_cancer_types_orr_finite": int(len(cts_orr_fin)),
        "n_valid_immune_features": int(ctx["X_all_arr"].shape[1]),
        "os_sig_hr_lt1_fdr01_n": n_sig_hr_lt1,
        "paad_os_fdr": round(paad_fdr, 4),
        "faithful_sig_subset_os_n": sig_counts["os"],
        "faithful_sig_subset_pfs_n": sig_counts["pfs"],
        "faithful_sig_subset_orr_n": sig_counts["orr"],
        "m1_os_spearman_rho": round(m1_rho, 4),
        "m1_os_spearman_p": round(m1_p, 4),
        "m1_os_bh_fdr_q": round(m1_q, 4),
        "rdc_os_spearman_rho": round(rdc_rho, 4),
        "rdc_os_spearman_p": round(rdc_p, 4),
        "rdc_os_bh_fdr_q": round(rdc_q, 4),
        "os_n_features_fdr_lt01": int((c_os["q"] < 0.1).sum()),
        "os_min_bh_fdr_q": round(float(c_os["q"].min()), 4),
        "pfs_n_features_fdr_lt01": int((c_pfs["q"] < 0.1).sum()),
        "pfs_min_bh_fdr_q": round(float(c_pfs["q"].min()), 4),
        "orr_n_features_fdr_lt01": int((c_orr["q"] < 0.1).sum()),
        "orr_min_bh_fdr_q": round(float(c_orr["q"].min()), 4),
        "fixed2_author_loocv_rho": round(loo_auth_rho, 4),
        "fixed2_author_loocv_p": round(loo_auth_p, 4),
        "fixed2_author_loocv_r2": round(loo_auth_r2, 4),
        "fixed2_fix_nsclc_loocv_rho": round(loo_fix_rho, 4),
        "fixed2_fix_nsclc_loocv_p": round(loo_fix_p, 4),
        "fixed2_fix_nsclc_loocv_r2": round(loo_fix_r2, 4),
        "fixed2_adj_cox_loocv_rho": round(loo_adj_rho, 4),
        "fixed2_adj_cox_loocv_p": round(loo_adj_p, 4),
        "fixed2_adj_cox_loocv_r2": round(loo_adj_r2, 4),
        "wls_iv_nloghr_r2": round(wls_r2, 4),
        "wls_iv_nloghr_f_p": round(wls_fp, 4),
    }


def audit_faithful_nested_and_permutations(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit reconstructed non-nested fit, genuinely nested LOOCV, B=2,000 matched permutations, and OS-only sensitivity."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _load_case17_context(data_dir)
    all_cts, cts_os = ctx["all_cts"], ctx["cts_os"]
    Xc_all, feat_names, X_all_arr, ep_obs = ctx["Xc_all"], ctx["feat_names"], ctx["X_all_arr"], ctx["ep_obs"]
    y_os = ctx["pow10"].loc[cts_os, "os_pot"].values
    n_total_cancers = len(all_cts)
    n_valid_feat = int(X_all_arr.shape[1])

    f_sel4_idx, f_best_idx, f_obs_rho, f_obs_r2, f_n_analyses, f_obs_split_ties = _faithful_author_select(
        X_all_arr, ep_obs, tie_decimals=TIE_DECIMALS
    )
    f_best_names = [feat_names[i] for i in f_best_idx]

    os_indices = [all_cts.index(c) for c in cts_os]
    f_nest_preds = np.full(len(os_indices), np.nan)
    f_nest_valid = 0
    f_nest_failed = 0
    f_fold_models: list[tuple[str, ...]] = []
    f_nest_split_ties = 0
    for k_i, hold_idx in enumerate(os_indices):
        tr_mask = np.arange(n_total_cancers) != hold_idx
        X_tr = X_all_arr[tr_mask]
        ep_tr = {k: v[tr_mask] for k, v in ep_obs.items()}
        try:
            _, bf_idx, _, _, _, st_fold = _faithful_author_select(X_tr, ep_tr, tie_decimals=TIE_DECIMALS)
            f_nest_split_ties += st_fold
            bf_names = tuple(feat_names[i] for i in bf_idx)
            f_fold_models.append(bf_names)
            tr_os_idx = np.where(np.isfinite(ep_tr["os_pot"]))[0]
            Xm = np.column_stack([np.ones(len(tr_os_idx)), X_tr[np.ix_(tr_os_idx, bf_idx)]])
            beta, _, _, _ = np.linalg.lstsq(Xm, ep_tr["os_pot"][tr_os_idx], rcond=None)
            f_nest_preds[k_i] = float(np.concatenate([[1.0], X_all_arr[hold_idx, list(bf_idx)]]) @ beta)
            f_nest_valid += 1
        except Exception:
            f_nest_failed += 1

    valid_pred_mask = np.isfinite(f_nest_preds)
    f_nest_rho, f_nest_p = [float(v) for v in stats.spearmanr(f_nest_preds[valid_pred_mask], y_os[valid_pred_mask])]
    f_nest_r2 = float(
        1.0
        - np.sum((y_os[valid_pred_mask] - f_nest_preds[valid_pred_mask]) ** 2)
        / np.sum((y_os[valid_pred_mask] - y_os[valid_pred_mask].mean()) ** 2)
    )
    f_nest_exact_recovery = sum(1 for m in f_fold_models if set(m) == {"M1 macrophage", "Resting dendritic cells"})
    f_nest_unique_models = len(set(tuple(sorted(m)) for m in f_fold_models))

    rng_faithful = np.random.default_rng(42)
    n_perm = 2000
    perm_orders = [rng_faithful.permutation(n_total_cancers) for _ in range(n_perm)]

    null_rho = np.zeros(n_perm)
    null_r2 = np.zeros(n_perm)
    for b, perm in enumerate(perm_orders):
        ep_p = {k: v[perm] for k, v in ep_obs.items()}
        _, _, br, br2, _, _ = _faithful_author_select(X_all_arr, ep_p, tie_decimals=TIE_DECIMALS)
        null_rho[b] = br
        null_r2[b] = br2
    ex_rho = int(np.sum(null_rho >= f_obs_rho - EXCEEDANCE_TOL))
    ex_r2 = int(np.sum(null_r2 >= f_obs_r2 - EXCEEDANCE_TOL))
    f_perm_rho_p = float((ex_rho + 1) / (n_perm + 1))
    f_perm_r2_p = float((ex_r2 + 1) / (n_perm + 1))

    # OS-only 31->4->15 sensitivity
    Xmat_os = Xc_all.loc[cts_os].values.astype(float)
    os_nest_preds = np.zeros(len(y_os))
    for i in range(len(y_os)):
        tr = np.arange(len(y_os)) != i
        Xtr, ytr = Xmat_os[tr], y_os[tr]
        rhos = np.nan_to_num(
            [abs(stats.spearmanr(Xtr[:, j], ytr)[0]) if np.std(Xtr[:, j]) > 0 else 0.0 for j in range(n_valid_feat)],
            nan=0.0,
        )
        t4 = np.argsort(rhos)[-4:]
        bs, bc = -2.0, None
        for k in range(1, 5):
            for cb in combinations(t4, k):
                rh, _ = _fast_loo_stats(Xtr[:, cb], ytr)
                if rh > bs:
                    bs, bc = rh, cb
        Xm = np.column_stack([np.ones(len(ytr)), Xtr[:, bc]])
        beta, _, _, _ = np.linalg.lstsq(Xm, ytr, rcond=None)
        os_nest_preds[i] = float(np.concatenate([[1.0], Xmat_os[i, bc]]) @ beta)
    os_nest_rho, os_nest_p = [float(v) for v in stats.spearmanr(os_nest_preds, y_os)]
    os_nest_r2 = float(1.0 - np.sum((y_os - os_nest_preds) ** 2) / np.sum((y_os - y_os.mean()) ** 2))

    Xr = np.apply_along_axis(stats.rankdata, 0, Xmat_os)
    Xr_c = Xr - Xr.mean(0)
    Xr_n = Xr_c / np.linalg.norm(Xr_c, axis=0)
    os_sel_rho, os_sel_r2, os_max31_rho, os_sel_cb = _select_best15_os_only(Xmat_os, Xr_n, y_os)

    rng_os = np.random.default_rng(42)
    os_null_rho, os_null_r2, os_null_max31 = np.zeros(n_perm), np.zeros(n_perm), np.zeros(n_perm)
    for b in range(n_perm):
        yp = rng_os.permutation(y_os)
        br, br2, bmax, _ = _select_best15_os_only(Xmat_os, Xr_n, yp)
        os_null_rho[b], os_null_r2[b], os_null_max31[b] = br, br2, bmax

    os_perm_matched_rho_p = float((np.sum(os_null_rho >= os_sel_rho) + 1) / (n_perm + 1))
    os_perm_matched_r2_p = float((np.sum(os_null_r2 >= os_sel_r2) + 1) / (n_perm + 1))
    os_perm_max31_p = float((np.sum(os_null_max31 >= os_max31_rho) + 1) / (n_perm + 1))

    return {
        "tie_handling_decimals": TIE_DECIMALS,
        "permutation_exceedance_tolerance": EXCEEDANCE_TOL,
        "faithful_obs_n_ranking_analyses": int(f_n_analyses),
        "faithful_obs_selected_model_k": int(len(f_best_names)),
        "faithful_obs_loocv_rho": round(f_obs_rho, 4),
        "faithful_obs_loocv_r2": round(f_obs_r2, 4),
        "faithful_obs_split_tie_entries": int(f_obs_split_ties),
        "faithful_nested_valid_folds": int(f_nest_valid),
        "faithful_nested_failed_folds": int(f_nest_failed),
        "faithful_nested_loocv_rho": round(f_nest_rho, 4),
        "faithful_nested_loocv_p": round(f_nest_p, 4),
        "faithful_nested_loocv_r2": round(f_nest_r2, 4),
        "faithful_nested_exact_model_recovery_n": int(f_nest_exact_recovery),
        "faithful_nested_unique_models_n": int(f_nest_unique_models),
        "faithful_nested_split_tie_entries": int(f_nest_split_ties),
        "faithful_perm2000_n_draws": int(n_perm),
        "faithful_perm2000_seed": 42,
        "faithful_perm2000_rho_exceedances": int(ex_rho),
        "faithful_perm2000_r2_exceedances": int(ex_r2),
        "faithful_perm2000_null_median_rho": round(float(np.median(null_rho)), 4),
        "faithful_perm2000_null_p95_rho": round(float(np.percentile(null_rho, 95)), 4),
        "faithful_perm2000_matched_rho_p": round(f_perm_rho_p, 4),
        "faithful_perm2000_null_median_r2": round(float(np.median(null_r2)), 4),
        "faithful_perm2000_null_p95_r2": round(float(np.percentile(null_r2, 95)), 4),
        "faithful_perm2000_matched_r2_p": round(f_perm_r2_p, 4),
        "os_only_sensitivity_nested_loocv_rho": round(os_nest_rho, 4),
        "os_only_sensitivity_nested_loocv_p": round(os_nest_p, 4),
        "os_only_sensitivity_nested_loocv_r2": round(os_nest_r2, 4),
        "os_only_sensitivity_obs_selected_k": int(len(os_sel_cb)),
        "os_only_sensitivity_obs_selected_rho": round(os_sel_rho, 4),
        "os_only_sensitivity_obs_selected_r2": round(os_sel_r2, 4),
        "os_only_sensitivity_perm2000_null_median_rho": round(float(np.median(os_null_rho)), 4),
        "os_only_sensitivity_perm2000_null_median_r2": round(float(np.median(os_null_r2)), 4),
        "os_only_sensitivity_perm2000_matched_rho_p": round(os_perm_matched_rho_p, 4),
        "os_only_sensitivity_perm2000_matched_r2_p": round(os_perm_matched_r2_p, 4),
        "os_only_sensitivity_perm2000_max31_univariate_p": round(os_perm_max31_p, 4),
    }


def audit_tmb_and_panimmune_sensitivity(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit alternative TMB cutoffs, well-powered subgroup (n_hi>=10), TCGA PanImmune means, and McGrail baseline."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _load_case17_context(data_dir)
    base, msk, joo_auth = ctx["base"], ctx["msk"], ctx["joo_auth"]
    pow10, cts_os = ctx["pow10"], ctx["cts_os"]
    y_os = pow10.loc[cts_os, "os_pot"].values
    X2_auth = joo_auth.loc[cts_os, ["M1 macrophage", "Resting dendritic cells"]].values

    pow_top20 = _compute_power(
        msk, lambda df: df.groupby("Cancer_Type_acronym")["TMB"].transform(lambda s: (s >= s.quantile(0.80)).astype(int))
    )
    top20_rho, top20_p, top20_r2 = _loocv_ols(X2_auth, pow_top20.loc[cts_os, "os_pot"].values)

    pow_cont = _compute_power(msk, lambda df: np.log1p(df["TMB"]), continuous=True)
    cont_rho, cont_p, cont_r2 = _loocv_ols(X2_auth, pow_cont.loc[cts_os, "os_pot"].values)

    well_cts = [c for c in cts_os if pow10.loc[c, "os_hi"] >= 10]
    well_m1_rho, well_m1_p = [
        float(v) for v in stats.spearmanr(joo_auth.loc[well_cts, "M1 macrophage"], pow10.loc[well_cts, "os_pot"])
    ]
    well_loo_rho, well_loo_p, well_loo_r2 = _loocv_ols(
        joo_auth.loc[well_cts, ["M1 macrophage", "Resting dendritic cells"]].values,
        pow10.loc[well_cts, "os_pot"].values,
    )

    pan_cols = [
        "TCGA Study",
        "Leukocyte Fraction",
        "Macrophages M1",
        "Dendritic Cells Resting",
        "T Cells CD8",
        "SNV Neoantigens",
    ]
    pan = pd.read_excel(base / "data" / "1-s2.0-S1074761318301213-mmc2.xlsx", usecols=pan_cols)
    for c in pan_cols[1:]:
        pan[c] = pd.to_numeric(pan[c], errors="coerce")
    pan["M1_abs"] = pan["Macrophages M1"] * pan["Leukocyte Fraction"]
    pan["RDC_abs"] = pan["Dendritic Cells Resting"] * pan["Leukocyte Fraction"]
    pan_mean = pan.groupby("TCGA Study")[["Macrophages M1", "Dendritic Cells Resting", "M1_abs", "RDC_abs"]].mean()
    pan_mean.loc["NSCLC"] = pan[pan["TCGA Study"].isin(["LUAD", "LUSC"])][
        ["Macrophages M1", "Dendritic Cells Resting", "M1_abs", "RDC_abs"]
    ].mean()
    pan_mean_rho, pan_mean_p, pan_mean_r2 = _loocv_ols(
        pan_mean.loc[cts_os, ["Macrophages M1", "Dendritic Cells Resting"]].values, y_os
    )
    pan_abs_rho, pan_abs_p, pan_abs_r2 = _loocv_ols(pan_mean.loc[cts_os, ["M1_abs", "RDC_abs"]].values, y_os)

    mcg = {
        ct: stats.spearmanr(g["T Cells CD8"], g["SNV Neoantigens"])[0]
        for ct, g in pan.dropna(subset=["T Cells CD8", "SNV Neoantigens"]).groupby("TCGA Study")
        if len(g) >= 10
    }
    ns_sub = pan[pan["TCGA Study"].isin(["LUAD", "LUSC"])].dropna(subset=["T Cells CD8", "SNV Neoantigens"])
    mcg["NSCLC"] = stats.spearmanr(ns_sub["T Cells CD8"], ns_sub["SNV Neoantigens"])[0]
    mcg_rho, mcg_p = [float(v) for v in stats.spearmanr(pd.Series(mcg).loc[cts_os], y_os)]

    return {
        "top20_incancer_loocv_rho": round(top20_rho, 4),
        "top20_incancer_loocv_p": round(top20_p, 4),
        "top20_incancer_loocv_r2": round(top20_r2, 4),
        "continuous_log1p_tmb_loocv_rho": round(cont_rho, 4),
        "continuous_log1p_tmb_loocv_p": round(cont_p, 4),
        "continuous_log1p_tmb_loocv_r2": round(cont_r2, 4),
        "well_powered_n_cancers": int(len(well_cts)),
        "well_powered_m1_rho": round(well_m1_rho, 4),
        "well_powered_m1_p": round(well_m1_p, 4),
        "well_powered_loocv_rho": round(well_loo_rho, 4),
        "well_powered_loocv_r2": round(well_loo_r2, 4),
        "panimmune_mean_loocv_rho": round(pan_mean_rho, 4),
        "panimmune_mean_loocv_p": round(pan_mean_p, 4),
        "panimmune_mean_loocv_r2": round(pan_mean_r2, 4),
        "panimmune_abs_loocv_rho": round(pan_abs_rho, 4),
        "panimmune_abs_loocv_p": round(pan_abs_p, 4),
        "panimmune_abs_loocv_r2": round(pan_abs_r2, 4),
        "mcgrail_cd8_snvneo_rho": round(mcg_rho, 4),
        "mcgrail_cd8_snvneo_p": round(mcg_p, 4),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    ctx = _load_case17_context(data_dir)
    c1 = audit_cohort_and_univariate(_ctx=ctx)
    c2 = audit_faithful_nested_and_permutations(_ctx=ctx)
    c3 = audit_tmb_and_panimmune_sensitivity(_ctx=ctx)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c3):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "mskcc_ici_patients": {
                "eligible_n": c1["n_patients_mskcc"],
                "evaluated_n": c1["n_patients_mskcc"],
                "note": "2,277 MSK-IMPACT ICI-treated patients across 14 cancer types (all treated; within-treated associations cannot isolate treatment-specific benefit).",
            },
            "os_analyzable_cancers": {
                "eligible_n": c1["n_cancer_types_total"],
                "evaluated_n": c1["n_cancer_types_os_analyzable"],
                "note": "13 of 14 cancer types analyzable for overall survival (KIRC excluded due to complete separation); 31 valid non-constant immune features.",
            },
            "well_powered_os_cancers": {
                "eligible_n": c1["n_cancer_types_os_analyzable"],
                "evaluated_n": c3["well_powered_n_cancers"],
                "note": "7 of 13 OS-analyzable cancer types with at least 10 TMB-high (TMB >= 10) patients.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 2000,
            "alpha": 0.1,
            "estimator": "Cox PH TMB power (1/HR), 12-analysis signed rank aggregation (OS/PFS/ORR x all/BH-FDR<0.1 x Spearman/Pearson) -> top-2+bottom-2 -> exhaustive 15-subset OLS LOOCV; genuinely nested LOOCV and B=2,000 joint-outcome permutation null",
            "notes": "Uniform 12-decimal tie canonicalization before rankdata(method='average') and mergesort (100% invariant across 10/12/14 decimals: 130/2000 rho exceedances p=0.0655, 15/2000 R2 exceedances p=0.0080). Figure 3C 5-cancer literature validation is absent from the staged repository.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_FIXED2_NSCLC_BUG_FIX",
                "label": "Fixed M1+RDC LOOCV: Author LUAD+LUAD bug vs Fixed LUAD+LUSC mean",
                "assumption_changed": "Repair s0_Build_Immune_matrix.Rmd L83 copy-paste bug averaging LUAD with LUSC",
                "baseline_value": c1["fixed2_author_loocv_rho"],
                "perturbed_value": c1["fixed2_fix_nsclc_loocv_rho"],
                "delta": round(c1["fixed2_fix_nsclc_loocv_rho"] - c1["fixed2_author_loocv_rho"], 6),
                "baseline_metric_key": "fixed2_author_loocv_rho",
                "perturbed_metric_key": "fixed2_fix_nsclc_loocv_rho",
                "p_value": c1["fixed2_fix_nsclc_loocv_p"],
                "p_value_metric_key": "fixed2_fix_nsclc_loocv_p",
                "n_evaluated": c1["n_cancer_types_os_analyzable"],
                "direction_preserved": True,
                "note": "Fixing the NSCLC copy-paste bug preserves the fixed-pair non-nested LOOCV fit (rho=+0.7912, p=0.0013).",
            },
            {
                "check_id": "S2_NONNESTED_TO_NESTED_LOOCV",
                "label": "Reconstructed multi-endpoint pipeline: Non-nested vs Genuinely nested LOOCV",
                "assumption_changed": "Exclude each held-out cancer type from OS, PFS, and ORR simultaneously before ranking and 15-subset selection",
                "baseline_value": c2["faithful_obs_loocv_rho"],
                "perturbed_value": c2["faithful_nested_loocv_rho"],
                "delta": round(c2["faithful_nested_loocv_rho"] - c2["faithful_obs_loocv_rho"], 6),
                "baseline_metric_key": "faithful_obs_loocv_rho",
                "perturbed_metric_key": "faithful_nested_loocv_rho",
                "p_value": c2["faithful_nested_loocv_p"],
                "p_value_metric_key": "faithful_nested_loocv_p",
                "n_evaluated": c1["n_cancer_types_os_analyzable"],
                "direction_preserved": True,
                "note": "Genuinely nested LOOCV drops from rho=+0.7637 (R2=+0.6817) to rho=+0.3681 (p=0.2159, R2=-0.1827), recovering M1+RDC in only 7/13 folds.",
            },
            {
                "check_id": "S3_TMB10_TO_TOP20_CUTOFF",
                "label": "Fixed M1+RDC LOOCV: TMB >= 10 cutoff vs within-cancer top-20% TMB",
                "assumption_changed": "Replace fixed TMB >= 10 cutoff with within-cancer top-20% TMB quantile",
                "baseline_value": c1["fixed2_author_loocv_rho"],
                "perturbed_value": c3["top20_incancer_loocv_rho"],
                "delta": round(c3["top20_incancer_loocv_rho"] - c1["fixed2_author_loocv_rho"], 6),
                "baseline_metric_key": "fixed2_author_loocv_rho",
                "perturbed_metric_key": "top20_incancer_loocv_rho",
                "p_value": c3["top20_incancer_loocv_p"],
                "p_value_metric_key": "top20_incancer_loocv_p",
                "n_evaluated": c1["n_cancer_types_os_analyzable"],
                "direction_preserved": False,
                "note": "Within-cancer top-20% TMB reverses the 2-feature LOOCV correlation to -0.7253 (p=0.0050, R2=-0.7799).",
            },
            {
                "check_id": "S4_TMB10_TO_CONTINUOUS_LOG1P",
                "label": "Fixed M1+RDC LOOCV: TMB >= 10 cutoff vs continuous log1p(TMB)",
                "assumption_changed": "Model continuous log1p(TMB) in Cox PH instead of binary TMB >= 10",
                "baseline_value": c1["fixed2_author_loocv_rho"],
                "perturbed_value": c3["continuous_log1p_tmb_loocv_rho"],
                "delta": round(c3["continuous_log1p_tmb_loocv_rho"] - c1["fixed2_author_loocv_rho"], 6),
                "baseline_metric_key": "fixed2_author_loocv_rho",
                "perturbed_metric_key": "continuous_log1p_tmb_loocv_rho",
                "p_value": c3["continuous_log1p_tmb_loocv_p"],
                "p_value_metric_key": "continuous_log1p_tmb_loocv_p",
                "n_evaluated": c1["n_cancer_types_os_analyzable"],
                "direction_preserved": False,
                "note": "Continuous log1p(TMB) yields rho=-0.0220 (p=0.9432, R2=-0.3479).",
            },
            {
                "check_id": "S5_JOO_TO_TCGA_PANIMMUNE_MEANS",
                "label": "Fixed M1+RDC LOOCV: Staged Joo matrix vs Recomputed TCGA PanImmune means",
                "assumption_changed": "Recompute cancer-type M1 and RDC means directly from TCGA PanImmune mmc2.xlsx",
                "baseline_value": c1["fixed2_author_loocv_rho"],
                "perturbed_value": c3["panimmune_mean_loocv_rho"],
                "delta": round(c3["panimmune_mean_loocv_rho"] - c1["fixed2_author_loocv_rho"], 6),
                "baseline_metric_key": "fixed2_author_loocv_rho",
                "perturbed_metric_key": "panimmune_mean_loocv_rho",
                "p_value": c3["panimmune_mean_loocv_p"],
                "p_value_metric_key": "panimmune_mean_loocv_p",
                "n_evaluated": c1["n_cancer_types_os_analyzable"],
                "direction_preserved": True,
                "note": "Recomputed TCGA PanImmune means attenuate LOOCV to rho=+0.4560 (p=0.1173, R2=+0.1746); absolute abundance drops to +0.1319 (p=0.6676).",
            },
            {
                "check_id": "S6_WELL_POWERED_M1_SUBGROUP",
                "label": "Univariate M1 macrophage OS Spearman: All 13 OS cancers vs 7 well-powered (n_hi>=10)",
                "assumption_changed": "Restrict to cancer types with at least 10 TMB-high patients",
                "baseline_value": c1["m1_os_spearman_rho"],
                "perturbed_value": c3["well_powered_m1_rho"],
                "delta": round(c3["well_powered_m1_rho"] - c1["m1_os_spearman_rho"], 6),
                "baseline_metric_key": "m1_os_spearman_rho",
                "perturbed_metric_key": "well_powered_m1_rho",
                "p_value": c3["well_powered_m1_p"],
                "p_value_metric_key": "well_powered_m1_p",
                "n_evaluated": c3["well_powered_n_cancers"],
                "direction_preserved": False,
                "note": "Single-marker M1 correlation drops from +0.6052 to 0.0000 (p=1.0000) across the 7 well-powered cancer types (2-feature LOOCV rho=+0.5714, R2=-0.8528).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the deterministic offline audit for case_17 and write audit_metrics.json and intermediate_results.json."""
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
