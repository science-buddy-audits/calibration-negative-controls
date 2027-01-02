#!/usr/bin/env python3
"""Deterministic offline reproduction & stress-test audit for Case 28:
Vanguri et al., Nature Cancer (2022) — PMC9586871.

Reads the official Nature Cancer Source Data Excel workbooks (MOESM3, MOESM5,
MOESM6, MOESM8, MOESM17) from DATA_DIR (defaulting to ../data/case_28) and
writes flat deterministic metrics to `audit_metrics.json` and aggregate
summaries to `intermediate_results.json`.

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
from scipy import stats
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

CASE_ID = "case_28"
HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"
OUT_INTER = HERE / "intermediate_results.json"


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_28/ directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        if os.environ.get(env_key):
            return Path(os.environ[env_key])
    candidates = [
        HERE.parent / "data" / CASE_ID,
        HERE / "data",
        HERE.parent.parent / "data" / CASE_ID,
    ]
    for cand in candidates:
        if (cand / "nature_source_data" / "43018_2022_416_MOESM17_ESM.xlsx").is_file():
            return cand
    return candidates[0]


def _midrank(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x)
    xs = x[order]
    n = len(x)
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i
        while j < n and xs[j] == xs[i]:
            j += 1
        ranks[i:j] = 0.5 * (i + j - 1) + 1.0
        i = j
    out = np.empty(n, dtype=float)
    out[order] = ranks
    return out


def delong_roc_cov(y_true: np.ndarray, preds_list: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(y_true, dtype=int)
    pos, neg = (y == 1), (y == 0)
    m, n = int(pos.sum()), int(neg.sum())
    k = len(preds_list)
    aucs = np.zeros(k)
    v10, v01 = np.zeros((k, m)), np.zeros((k, n))
    for r, p in enumerate(preds_list):
        p = np.asarray(p, dtype=float)
        tx, ty = _midrank(p[pos]), _midrank(p[neg])
        tz = _midrank(np.concatenate([p[pos], p[neg]]))
        aucs[r] = (tz[:m].sum() / m - (m + 1.0) / 2.0) / n
        v10[r] = (tz[:m] - tx) / n
        v01[r] = 1.0 - (tz[m:] - ty) / m
    s10 = np.cov(v10, bias=False) if k > 1 else np.array([[np.var(v10[0], ddof=1)]])
    s01 = np.cov(v01, bias=False) if k > 1 else np.array([[np.var(v01[0], ddof=1)]])
    return aucs, s10 / m + s01 / n


def delong_ci(y: np.ndarray, p: np.ndarray) -> tuple[float, float, float]:
    aucs, cov = delong_roc_cov(y, [p])
    se = float(np.sqrt(max(cov[0, 0], 1e-12)))
    a = float(aucs[0])
    return a, a - 1.96 * se, a + 1.96 * se


def paired_delong(
    y: np.ndarray, p1: np.ndarray, p2: np.ndarray
) -> tuple[float, float, float, float, float, float]:
    aucs, cov = delong_roc_cov(y, [p1, p2])
    diff = float(aucs[0] - aucs[1])
    se = float(np.sqrt(max(cov[0, 0] + cov[1, 1] - 2.0 * cov[0, 1], 1e-12)))
    pval = float(2.0 * stats.norm.sf(abs(diff / se)))
    return float(aucs[0]), float(aucs[1]), diff, diff - 1.96 * se, diff + 1.96 * se, pval


def km_4mo(df: pd.DataFrame) -> dict[str, Any]:
    sub = df[df["event_at"] <= 4.0]
    res: dict[str, tuple[float, float, int]] = {}
    for q in ("Q1", "Q4"):
        surv, ev = 1.0, 0.0
        for _, row in sub.iterrows():
            ar, ob = float(row[f"{q}__at_risk"]), float(row[f"{q}__observed"])
            if ar > 0 and ob > 0:
                surv *= 1.0 - ob / ar
                ev += ob
        res[q] = (1.0 - surv, ev, int(df[f"{q}__at_risk"].iloc[0]))
    p1, e1, n1 = res["Q1"]
    p4, e4, n4 = res["Q4"]
    rat = float(p4 / p1)
    se_b = float(np.sqrt((1.0 - p1) / max(e1, 1.0) + (1.0 - p4) / max(e4, 1.0)))
    se_p = float(np.sqrt(1.0 / max(e1, 1.0) + 1.0 / max(e4, 1.0)))
    return {
        "q1_prog_rate": round(p1, 6),
        "q1_events": int(round(e1)),
        "q1_n": int(n1),
        "q4_prog_rate": round(p4, 6),
        "q4_events": int(round(e4)),
        "q4_n": int(n4),
        "ratio": round(rat, 6),
        "binom_ci_lo": round(float(rat * np.exp(-1.96 * se_b)), 6),
        "binom_ci_hi": round(float(rat * np.exp(1.96 * se_b)), 6),
        "poisson_ci_lo": round(float(rat * np.exp(-1.96 * se_p)), 6),
        "poisson_ci_hi": round(float(rat * np.exp(1.96 * se_p)), 6),
    }


def _load_merged(data_dir: Path | None = None) -> tuple[Path, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    src = resolve_data_dir(data_dir) / "nature_source_data"
    df1a = pd.read_excel(src / "43018_2022_416_MOESM3_ESM.xlsx", sheet_name="1A")
    df17 = pd.read_excel(src / "43018_2022_416_MOESM17_ESM.xlsx")
    dyam = "DyAM Rad+IHC-A+Gen+PDL1"
    mrg = df1a[["main_index", "Response", "PD-L1 Score", "TMB"]].merge(
        df17.rename(columns={"Unnamed: 0": "main_index"}), on="main_index", how="inner"
    )
    y_all = mrg[f"{dyam} label"].astype(int).values
    assert len(mrg) == 247
    assert int(((mrg["Response"] == "SD/PD").astype(int).values == y_all).sum()) == 247
    return src, df1a, df17, mrg


def audit_headline_aucs_and_paired_delong(
    data_dir: Path | None = None,
    _loaded: tuple[Path, pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit pooled 10-fold CV ROC-AUCs, matched-denominator paired DeLong tests, and tabular baselines."""
    _, _, df17, mrg = _loaded if _loaded is not None else _load_merged(data_dir)
    dyam = "DyAM Rad+IHC-A+Gen+PDL1"
    y_all = mrg[f"{dyam} label"].astype(int).values
    n_total = int(len(mrg))
    n_nonresponders = int(y_all.sum())
    n_responders = int(n_total - n_nonresponders)

    headline = [
        dyam,
        "DyAM Rad+IHC-G+Gen",
        "DyAM Rad+Gen",
        "LR PDL1-TPS",
        "LR Gen-Only-TMB",
        "LR Gen-Combined",
        "LR Rad-Average",
        "LR Multimodal-Average",
    ]
    hm: dict[str, dict[str, Any]] = {}
    for m in headline:
        sc, lb = df17[f"{m} score"], df17[f"{m} label"]
        ok = sc.notna() & lb.notna()
        ym, sm = lb[ok].astype(int).values, sc[ok].astype(float).values
        a, lo, hi = delong_ci(ym, sm)
        fmean, zpool = None, None
        if f"{m} fold" in df17.columns:
            fm = df17.loc[ok, f"{m} fold"].values
            uf = sorted(pd.unique(fm))
            fa = [roc_auc_score(ym[fm == v], sm[fm == v]) for v in uf if len(np.unique(ym[fm == v])) == 2]
            fmean = round(float(np.mean(fa)), 6)
            sz = np.empty_like(sm)
            for v in uf:
                ix = fm == v
                sd = float(np.std(sm[ix]))
                sz[ix] = (sm[ix] - float(np.mean(sm[ix]))) / (sd if sd > 0 else 1.0)
            zpool = round(float(roc_auc_score(ym, sz)), 6)
        ap_r = float(average_precision_score(1 - ym, -sm))
        hm[m] = {
            "n": int(ok.sum()),
            "auc": round(a, 6),
            "ci_lo": round(lo, 6),
            "ci_hi": round(hi, 6),
            "fold_mean": fmean,
            "zpool": zpool,
            "ap_r": round(ap_r, 6),
        }

    s_dy = mrg[f"{dyam} score"].astype(float).values
    folds = mrg[f"{dyam} fold"].astype(int).values
    pc: dict[str, dict[str, Any]] = {}
    for comp in [
        "LR Gen-Only-TMB",
        "LR Rad-Average",
        "LR Multimodal-Average",
        "LR PDL1-TPS",
        "DyAM Rad+Gen",
    ]:
        ok = mrg[f"{comp} score"].notna().values
        a1, a2, d, lo, hi, pv = paired_delong(
            y_all[ok], s_dy[ok], mrg.loc[ok, f"{comp} score"].astype(float).values
        )
        pc[comp] = {
            "n": int(ok.sum()),
            "dyam_auc": round(a1, 6),
            "comp_auc": round(a2, 6),
            "delta_auc": round(d, 6),
            "ci_lo": round(lo, 6),
            "ci_hi": round(hi, 6),
            "p": float(pv),
        }

    ok_raw = mrg["PD-L1 Score"].notna().values
    raw_tps_scores = -mrg.loc[ok_raw, "PD-L1 Score"].astype(float).values
    _, lo_rt, hi_rt = delong_ci(y_all[ok_raw], raw_tps_scores)
    a1r, a2r, dr, lor, hir, pvr = paired_delong(y_all[ok_raw], s_dy[ok_raw], raw_tps_scores)

    x_st_nom = pd.DataFrame(
        {
            "Rad": mrg["LR Rad-Average score"],
            "TPS": mrg["LR PDL1-TPS score"],
            "IHC": mrg["LR IHC-A score"],
            "Gen": mrg["LR Gen-Combined score"],
        }
    )
    x_raw_ft = pd.DataFrame(
        {
            "TPS": mrg["PD-L1 Score"],
            "TPS_m": mrg["PD-L1 Score"].isna().astype(float),
            "TPS_pos": (mrg["PD-L1 Score"] >= 1).astype(float),
            "TMB": mrg["TMB"],
        }
    )
    tb: dict[str, dict[str, Any]] = {}
    for nm, xd in [
        ("stack_nomiss", x_st_nom),
        ("raw_tabular", x_raw_ft),
    ]:
        oof = np.zeros(len(y_all))
        for fv in np.unique(folds):
            tr, te = (folds != fv), (folds == fv)
            pipe = Pipeline(
                [
                    ("imp", SimpleImputer(strategy="median")),
                    ("sc", StandardScaler()),
                    ("lr", LogisticRegression(C=0.5, class_weight="balanced", max_iter=500)),
                ]
            )
            pipe.fit(xd.iloc[tr], y_all[tr])
            oof[te] = pipe.predict_proba(xd.iloc[te])[:, 1]
        a_tb, lo_tb, hi_tb = delong_ci(y_all, oof)
        _, _, ds, _, _, pvs = paired_delong(y_all, s_dy, oof)
        tb[nm] = {
            "auc": round(a_tb, 6),
            "ci_lo": round(lo_tb, 6),
            "ci_hi": round(hi_tb, 6),
            "delta_auc": round(ds, 6),
            "p": float(pvs),
        }

    return {
        "n_total": n_total,
        "n_responders": n_responders,
        "n_nonresponders": n_nonresponders,
        "n_pdl1_known": int(ok_raw.sum()),
        "n_rad_known": int(hm["LR Rad-Average"]["n"]),
        "dyam_auc": hm[dyam]["auc"],
        "dyam_ci_lo": hm[dyam]["ci_lo"],
        "dyam_ci_hi": hm[dyam]["ci_hi"],
        "dyam_fold_mean_auc": hm[dyam]["fold_mean"],
        "dyam_zpool_auc": hm[dyam]["zpool"],
        "dyam_ap_r": hm[dyam]["ap_r"],
        "dyam_ihcg_auc": hm["DyAM Rad+IHC-G+Gen"]["auc"],
        "dyam_ihcg_ci_lo": hm["DyAM Rad+IHC-G+Gen"]["ci_lo"],
        "dyam_ihcg_ci_hi": hm["DyAM Rad+IHC-G+Gen"]["ci_hi"],
        "dyam_radgen_auc": hm["DyAM Rad+Gen"]["auc"],
        "dyam_radgen_ci_lo": hm["DyAM Rad+Gen"]["ci_lo"],
        "dyam_radgen_ci_hi": hm["DyAM Rad+Gen"]["ci_hi"],
        "tps_auc": hm["LR PDL1-TPS"]["auc"],
        "tps_ci_lo": hm["LR PDL1-TPS"]["ci_lo"],
        "tps_ci_hi": hm["LR PDL1-TPS"]["ci_hi"],
        "raw_tps_auc": round(a2r, 6),
        "raw_tps_ci_lo": round(lo_rt, 6),
        "raw_tps_ci_hi": round(hi_rt, 6),
        "tmb_auc": hm["LR Gen-Only-TMB"]["auc"],
        "tmb_ci_lo": hm["LR Gen-Only-TMB"]["ci_lo"],
        "tmb_ci_hi": hm["LR Gen-Only-TMB"]["ci_hi"],
        "gen_comb_auc": hm["LR Gen-Combined"]["auc"],
        "gen_comb_ci_lo": hm["LR Gen-Combined"]["ci_lo"],
        "gen_comb_ci_hi": hm["LR Gen-Combined"]["ci_hi"],
        "rad_avg_auc": hm["LR Rad-Average"]["auc"],
        "rad_avg_ci_lo": hm["LR Rad-Average"]["ci_lo"],
        "rad_avg_ci_hi": hm["LR Rad-Average"]["ci_hi"],
        "mavg_auc": hm["LR Multimodal-Average"]["auc"],
        "mavg_ci_lo": hm["LR Multimodal-Average"]["ci_lo"],
        "mavg_ci_hi": hm["LR Multimodal-Average"]["ci_hi"],
        "stack_nomiss_auc": tb["stack_nomiss"]["auc"],
        "stack_nomiss_ci_lo": tb["stack_nomiss"]["ci_lo"],
        "stack_nomiss_ci_hi": tb["stack_nomiss"]["ci_hi"],
        "raw_tabular_auc": tb["raw_tabular"]["auc"],
        "raw_tabular_ci_lo": tb["raw_tabular"]["ci_lo"],
        "raw_tabular_ci_hi": tb["raw_tabular"]["ci_hi"],
        "dauc_dyam_vs_tmb": pc["LR Gen-Only-TMB"]["delta_auc"],
        "p_dyam_vs_tmb": pc["LR Gen-Only-TMB"]["p"],
        "dauc_dyam_vs_rad": pc["LR Rad-Average"]["delta_auc"],
        "p_dyam_vs_rad": pc["LR Rad-Average"]["p"],
        "dauc_dyam_vs_mavg": pc["LR Multimodal-Average"]["delta_auc"],
        "p_dyam_vs_mavg": pc["LR Multimodal-Average"]["p"],
        "dauc_dyam_vs_tps": pc["LR PDL1-TPS"]["delta_auc"],
        "p_dyam_vs_tps": pc["LR PDL1-TPS"]["p"],
        "dyam_pdl1_matched_auc": round(a1r, 6),
        "dauc_dyam_vs_raw_tps": round(dr, 6),
        "p_dyam_vs_raw_tps": float(pvr),
        "dauc_dyam_vs_radgen": pc["DyAM Rad+Gen"]["delta_auc"],
        "p_dyam_vs_radgen": pc["DyAM Rad+Gen"]["p"],
        "dauc_dyam_vs_stack_nomiss": tb["stack_nomiss"]["delta_auc"],
        "p_dyam_vs_stack_nomiss": tb["stack_nomiss"]["p"],
        "dauc_dyam_vs_raw_tabular": tb["raw_tabular"]["delta_auc"],
        "p_dyam_vs_raw_tabular": tb["raw_tabular"]["p"],
    }


def audit_ihc_missingness_confounding(
    data_dir: Path | None = None,
    _loaded: tuple[Path, pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit pathologist-gated IHC missingness mask and IHC-present/IHC-missing subgroup comparisons."""
    _, _, _, mrg = _loaded if _loaded is not None else _load_merged(data_dir)
    dyam = "DyAM Rad+IHC-A+Gen+PDL1"
    y_all = mrg[f"{dyam} label"].astype(int).values

    has_ihc = mrg["LR IHC-A score"].notna().values
    n_ihc_present = int(has_ihc.sum())
    n_ihc_missing = int((~has_ihc).sum())
    n_ihc_present_pdl1_pos = int(((mrg["PD-L1 Score"] > 0) & has_ihc).sum())
    n_resp_ihc_present = int(((y_all == 0) & has_ihc).sum())
    n_resp_ihc_missing = int(((y_all == 0) & (~has_ihc)).sum())
    auc_mask, mask_lo, mask_hi = delong_ci(y_all, (~has_ihc).astype(float))
    p_fish_ihc = float(stats.fisher_exact(pd.crosstab(has_ihc, y_all))[1])

    s_ihcg = mrg["DyAM Rad+IHC-G+Gen score"].astype(float).values
    s_rg = mrg["DyAM Rad+Gen score"].astype(float).values
    a_ig_m_ci = delong_ci(y_all[~has_ihc], s_ihcg[~has_ihc])
    a_rg_m_ci = delong_ci(y_all[~has_ihc], s_rg[~has_ihc])
    a_ig_m, a_rg_m, d_ig_m, lo_ig_m, hi_ig_m, p_ig_m = paired_delong(
        y_all[~has_ihc], s_ihcg[~has_ihc], s_rg[~has_ihc]
    )
    a_ig_p_ci = delong_ci(y_all[has_ihc], s_ihcg[has_ihc])
    a_rg_p_ci = delong_ci(y_all[has_ihc], s_rg[has_ihc])
    a_ig_p, a_rg_p, d_ig_p, _, _, p_ig_p = paired_delong(
        y_all[has_ihc], s_ihcg[has_ihc], s_rg[has_ihc]
    )

    return {
        "n_ihc_present": n_ihc_present,
        "n_ihc_missing": n_ihc_missing,
        "n_ihc_present_pdl1_pos": n_ihc_present_pdl1_pos,
        "n_resp_ihc_present": n_resp_ihc_present,
        "n_resp_ihc_missing": n_resp_ihc_missing,
        "resp_rate_ihc_present": round(n_resp_ihc_present / n_ihc_present, 6),
        "resp_rate_ihc_missing": round(n_resp_ihc_missing / n_ihc_missing, 6),
        "mask_ihc_auc": round(auc_mask, 6),
        "mask_ihc_ci_lo": round(mask_lo, 6),
        "mask_ihc_ci_hi": round(mask_hi, 6),
        "mask_ihc_fisher_p": p_fish_ihc,
        "ihc_neg_ihcg_auc": round(a_ig_m, 6),
        "ihc_neg_ihcg_ci_lo": round(a_ig_m_ci[1], 6),
        "ihc_neg_ihcg_ci_hi": round(a_ig_m_ci[2], 6),
        "ihc_neg_radgen_auc": round(a_rg_m, 6),
        "ihc_neg_radgen_ci_lo": round(a_rg_m_ci[1], 6),
        "ihc_neg_radgen_ci_hi": round(a_rg_m_ci[2], 6),
        "ihc_neg_dauc": round(d_ig_m, 6),
        "ihc_neg_ci_lo": round(lo_ig_m, 6),
        "ihc_neg_ci_hi": round(hi_ig_m, 6),
        "ihc_neg_p": float(p_ig_m),
        "ihc_pos_ihcg_auc": round(a_ig_p, 6),
        "ihc_pos_ihcg_ci_lo": round(a_ig_p_ci[1], 6),
        "ihc_pos_ihcg_ci_hi": round(a_ig_p_ci[2], 6),
        "ihc_pos_radgen_auc": round(a_rg_p, 6),
        "ihc_pos_radgen_ci_lo": round(a_rg_p_ci[1], 6),
        "ihc_pos_radgen_ci_hi": round(a_rg_p_ci[2], 6),
        "ihc_pos_dauc": round(d_ig_p, 6),
        "ihc_pos_p": float(p_ig_p),
    }


def audit_source_data_discrepancies(
    data_dir: Path | None = None,
    _loaded: tuple[Path, pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit prose-versus-Source-Data discrepancies across MOESM3, MOESM5, MOESM6, and MOESM8."""
    src, df1a, _, _ = _loaded if _loaded is not None else _load_merged(data_dir)
    df3e = pd.read_excel(src / "43018_2022_416_MOESM5_ESM.xlsx", sheet_name="3E")
    df4a = pd.read_excel(src / "43018_2022_416_MOESM6_ESM.xlsx", sheet_name="4A")
    df4c = pd.read_excel(src / "43018_2022_416_MOESM6_ESM.xlsx", sheet_name="4C")
    df6b_dy = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6B-DyAM")
    df6b_lr = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6B-LR")
    df6c = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6C-PFSR")

    cox_map = {r["covariate"]: (float(r["exp(coef)"]), float(r["p"])) for _, r in df4a.iterrows()}
    egfr_hr, egfr_p = cox_map["EGFR Mutation"]
    stk_hr, stk_p = cox_map["STK11 Mutation"]
    tmb_hr, tmb_p = cox_map["TMB"]

    gcomb = df4c[df4c["model"] == "LR Gen-Combined"].iloc[0]
    ihcg_v = df3e[df3e["model"] == "LR IHC-G-Valid"].iloc[0]
    pfs_dyam = km_4mo(df6b_dy)
    pfs_lr = km_4mo(df6b_lr)
    mid6c = df6c.iloc[len(df6c) // 2]
    r6c_val = float(mid6c["Parenchymal Attention PFS ratio (Q1 vs. Q4) after Reweighting"])
    r6c_err = float(mid6c["Parenchymal Attention PFS ratio (Q1 vs. Q4) after Reweighting_err"])

    pdl1_zero = int((df1a["PD-L1 Score"] == 0).sum())
    pdl1_1_49 = int(((df1a["PD-L1 Score"] >= 1) & (df1a["PD-L1 Score"] < 50)).sum())
    pdl1_ge50 = int((df1a["PD-L1 Score"] >= 50).sum())
    pdl1_na = int(df1a["PD-L1 Score"].isna().sum())

    return {
        "cox_egfr_hr": round(egfr_hr, 6),
        "cox_egfr_p": float(egfr_p),
        "cox_stk11_hr": round(stk_hr, 6),
        "cox_stk11_p": float(stk_p),
        "cox_tmb_hr": round(tmb_hr, 6),
        "cox_tmb_p": float(tmb_p),
        "gen_comb_source_ci_lo": round(float(gcomb["auc_lower_95CI"]), 6),
        "gen_comb_source_ci_hi": round(float(gcomb["auc_upper_95CI"]), 6),
        "ihcg_valid_source_ci_lo": round(float(ihcg_v["auc_lower_95CI"]), 6),
        "ihcg_valid_source_ci_hi": round(float(ihcg_v["auc_upper_95CI"]), 6),
        "pfs_4mo_ratio_dyam": pfs_dyam["ratio"],
        "pfs_4mo_dyam_q1_rate": pfs_dyam["q1_prog_rate"],
        "pfs_4mo_dyam_q4_rate": pfs_dyam["q4_prog_rate"],
        "pfs_4mo_dyam_binom_ci_lo": pfs_dyam["binom_ci_lo"],
        "pfs_4mo_dyam_binom_ci_hi": pfs_dyam["binom_ci_hi"],
        "pfs_4mo_dyam_poisson_ci_lo": pfs_dyam["poisson_ci_lo"],
        "pfs_4mo_dyam_poisson_ci_hi": pfs_dyam["poisson_ci_hi"],
        "pfs_4mo_ratio_lr": pfs_lr["ratio"],
        "pfs_4mo_lr_binom_ci_lo": pfs_lr["binom_ci_lo"],
        "pfs_4mo_lr_binom_ci_hi": pfs_lr["binom_ci_hi"],
        "pfs_6c_m1_ratio": round(r6c_val, 6),
        "pfs_6c_m1_err": round(r6c_err, 6),
        "pdl1_zero_n": pdl1_zero,
        "pdl1_1_49_n": pdl1_1_49,
        "pdl1_ge50_n": pdl1_ge50,
        "pdl1_missing_n": pdl1_na,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    loaded = _load_merged(data_dir)
    c1 = audit_headline_aucs_and_paired_delong(_loaded=loaded)
    c2 = audit_ihc_missingness_confounding(_loaded=loaded)
    c34 = audit_source_data_discrepancies(_loaded=loaded)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c34):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "nsclc_full_cohort": {
                "eligible_n": c1["n_total"],
                "evaluated_n": c1["n_total"],
                "events": c1["n_nonresponders"],
                "non_events": c1["n_responders"],
                "note": "Full NSCLC PD-(L)1 blockade cohort (N=247: 185 SD/PD non-responders [label=1], 62 CR/PR responders [label=0]).",
            },
            "pdl1_known_subset": {
                "eligible_n": c1["n_total"],
                "evaluated_n": c1["n_pdl1_known"],
                "note": "Patients with recorded PD-L1 Score in MOESM3 1A (N=201; 46 missing).",
            },
            "ihc_missing_subgroup": {
                "eligible_n": c1["n_total"],
                "evaluated_n": c2["n_ihc_missing"],
                "events": c2["n_ihc_missing"] - c2["n_resp_ihc_missing"],
                "non_events": c2["n_resp_ihc_missing"],
                "note": "Patients without IHC texture features (N=142; 20 responders [14.1%]).",
            },
            "ihc_present_subgroup": {
                "eligible_n": c1["n_total"],
                "evaluated_n": c2["n_ihc_present"],
                "events": c2["n_ihc_present"] - c2["n_resp_ihc_present"],
                "non_events": c2["n_resp_ihc_present"],
                "note": "Patients with IHC texture features (N=105; 105/105 have PD-L1 > 0; 42 responders [40.0%]).",
            },
            "pfs_quartiles_q1_q4": {
                "eligible_n": 124,
                "evaluated_n": 124,
                "note": "Extreme quartiles Q1 (N=62) and Q4 (N=62) from MOESM8 6B-DyAM 4-month PFS Kaplan-Meier table.",
            },
        },
        "model_settings_and_seeds": {
            "n_splits": 10,
            "alpha": 0.05,
            "estimator": "Exact midrank DeLong ROC covariance, paired DeLong tests, 10-fold LogisticRegression (C=0.5, class_weight=balanced) on exact MOESM17 folds, KM 4-month progression ratio",
            "notes": "Deterministic evaluation on official MOESM17 out-of-fold predictions and exact fold indices.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_DYAM_VS_PDL1_TPS_MATCHED",
                "label": "Matched N=201 AUC: LR PDL1-TPS vs primary DyAM",
                "assumption_changed": "Evaluate paired DeLong test on exact matched N=201 PD-L1 subset",
                "baseline_value": c1["tps_auc"],
                "perturbed_value": c1["dyam_pdl1_matched_auc"],
                "delta": round(c1["dyam_pdl1_matched_auc"] - c1["tps_auc"], 6),
                "baseline_metric_key": "tps_auc",
                "perturbed_metric_key": "dyam_pdl1_matched_auc",
                "p_value": c1["p_dyam_vs_tps"],
                "p_value_metric_key": "p_dyam_vs_tps",
                "n_evaluated": c1["n_pdl1_known"],
                "direction_preserved": True,
                "note": "DyAM +0.0743 edge over LR PDL1-TPS is not statistically significant on matched N=201 (p=0.1051).",
            },
            {
                "check_id": "S2_DYAM_VS_BIMODAL_RADGEN",
                "label": "Full N=247 AUC: bimodal DyAM Rad+Gen vs full DyAM Rad+IHC-A+Gen+PDL1",
                "assumption_changed": "Remove pathology IHC/PD-L1 channel from DyAM",
                "baseline_value": c1["dyam_radgen_auc"],
                "perturbed_value": c1["dyam_auc"],
                "delta": round(c1["dyam_auc"] - c1["dyam_radgen_auc"], 6),
                "baseline_metric_key": "dyam_radgen_auc",
                "perturbed_metric_key": "dyam_auc",
                "p_value": c1["p_dyam_vs_radgen"],
                "p_value_metric_key": "p_dyam_vs_radgen",
                "n_evaluated": c1["n_total"],
                "direction_preserved": True,
                "note": "3-mode DyAM does not significantly outperform bimodal Rad+Gen (dAUC=+0.0389, p=0.1311).",
            },
            {
                "check_id": "S3_DYAM_VS_TABULAR_STACK",
                "label": "Full N=247 AUC: 10-fold LR unimodal stack (no missingness flags) vs primary DyAM",
                "assumption_changed": "Replace DyAM attention fusion with L2 logistic stack on exact MOESM17 folds",
                "baseline_value": c1["stack_nomiss_auc"],
                "perturbed_value": c1["dyam_auc"],
                "delta": round(c1["dyam_auc"] - c1["stack_nomiss_auc"], 6),
                "baseline_metric_key": "stack_nomiss_auc",
                "perturbed_metric_key": "dyam_auc",
                "p_value": c1["p_dyam_vs_stack_nomiss"],
                "p_value_metric_key": "p_dyam_vs_stack_nomiss",
                "n_evaluated": c1["n_total"],
                "direction_preserved": True,
                "note": "Simple 10-fold logistic stack reaches AUC=0.7508 (paired DeLong vs DyAM p=0.1290).",
            },
            {
                "check_id": "S4_IHC_MISSING_SUBGROUP_DEGRADATION",
                "label": "IHC-missing subgroup (N=142) AUC: bimodal DyAM Rad+Gen vs automated DyAM Rad+IHC-G+Gen",
                "assumption_changed": "Restrict evaluation to the 142 patients lacking IHC texture features",
                "baseline_value": c2["ihc_neg_radgen_auc"],
                "perturbed_value": c2["ihc_neg_ihcg_auc"],
                "delta": round(c2["ihc_neg_ihcg_auc"] - c2["ihc_neg_radgen_auc"], 6),
                "baseline_metric_key": "ihc_neg_radgen_auc",
                "perturbed_metric_key": "ihc_neg_ihcg_auc",
                "p_value": c2["ihc_neg_p"],
                "p_value_metric_key": "ihc_neg_p",
                "n_evaluated": c2["n_ihc_missing"],
                "direction_preserved": False,
                "note": "Inside IHC-missing patients, adding IHC-G significantly degrades AUC (-0.0611, p=0.0493).",
            },
            {
                "check_id": "S5_DYAM_FOLD_ZPOOL_CALIBRATION",
                "label": "Primary DyAM AUC: pooled out-of-fold vs within-fold z-standardized pooled",
                "assumption_changed": "Standardize DyAM scores within each CV fold prior to pooling",
                "baseline_value": c1["dyam_auc"],
                "perturbed_value": c1["dyam_zpool_auc"],
                "delta": round(c1["dyam_zpool_auc"] - c1["dyam_auc"], 6),
                "baseline_metric_key": "dyam_auc",
                "perturbed_metric_key": "dyam_zpool_auc",
                "p_value": None,
                "n_evaluated": c1["n_total"],
                "direction_preserved": True,
                "note": "Minimal attenuation from 0.7982 to 0.7823 rules out severe cross-fold score-shift inflation.",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    OUT_JSON.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    OUT_INTER.write_text(json.dumps(intermediates, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON.name} ({len(metrics)} flat keys) and {OUT_INTER.name}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
