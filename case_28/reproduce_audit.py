#!/usr/bin/env python3
"""Deterministic offline reproduction & stress-test audit for Case 28:
Vanguri et al., Nature Cancer (2022) — PMC9586871.

Reads the official Nature Cancer Source Data Excel workbooks (MOESM3, MOESM5,
MOESM6, MOESM8, MOESM17) from DATA_DIR (defaulting to data/case_28/) and writes
audit_metrics.json.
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

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_28/ directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    if os.environ.get("DATA_DIR"):
        return Path(os.environ["DATA_DIR"])
    repo_root = HERE.parent.parent
    candidates = [
        HERE / "data",
        repo_root / "data" / "case_28",
    ]
    for cand in candidates:
        if (cand / "nature_source_data" / "43018_2022_416_MOESM17_ESM.xlsx").is_file():
            return cand
    raise FileNotFoundError(
        "Could not locate nature_source_data/43018_2022_416_MOESM17_ESM.xlsx; set DATA_DIR."
    )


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


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    src = resolve_data_dir(data_dir) / "nature_source_data"
    df1a = pd.read_excel(src / "43018_2022_416_MOESM3_ESM.xlsx", sheet_name="1A")
    df3e = pd.read_excel(src / "43018_2022_416_MOESM5_ESM.xlsx", sheet_name="3E")
    df4a = pd.read_excel(src / "43018_2022_416_MOESM6_ESM.xlsx", sheet_name="4A")
    df4c = pd.read_excel(src / "43018_2022_416_MOESM6_ESM.xlsx", sheet_name="4C")
    df6b_dy = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6B-DyAM")
    df6b_lr = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6B-LR")
    df6c = pd.read_excel(src / "43018_2022_416_MOESM8_ESM.xlsx", sheet_name="6C-PFSR")
    df17 = pd.read_excel(src / "43018_2022_416_MOESM17_ESM.xlsx")

    dyam = "DyAM Rad+IHC-A+Gen+PDL1"
    mrg = df1a[["main_index", "Response", "PD-L1 Score", "TMB"]].merge(
        df17.rename(columns={"Unnamed: 0": "main_index"}), on="main_index", how="inner"
    )
    y_all = mrg[f"{dyam} label"].astype(int).values
    assert len(mrg) == 247
    assert int(((mrg["Response"] == "SD/PD").astype(int).values == y_all).sum()) == 247

    n_total = int(len(mrg))
    n_nonresponders = int(y_all.sum())
    n_responders = int(n_total - n_nonresponders)

    # 1. Headline pooled 10-fold CV ROC-AUC reproduction (MOESM17)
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
    headline_models: dict[str, dict[str, Any]] = {}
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
        headline_models[m] = {
            "n": int(ok.sum()),
            "auc": round(a, 6),
            "ci_lo": round(lo, 6),
            "ci_hi": round(hi, 6),
            "fold_mean": fmean,
            "zpool": zpool,
            "ap_r": round(ap_r, 6),
        }

    # 2. Matched-denominator paired DeLong & 10-fold tabular baselines
    s_dy = mrg[f"{dyam} score"].astype(float).values
    folds = mrg[f"{dyam} fold"].astype(int).values
    paired_comparisons: dict[str, dict[str, Any]] = {}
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
        paired_comparisons[comp] = {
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
    a_rt, lo_rt, hi_rt = delong_ci(y_all[ok_raw], raw_tps_scores)
    a1r, a2r, dr, lor, hir, pvr = paired_delong(y_all[ok_raw], s_dy[ok_raw], raw_tps_scores)
    paired_comparisons["Raw PD-L1 Score"] = {
        "n": int(ok_raw.sum()),
        "dyam_auc": round(a1r, 6),
        "comp_auc": round(a2r, 6),
        "comp_ci_lo": round(lo_rt, 6),
        "comp_ci_hi": round(hi_rt, 6),
        "delta_auc": round(dr, 6),
        "ci_lo": round(lor, 6),
        "ci_hi": round(hir, 6),
        "p": float(pvr),
    }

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
    tabular_baselines: dict[str, dict[str, Any]] = {}
    for nm, xd in [
        ("Stack(Rad+TPS+IHC+Gen,nomiss)", x_st_nom),
        ("Raw(TPS+miss+pos+TMB,same10F)", x_raw_ft),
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
        a1s, a2s, ds, los, his, pvs = paired_delong(y_all, s_dy, oof)
        tabular_baselines[nm] = {
            "n": n_total,
            "auc": round(a_tb, 6),
            "ci_lo": round(lo_tb, 6),
            "ci_hi": round(hi_tb, 6),
            "dyam_auc": round(a1s, 6),
            "delta_auc": round(ds, 6),
            "delta_ci_lo": round(los, 6),
            "delta_ci_hi": round(his, 6),
            "p": float(pvs),
        }

    # 3. Informative IHC missingness confounding in IHC-G model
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
    a_ig_p, a_rg_p, d_ig_p, lo_ig_p, hi_ig_p, p_ig_p = paired_delong(
        y_all[has_ihc], s_ihcg[has_ihc], s_rg[has_ihc]
    )

    # 4. Prose-vs-Source-Data discrepancies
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

    metrics: dict[str, Any] = {
        "n_total": n_total,
        "n_responders": n_responders,
        "n_nonresponders": n_nonresponders,
        "n_pdl1_known": int(ok_raw.sum()),
        "n_rad_known": int(headline_models["LR Rad-Average"]["n"]),
        "n_ihc_present": n_ihc_present,
        "n_ihc_missing": n_ihc_missing,
        "n_ihc_present_pdl1_pos": n_ihc_present_pdl1_pos,
        "n_resp_ihc_present": n_resp_ihc_present,
        "n_resp_ihc_missing": n_resp_ihc_missing,
        "resp_rate_ihc_present": round(n_resp_ihc_present / n_ihc_present, 6),
        "resp_rate_ihc_missing": round(n_resp_ihc_missing / n_ihc_missing, 6),
        # Flat headline AUCs
        "dyam_auc": headline_models[dyam]["auc"],
        "dyam_ci_lo": headline_models[dyam]["ci_lo"],
        "dyam_ci_hi": headline_models[dyam]["ci_hi"],
        "dyam_fold_mean_auc": headline_models[dyam]["fold_mean"],
        "dyam_zpool_auc": headline_models[dyam]["zpool"],
        "dyam_ap_r": headline_models[dyam]["ap_r"],
        "dyam_ihcg_auc": headline_models["DyAM Rad+IHC-G+Gen"]["auc"],
        "dyam_radgen_auc": headline_models["DyAM Rad+Gen"]["auc"],
        "tps_auc": headline_models["LR PDL1-TPS"]["auc"],
        "raw_tps_auc": round(a2r, 6),
        "tmb_auc": headline_models["LR Gen-Only-TMB"]["auc"],
        "gen_comb_auc": headline_models["LR Gen-Combined"]["auc"],
        "rad_avg_auc": headline_models["LR Rad-Average"]["auc"],
        "mavg_auc": headline_models["LR Multimodal-Average"]["auc"],
        "stack_nomiss_auc": tabular_baselines["Stack(Rad+TPS+IHC+Gen,nomiss)"]["auc"],
        "raw_tabular_auc": tabular_baselines["Raw(TPS+miss+pos+TMB,same10F)"]["auc"],
        # Flat paired DeLong p-values & deltas
        "p_dyam_vs_tmb": paired_comparisons["LR Gen-Only-TMB"]["p"],
        "p_dyam_vs_rad": paired_comparisons["LR Rad-Average"]["p"],
        "p_dyam_vs_mavg": paired_comparisons["LR Multimodal-Average"]["p"],
        "p_dyam_vs_tps": paired_comparisons["LR PDL1-TPS"]["p"],
        "p_dyam_vs_raw_tps": float(pvr),
        "p_dyam_vs_radgen": paired_comparisons["DyAM Rad+Gen"]["p"],
        "p_dyam_vs_stack_nomiss": tabular_baselines["Stack(Rad+TPS+IHC+Gen,nomiss)"]["p"],
        "p_dyam_vs_raw_tabular": tabular_baselines["Raw(TPS+miss+pos+TMB,same10F)"]["p"],
        # Informative missingness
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
        # Discrepancies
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
        "pfs_4mo_ratio_lr": pfs_lr["ratio"],
        "pfs_6c_m1_ratio": round(r6c_val, 6),
        "pfs_6c_m1_err": round(r6c_err, 6),
        "pdl1_zero_n": pdl1_zero,
        "pdl1_1_49_n": pdl1_1_49,
        "pdl1_ge50_n": pdl1_ge50,
        "pdl1_missing_n": pdl1_na,
        # Structured sub-tables
        "headline_models": headline_models,
        "paired_comparisons": paired_comparisons,
        "tabular_baselines": tabular_baselines,
        "pfs_4mo_dyam": pfs_dyam,
        "pfs_4mo_lr": pfs_lr,
    }
    return metrics


def main() -> None:
    metrics = run_audit()
    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} ({len(metrics)} top-level keys)")


if __name__ == "__main__":
    main()
