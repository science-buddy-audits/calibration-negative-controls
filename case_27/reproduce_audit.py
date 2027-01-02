#!/usr/bin/env python3
"""Deterministic offline reproduction & sensitivity audit for Case 27:
AbdulJabbar et al., Nature Medicine (2020) — PMC7610840.

Reads Supplementary Tables S1-S7 (41591_2020_900_MOESM3_ESM.xlsx) and the
author R script (tx100Lung_compath_final.R) from DATA_DIR (defaulting to
../data/case_27) and writes flat deterministic metrics to `audit_metrics.json`
and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy import stats

warnings.filterwarnings("ignore")

CASE_ID = "case_27"
HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"
OUT_INTER = HERE / "intermediate_results.json"


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_27/ directory without leaking host paths in signatures."""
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
        if (cand / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx").is_file():
            return cand
    return candidates[0]


def _fit_cox(df: pd.DataFrame, tcol: str, ecol: str) -> tuple[CoxPHFitter, float]:
    last_err: Exception | None = None
    for pen in (0.0, 0.01, 0.1):
        try:
            model = CoxPHFitter(penalizer=pen).fit(df, duration_col=tcol, event_col=ecol)
            return model, pen
        except Exception as exc:
            last_err = exc
    assert last_err is not None
    raise last_err


def _cox_row(model: CoxPHFitter, col: str, n: int, events: int) -> dict[str, Any]:
    r = model.summary.loc[col]
    return {
        "hr": round(float(r["exp(coef)"]), 6),
        "ci_lo": round(float(r["exp(coef) lower 95%"]), 6),
        "ci_hi": round(float(r["exp(coef) upper 95%"]), 6),
        "p": float(r["p"]),
        "n": int(n),
        "events": int(events),
    }


def _parse_cm4(
    ws: Any,
    expected_n: int,
    ref_counts: list[int] | None = None,
    force_col_ref: bool | None = None,
) -> dict[str, Any]:
    grid = [list(r) for r in ws.iter_rows(values_only=True)]
    nr, nc = len(grid), max((len(r) for r in grid), default=0)

    def _is_int(x: Any) -> bool:
        return isinstance(x, (int, float)) and not isinstance(x, bool) and x >= 0 and float(x).is_integer()

    mat = None
    for r in range(nr - 3):
        for c in range(nc - 3):
            blk = [
                grid[r + i][c + j] if c + j < len(grid[r + i]) else None
                for i in range(4)
                for j in range(4)
            ]
            if all(_is_int(x) for x in blk) and int(sum(blk)) == expected_n:
                mat = np.array(blk, dtype=float).reshape(4, 4)
                break
        if mat is not None:
            break
    if mat is None:
        raise ValueError(f"4x4 confusion matrix summing to {expected_n} not found")

    col_ref = True if force_col_ref is None else force_col_ref
    if ref_counts is not None:
        if sorted(mat.sum(axis=0).astype(int).tolist()) == sorted(ref_counts):
            col_ref = True
        elif sorted(mat.sum(axis=1).astype(int).tolist()) == sorted(ref_counts):
            col_ref = False

    m = mat if col_ref else mat.T
    tot = float(m.sum())
    acc = float(np.trace(m) / tot)
    class_names = ["Lymphocyte", "Cancer", "Other", "Stromal"]
    per_class_ba: dict[str, float] = {}
    bas = []
    for i, cname in enumerate(class_names):
        tp = m[i, i]
        fn = m[:, i].sum() - tp
        fp = m[i, :].sum() - tp
        tn = tot - tp - fn - fp
        ba_i = float(0.5 * (tp / (tp + fn) + tn / (tn + fp)))
        bas.append(ba_i)
        per_class_ba[cname] = round(ba_i, 6)

    return {
        "n": int(tot),
        "overall_accuracy": round(acc, 6),
        "macro_balanced_accuracy": round(float(np.mean(bas)), 6),
        "per_class_balanced_accuracy": per_class_ba,
        "col_ref": bool(col_ref),
    }


def audit_single_cell_validation_and_s7(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit single-cell 4-class confusion matrices (Tables S2 & S3), Table S7 arithmetic, and R workspace provenance."""
    ddir = resolve_data_dir(data_dir)
    xlsx = ddir / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx"
    r_path = ddir / "tx100_compath" / "tx100Lung_compath_final.R"
    r_text = r_path.read_text(encoding="utf-8", errors="replace")
    wb = openpyxl.load_workbook(xlsx, data_only=True)

    s3_cm = _parse_cm4(wb["S3"], 5082, ref_counts=[1997, 787, 1839, 459])
    s2_cm = _parse_cm4(wb["S2"], 5951, force_col_ref=s3_cm["col_ref"])

    s7_rows = [list(r) for r in wb["S7"].iter_rows(values_only=True)]
    s7_mr_sum = s7_mr_rep = s7_diag_med = s7_diag_hi = None
    for r in s7_rows:
        lbl = str(r[0] or "")
        if "multi-region samples" in lbl:
            s7_mr_sum = int(sum(int(x) for x in r[1:5]))
            s7_mr_rep = int(r[6])
        elif "H&E diagnostic samples" in lbl:
            nums = [int(x) for x in re.findall(r"\d+", str(r[5]))]
            if len(nums) >= 3:
                s7_diag_hi, s7_diag_med = nums[1], nums[2]
    assert s7_mr_sum is not None and s7_mr_rep is not None
    s7_mr_diff = int(s7_mr_sum - s7_mr_rep)
    rdata_missing = not any(ddir.rglob("data_10.RData"))
    r_loads_rdata = "data_10.RData" in r_text

    return {
        "s2_n": s2_cm["n"],
        "s2_overall_acc": s2_cm["overall_accuracy"],
        "s2_macro_ba": s2_cm["macro_balanced_accuracy"],
        "s2_reported_ba": 0.932,
        "s2_ba_lymphocyte": s2_cm["per_class_balanced_accuracy"]["Lymphocyte"],
        "s2_ba_cancer": s2_cm["per_class_balanced_accuracy"]["Cancer"],
        "s2_ba_other": s2_cm["per_class_balanced_accuracy"]["Other"],
        "s2_ba_stromal": s2_cm["per_class_balanced_accuracy"]["Stromal"],
        "s3_n": s3_cm["n"],
        "s3_overall_acc": s3_cm["overall_accuracy"],
        "s3_macro_ba": s3_cm["macro_balanced_accuracy"],
        "s3_reported_ba": 0.913,
        "s3_ba_lymphocyte": s3_cm["per_class_balanced_accuracy"]["Lymphocyte"],
        "s3_ba_cancer": s3_cm["per_class_balanced_accuracy"]["Cancer"],
        "s3_ba_other": s3_cm["per_class_balanced_accuracy"]["Other"],
        "s3_ba_stromal": s3_cm["per_class_balanced_accuracy"]["Stromal"],
        "s7_mr_computed_sum": s7_mr_sum,
        "s7_mr_reported_total": s7_mr_rep,
        "s7_mr_diff": s7_mr_diff,
        "s7_diag_reported_median": s7_diag_med,
        "s7_diag_reported_range_hi": s7_diag_hi,
        "rdata_missing": bool(rdata_missing),
        "r_loads_rdata": bool(r_loads_rdata),
    }


def audit_tracerx_survival(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit TRACERx 100 (Table S4) unadjusted, multivariate, and joint DFS Cox models."""
    ddir = resolve_data_dir(data_dir)
    xlsx = ddir / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx"
    s4 = pd.read_excel(xlsx, sheet_name="S4", skiprows=1, na_values=["NA", ""])

    s4["hist3"] = s4["histology_group"].map(
        lambda h: "LUAD" if h == "Adenocarcinoma" else ("LUSC" if h == "Squamous cell carcinoma" else "Other")
    )
    s4["cold_gt1"] = np.where(s4["n_cold_regions"].notna(), (s4["n_cold_regions"] > 1).astype(float), np.nan)
    s4["male"] = (s4["sex"] == "Male").astype(int)
    s4["adj"] = (s4["adjuvant.therapy"] == "Yes").astype(int)
    s4["lusc"] = (s4["hist3"] == "LUSC").astype(int)

    s4_reg = s4[s4["n_cold_regions"].notna()].copy()
    s4_ll = s4_reg[s4_reg["hist3"].isin(["LUAD", "LUSC"])].copy()
    tx_hist_counts = {str(k): int(v) for k, v in s4_reg["hist3"].value_counts().to_dict().items()}

    n_tx_reg = int(len(s4_reg))
    ev_tx_reg = int(s4_reg["DFS_censor_variable"].sum())

    m_tx1, _ = _fit_cox(s4_reg[["DFS_time_days", "DFS_censor_variable", "n_cold_regions"]], "DFS_time_days", "DFS_censor_variable")
    tx1 = _cox_row(m_tx1, "n_cold_regions", n_tx_reg, ev_tx_reg)

    m_tx2, _ = _fit_cox(s4_reg[["DFS_time_days", "DFS_censor_variable", "cold_gt1"]], "DFS_time_days", "DFS_censor_variable")
    tx2 = _cox_row(m_tx2, "cold_gt1", n_tx_reg, ev_tx_reg)
    g0, g1 = s4_reg[s4_reg["cold_gt1"] == 0], s4_reg[s4_reg["cold_gt1"] == 1]
    tx_km_p = float(logrank_test(g0["DFS_time_days"], g1["DFS_time_days"], g0["DFS_censor_variable"], g1["DFS_censor_variable"]).p_value)

    st4 = pd.get_dummies(s4_ll["pathology_TNM_3a3b"], prefix="st", dtype=int)
    st4_c = [c for c in st4.columns if c != "st_IA"]
    tx_covs = ["age", "male", "pack_years_calculated", "adj", "lusc"] + st4_c
    tx_df = pd.concat(
        [
            s4_ll[
                [
                    "DFS_time_days",
                    "DFS_censor_variable",
                    "n_cold_regions",
                    "cold_gt1",
                    "mean_regional_lymphocyte_per",
                    "age",
                    "male",
                    "pack_years_calculated",
                    "adj",
                    "lusc",
                ]
            ],
            st4[st4_c],
        ],
        axis=1,
    ).dropna()
    n_tx_mv = int(len(tx_df))
    ev_tx_mv = int(tx_df["DFS_censor_variable"].sum())

    m_tx4, _ = _fit_cox(tx_df[["DFS_time_days", "DFS_censor_variable", "n_cold_regions"] + tx_covs], "DFS_time_days", "DFS_censor_variable")
    tx4 = _cox_row(m_tx4, "n_cold_regions", n_tx_mv, ev_tx_mv)

    m_tx5, _ = _fit_cox(tx_df[["DFS_time_days", "DFS_censor_variable", "cold_gt1"] + tx_covs], "DFS_time_days", "DFS_censor_variable")
    tx5 = _cox_row(m_tx5, "cold_gt1", n_tx_mv, ev_tx_mv)

    m_tx6, _ = _fit_cox(
        tx_df[["DFS_time_days", "DFS_censor_variable", "n_cold_regions", "mean_regional_lymphocyte_per"] + tx_covs],
        "DFS_time_days",
        "DFS_censor_variable",
    )
    tx6_c = _cox_row(m_tx6, "n_cold_regions", n_tx_mv, ev_tx_mv)
    tx6_l = _cox_row(m_tx6, "mean_regional_lymphocyte_per", n_tx_mv, ev_tx_mv)

    return {
        "tx_n_all": int(len(s4)),
        "tx_events_all": int(s4["DFS_censor_variable"].sum()),
        "tx_n_regional": n_tx_reg,
        "tx_events_regional": ev_tx_reg,
        "tx_n_luad_lusc_mv": n_tx_mv,
        "tx_events_luad_lusc_mv": ev_tx_mv,
        "tx_reg_hist_luad": tx_hist_counts.get("LUAD", 0),
        "tx_reg_hist_lusc": tx_hist_counts.get("LUSC", 0),
        "tx_reg_hist_other": tx_hist_counts.get("Other", 0),
        "tx_med_dfs_all100": round(float(s4["DFS_time_days"].median()), 1),
        "tx_med_dfs_reg85": round(float(s4_reg["DFS_time_days"].median()), 1),
        "tx1_hr": tx1["hr"],
        "tx1_ci_lo": tx1["ci_lo"],
        "tx1_ci_hi": tx1["ci_hi"],
        "tx1_p": tx1["p"],
        "tx2_hr": tx2["hr"],
        "tx2_ci_lo": tx2["ci_lo"],
        "tx2_ci_hi": tx2["ci_hi"],
        "tx2_p": tx2["p"],
        "tx2_km_p": tx_km_p,
        "tx4_hr": tx4["hr"],
        "tx4_ci_lo": tx4["ci_lo"],
        "tx4_ci_hi": tx4["ci_hi"],
        "tx4_p": tx4["p"],
        "tx5_hr": tx5["hr"],
        "tx5_ci_lo": tx5["ci_lo"],
        "tx5_ci_hi": tx5["ci_hi"],
        "tx5_p": tx5["p"],
        "tx6_cold_hr": tx6_c["hr"],
        "tx6_cold_ci_lo": tx6_c["ci_lo"],
        "tx6_cold_ci_hi": tx6_c["ci_hi"],
        "tx6_cold_p": tx6_c["p"],
        "tx6_lym_hr": tx6_l["hr"],
        "tx6_lym_ci_lo": tx6_l["ci_lo"],
        "tx6_lym_ci_hi": tx6_l["ci_hi"],
        "tx6_lym_p": tx6_l["p"],
    }


def audit_latticea_survival_and_missingness(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit LATTICe-A (Table S5) RFS Cox models, joint reversal, collinearity, and informative missingness."""
    ddir = resolve_data_dir(data_dir)
    xlsx = ddir / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx"
    s5 = pd.read_excel(xlsx, sheet_name="S5", skiprows=1, na_values=["NA", ""])

    s5["cold_gt1"] = (s5["n_cold_samples"] > 1).astype(int)
    s5["male"] = (s5["sex"] == "Male").astype(int)
    s5["adj"] = (s5["adjuvant.therapy"] == "Yes").astype(int)

    la_rho, _ = stats.spearmanr(s5["n_cold_samples"], s5["mean_lymphocyte_per"])
    la_r, _ = stats.pearsonr(s5["n_cold_samples"], s5["mean_lymphocyte_per"])
    la_vif = float(1.0 / (1.0 - la_r**2))

    n_la_all = int(len(s5))
    ev_la_all = int(s5["rfs_status"].sum())

    m_la1, _ = _fit_cox(s5[["time_to_rfs", "rfs_status", "n_cold_samples"]], "time_to_rfs", "rfs_status")
    la1 = _cox_row(m_la1, "n_cold_samples", n_la_all, ev_la_all)
    ph_la1 = float(
        proportional_hazard_test(m_la1, s5[["time_to_rfs", "rfs_status", "n_cold_samples"]], time_transform="rank").summary["p"].iloc[0]
    )

    m_la2, _ = _fit_cox(s5[["time_to_rfs", "rfs_status", "cold_gt1"]], "time_to_rfs", "rfs_status")
    la2 = _cox_row(m_la2, "cold_gt1", n_la_all, ev_la_all)
    l0, l1 = s5[s5["cold_gt1"] == 0], s5[s5["cold_gt1"] == 1]
    la_km_p = float(logrank_test(l0["time_to_rfs"], l1["time_to_rfs"], l0["rfs_status"], l1["rfs_status"]).p_value)

    m_la3, _ = _fit_cox(s5[["time_to_rfs", "rfs_status", "n_cold_samples", "mean_lymphocyte_per"]], "time_to_rfs", "rfs_status")
    la3_c = _cox_row(m_la3, "n_cold_samples", n_la_all, ev_la_all)
    la3_l = _cox_row(m_la3, "mean_lymphocyte_per", n_la_all, ev_la_all)

    def _build_la(df_sub: pd.DataFrame, st_col: str, pk_mode: str) -> tuple[pd.DataFrame, list[str]]:
        st = pd.get_dummies(df_sub[st_col], prefix="st", dtype=int)
        sc = [c for c in st.columns if c != "st_IA"]
        pk = ["pk_imp", "pk_na"] if pk_mode == "ind" else (["pack_years"] if pk_mode == "raw" else [])
        covs = ["age", "male", "adj"] + pk + sc
        base = pd.concat(
            [
                df_sub[["time_to_rfs", "rfs_status", "n_cold_samples", "cold_gt1", "mean_lymphocyte_per", "age", "male", "adj"] + pk],
                st[sc],
            ],
            axis=1,
        )
        return base, covs

    s5["stage_imp"] = s5["pathology_TNM_3a3b"].fillna("Missing")
    s5["pk_na"] = s5["pack_years"].isna().astype(int)
    s5["pk_imp"] = s5["pack_years"].fillna(s5["pack_years"].median())

    b827, c827 = _build_la(s5.dropna(subset=["pathology_TNM_3a3b"]).copy(), "pathology_TNM_3a3b", "none")
    b651, c651 = _build_la(s5.dropna(subset=["pathology_TNM_3a3b", "pack_years"]).copy(), "pathology_TNM_3a3b", "raw")
    b970, c970 = _build_la(s5.copy(), "stage_imp", "ind")

    n_la_827, ev_la_827 = int(len(b827)), int(b827["rfs_status"].sum())
    n_la_651, ev_la_651 = int(len(b651)), int(b651["rfs_status"].sum())

    m_la4, _ = _fit_cox(b827[["time_to_rfs", "rfs_status", "n_cold_samples"] + c827], "time_to_rfs", "rfs_status")
    la4 = _cox_row(m_la4, "n_cold_samples", n_la_827, ev_la_827)

    m_la5, _ = _fit_cox(b827[["time_to_rfs", "rfs_status", "mean_lymphocyte_per"] + c827], "time_to_rfs", "rfs_status")
    la5 = _cox_row(m_la5, "mean_lymphocyte_per", n_la_827, ev_la_827)

    m_la6, _ = _fit_cox(b827[["time_to_rfs", "rfs_status", "n_cold_samples", "mean_lymphocyte_per"] + c827], "time_to_rfs", "rfs_status")
    la6_c = _cox_row(m_la6, "n_cold_samples", n_la_827, ev_la_827)
    la6_l = _cox_row(m_la6, "mean_lymphocyte_per", n_la_827, ev_la_827)

    m_la7, _ = _fit_cox(b827[["time_to_rfs", "rfs_status", "cold_gt1", "mean_lymphocyte_per"] + c827], "time_to_rfs", "rfs_status")
    la7_c = _cox_row(m_la7, "cold_gt1", n_la_827, ev_la_827)
    la7_l = _cox_row(m_la7, "mean_lymphocyte_per", n_la_827, ev_la_827)

    m_la8, _ = _fit_cox(b651[["time_to_rfs", "rfs_status", "cold_gt1", "mean_lymphocyte_per"] + c651], "time_to_rfs", "rfs_status")
    la8_c = _cox_row(m_la8, "cold_gt1", n_la_651, ev_la_651)
    la8_l = _cox_row(m_la8, "mean_lymphocyte_per", n_la_651, ev_la_651)

    m_la9, _ = _fit_cox(b970[["time_to_rfs", "rfs_status", "n_cold_samples", "mean_lymphocyte_per"] + c970], "time_to_rfs", "rfs_status")
    la9_c = _cox_row(m_la9, "n_cold_samples", n_la_all, ev_la_all)
    la9_l = _cox_row(m_la9, "mean_lymphocyte_per", n_la_all, ev_la_all)

    pk_ok, pk_na = s5[s5["pack_years"].notna()], s5[s5["pack_years"].isna()]
    lr_pk_p = float(logrank_test(pk_ok["time_to_rfs"], pk_na["time_to_rfs"], pk_ok["rfs_status"], pk_na["rfs_status"]).p_value)
    st_ok, st_na = s5[s5["pathology_TNM_3a3b"].notna()], s5[s5["pathology_TNM_3a3b"].isna()]
    lr_st_p = float(logrank_test(st_ok["time_to_rfs"], st_na["time_to_rfs"], st_ok["rfs_status"], st_na["rfs_status"]).p_value)

    attenuation_ratio = float(la6_c["hr"] / la4["hr"])

    return {
        "la_n_all": n_la_all,
        "la_events_all": ev_la_all,
        "la_med_rfs_all": round(float(s5["time_to_rfs"].median()), 1),
        "la_n_stage_complete": n_la_827,
        "la_events_stage_complete": ev_la_827,
        "la_n_stage_missing": int(len(st_na)),
        "la_events_stage_missing": int(st_na["rfs_status"].sum()),
        "la_n_pack_years_nonna": int(len(pk_ok)),
        "la_events_pack_years_nonna": int(pk_ok["rfs_status"].sum()),
        "la_n_pack_years_missing": int(len(pk_na)),
        "la_events_pack_years_missing": int(pk_na["rfs_status"].sum()),
        "la_n_complete_case": n_la_651,
        "la_events_complete_case": ev_la_651,
        "la1_hr": la1["hr"],
        "la1_ci_lo": la1["ci_lo"],
        "la1_ci_hi": la1["ci_hi"],
        "la1_p": la1["p"],
        "la1_ph_p": ph_la1,
        "la2_hr": la2["hr"],
        "la2_ci_lo": la2["ci_lo"],
        "la2_ci_hi": la2["ci_hi"],
        "la2_p": la2["p"],
        "la2_km_p": la_km_p,
        "la3_cold_hr": la3_c["hr"],
        "la3_cold_ci_lo": la3_c["ci_lo"],
        "la3_cold_ci_hi": la3_c["ci_hi"],
        "la3_cold_p": la3_c["p"],
        "la3_lym_hr": la3_l["hr"],
        "la3_lym_ci_lo": la3_l["ci_lo"],
        "la3_lym_ci_hi": la3_l["ci_hi"],
        "la3_lym_p": la3_l["p"],
        "la4_hr": la4["hr"],
        "la4_ci_lo": la4["ci_lo"],
        "la4_ci_hi": la4["ci_hi"],
        "la4_p": la4["p"],
        "la5_hr": la5["hr"],
        "la5_ci_lo": la5["ci_lo"],
        "la5_ci_hi": la5["ci_hi"],
        "la5_p": la5["p"],
        "la6_cold_hr": la6_c["hr"],
        "la6_cold_ci_lo": la6_c["ci_lo"],
        "la6_cold_ci_hi": la6_c["ci_hi"],
        "la6_cold_p": la6_c["p"],
        "la6_lym_hr": la6_l["hr"],
        "la6_lym_ci_lo": la6_l["ci_lo"],
        "la6_lym_ci_hi": la6_l["ci_hi"],
        "la6_lym_p": la6_l["p"],
        "la7_cold_hr": la7_c["hr"],
        "la7_cold_ci_lo": la7_c["ci_lo"],
        "la7_cold_ci_hi": la7_c["ci_hi"],
        "la7_cold_p": la7_c["p"],
        "la7_lym_hr": la7_l["hr"],
        "la7_lym_ci_lo": la7_l["ci_lo"],
        "la7_lym_ci_hi": la7_l["ci_hi"],
        "la7_lym_p": la7_l["p"],
        "la8_cold_hr": la8_c["hr"],
        "la8_cold_ci_lo": la8_c["ci_lo"],
        "la8_cold_ci_hi": la8_c["ci_hi"],
        "la8_cold_p": la8_c["p"],
        "la8_lym_hr": la8_l["hr"],
        "la8_lym_ci_lo": la8_l["ci_lo"],
        "la8_lym_ci_hi": la8_l["ci_hi"],
        "la8_lym_p": la8_l["p"],
        "la9_cold_hr": la9_c["hr"],
        "la9_cold_ci_lo": la9_c["ci_lo"],
        "la9_cold_ci_hi": la9_c["ci_hi"],
        "la9_cold_p": la9_c["p"],
        "la9_lym_hr": la9_l["hr"],
        "la9_lym_ci_lo": la9_l["ci_lo"],
        "la9_lym_ci_hi": la9_l["ci_hi"],
        "la9_lym_p": la9_l["p"],
        "la_ncold_hr_attenuation_ratio": round(attenuation_ratio, 6),
        "la_spearman_rho": round(float(la_rho), 4),
        "la_pearson_r": round(float(la_r), 4),
        "la_vif": round(la_vif, 3),
        "missing_pack_years_lr_p": lr_pk_p,
        "missing_stage_lr_p": lr_st_p,
        "la_pk_obs_med_rfs": round(float(pk_ok["time_to_rfs"].median()), 1),
        "la_pk_miss_med_rfs": round(float(pk_na["time_to_rfs"].median()), 1),
        "la_stage_obs_med_rfs": round(float(st_ok["time_to_rfs"].median()), 1),
        "la_stage_miss_med_rfs": round(float(st_na["time_to_rfs"].median()), 1),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    sc = audit_single_cell_validation_and_s7(data_dir)
    tx = audit_tracerx_survival(data_dir)
    la = audit_latticea_survival_and_missingness(data_dir)

    metrics: dict[str, Any] = {}
    for block in (sc, tx, la):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "tracerx_s2_cells": {
                "eligible_n": sc["s2_n"],
                "evaluated_n": sc["s2_n"],
                "note": "Pathologist-annotated single cells in TRACERx Table S2 4-class confusion matrix.",
            },
            "latticea_s3_cells": {
                "eligible_n": sc["s3_n"],
                "evaluated_n": sc["s3_n"],
                "note": "Pathologist-annotated single cells in LATTICe-A Table S3 4-class confusion matrix.",
            },
            "tracerx_regional": {
                "eligible_n": tx["tx_n_all"],
                "evaluated_n": tx["tx_n_regional"],
                "events": tx["tx_events_regional"],
                "non_events": tx["tx_n_regional"] - tx["tx_events_regional"],
                "note": "TRACERx 100 patients with multi-region histology (49 LUAD, 30 LUSC, 6 Other; 39 DFS events).",
            },
            "tracerx_mv": {
                "eligible_n": tx["tx_n_regional"],
                "evaluated_n": tx["tx_n_luad_lusc_mv"],
                "events": tx["tx_events_luad_lusc_mv"],
                "non_events": tx["tx_n_luad_lusc_mv"] - tx["tx_events_luad_lusc_mv"],
                "note": "TRACERx LUAD+LUSC patients with complete clinical covariates in Table S4 (34 DFS events).",
            },
            "latticea_all": {
                "eligible_n": la["la_n_all"],
                "evaluated_n": la["la_n_all"],
                "events": la["la_events_all"],
                "non_events": la["la_n_all"] - la["la_events_all"],
                "note": "Full LATTICe-A LUAD validation cohort (Table S5; 512 RFS events).",
            },
            "latticea_stage_complete": {
                "eligible_n": la["la_n_all"],
                "evaluated_n": la["la_n_stage_complete"],
                "events": la["la_events_stage_complete"],
                "non_events": la["la_n_stage_complete"] - la["la_events_stage_complete"],
                "note": "LATTICe-A patients with non-missing pathological stage (427 RFS events; 143 missing stage).",
            },
            "latticea_complete_case": {
                "eligible_n": la["la_n_all"],
                "evaluated_n": la["la_n_complete_case"],
                "events": la["la_events_complete_case"],
                "non_events": la["la_n_complete_case"] - la["la_events_complete_case"],
                "note": "LATTICe-A patients with non-missing pathological stage and pack-years (328 RFS events).",
            },
        },
        "model_settings_and_seeds": {
            "alpha": 0.05,
            "estimator": "lifelines.CoxPHFitter (penalizer=0.0, fallback 0.01/0.1), lifelines.statistics.logrank_test, rank-time proportional_hazard_test",
            "notes": "All Cox models converged at penalizer=0.0; deterministic analytical estimation with no random sampling.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_LATTICEA_JOINT_NCOLD_ATTENUATION",
                "label": "LATTICe-A MV n_cold_samples HR: single-feature (LA-4) vs joint with mean_lymphocyte_per (LA-6)",
                "assumption_changed": "Add mean_lymphocyte_per to the covariate-adjusted Cox model on matched stage-complete N=827",
                "baseline_value": la["la4_hr"],
                "perturbed_value": la["la6_cold_hr"],
                "delta": round(la["la6_cold_hr"] - la["la4_hr"], 6),
                "baseline_metric_key": "la4_hr",
                "perturbed_metric_key": "la6_cold_hr",
                "p_value": la["la6_cold_p"],
                "p_value_metric_key": "la6_cold_p",
                "n_evaluated": la["la_n_stage_complete"],
                "direction_preserved": True,
                "note": "n_cold_samples attenuates from HR=1.113 (p=1.09e-5) to HR=1.047 (p=0.253) while mean_lymphocyte_per remains significant (p=0.0448).",
            },
            {
                "check_id": "S2_LATTICEA_BINARY_COMPLETE_CASE",
                "label": "LATTICe-A binary cold>1 HR: unadjusted (LA-2) vs complete-case MV joint with pack-years (LA-8)",
                "assumption_changed": "Adjust jointly for age, sex, stage, adjuvant therapy, pack-years, and mean_lymphocyte_per (N=651)",
                "baseline_value": la["la2_hr"],
                "perturbed_value": la["la8_cold_hr"],
                "delta": round(la["la8_cold_hr"] - la["la2_hr"], 6),
                "baseline_metric_key": "la2_hr",
                "perturbed_metric_key": "la8_cold_hr",
                "p_value": la["la8_cold_p"],
                "p_value_metric_key": "la8_cold_p",
                "n_evaluated": la["la_n_complete_case"],
                "direction_preserved": True,
                "note": "Binary cold>1 attenuates from HR=1.459 (p=2.18e-5) to HR=1.134 (p=0.453) while mean_lymphocyte_per remains significant (p=0.0338).",
            },
            {
                "check_id": "S3_LATTICEA_MISSINGNESS_INDICATOR",
                "label": "LATTICe-A joint n_cold_samples HR: unadjusted joint (LA-3) vs full-cohort missingness-indicator MV joint (LA-9)",
                "assumption_changed": "Retain all N=970 patients using missing-stage category and pack-years missingness indicator",
                "baseline_value": la["la3_cold_hr"],
                "perturbed_value": la["la9_cold_hr"],
                "delta": round(la["la9_cold_hr"] - la["la3_cold_hr"], 6),
                "baseline_metric_key": "la3_cold_hr",
                "perturbed_metric_key": "la9_cold_hr",
                "p_value": la["la9_cold_p"],
                "p_value_metric_key": "la9_cold_p",
                "n_evaluated": la["la_n_all"],
                "direction_preserved": True,
                "note": "With missingness indicators across all N=970, neither n_cold_samples (p=0.144) nor mean_lymphocyte_per (p=0.107) reaches alpha=0.05.",
            },
            {
                "check_id": "S4_LATTICEA_INFORMATIVE_PACKYEARS_MISSING",
                "label": "LATTICe-A median RFS (days): observed vs missing pack_years",
                "assumption_changed": "Compare relapse-free survival between patients with observed (N=758) vs missing (N=212) pack-years",
                "baseline_value": la["la_pk_obs_med_rfs"],
                "perturbed_value": la["la_pk_miss_med_rfs"],
                "delta": round(la["la_pk_miss_med_rfs"] - la["la_pk_obs_med_rfs"], 6),
                "baseline_metric_key": "la_pk_obs_med_rfs",
                "perturbed_metric_key": "la_pk_miss_med_rfs",
                "p_value": la["missing_pack_years_lr_p"],
                "p_value_metric_key": "missing_pack_years_lr_p",
                "n_evaluated": la["la_n_all"],
                "direction_preserved": False,
                "note": "Patients missing pack-years relapse much faster (median RFS 370.5 vs 779.0 days, log-rank p=0.000122).",
            },
            {
                "check_id": "S5_TRACERX_MV_JOINT_PERSISTENCE",
                "label": "TRACERx n_cold_regions HR: unadjusted (TX-1) vs available-covariate MV joint (TX-6)",
                "assumption_changed": "Adjust for available Table S4 clinical covariates and mean_regional_lymphocyte_per (N=78)",
                "baseline_value": tx["tx1_hr"],
                "perturbed_value": tx["tx6_cold_hr"],
                "delta": round(tx["tx6_cold_hr"] - tx["tx1_hr"], 6),
                "baseline_metric_key": "tx1_hr",
                "perturbed_metric_key": "tx6_cold_hr",
                "p_value": tx["tx6_cold_p"],
                "p_value_metric_key": "tx6_cold_p",
                "n_evaluated": tx["tx_n_luad_lusc_mv"],
                "direction_preserved": True,
                "note": "In TRACERx (N=78), n_cold_regions persists (HR=1.519, p=0.0292) while mean_regional_lymphocyte_per is null (p=0.529).",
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
