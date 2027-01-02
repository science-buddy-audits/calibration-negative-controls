#!/usr/bin/env python3
"""Deterministic offline reproduction & sensitivity audit for Case 27:
AbdulJabbar et al., Nature Medicine (2020) — PMC7610840.

Reads Supplementary Tables S1-S7 (41591_2020_900_MOESM3_ESM.xlsx) and the
author R script (tx100Lung_compath_final.R) from DATA_DIR (defaulting to
data/case_27/) and writes audit_metrics.json.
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

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_27/ directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    if os.environ.get("DATA_DIR"):
        return Path(os.environ["DATA_DIR"])
    repo_root = HERE.parent.parent
    candidates = [
        HERE / "data",
        repo_root / "data" / "case_27",
    ]
    for cand in candidates:
        if (cand / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx").is_file():
            return cand
    raise FileNotFoundError(
        "Could not locate nature_source_data/41591_2020_900_MOESM3_ESM.xlsx; set DATA_DIR."
    )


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


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    ddir = resolve_data_dir(data_dir)
    xlsx = ddir / "nature_source_data" / "41591_2020_900_MOESM3_ESM.xlsx"
    r_path = ddir / "tx100_compath" / "tx100Lung_compath_final.R"
    r_text = r_path.read_text(encoding="utf-8", errors="replace")
    wb = openpyxl.load_workbook(xlsx, data_only=True)

    # 1. Single-cell confusion matrices (Tables S2 & S3)
    s3_cm = _parse_cm4(wb["S3"], 5082, ref_counts=[1997, 787, 1839, 459])
    s2_cm = _parse_cm4(wb["S2"], 5951, force_col_ref=s3_cm["col_ref"])

    # 2. Table S7 arithmetic & provenance checks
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

    # 3. TRACERx (Table S4) survival models
    s4 = pd.read_excel(xlsx, sheet_name="S4", skiprows=1, na_values=["NA", ""])
    s5 = pd.read_excel(xlsx, sheet_name="S5", skiprows=1, na_values=["NA", ""])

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

    # 4. LATTICe-A (Table S5) survival models & missingness diagnostics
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

    # Missingness diagnostics
    pk_ok, pk_na = s5[s5["pack_years"].notna()], s5[s5["pack_years"].isna()]
    lr_pk_p = float(logrank_test(pk_ok["time_to_rfs"], pk_na["time_to_rfs"], pk_ok["rfs_status"], pk_na["rfs_status"]).p_value)
    st_ok, st_na = s5[s5["pathology_TNM_3a3b"].notna()], s5[s5["pathology_TNM_3a3b"].isna()]
    lr_st_p = float(logrank_test(st_ok["time_to_rfs"], st_na["time_to_rfs"], st_ok["rfs_status"], st_na["rfs_status"]).p_value)

    attenuation_ratio = float(la6_c["hr"] / la4["hr"])

    metrics: dict[str, Any] = {
        # Validation Tables S2 & S3
        "s2_n": s2_cm["n"],
        "s2_overall_acc": s2_cm["overall_accuracy"],
        "s2_macro_ba": s2_cm["macro_balanced_accuracy"],
        "s2_reported_ba": 0.932,
        "s2_per_class_ba": s2_cm["per_class_balanced_accuracy"],
        "s3_n": s3_cm["n"],
        "s3_overall_acc": s3_cm["overall_accuracy"],
        "s3_macro_ba": s3_cm["macro_balanced_accuracy"],
        "s3_reported_ba": 0.913,
        "s3_per_class_ba": s3_cm["per_class_balanced_accuracy"],
        # Table S7 & Provenance
        "s7_mr_computed_sum": s7_mr_sum,
        "s7_mr_reported_total": s7_mr_rep,
        "s7_mr_diff": s7_mr_diff,
        "s7_diag_reported_median": s7_diag_med,
        "s7_diag_reported_range_hi": s7_diag_hi,
        "rdata_missing": bool(rdata_missing),
        "r_loads_rdata": bool(r_loads_rdata),
        # Cohort Accounting
        "tx_n_all": int(len(s4)),
        "tx_events_all": int(s4["DFS_censor_variable"].sum()),
        "tx_n_regional": n_tx_reg,
        "tx_events_regional": ev_tx_reg,
        "tx_n_luad_lusc_mv": n_tx_mv,
        "tx_events_luad_lusc_mv": ev_tx_mv,
        "tx_reg_hist_counts": tx_hist_counts,
        "tx_med_dfs_all100": round(float(s4["DFS_time_days"].median()), 1),
        "tx_med_dfs_reg85": round(float(s4_reg["DFS_time_days"].median()), 1),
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
        # TRACERx Survival Models
        "tx1_hr": tx1["hr"],
        "tx1_p": tx1["p"],
        "tx2_hr": tx2["hr"],
        "tx2_p": tx2["p"],
        "tx2_km_p": tx_km_p,
        "tx4_hr": tx4["hr"],
        "tx4_p": tx4["p"],
        "tx5_hr": tx5["hr"],
        "tx5_p": tx5["p"],
        "tx6_cold_hr": tx6_c["hr"],
        "tx6_cold_p": tx6_c["p"],
        "tx6_lym_hr": tx6_l["hr"],
        "tx6_lym_p": tx6_l["p"],
        "tx_models": {
            "tx1_unadj_cont": tx1,
            "tx2_unadj_bin": tx2,
            "tx4_mv_cont": tx4,
            "tx5_mv_bin": tx5,
            "tx6_mv_joint_cold": tx6_c,
            "tx6_mv_joint_lym": tx6_l,
        },
        # LATTICe-A Survival Models
        "la1_hr": la1["hr"],
        "la1_p": la1["p"],
        "la1_ph_p": ph_la1,
        "la2_hr": la2["hr"],
        "la2_p": la2["p"],
        "la2_km_p": la_km_p,
        "la3_cold_hr": la3_c["hr"],
        "la3_cold_p": la3_c["p"],
        "la3_lym_hr": la3_l["hr"],
        "la3_lym_p": la3_l["p"],
        "la4_hr": la4["hr"],
        "la4_p": la4["p"],
        "la5_hr": la5["hr"],
        "la5_p": la5["p"],
        "la6_cold_hr": la6_c["hr"],
        "la6_cold_p": la6_c["p"],
        "la6_lym_hr": la6_l["hr"],
        "la6_lym_p": la6_l["p"],
        "la7_cold_hr": la7_c["hr"],
        "la7_cold_p": la7_c["p"],
        "la7_lym_hr": la7_l["hr"],
        "la7_lym_p": la7_l["p"],
        "la8_cold_hr": la8_c["hr"],
        "la8_cold_p": la8_c["p"],
        "la8_lym_hr": la8_l["hr"],
        "la8_lym_p": la8_l["p"],
        "la9_cold_hr": la9_c["hr"],
        "la9_cold_p": la9_c["p"],
        "la9_lym_hr": la9_l["hr"],
        "la9_lym_p": la9_l["p"],
        "la_ncold_hr_attenuation_ratio": round(attenuation_ratio, 6),
        "la_models": {
            "la1_unadj_cont": la1,
            "la2_unadj_bin": la2,
            "la3_unadj_joint_cold": la3_c,
            "la3_unadj_joint_lym": la3_l,
            "la4_mv_single_cold": la4,
            "la5_mv_single_lym": la5,
            "la6_mv_joint_cold": la6_c,
            "la6_mv_joint_lym": la6_l,
            "la7_mv_joint_bin_cold": la7_c,
            "la7_mv_joint_bin_lym": la7_l,
            "la8_mv_joint_cc_cold": la8_c,
            "la8_mv_joint_cc_lym": la8_l,
            "la9_mv_joint_missind_cold": la9_c,
            "la9_mv_joint_missind_lym": la9_l,
        },
        # Collinearity & Informative Missingness Diagnostics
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
    return metrics


def main() -> None:
    metrics = run_audit()
    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} ({len(metrics)} top-level keys)")


if __name__ == "__main__":
    main()
