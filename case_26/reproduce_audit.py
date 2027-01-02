#!/usr/bin/env python3
"""Deterministic offline reproduction & stress-test audit for Case 26:
Abel, Kirkup et al., npj Precision Oncology (2024) — PMC11187064.

Reads public nuclear-morphology feature tables and metadata from DATA_DIR
(defaulting to ../data/case_26) and writes flat deterministic metrics to
`audit_metrics.json` and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import hashlib
import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CASE_ID = "case_26"
HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"
OUT_INTER = HERE / "intermediate_results.json"

MORPH = [
    "AREA",
    "CIRCULARITY",
    "ECCENTRICITY",
    "MAJOR_AXIS_LENGTH",
    "MINOR_AXIS_LENGTH",
    "PERIMETER",
    "SOLIDITY",
]
STAIN = [
    "MEAN_GRAYSCALE_CHANNEL_GRAY",
    "STD_GRAYSCALE_CHANNEL_GRAY",
    "MEAN_HSV_CHANNEL_SATURATION",
    "STD_HSV_CHANNEL_SATURATION",
    "MEAN_LAB_CHANNEL_A",
    "STD_LAB_CHANNEL_A",
    "MEAN_LAB_CHANNEL_B",
    "STD_LAB_CHANNEL_B",
]
ALL15 = MORPH + STAIN
CELL_MAP = {
    "brca": {"cancer": "CANCER", "fibroblast": "FIBROBLAST", "lymphocyte": "LYMPHOCYTE"},
    "luad": {"cancer": "CANCER CELL", "fibroblast": "FIBROBLAST", "lymphocyte": "LYMPHOCYTE"},
    "prad": {"cancer": "CANCER", "fibroblast": "FIBROBLAST", "lymphocyte": "LYMPHOCYTE"},
}
STAGE_MAP = {
    "Stage I": 1,
    "Stage IA": 1,
    "Stage IB": 1,
    "Stage II": 2,
    "Stage IIA": 2,
    "Stage IIB": 2,
    "Stage III": 3,
    "Stage IIIA": 3,
    "Stage IIIB": 3,
    "Stage IIIC": 3,
    "Stage IV": 4,
}
# SHA-256 prefixes (first 16 hex chars) of the 22 Table 1 segmentation patch barcodes
# (stored hashed so no patient-level TCGA barcode strings appear in published source code).
TABLE1_PATIENT_HASHES = {
    "062da547da77d082",
    "087b0675924151c0",
    "215bd4ecbdedce8d",
    "2851c68aee98621e",
    "358cb714b2ad949c",
    "3c244e96c4bf62bd",
    "507a263fc5bff065",
    "62e556728e56ea90",
    "648012680ebca21d",
    "728df897354ad98f",
    "8f9f6d09410a8e92",
    "9de8e3fcbec09176",
    "9f524a24ce13a104",
    "a2774ef37797b5c3",
    "a684bec3270fec73",
    "ad1a5ce488432d69",
    "b57755abee517750",
    "c23650b3738a96fb",
    "c875bea37ac4fd01",
    "d5fb2c1b779e50c8",
    "d91fcb349232b08d",
    "e3f1c5e3768408dc",
}


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_26/ directory without leaking host paths in signatures."""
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
        if (cand / "nuclear-features" / "data" / "features").is_dir():
            return cand
    return candidates[0]


def load_cohorts(data_dir: Path | None = None) -> dict[str, pd.DataFrame]:
    feat_dir = resolve_data_dir(data_dir) / "nuclear-features" / "data" / "features"
    cohorts: dict[str, pd.DataFrame] = {}
    for c in ("brca", "luad", "prad"):
        m = pd.read_excel(feat_dir / f"{c}_metadata.xlsx")
        f = pd.read_excel(feat_dir / f"{c}_nuhifs.xlsx")
        d = m.merge(f, on="H & E_ID", how="inner", validate="one_to_one")
        d["tss"] = d["bcr_patient_barcode"].str.split("-").str[1]
        cohorts[c] = d
    return cohorts


def _get_feats(df: pd.DataFrame, c: str, role: str, stats_list: list[str], attrs: list[str]) -> pd.DataFrame:
    p = CELL_MAP[c][role]
    cols = [f"{st}[{p}_NUCLEUS_{a}]_H & E" for st in stats_list for a in attrs]
    out = df[cols].copy()
    out.columns = [f"{st}_{a}" for st in stats_list for a in attrs]
    return out


def _rz(s: pd.Series) -> pd.Series:
    return (s - s.median()) / ((s.quantile(0.75) - s.quantile(0.25)) / 1.3489795)


def _fit_cox(
    df: pd.DataFrame,
    tcol: str,
    ecol: str,
    strata: list[str] | None = None,
    cluster_col: str | None = None,
) -> CoxPHFitter:
    last_err: Exception | None = None
    for pen in (0.0, 0.01, 0.1):
        try:
            return CoxPHFitter(penalizer=pen).fit(df, tcol, ecol, strata=strata, cluster_col=cluster_col)
        except Exception as exc:
            last_err = exc
    assert last_err is not None
    raise last_err


def _partial_spearman(df: pd.DataFrame, xcol: str, ycol: str, cov_df: pd.DataFrame) -> tuple[float, float, int, int]:
    """Partial Spearman correlation via OLS residualization of ranked endpoints on covariates.

    Endpoints (xcol, ycol) are rank-transformed; adjustment covariates (continuous covariates and
    indicator columns) enter on their original scale. Two-sided Student's t p-value accounts for the
    effective rank of the covariate design matrix (handling collinear cohort/TSS indicators):
    df_eff = n - matrix_rank([1, Z]) - 1.
    """
    tmp = pd.concat([df[[xcol, ycol]].reset_index(drop=True), cov_df.reset_index(drop=True)], axis=1).dropna()
    xr = stats.rankdata(tmp[xcol].values)
    yr = stats.rankdata(tmp[ycol].values)
    cmat = np.column_stack([np.ones(len(tmp)), tmp.iloc[:, 2:].values.astype(float)])
    rx = xr - cmat @ np.linalg.lstsq(cmat, xr, rcond=None)[0]
    ry = yr - cmat @ np.linalg.lstsq(cmat, yr, rcond=None)[0]
    r = float(np.corrcoef(rx, ry)[0, 1])
    eff_rank = int(np.linalg.matrix_rank(cmat))
    df_eff = max(int(len(tmp) - eff_rank - 1), 1)
    t_stat = r * np.sqrt(df_eff / max(1.0 - r * r, 1e-15))
    p = float(2.0 * stats.t.sf(abs(t_stat), df=df_eff))
    return r, p, int(len(tmp)), df_eff


def _rf_cv_auc(X: pd.DataFrame, y: np.ndarray, groups: np.ndarray | None = None, seeds: tuple[int, ...] = (42,)) -> float:
    xv = np.asarray(X, dtype=float)
    yv = np.asarray(y, dtype=int)
    if groups is not None:
        scores = []
        for tr, te in GroupKFold(n_splits=5).split(xv, yv, groups):
            rf = RandomForestClassifier(n_estimators=100, class_weight="balanced", random_state=42, n_jobs=-1)
            rf.fit(xv[tr], yv[tr])
            scores.append(roc_auc_score(yv[te], rf.predict_proba(xv[te])[:, 1]))
        return float(np.mean(scores))
    seed_means = []
    for sd in seeds:
        fold_scores = []
        for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=sd).split(xv, yv):
            rf = RandomForestClassifier(n_estimators=100, class_weight="balanced", random_state=42, n_jobs=-1)
            rf.fit(xv[tr], yv[tr])
            fold_scores.append(roc_auc_score(yv[te], rf.predict_proba(xv[te])[:, 1]))
        seed_means.append(float(np.mean(fold_scores)))
    return float(np.mean(seed_means))


def _rf_oof_mean_probs(X: pd.DataFrame, y: np.ndarray, seeds: tuple[int, ...] = (0, 1, 2, 3, 4)) -> np.ndarray:
    """Return patient-level mean out-of-fold probabilities across repeated 5-fold CV."""
    xv = np.asarray(X, dtype=float)
    yv = np.asarray(y, dtype=int)
    oof_sum = np.zeros(len(yv), dtype=float)
    for sd in seeds:
        preds = np.zeros(len(yv), dtype=float)
        for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=sd).split(xv, yv):
            rf = RandomForestClassifier(n_estimators=100, class_weight="balanced", random_state=42, n_jobs=-1)
            rf.fit(xv[tr], yv[tr])
            preds[te] = rf.predict_proba(xv[te])[:, 1]
        oof_sum += preds
    return oof_sum / float(len(seeds))


def _paired_auc_diff_bootstrap(
    y: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    n_boot: int = 2000,
    seed: int = 42,
) -> tuple[float, float, float]:
    """Stratified patient-level bootstrap 95% CI for AUROC(p_a) - AUROC(p_b)."""
    yv = np.asarray(y, dtype=int)
    pos_idx = np.where(yv == 1)[0]
    neg_idx = np.where(yv == 0)[0]
    obs_diff = float(roc_auc_score(yv, p_a) - roc_auc_score(yv, p_b))
    rng = np.random.default_rng(seed)
    diffs = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = np.concatenate([rng.choice(pos_idx, len(pos_idx), replace=True), rng.choice(neg_idx, len(neg_idx), replace=True)])
        diffs[i] = roc_auc_score(yv[idx], p_a[idx]) - roc_auc_score(yv[idx], p_b[idx])
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return obs_diff, float(lo), float(hi)


def audit_cohort_and_brca_survival(
    data_dir: Path | None = None,
    _cohorts: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit cohort integrity and BRCA fibroblast nuclear area Cox survival & TSS-stratified controls."""
    cohorts = _cohorts if _cohorts is not None else load_cohorts(data_dir)

    def _h16(val: str) -> str:
        return hashlib.sha256(str(val).encode("utf-8")).hexdigest()[:16]

    ov_tab1 = {
        c: sorted({b for b in cohorts[c]["bcr_patient_barcode"].dropna().astype(str) if _h16(b) in TABLE1_PATIENT_HASHES})
        for c in cohorts
    }
    shared_tss = (
        len(set(cohorts["brca"]["tss"]) & set(cohorts["luad"]["tss"]))
        + len(set(cohorts["brca"]["tss"]) & set(cohorts["prad"]["tss"]))
        + len(set(cohorts["luad"]["tss"]) & set(cohorts["prad"]["tss"]))
    )

    brca = cohorts["brca"].copy()
    brca["ordinal_stage"] = brca["ajcc_pathologic_tumor_stage"].map(STAGE_MAP)
    surv = brca.dropna(
        subset=["ordinal_stage", "age_at_initial_pathologic_diagnosis", "pfs", "pfs_time", "os", "os_time"]
    ).copy()
    surv["age"] = surv["age_at_initial_pathologic_diagnosis"]
    surv["tss_cl"] = surv["tss"]
    surv["fib_area"] = surv["MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E"]
    surv["lym_area"] = surv["MEAN[LYMPHOCYTE_NUCLEUS_AREA]_H & E"]
    surv["fib_high"] = (surv["fib_area"] > surv["fib_area"].median()).astype(int)
    surv["fib_rz"] = _rz(surv["fib_area"])
    surv["lym_rz"] = _rz(surv["lym_area"])
    surv["fl_rz"] = _rz(surv["fib_area"] / surv["lym_area"])
    pca_s = PCA(n_components=3).fit_transform(
        StandardScaler().fit_transform(_get_feats(surv, "brca", "fibroblast", ["MEAN", "STD"], STAIN))
    )
    surv["stain_pc1"], surv["stain_pc2"], surv["stain_pc3"] = pca_s[:, 0], pca_s[:, 1], pca_s[:, 2]
    sub_dum = pd.get_dummies(surv["subtype"].fillna("Missing"), prefix="sub", drop_first=True, dtype=float)
    surv = pd.concat([surv, sub_dum], axis=1)
    sub_cols = list(sub_dum.columns)
    r_fib_lym = float(stats.pearsonr(surv["fib_rz"], surv["lym_rz"])[0])
    tss_r2 = float(
        sum(len(g) * (g.mean() - surv["fib_area"].mean()) ** 2 for _, g in surv.groupby("tss")["fib_area"])
        / ((surv["fib_area"] - surv["fib_area"].mean()) ** 2).sum()
    )

    c5_specs = [
        ("author_median_split", "fib_high", ["age", "ordinal_stage"], None, None),
        ("author_cont_rz", "fib_rz", ["age", "ordinal_stage"], None, None),
        ("tss_strata_cont_rz", "fib_rz", ["age", "ordinal_stage"], ["tss"], None),
        ("tss_strata_median_split", "fib_high", ["age", "ordinal_stage"], ["tss"], None),
        ("tss_strata_fib_lymph_ratio", "fl_rz", ["age", "ordinal_stage"], ["tss"], None),
        ("tss_strata_fl_cluster_se", "fl_rz", ["age", "ordinal_stage"], ["tss"], "tss_cl"),
        (
            "tss_all_adj_lymph_pam50_stain",
            "fib_rz",
            ["age", "ordinal_stage", "lym_rz", "mpp", "stain_pc1", "stain_pc2", "stain_pc3"] + sub_cols,
            ["tss"],
            None,
        ),
    ]
    out: dict[str, Any] = {
        "n_brca": int(len(cohorts["brca"])),
        "n_luad": int(len(cohorts["luad"])),
        "n_prad": int(len(cohorts["prad"])),
        "n_total_patients": int(len(cohorts["brca"]) + len(cohorts["luad"]) + len(cohorts["prad"])),
        "table1_deployment_overlap_count": int(sum(len(v) for v in ov_tab1.values())),
        "table1_overlap_brca": int(len(ov_tab1["brca"])),
        "table1_overlap_luad": int(len(ov_tab1["luad"])),
        "table1_overlap_prad": int(len(ov_tab1["prad"])),
        "cross_cohort_shared_tss": int(shared_tss),
        "n_brca_survival": int(len(surv)),
        "brca_survival_n_tss": int(surv["tss"].nunique()),
        "brca_survival_n_tss_pfs_events": int((surv.groupby("tss")["pfs"].sum() > 0).sum()),
        "brca_survival_n_tss_os_events": int((surv.groupby("tss")["os"].sum() > 0).sum()),
        "brca_pfs_events": int(surv["pfs"].sum()),
        "brca_os_events": int(surv["os"].sum()),
        "r_fib_lymph_area": round(r_fib_lym, 4),
        "tss_anova_r2_fib_area": round(tss_r2, 4),
    }
    for ep, tc, ec in (("pfs", "pfs_time", "pfs"), ("os", "os_time", "os")):
        for nm, exp, covs, st, cl in c5_specs:
            cols = list(dict.fromkeys([exp] + covs + [tc, ec] + (st or []) + ([cl] if cl else [])))
            d = surv[cols].dropna()
            cph = _fit_cox(d, tc, ec, strata=st, cluster_col=cl)
            s = cph.summary.loc[exp]
            prefix = f"c5_{nm}_{ep}"
            out[f"{prefix}_hr"] = round(float(s["exp(coef)"]), 6)
            out[f"{prefix}_ci_lo"] = round(float(s["exp(coef) lower 95%"]), 6)
            out[f"{prefix}_ci_hi"] = round(float(s["exp(coef) upper 95%"]), 6)
            out[f"{prefix}_p"] = float(s["p"])
            out[f"{prefix}_n"] = int(len(d))

    for stn, tag in (("BRCA_Basal", "basal"), ("BRCA_LumA", "luma")):
        ds = surv[surv["subtype"] == stn]
        for ep, tc, ec in (("pfs", "pfs_time", "pfs"), ("os", "os_time", "os")):
            s = _fit_cox(ds[["fl_rz", "age", "ordinal_stage", "tss", tc, ec]], tc, ec, strata=["tss"]).summary.loc[
                "fl_rz"
            ]
            prefix = f"c5_pam50_{tag}_{ep}"
            out[f"{prefix}_hr"] = round(float(s["exp(coef)"]), 6)
            out[f"{prefix}_ci_lo"] = round(float(s["exp(coef) lower 95%"]), 6)
            out[f"{prefix}_ci_hi"] = round(float(s["exp(coef) upper 95%"]), 6)
            out[f"{prefix}_p"] = float(s["p"])
            out[f"{prefix}_n"] = int(len(ds))

    x30_fib = _get_feats(surv, "brca", "fibroblast", ["MEAN", "STD"], ALL15)
    for ep, tc, ec in (("pfs", "pfs_time", "pfs"), ("os", "os_time", "os")):
        p0, p1 = [], []
        for col in x30_fib.columns:
            dd = pd.DataFrame(
                {"x": _rz(x30_fib[col]), "age": surv["age"], "stage": surv["ordinal_stage"], "tss": surv["tss"], "t": surv[tc], "e": surv[ec]}
            )
            p0.append(_fit_cox(dd.drop(columns=["tss"]), "t", "e").summary.loc["x", "p"])
            p1.append(_fit_cox(dd, "t", "e", strata=["tss"]).summary.loc["x", "p"])
        out[f"fdr30_{ep}_unstrat"] = int((multipletests(p0, method="fdr_bh")[1] < 0.05).sum())
        out[f"fdr30_{ep}_tss_strat"] = int((multipletests(p1, method="fdr_bh")[1] < 0.05).sum())

    d_ph = surv[["fib_rz", "age", "ordinal_stage", "pfs_time", "pfs"]].dropna()
    out["unstrat_stage_ph_p"] = float(
        proportional_hazard_test(_fit_cox(d_ph, "pfs_time", "pfs"), d_ph, time_transform="rank").summary.loc["ordinal_stage", "p"]
    )
    return out


def audit_intercancer_classification(
    data_dir: Path | None = None,
    _cohorts: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit inter-cancer classification and STD_SOLIDITY tail-feature ablation."""
    cohorts = _cohorts if _cohorts is not None else load_cohorts(data_dir)
    matched = {c: cohorts[c].dropna(subset=["MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E"]).query("0.245 <= mpp <= 0.255") for c in ("brca", "luad", "prad")}

    def _pair_auc(d1: pd.DataFrame, c1: str, d2: pd.DataFrame, c2: str, role: str, slist: list[str]) -> tuple[float, int, pd.DataFrame, np.ndarray]:
        xmat = pd.concat([_get_feats(d1, c1, role, slist, MORPH), _get_feats(d2, c2, role, slist, MORPH)], ignore_index=True)
        yvec = np.array([0] * len(d1) + [1] * len(d2))
        return _rf_cv_auc(xmat, yvec), len(yvec), xmat, yvec

    bp_lym_m14, n_bp_matched, x_bp, y_bp = _pair_auc(matched["brca"], "brca", matched["prad"], "prad", "lymphocyte", ["MEAN", "STD"])
    bp_lym_m14_no_std_sol = _rf_cv_auc(x_bp.drop(columns=["STD_SOLIDITY"]), y_bp)
    bp_lym_mean7_matched, _, _, _ = _pair_auc(matched["brca"], "brca", matched["prad"], "prad", "lymphocyte", ["MEAN"])
    bp_lym_std_sol_auc = float(max(roc_auc_score(y_bp, x_bp["STD_SOLIDITY"]), 1.0 - roc_auc_score(y_bp, x_bp["STD_SOLIDITY"])))
    bp_fib_m14, _, _, _ = _pair_auc(matched["brca"], "brca", matched["prad"], "prad", "fibroblast", ["MEAN", "STD"])
    brca_nn = cohorts["brca"].dropna(subset=["MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E"])
    prad_nn = cohorts["prad"].dropna(subset=["MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E"])
    luad_nn = cohorts["luad"].dropna(subset=["MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E"])
    bp_lym_mean7, n_bp_all, _, _ = _pair_auc(brca_nn, "brca", prad_nn, "prad", "lymphocyte", ["MEAN"])
    bl_can_m14, n_bl_all, _, _ = _pair_auc(brca_nn, "brca", luad_nn, "luad", "cancer", ["MEAN", "STD"])
    bl_can_mean7, _, _, _ = _pair_auc(brca_nn, "brca", luad_nn, "luad", "cancer", ["MEAN"])
    bl_fib_mean7, _, _, _ = _pair_auc(brca_nn, "brca", luad_nn, "luad", "fibroblast", ["MEAN"])

    return {
        "c1_bp_lymph_morph14_auc": round(bp_lym_m14, 6),
        "c1_bp_lymph_morph14_no_std_sol_matched_auc": round(bp_lym_m14_no_std_sol, 6),
        "c1_bp_lymph_mean7_matched_auc": round(bp_lym_mean7_matched, 6),
        "c1_bp_lymph_matched_drop": round(bp_lym_m14 - bp_lym_mean7_matched, 6),
        "c1_bp_lymph_no_std_sol_matched_drop": round(bp_lym_m14 - bp_lym_m14_no_std_sol, 6),
        "c1_bp_lymph_std_solidity_auc": round(bp_lym_std_sol_auc, 6),
        "c1_bp_fib_morph14_auc": round(bp_fib_m14, 6),
        "c1_bp_lymph_mean7_auc": round(bp_lym_mean7, 6),
        "c1_bp_lymph_drop": round(bp_lym_m14 - bp_lym_mean7, 6),
        "c1_n_bp_matched": int(n_bp_matched),
        "c1_n_bp_all": int(n_bp_all),
        "c1_bl_cancer_morph14_auc": round(bl_can_m14, 6),
        "c1_bl_cancer_mean7_auc": round(bl_can_mean7, 6),
        "c1_bl_fib_mean7_auc": round(bl_fib_mean7, 6),
        "c1_n_bl_all": int(n_bl_all),
        "c1_lymph_median_solidity_brca": round(float(matched["brca"]["MEDIAN[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
        "c1_lymph_median_solidity_luad": round(float(matched["luad"]["MEDIAN[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
        "c1_lymph_median_solidity_prad": round(float(matched["prad"]["MEDIAN[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
        "c1_lymph_std_solidity_brca": round(float(matched["brca"]["STD[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
        "c1_lymph_std_solidity_luad": round(float(matched["luad"]["STD[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
        "c1_lymph_std_solidity_prad": round(float(matched["prad"]["STD[LYMPHOCYTE_NUCLEUS_SOLIDITY]_H & E"].mean()), 4),
    }


def audit_genomic_instability(
    data_dir: Path | None = None,
    _cohorts: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit cancer nuclear area STD correlations with aneuploidy and HRD across cohorts."""
    cohorts = _cohorts if _cohorts is not None else load_cohorts(data_dir)
    pan_parts = []
    for c in ("brca", "luad", "prad"):
        d = cohorts[c]
        cp = CELL_MAP[c]["cancer"]
        pan_parts.append(
            pd.DataFrame(
                {
                    "c": c,
                    "tss": d["tss"],
                    "c_std": d[f"STD[{cp}_NUCLEUS_AREA]_H & E"],
                    "c_mean": d[f"MEAN[{cp}_NUCLEUS_AREA]_H & E"],
                    "l_mean": d["MEAN[LYMPHOCYTE_NUCLEUS_AREA]_H & E"],
                    "aneu": d["aneuploidy_score"],
                    "hrd": d["hrd_score"],
                }
            ).dropna()
        )
    pdf = pd.concat(pan_parts, ignore_index=True)
    pan_aneu_r, pan_aneu_p = stats.spearmanr(pdf["c_std"], pdf["aneu"])
    pan_hrd_r, pan_hrd_p = stats.spearmanr(pdf["c_std"], pdf["hrd"])
    cov_pan = pd.concat(
        [pd.get_dummies(pdf["c"], drop_first=True, dtype=float), pd.get_dummies(pdf["tss"], drop_first=True, dtype=float), pdf[["c_mean", "l_mean"]]],
        axis=1,
    )
    pan_aneu_pr, pan_aneu_pp, n_pan, df_pan = _partial_spearman(pdf, "c_std", "aneu", cov_pan)
    pan_hrd_pr, pan_hrd_pp, _, _ = _partial_spearman(pdf, "c_std", "hrd", cov_pan)
    luad_df = pan_parts[1]
    luad_aneu_pr, luad_aneu_pp, n_luad_c2, df_luad = _partial_spearman(luad_df, "c_std", "aneu", luad_df[["c_mean"]])
    luad_hrd_pr, luad_hrd_pp, _, _ = _partial_spearman(luad_df, "c_std", "hrd", luad_df[["c_mean"]])
    brca_pam_df = cohorts["brca"][["STD[CANCER_NUCLEUS_AREA]_H & E", "hrd_score", "subtype"]].dropna()
    brca_hrd_pam_r, brca_hrd_pam_p, n_brca_pam, df_brca_pam = _partial_spearman(
        brca_pam_df,
        "STD[CANCER_NUCLEUS_AREA]_H & E",
        "hrd_score",
        pd.get_dummies(brca_pam_df["subtype"], drop_first=True, dtype=float),
    )
    return {
        "c2_n_pancancer": int(n_pan),
        "c2_pan_adj_df": int(df_pan),
        "c2_pan_aneu_r": round(float(pan_aneu_r), 6),
        "c2_pan_aneu_p": float(pan_aneu_p),
        "c2_pan_hrd_r": round(float(pan_hrd_r), 6),
        "c2_pan_hrd_p": float(pan_hrd_p),
        "c2_pan_aneu_adj_r": round(pan_aneu_pr, 6),
        "c2_pan_aneu_adj_p": float(pan_aneu_pp),
        "c2_pan_hrd_adj_r": round(pan_hrd_pr, 6),
        "c2_pan_hrd_adj_p": float(pan_hrd_pp),
        "c2_n_luad": int(n_luad_c2),
        "c2_luad_meanadj_df": int(df_luad),
        "c2_luad_aneu_meanadj_r": round(luad_aneu_pr, 6),
        "c2_luad_aneu_meanadj_p": float(luad_aneu_pp),
        "c2_luad_hrd_meanadj_r": round(luad_hrd_pr, 6),
        "c2_luad_hrd_meanadj_p": float(luad_hrd_pp),
        "c2_n_brca_pam50": int(n_brca_pam),
        "c2_brca_pam50_adj_df": int(df_brca_pam),
        "c2_brca_hrd_pam50_adj_r": round(brca_hrd_pam_r, 6),
        "c2_brca_hrd_pam50_adj_p": float(brca_hrd_pam_p),
    }


def audit_wgd_and_pam50(
    data_dir: Path | None = None,
    _cohorts: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit BRCA and PRAD whole-genome doubling stain ablations and BRCA PAM50 subtype classification."""
    cohorts = _cohorts if _cohorts is not None else load_cohorts(data_dir)

    bw = cohorts["brca"].dropna(subset=["genome_doublings", "MEAN[CANCER_NUCLEUS_AREA]_H & E"])
    y_bw = (bw["genome_doublings"] > 0).astype(int).values
    brca_wgd_all = _rf_cv_auc(_get_feats(bw, "brca", "cancer", ["MEAN", "STD"], ALL15), y_bw)
    brca_wgd_tss = _rf_cv_auc(_get_feats(bw, "brca", "cancer", ["MEAN", "STD"], ALL15), y_bw, groups=bw["tss"].values)
    brca_wgd_m14 = _rf_cv_auc(_get_feats(bw, "brca", "cancer", ["MEAN", "STD"], MORPH), y_bw)
    brca_wgd_s16 = _rf_cv_auc(_get_feats(bw, "brca", "cancer", ["MEAN", "STD"], STAIN), y_bw)

    pw = cohorts["prad"].dropna(subset=["genome_doublings", "MEAN[CANCER_NUCLEUS_AREA]_H & E", "MEAN[LYMPHOCYTE_NUCLEUS_AREA]_H & E"])
    y_pw = (pw["genome_doublings"] > 0).astype(int).values
    x_pw_all = _get_feats(pw, "prad", "cancer", ["MEAN", "STD"], ALL15)
    x_pw_m14 = _get_feats(pw, "prad", "cancer", ["MEAN", "STD"], MORPH)
    x_pw_s16 = _get_feats(pw, "prad", "cancer", ["MEAN", "STD"], STAIN)
    x_pw_lym_s16 = _get_feats(pw, "prad", "lymphocyte", ["MEAN", "STD"], STAIN)
    prad_wgd_all = _rf_cv_auc(x_pw_all, y_pw, seeds=(0, 1, 2, 3, 4))
    prad_wgd_m14 = _rf_cv_auc(x_pw_m14, y_pw, seeds=(0, 1, 2, 3, 4))
    prad_wgd_s16 = _rf_cv_auc(x_pw_s16, y_pw, seeds=(0, 1, 2, 3, 4))
    prad_lym_s16 = _rf_cv_auc(x_pw_lym_s16, y_pw, seeds=(0, 1, 2, 3, 4))
    oof_s16 = _rf_oof_mean_probs(x_pw_s16, y_pw, seeds=(0, 1, 2, 3, 4))
    oof_m14 = _rf_oof_mean_probs(x_pw_m14, y_pw, seeds=(0, 1, 2, 3, 4))
    prad_diff_obs, prad_diff_lo, prad_diff_hi = _paired_auc_diff_bootstrap(y_pw, oof_s16, oof_m14, n_boot=2000, seed=42)

    bp = cohorts["brca"].dropna(
        subset=["subtype", "MEAN[CANCER_NUCLEUS_AREA]_H & E", "MEAN[FIBROBLAST_NUCLEUS_AREA]_H & E", "MEAN[LYMPHOCYTE_NUCLEUS_AREA]_H & E"]
    )
    x_all3 = pd.concat(
        [_get_feats(bp, "brca", r, ["MEAN", "STD"], ALL15).add_prefix(f"{r}_") for r in ("cancer", "fibroblast", "lymphocyte")],
        axis=1,
    )
    pam_basal_auc = _rf_cv_auc(x_all3, (bp["subtype"] == "BRCA_Basal").astype(int).values)
    pam_luma_auc = _rf_cv_auc(x_all3, (bp["subtype"] == "BRCA_LumA").astype(int).values)
    pam_lym_shape = _rf_cv_auc(
        _get_feats(bp, "brca", "lymphocyte", ["MEAN", "STD"], ["CIRCULARITY", "ECCENTRICITY", "SOLIDITY"]),
        (bp["subtype"] == "BRCA_Basal").astype(int).values,
    )

    return {
        "c3_n_brca_wgd": int(len(bw)),
        "c3_brca_wgd_pos": int(y_bw.sum()),
        "c3_brca_wgd_all30_auc": round(brca_wgd_all, 6),
        "c3_brca_wgd_tss_auc": round(brca_wgd_tss, 6),
        "c3_brca_wgd_morph14_auc": round(brca_wgd_m14, 6),
        "c3_brca_wgd_stain16_auc": round(brca_wgd_s16, 6),
        "c3_n_prad_wgd": int(len(pw)),
        "c3_prad_wgd_pos": int(y_pw.sum()),
        "c3_prad_wgd_all30_auc": round(prad_wgd_all, 6),
        "c3_prad_wgd_morph14_auc": round(prad_wgd_m14, 6),
        "c3_prad_wgd_stain16_auc": round(prad_wgd_s16, 6),
        "c3_prad_wgd_lymph_stain16_auc": round(prad_lym_s16, 6),
        "c3_prad_wgd_stain_minus_morph_oof_diff": round(prad_diff_obs, 6),
        "c3_prad_wgd_stain_minus_morph_ci_lo": round(prad_diff_lo, 6),
        "c3_prad_wgd_stain_minus_morph_ci_hi": round(prad_diff_hi, 6),
        "c4_n_brca_pam50": int(len(bp)),
        "c4_pam50_basal_all3_auc": round(pam_basal_auc, 6),
        "c4_pam50_luma_all3_auc": round(pam_luma_auc, 6),
        "c4_pam50_basal_lymph_shape6_auc": round(pam_lym_shape, 6),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    cohorts = load_cohorts(data_dir)
    c5 = audit_cohort_and_brca_survival(_cohorts=cohorts)
    c1 = audit_intercancer_classification(_cohorts=cohorts)
    c2 = audit_genomic_instability(_cohorts=cohorts)
    c34 = audit_wgd_and_pam50(_cohorts=cohorts)

    metrics: dict[str, Any] = {}
    for block in (c5, c1, c2, c34):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "brca_survival": {
                "eligible_n": c5["n_brca"],
                "evaluated_n": c5["n_brca_survival"],
                "events": c5["brca_pfs_events"],
                "non_events": c5["n_brca_survival"] - c5["brca_pfs_events"],
                "note": "TCGA BRCA patients with complete stage, age, PFS (161 events), and OS (119 events).",
            },
            "intercancer_bp_matched": {
                "eligible_n": c1["c1_n_bp_all"],
                "evaluated_n": c1["c1_n_bp_matched"],
                "note": "MPP-matched 40x (0.245-0.255) BRCA vs PRAD slides; 0 shared TCGA Tissue Source Sites across cohorts.",
            },
            "pancancer_instability": {
                "eligible_n": c5["n_total_patients"],
                "evaluated_n": c2["c2_n_pancancer"],
                "note": "Pooled BRCA+LUAD+PRAD patients with complete cancer nuclear area STD, aneuploidy, and HRD scores.",
            },
            "luad_instability": {
                "eligible_n": c5["n_luad"],
                "evaluated_n": c2["c2_n_luad"],
                "note": "LUAD patients with complete cancer nuclear area STD, mean area, aneuploidy, and HRD scores.",
            },
            "brca_wgd": {
                "eligible_n": c5["n_brca"],
                "evaluated_n": c34["c3_n_brca_wgd"],
                "events": c34["c3_brca_wgd_pos"],
                "non_events": c34["c3_n_brca_wgd"] - c34["c3_brca_wgd_pos"],
                "note": "BRCA patients with non-missing whole-genome doubling status (335 WGD+).",
            },
            "prad_wgd": {
                "eligible_n": c5["n_prad"],
                "evaluated_n": c34["c3_n_prad_wgd"],
                "events": c34["c3_prad_wgd_pos"],
                "non_events": c34["c3_n_prad_wgd"] - c34["c3_prad_wgd_pos"],
                "note": "PRAD patients with non-missing whole-genome doubling status (29 WGD+).",
            },
            "brca_pam50": {
                "eligible_n": c5["n_brca"],
                "evaluated_n": c34["c4_n_brca_pam50"],
                "note": "BRCA patients with PAM50 subtype and complete nuclear features across cancer, fibroblast, and lymphocyte cells.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 5,
            "alpha": 0.05,
            "estimator": "lifelines.CoxPHFitter (penalizer ladder 0.0/0.01/0.1), RandomForestClassifier (n_estimators=100, class_weight=balanced, random_state=42), partial Spearman",
            "notes": "5-fold StratifiedKFold (random_state=42), 5-fold GroupKFold(groups=tss), and 5x5 repeated StratifiedKFold (seeds=0..4) for PRAD WGD.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_BRCA_PFS_TSS_STRATIFICATION",
                "label": "BRCA continuous fibroblast nuclear area PFS HR: unstratified vs TSS-stratified",
                "assumption_changed": "Stratify Cox baseline hazard by TCGA Tissue Source Site (TSS) using continuous robust-z fibroblast nuclear area",
                "baseline_value": c5["c5_author_cont_rz_pfs_hr"],
                "perturbed_value": c5["c5_tss_strata_cont_rz_pfs_hr"],
                "delta": round(c5["c5_tss_strata_cont_rz_pfs_hr"] - c5["c5_author_cont_rz_pfs_hr"], 6),
                "baseline_metric_key": "c5_author_cont_rz_pfs_hr",
                "perturbed_metric_key": "c5_tss_strata_cont_rz_pfs_hr",
                "p_value": c5["c5_tss_strata_cont_rz_pfs_p"],
                "p_value_metric_key": "c5_tss_strata_cont_rz_pfs_p",
                "n_evaluated": c5["n_brca_survival"],
                "direction_preserved": True,
                "note": "Continuous robust-z fibroblast nuclear area attenuates from HR=1.250 (p=0.0026) to HR=1.091 (p=0.326) under TSS stratification.",
            },
            {
                "check_id": "S1B_BRCA_PFS_MEDIAN_SPLIT_TSS",
                "label": "BRCA median-split fibroblast nuclear area PFS HR: unstratified vs TSS-stratified",
                "assumption_changed": "Stratify Cox baseline hazard by TCGA Tissue Source Site (TSS) using the published binary median split",
                "baseline_value": c5["c5_author_median_split_pfs_hr"],
                "perturbed_value": c5["c5_tss_strata_median_split_pfs_hr"],
                "delta": round(c5["c5_tss_strata_median_split_pfs_hr"] - c5["c5_author_median_split_pfs_hr"], 6),
                "baseline_metric_key": "c5_author_median_split_pfs_hr",
                "perturbed_metric_key": "c5_tss_strata_median_split_pfs_hr",
                "p_value": c5["c5_tss_strata_median_split_pfs_p"],
                "p_value_metric_key": "c5_tss_strata_median_split_pfs_p",
                "n_evaluated": c5["n_brca_survival"],
                "direction_preserved": True,
                "note": "Under TSS stratification, the published binary median-split PFS HR attenuates from 1.811 to 1.487 (95% CI 1.037-2.133) but remains nominally significant (p=0.0311).",
            },
            {
                "check_id": "S2_BRCA_PFS_LYMPH_RATIO_RECOVERY",
                "label": "BRCA TSS-stratified PFS HR: continuous fibroblast area vs exploratory fibroblast/lymphocyte ratio",
                "assumption_changed": "Replace absolute fibroblast nuclear area with exploratory fibroblast-to-lymphocyte nuclear area ratio within TSS strata",
                "baseline_value": c5["c5_tss_strata_cont_rz_pfs_hr"],
                "perturbed_value": c5["c5_tss_strata_fib_lymph_ratio_pfs_hr"],
                "delta": round(c5["c5_tss_strata_fib_lymph_ratio_pfs_hr"] - c5["c5_tss_strata_cont_rz_pfs_hr"], 6),
                "baseline_metric_key": "c5_tss_strata_cont_rz_pfs_hr",
                "perturbed_metric_key": "c5_tss_strata_fib_lymph_ratio_pfs_hr",
                "p_value": c5["c5_tss_strata_fib_lymph_ratio_pfs_p"],
                "p_value_metric_key": "c5_tss_strata_fib_lymph_ratio_pfs_p",
                "n_evaluated": c5["n_brca_survival"],
                "direction_preserved": True,
                "note": "Exploratory fibroblast-to-lymphocyte nuclear area ratio retains a TSS-stratified PFS association (HR=1.270, p=0.00287); jointly adjusting for lymphocyte area, PAM50 subtype, MPP, and stain PCs also retains PFS HR=1.472 (p=0.00509).",
            },
            {
                "check_id": "S3_BP_LYMPH_STD_TAIL_ABLATION",
                "label": "Matched-sample BRCA vs PRAD lymphocyte AUROC: Morph14 (MEAN+STD) vs MEAN7 (N=1,272)",
                "assumption_changed": "Drop all 7 STD dispersion features on identical MPP-matched slides (0.245 <= mpp <= 0.255, N=1,272) and identical CV folds",
                "baseline_value": c1["c1_bp_lymph_morph14_auc"],
                "perturbed_value": c1["c1_bp_lymph_mean7_matched_auc"],
                "delta": round(c1["c1_bp_lymph_mean7_matched_auc"] - c1["c1_bp_lymph_morph14_auc"], 6),
                "baseline_metric_key": "c1_bp_lymph_morph14_auc",
                "perturbed_metric_key": "c1_bp_lymph_mean7_matched_auc",
                "p_value": None,
                "n_evaluated": c1["c1_n_bp_matched"],
                "direction_preserved": True,
                "note": "On identical MPP-matched slides (N=1,272), removing all 7 STD dispersion features reduces BRCA-PRAD lymphocyte AUROC from 0.973 to 0.713 (-0.260).",
            },
            {
                "check_id": "S3B_BP_LYMPH_NO_STD_SOLIDITY",
                "label": "Matched-sample BRCA vs PRAD lymphocyte AUROC: Morph14 vs Morph14 excluding STD_SOLIDITY alone (N=1,272)",
                "assumption_changed": "Drop only STD_SOLIDITY from Morph14 on identical MPP-matched slides (N=1,272) and identical CV folds",
                "baseline_value": c1["c1_bp_lymph_morph14_auc"],
                "perturbed_value": c1["c1_bp_lymph_morph14_no_std_sol_matched_auc"],
                "delta": round(c1["c1_bp_lymph_morph14_no_std_sol_matched_auc"] - c1["c1_bp_lymph_morph14_auc"], 6),
                "baseline_metric_key": "c1_bp_lymph_morph14_auc",
                "perturbed_metric_key": "c1_bp_lymph_morph14_no_std_sol_matched_auc",
                "p_value": None,
                "n_evaluated": c1["c1_n_bp_matched"],
                "direction_preserved": True,
                "note": "Removing STD_SOLIDITY alone reduces matched BRCA-PRAD lymphocyte AUROC modestly from 0.973 to 0.941 (-0.032), showing substantial remaining discrimination from other dispersion features.",
            },
            {
                "check_id": "S4_PANCANCER_ANEUPLOIDY_FULL_ADJ",
                "label": "Pan-cancer cancer area STD vs aneuploidy Spearman r: pooled vs full covariate adjustment",
                "assumption_changed": "Control for cancer type, TSS, mean cancer nuclear area, and mean lymphocyte nuclear area (effective-rank df t-test)",
                "baseline_value": c2["c2_pan_aneu_r"],
                "perturbed_value": c2["c2_pan_aneu_adj_r"],
                "delta": round(c2["c2_pan_aneu_adj_r"] - c2["c2_pan_aneu_r"], 6),
                "baseline_metric_key": "c2_pan_aneu_r",
                "perturbed_metric_key": "c2_pan_aneu_adj_r",
                "p_value": c2["c2_pan_aneu_adj_p"],
                "p_value_metric_key": "c2_pan_aneu_adj_p",
                "n_evaluated": c2["c2_n_pancancer"],
                "direction_preserved": True,
                "note": "Pan-cancer correlation attenuates from 0.462 to 0.154 but remains significant (effective-rank df t-test); LUAD mean-area adjusted r attenuates to 0.031 (not statistically significant).",
            },
            {
                "check_id": "S5_PRAD_WGD_STAIN_VS_MORPH",
                "label": "PRAD WGD 5x5 CV AUROC: Stain16 color/intensity features vs Morph14 size/shape features",
                "assumption_changed": "Train separate PRAD WGD classifier on size/shape features (Morph14) vs color/intensity features (Stain16) in N=366 (29 WGD+)",
                "baseline_value": c34["c3_prad_wgd_stain16_auc"],
                "perturbed_value": c34["c3_prad_wgd_morph14_auc"],
                "delta": round(c34["c3_prad_wgd_morph14_auc"] - c34["c3_prad_wgd_stain16_auc"], 6),
                "baseline_metric_key": "c3_prad_wgd_stain16_auc",
                "perturbed_metric_key": "c3_prad_wgd_morph14_auc",
                "p_value": None,
                "n_evaluated": c34["c3_n_prad_wgd"],
                "direction_preserved": True,
                "note": "Separately trained PRAD WGD models achieve AUROC 0.683 with Stain16 color/intensity features vs 0.567 with Morph14 size/shape features (N=366, 29 WGD+).",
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
