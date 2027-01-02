#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_24.

Audits Al-Zaiti et al., Nature Medicine (2023) (PMC10353937; ECG-SMART OMI ML).
Reads public derivation and external validation datasets from DATA_DIR (via
SCIENCE_BUDDY_DATA_DIR, DATA_DIR, or ../data/case_24 fallback) and writes flat
deterministic metrics to `audit_metrics.json` and aggregate summaries to
`intermediate_results.json`.

All core analytical stages are exposed as modular, callable `audit_*()` functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn import preprocessing
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, confusion_matrix, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold, cross_val_predict, train_test_split

CASE_ID = "case_24"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_24 data directory from explicit argument, env vars, or local fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            p = Path(env_val)
            if (p / "sharing-github-nature-medicine").is_dir():
                return p
            if (p / CASE_ID / "sharing-github-nature-medicine").is_dir():
                return p / CASE_ID
            return p
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _make_nb_rf(seed: int = 42) -> RandomForestClassifier:
    return RandomForestClassifier(
        class_weight="balanced_subsample",
        criterion="entropy",
        n_jobs=-1,
        random_state=seed,
        max_features="log2",
        n_estimators=20,
        min_samples_split=0.01,
        min_samples_leaf=0.005,
        min_impurity_decrease=1e-2,
        bootstrap=True,
        ccp_alpha=1e-2,
        max_samples=0.75,
    )


def _eval_model(y_t: np.ndarray, p: np.ndarray) -> dict[str, Any]:
    s = np.round(p * 100.0, 2)
    low = s < 5.0
    high = s > 20.0
    tn5, fp5, fn5, tp5 = confusion_matrix(y_t, ~low, labels=[0, 1]).ravel()
    tn20, fp20, fn20, tp20 = confusion_matrix(y_t, high, labels=[0, 1]).ravel()
    fpr, tpr, _ = roc_curve(y_t, p)
    s93 = float(np.interp(0.07, fpr, tpr))
    s80 = float(np.interp(0.20, fpr, tpr))
    return {
        "auroc": round(float(roc_auc_score(y_t, p)), 6),
        "auprc": round(float(average_precision_score(y_t, p)), 6),
        "brier": round(float(brier_score_loss(y_t, p)), 6),
        "n": int(len(y_t)),
        "omi": int(y_t.sum()),
        "n_low": int(low.sum()),
        "pct_low": round(float(100.0 * low.mean()), 2),
        "n_int": int((~low & ~high).sum()),
        "pct_int": round(float(100.0 * (~low & ~high).mean()), 2),
        "omi_int": int(y_t[~low & ~high].sum()),
        "pct_omi_in_int": round(float(100.0 * y_t[~low & ~high].sum() / max(int(y_t.sum()), 1)), 2),
        "n_high": int(high.sum()),
        "pct_high": round(float(100.0 * high.mean()), 2),
        "ro_sens": round(float(tp5 / (tp5 + fn5)), 6),
        "ro_npv": round(float(tn5 / (tn5 + fn5)), 6),
        "ri_spec": round(float(tn20 / (tn20 + fp20)), 6),
        "ri_ppv": round(float(tp20 / (tp20 + fp20)) if (tp20 + fp20) else 0.0, 6),
        "sens_at_spec93": round(s93, 6),
        "sens_at_spec80": round(s80, 6),
    }


def _boot_roc(y_t: np.ndarray, p: np.ndarray, n_boot: int = 1000, seed: int = 42) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    aucs, s93s, s80s = np.empty(n_boot), np.empty(n_boot), np.empty(n_boot)
    n = len(y_t)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        yb, pb = y_t[idx], p[idx]
        aucs[b] = roc_auc_score(yb, pb)
        fb, tb, _ = roc_curve(yb, pb)
        s93s[b] = np.interp(0.07, fb, tb)
        s80s[b] = np.interp(0.20, fb, tb)
    return {
        "auc_ci95_low": round(float(np.percentile(aucs, 2.5)), 6),
        "auc_ci95_high": round(float(np.percentile(aucs, 97.5)), 6),
        "s93_ci95_low": round(float(np.percentile(s93s, 2.5)), 6),
        "s93_ci95_high": round(float(np.percentile(s93s, 97.5)), 6),
        "s80_ci95_low": round(float(np.percentile(s80s, 2.5)), 6),
        "s80_ci95_high": round(float(np.percentile(s80s, 97.5)), 6),
        "boot_frac_gt_clin058": round(float(np.mean(s93s > 0.58)), 4),
        "boot_frac_gt_dxl079": round(float(np.mean(s80s > 0.79)), 4),
    }


def _flatten_prefixed(prefix: str, d: dict[str, Any]) -> dict[str, Any]:
    return {f"{prefix}_{k}": v for k, v in d.items()}


def _load_core_data(data_dir: Path | None = None) -> dict[str, Any]:
    repo = resolve_data_dir(data_dir) / "sharing-github-nature-medicine"
    deriv = pd.read_csv(repo / "data" / "Derivation_dataset.csv")
    extv = pd.read_csv(repo / "data" / "External_validation_dataset.csv")
    feat_cols = [c for c in deriv.columns if c != "Outcome_Occlusion_MI"]
    y_all = deriv["Outcome_Occlusion_MI"].to_numpy(dtype=int)
    y_val = extv["Outcome_Occlusion_MI"].to_numpy(dtype=int)

    Xtr, Xte, ytr, yte = train_test_split(deriv[feat_cols], y_all, test_size=0.2, stratify=y_all, random_state=99)
    modes = Xtr.mode().iloc[0]
    sc_nb = preprocessing.StandardScaler().fit(Xtr.fillna(modes).values)
    Xt_nb = sc_nb.transform(Xtr.fillna(modes).values)
    Xvi_nb = sc_nb.transform(Xte.fillna(modes).values)
    Xve_nb = sc_nb.transform(extv[feat_cols].fillna(modes).values)

    clf_nb = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(Xt_nb, ytr)
    p_int_nb = clf_nb.predict_proba(Xvi_nb)[:, 1]
    p_ext_nb = clf_nb.predict_proba(Xve_nb)[:, 1]
    return {
        "deriv": deriv,
        "extv": extv,
        "feat_cols": feat_cols,
        "y_all": y_all,
        "y_val": y_val,
        "Xtr": Xtr,
        "Xte": Xte,
        "ytr": ytr,
        "yte": yte,
        "p_int_nb": p_int_nb,
        "p_ext_nb": p_ext_nb,
    }


def audit_published_rf_and_multiverse(
    data_dir: Path | None = None,
    _data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit exact main.ipynb 20-tree calibrated RF on internal/external cohorts and 50-split multiverse."""
    d = _data if _data is not None else _load_core_data(data_dir)
    deriv, extv, feat_cols = d["deriv"], d["extv"], d["feat_cols"]
    y_all, y_val, yte = d["y_all"], d["y_val"], d["yte"]
    p_int_nb, p_ext_nb = d["p_int_nb"], d["p_ext_nb"]

    m_int = _eval_model(yte, p_int_nb)
    m_ext = _eval_model(y_val, p_ext_nb)
    b_ext = _boot_roc(y_val, p_ext_nb)

    int_aucs, ext_aucs = [], []
    for s in range(50):
        X1, X2, y1, y2 = train_test_split(deriv[feat_cols], y_all, test_size=0.2, stratify=y_all, random_state=s)
        md = X1.mode().iloc[0]
        sc = preprocessing.StandardScaler().fit(X1.fillna(md).values)
        c = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(sc.transform(X1.fillna(md).values), y1)
        int_aucs.append(roc_auc_score(y2, c.predict_proba(sc.transform(X2.fillna(md).values))[:, 1]))
        ext_aucs.append(roc_auc_score(y_val, c.predict_proba(sc.transform(extv[feat_cols].fillna(md).values))[:, 1]))

    out: dict[str, Any] = {
        "n_derivation": int(len(deriv)),
        "omi_derivation": int(y_all.sum()),
        "prevalence_derivation_pct": round(100.0 * float(y_all.mean()), 2),
        "n_external": int(len(extv)),
        "omi_external": int(y_val.sum()),
        "prevalence_external_pct": round(100.0 * float(y_val.mean()), 2),
        "split50_internal_mean_auroc": round(float(np.mean(int_aucs)), 6),
        "split50_internal_sd_auroc": round(float(np.std(int_aucs, ddof=1)), 6),
        "split99_internal_pctile": round(float(100.0 * np.mean(np.array(int_aucs) <= m_int["auroc"])), 1),
        "split50_external_mean_auroc": round(float(np.mean(ext_aucs)), 6),
        "split50_external_sd_auroc": round(float(np.std(ext_aucs, ddof=1)), 6),
        "split99_external_pctile": round(float(100.0 * np.mean(np.array(ext_aucs) <= m_ext["auroc"])), 1),
    }
    out.update(_flatten_prefixed("nb_int", m_int))
    out.update(_flatten_prefixed("nb_ext", m_ext))
    out.update(_flatten_prefixed("nb_ext", b_ext))
    return out


def audit_external_distribution_shift(
    data_dir: Path | None = None,
    _data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit external TrelAmp sign/distribution discrepancy, adversarial shift, and frozen-scaler LogReg collapse."""
    d = _data if _data is not None else _load_core_data(data_dir)
    deriv, extv, feat_cols = d["deriv"], d["extv"], d["feat_cols"]
    y_all, y_val, Xtr, ytr = d["y_all"], d["y_val"], d["Xtr"], d["ytr"]

    trel_auc_d = float(roc_auc_score(y_all[~deriv["TrelAmp"].isna()], deriv["TrelAmp"].dropna()))
    trel_auc_e = float(roc_auc_score(y_val[~extv["TrelAmp"].isna()], extv["TrelAmp"].dropna()))
    trel_neg_e = int((extv["TrelAmp"] < 0).sum())
    trel_neg_d = int((deriv["TrelAmp"] < 0).sum())
    ratio_d = float((deriv["Tamp"] / deriv["TampInfl1"].replace(0, np.nan)).median())
    ratio_e = float((extv["Tamp"] / extv["TampInfl1"].replace(0, np.nan)).median())

    X_adv = pd.concat([deriv[feat_cols], extv[feat_cols]], ignore_index=True)
    X_adv = X_adv.fillna(X_adv.median()).values
    y_adv = np.concatenate([np.zeros(len(deriv), dtype=int), np.ones(len(extv), dtype=int)])
    p_adv = cross_val_predict(
        RandomForestClassifier(n_estimators=100, max_depth=8, random_state=42, n_jobs=-1),
        X_adv,
        y_adv,
        cv=StratifiedKFold(5, shuffle=True, random_state=42),
        method="predict_proba",
    )[:, 1]
    adv_auroc = float(roc_auc_score(y_adv, p_adv))

    med74 = Xtr.median()
    sc74 = preprocessing.StandardScaler().fit(Xtr.fillna(med74).values)
    lr74 = LogisticRegression(C=0.1, max_iter=1000, random_state=42).fit(sc74.transform(Xtr.fillna(med74).values), ytr)
    lr74_ext_auc = float(roc_auc_score(y_val, lr74.predict_proba(sc74.transform(extv[feat_cols].fillna(med74).values))[:, 1]))

    clean70 = [c for c in feat_cols if c not in {"TrelAmp", "Tamp", "JNDPV", "pctJNDPV"}]
    med70 = Xtr[clean70].median()
    sc70 = preprocessing.StandardScaler().fit(Xtr[clean70].fillna(med70).values)
    lr70 = LogisticRegression(C=0.1, max_iter=1000, random_state=42).fit(sc70.transform(Xtr[clean70].fillna(med70).values), ytr)
    lr70_ext_auc = float(roc_auc_score(y_val, lr70.predict_proba(sc70.transform(extv[clean70].fillna(med70).values))[:, 1]))

    no_tr = [c for c in feat_cols if c != "TrelAmp"]
    md_tr = Xtr[no_tr].mode().iloc[0]
    sc_tr = preprocessing.StandardScaler().fit(Xtr[no_tr].fillna(md_tr).values)
    clf_notr = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(
        sc_tr.transform(Xtr[no_tr].fillna(md_tr).values), ytr
    )
    m_notr = _eval_model(y_val, clf_notr.predict_proba(sc_tr.transform(extv[no_tr].fillna(md_tr).values))[:, 1])

    return {
        "adversarial_cohort_auroc": round(adv_auroc, 6),
        "trelamp_negative_count_external": trel_neg_e,
        "trelamp_negative_pct_external": round(100.0 * trel_neg_e / len(extv), 2),
        "trelamp_negative_count_derivation": trel_neg_d,
        "trelamp_univariate_auroc_derivation": round(trel_auc_d, 6),
        "trelamp_univariate_auroc_external": round(trel_auc_e, 6),
        "tamp_to_tampinfl1_median_derivation": round(ratio_d, 4),
        "tamp_to_tampinfl1_median_external": round(ratio_e, 4),
        "logreg_74_frozen_scaler_ext_auroc": round(lr74_ext_auc, 6),
        "logreg_70_unshifted_ext_auroc": round(lr70_ext_auc, 6),
        "nb_rf_drop_trelamp_ext_auroc": m_notr["auroc"],
    }


def audit_multilead_signal_models(
    data_dir: Path | None = None,
    _data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit exploratory 70-feature multi-lead models (HistGB, 300-tree RF) vs 10-feature ST80-only baseline."""
    d = _data if _data is not None else _load_core_data(data_dir)
    extv, feat_cols = d["extv"], d["feat_cols"]
    y_val, Xtr, ytr = d["y_val"], d["Xtr"], d["ytr"]

    clean70 = [c for c in feat_cols if c not in {"TrelAmp", "Tamp", "JNDPV", "pctJNDPV"}]
    med70 = Xtr[clean70].median()
    sc70 = preprocessing.StandardScaler().fit(Xtr[clean70].fillna(med70).values)
    Xt70 = sc70.transform(Xtr[clean70].fillna(med70).values)
    Xve70 = sc70.transform(extv[clean70].fillna(med70).values)

    clf_rf300 = CalibratedClassifierCV(
        RandomForestClassifier(n_estimators=300, max_depth=15, class_weight="balanced_subsample", random_state=42, n_jobs=-1),
        cv=5,
        method="sigmoid",
    ).fit(Xt70, ytr)
    p_ext_rf300 = clf_rf300.predict_proba(Xve70)[:, 1]
    m_rf300, b_rf300 = _eval_model(y_val, p_ext_rf300), _boot_roc(y_val, p_ext_rf300)

    clf_hgb = CalibratedClassifierCV(
        HistGradientBoostingClassifier(max_iter=200, max_depth=4, learning_rate=0.05, random_state=42),
        cv=5,
        method="isotonic",
    ).fit(Xt70, ytr)
    p_ext_hgb = clf_hgb.predict_proba(Xve70)[:, 1]
    m_hgb, b_hgb = _eval_model(y_val, p_ext_hgb), _boot_roc(y_val, p_ext_hgb)

    st_cols = [c for c in feat_cols if c.startswith("st80_")]
    sc_st = preprocessing.StandardScaler().fit(Xtr[st_cols].fillna(Xtr[st_cols].median()).values)
    lr_st = LogisticRegression(C=0.1, max_iter=1000, random_state=42).fit(
        sc_st.transform(Xtr[st_cols].fillna(Xtr[st_cols].median()).values), ytr
    )
    st80_ext_auc = float(
        roc_auc_score(y_val, lr_st.predict_proba(sc_st.transform(extv[st_cols].fillna(Xtr[st_cols].median()).values))[:, 1])
    )

    out: dict[str, Any] = {"st80_only_logreg_ext_auroc": round(st80_ext_auc, 6)}
    out.update(_flatten_prefixed("rf300_70_ext", m_rf300))
    out.update(_flatten_prefixed("rf300_70_ext", b_rf300))
    out.update(_flatten_prefixed("histgb_70_ext", m_hgb))
    out.update(_flatten_prefixed("histgb_70_ext", b_hgb))
    return out


def audit_external_subgroups(
    data_dir: Path | None = None,
    _data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit reconstructed notebook RF discrimination in Wide vs Narrow QRS and Contiguous-ST80 subgroups."""
    d = _data if _data is not None else _load_core_data(data_dir)
    extv, y_val, p_ext_nb = d["extv"], d["y_val"], d["p_ext_nb"]

    m_wide = (extv["QRSd"] >= 120).fillna(False).to_numpy()
    m_narr = (extv["QRSd"] < 120).fillna(False).to_numpy()
    sg_wide, sg_narr = _eval_model(y_val[m_wide], p_ext_nb[m_wide]), _eval_model(y_val[m_narr], p_ext_nb[m_narr])

    contig = [
        (a, b)
        for a, b in [("I", "aVL"), ("III", "aVF"), ("V1", "V2"), ("V2", "V3"), ("V3", "V4"), ("V4", "V5"), ("V5", "V6")]
        if f"st80_{a}" in extv and f"st80_{b}" in extv
    ]
    hit_ste = np.zeros(len(extv), dtype=bool)
    for a, b in contig:
        ta = 200 if a in ("V2", "V3") else 100
        tb = 200 if b in ("V2", "V3") else 100
        hit_ste |= (extv[f"st80_{a}"].to_numpy() >= ta) & (extv[f"st80_{b}"].to_numpy() >= tb)
    sg_ste, sg_noste = _eval_model(y_val[hit_ste], p_ext_nb[hit_ste]), _eval_model(y_val[~hit_ste], p_ext_nb[~hit_ste])

    out: dict[str, Any] = {}
    out.update(_flatten_prefixed("sg_narrow_qrs", sg_narr))
    out.update(_flatten_prefixed("sg_wide_qrs", sg_wide))
    out.update(_flatten_prefixed("sg_st80_flagged", sg_ste))
    out.update(_flatten_prefixed("sg_st80_nonflagged", sg_noste))
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    data = _load_core_data(data_dir)
    c1 = audit_published_rf_and_multiverse(_data=data)
    c2 = audit_external_distribution_shift(_data=data)
    c3 = audit_multilead_signal_models(_data=data)
    c4 = audit_external_subgroups(_data=data)

    metrics: dict[str, Any] = {}
    for blk in (c1, c2, c3, c4):
        metrics.update(blk)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "derivation_cohort": {
                "eligible_n": c1["n_derivation"],
                "evaluated_n": c1["n_derivation"],
                "events": c1["omi_derivation"],
                "non_events": c1["n_derivation"] - c1["omi_derivation"],
                "note": "Derivation cohort (n=4,026; 210 OMI, 5.22%); 80/20 stratified split (random_state=99) leaves n=806 (42 OMI) internal holdout.",
            },
            "external_validation_cohort": {
                "eligible_n": c1["n_external"],
                "evaluated_n": c1["n_external"],
                "events": c1["omi_external"],
                "non_events": c1["n_external"] - c1["omi_external"],
                "note": "Multi-center external validation cohort (n=3,287; 209 OMI, 6.36%).",
            },
            "external_wide_qrs_subgroup": {
                "eligible_n": c4["sg_wide_qrs_n"],
                "evaluated_n": c4["sg_wide_qrs_n"],
                "events": c4["sg_wide_qrs_omi"],
                "non_events": c4["sg_wide_qrs_n"] - c4["sg_wide_qrs_omi"],
                "note": "External validation patients with wide QRS >= 120 ms (n=472; 31 OMI).",
            },
            "external_nonflagged_st80_subgroup": {
                "eligible_n": c4["sg_st80_nonflagged_n"],
                "evaluated_n": c4["sg_st80_nonflagged_n"],
                "events": c4["sg_st80_nonflagged_omi"],
                "non_events": c4["sg_st80_nonflagged_n"] - c4["sg_st80_nonflagged_omi"],
                "note": "External validation patients without contiguous-lead ST80 elevation proxy (n=2,221; 51 OMI).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 50,
            "n_bootstrap": 1000,
            "cv_folds": 5,
            "estimator": "20-tree CalibratedClassifierCV(RandomForestClassifier, isotonic, cv=5), 70-feature HistGradientBoostingClassifier (isotonic), 300-tree RF (sigmoid), L2 LogisticRegression (C=0.1)",
            "notes": "Published split uses random_state=99; 50-split multiverse uses seeds 0..49; patient-level percentile bootstrap uses 1,000 resamples (default_rng(42)).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_LOGREG_74_VS_70_UNSHIFTED",
                "label": "External L2 Logistic Regression AUROC: All 74 features (frozen scaler) vs 70 unshifted features",
                "assumption_changed": "Drop the 4 externally shifted features (TrelAmp, Tamp, JNDPV, pctJNDPV)",
                "baseline_value": c2["logreg_74_frozen_scaler_ext_auroc"],
                "perturbed_value": c2["logreg_70_unshifted_ext_auroc"],
                "delta": round(c2["logreg_70_unshifted_ext_auroc"] - c2["logreg_74_frozen_scaler_ext_auroc"], 6),
                "baseline_metric_key": "logreg_74_frozen_scaler_ext_auroc",
                "perturbed_metric_key": "logreg_70_unshifted_ext_auroc",
                "p_value": None,
                "n_evaluated": c1["n_external"],
                "direction_preserved": False,
                "note": "Removing the 4 shifted features recovers linear external AUROC from 0.3604 to 0.8559.",
            },
            {
                "check_id": "S2_NB_RF_DROP_TRELAMP",
                "label": "Reconstructed 20-tree RF external AUROC: All 74 features vs dropping TrelAmp",
                "assumption_changed": "Exclude TrelAmp (negative in 2,985/3,287 external rows) from the 20-tree calibrated RF",
                "baseline_value": c1["nb_ext_auroc"],
                "perturbed_value": c2["nb_rf_drop_trelamp_ext_auroc"],
                "delta": round(c2["nb_rf_drop_trelamp_ext_auroc"] - c1["nb_ext_auroc"], 6),
                "baseline_metric_key": "nb_ext_auroc",
                "perturbed_metric_key": "nb_rf_drop_trelamp_ext_auroc",
                "p_value": None,
                "n_evaluated": c1["n_external"],
                "direction_preserved": True,
                "note": "Dropping TrelAmp alone raises external RF AUROC from 0.8678 to 0.8772.",
            },
            {
                "check_id": "S3_MULTILEAD_HISTGB_VS_ST80",
                "label": "Multi-lead signal check: 10-feature ST80-only LogReg vs 70-feature HistGB",
                "assumption_changed": "Replace ST80-only linear baseline with 70-feature multi-lead HistGradientBoostingClassifier",
                "baseline_value": c3["st80_only_logreg_ext_auroc"],
                "perturbed_value": c3["histgb_70_ext_auroc"],
                "delta": round(c3["histgb_70_ext_auroc"] - c3["st80_only_logreg_ext_auroc"], 6),
                "baseline_metric_key": "st80_only_logreg_ext_auroc",
                "perturbed_metric_key": "histgb_70_ext_auroc",
                "p_value": None,
                "n_evaluated": c1["n_external"],
                "direction_preserved": True,
                "note": "70-feature HistGB outperforms ST80-only baseline by +0.2460 AUROC (0.9051 vs 0.6591), confirming genuine multi-lead ECG signal.",
            },
            {
                "check_id": "S4_SUBGROUP_NARROW_VS_WIDE_QRS",
                "label": "External Reconstructed RF AUROC: Narrow QRS (<120 ms) vs Wide QRS (>=120 ms)",
                "assumption_changed": "Stratify external validation by baseline QRS duration (<120 ms vs >=120 ms)",
                "baseline_value": c4["sg_narrow_qrs_auroc"],
                "perturbed_value": c4["sg_wide_qrs_auroc"],
                "delta": round(c4["sg_wide_qrs_auroc"] - c4["sg_narrow_qrs_auroc"], 6),
                "baseline_metric_key": "sg_narrow_qrs_auroc",
                "perturbed_metric_key": "sg_wide_qrs_auroc",
                "p_value": None,
                "n_evaluated": c4["sg_wide_qrs_n"],
                "direction_preserved": True,
                "note": "External AUROC drops by -0.1051 in wide-QRS ECGs (0.8815 -> 0.7764; PPV 0.506 -> 0.269).",
            },
            {
                "check_id": "S5_SUBGROUP_CONTIG_ST80_NONFLAGGED",
                "label": "External Reconstructed RF AUROC: Contiguous-ST80 flagged vs non-flagged",
                "assumption_changed": "Stratify external validation by contiguous-lead ST80 elevation proxy",
                "baseline_value": c4["sg_st80_flagged_auroc"],
                "perturbed_value": c4["sg_st80_nonflagged_auroc"],
                "delta": round(c4["sg_st80_nonflagged_auroc"] - c4["sg_st80_flagged_auroc"], 6),
                "baseline_metric_key": "sg_st80_flagged_auroc",
                "perturbed_metric_key": "sg_st80_nonflagged_auroc",
                "p_value": None,
                "n_evaluated": c4["sg_st80_nonflagged_n"],
                "direction_preserved": True,
                "note": "External AUROC drops by -0.1432 in non-flagged ECGs (0.8683 -> 0.7252; rule-out Sens 0.949 -> 0.412).",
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
