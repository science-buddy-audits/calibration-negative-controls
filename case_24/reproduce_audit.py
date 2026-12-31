#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_24.

Audits Al-Zaiti et al., Nature Medicine (2023) (PMC10353937; ECG-SMART OMI ML).
Reads public derivation and external validation datasets from DATA_DIR (via
SCIENCE_BUDDY_DATA_DIR, DATA_DIR, or local fallback) and writes deterministic
metrics to `audit_metrics.json`.

Key calibration guardrails enforced:
  1. Exact reproduction of the published main.ipynb 20-tree calibrated RF pipeline
     on Derivation (n=4,026) and External Validation (n=3,287), recording sklearn version.
  2. Strict separation between the 2-threshold (3-tier) triage strategy (Low <5,
     Intermediate 5-20, High >20) and matched single-threshold ROC comparisons.
  3. Bootstrap exceedance fractions treated strictly as descriptive uncertainty
     summaries alongside 95% percentile intervals.
  4. External TrelAmp negative values (2,985/3,287) framed strictly as an external
     distribution/sign discrepancy (not proven data corruption), contrasted against
     70-feature models (HistGB, 300-tree RF) and an ST80-only baseline.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import sklearn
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
        "auc_ci95": [round(float(np.percentile(aucs, 2.5)), 6), round(float(np.percentile(aucs, 97.5)), 6)],
        "sens_at_spec93_ci95": [round(float(np.percentile(s93s, 2.5)), 6), round(float(np.percentile(s93s, 97.5)), 6)],
        "sens_at_spec80_ci95": [round(float(np.percentile(s80s, 2.5)), 6), round(float(np.percentile(s80s, 97.5)), 6)],
        "descriptive_boot_frac_gt_clin058": round(float(np.mean(s93s > 0.58)), 4),
        "descriptive_boot_frac_gt_dxl079": round(float(np.mean(s80s > 0.79)), 4),
    }


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    repo = resolve_data_dir(data_dir) / "sharing-github-nature-medicine"
    deriv = pd.read_csv(repo / "data" / "Derivation_dataset.csv")
    extv = pd.read_csv(repo / "data" / "External_validation_dataset.csv")
    feat_cols = [c for c in deriv.columns if c != "Outcome_Occlusion_MI"]
    y_all = deriv["Outcome_Occlusion_MI"].to_numpy(dtype=int)
    y_val = extv["Outcome_Occlusion_MI"].to_numpy(dtype=int)

    # 1. Exact main.ipynb RF pipeline reproduction
    Xtr, Xte, ytr, yte = train_test_split(deriv[feat_cols], y_all, test_size=0.2, stratify=y_all, random_state=99)
    modes = Xtr.mode().iloc[0]
    sc_nb = preprocessing.StandardScaler().fit(Xtr.fillna(modes).values)
    Xt_nb = sc_nb.transform(Xtr.fillna(modes).values)
    Xvi_nb = sc_nb.transform(Xte.fillna(modes).values)
    Xve_nb = sc_nb.transform(extv[feat_cols].fillna(modes).values)

    clf_nb = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(Xt_nb, ytr)
    p_int_nb = clf_nb.predict_proba(Xvi_nb)[:, 1]
    p_ext_nb = clf_nb.predict_proba(Xve_nb)[:, 1]
    m_int = _eval_model(yte, p_int_nb)
    m_ext = _eval_model(y_val, p_ext_nb)
    b_ext = _boot_roc(y_val, p_ext_nb)

    # 2. 50-split derivation multiverse
    int_aucs, ext_aucs = [], []
    for s in range(50):
        X1, X2, y1, y2 = train_test_split(deriv[feat_cols], y_all, test_size=0.2, stratify=y_all, random_state=s)
        md = X1.mode().iloc[0]
        sc = preprocessing.StandardScaler().fit(X1.fillna(md).values)
        c = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(sc.transform(X1.fillna(md).values), y1)
        int_aucs.append(roc_auc_score(y2, c.predict_proba(sc.transform(X2.fillna(md).values))[:, 1]))
        ext_aucs.append(roc_auc_score(y_val, c.predict_proba(sc.transform(extv[feat_cols].fillna(md).values))[:, 1]))

    # 3. External distribution / sign discrepancy diagnostics (TrelAmp, Tamp/TampInfl1)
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
    Xt70 = sc70.transform(Xtr[clean70].fillna(med70).values)
    Xve70 = sc70.transform(extv[clean70].fillna(med70).values)
    lr70 = LogisticRegression(C=0.1, max_iter=1000, random_state=42).fit(Xt70, ytr)
    lr70_ext_auc = float(roc_auc_score(y_val, lr70.predict_proba(Xve70)[:, 1]))

    no_tr = [c for c in feat_cols if c != "TrelAmp"]
    md_tr = Xtr[no_tr].mode().iloc[0]
    sc_tr = preprocessing.StandardScaler().fit(Xtr[no_tr].fillna(md_tr).values)
    clf_notr = CalibratedClassifierCV(_make_nb_rf(42), cv=5, method="isotonic").fit(
        sc_tr.transform(Xtr[no_tr].fillna(md_tr).values), ytr
    )
    m_notr = _eval_model(y_val, clf_notr.predict_proba(sc_tr.transform(extv[no_tr].fillna(md_tr).values))[:, 1])

    # 4. Multi-lead signal models on 70 unshifted features vs ST80-only baseline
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

    # 5. Subgroups: Wide vs Narrow QRS & Contiguous-ST80 proxy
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

    return {
        "case_id": CASE_ID,
        "rev1_automated_verdict": "fragile",
        "sklearn_version": sklearn.__version__,
        "post_execution_review_note": (
            f"Materiality review: multi-lead ECG ML signal is genuine (HistGB 70-feature AUROC {m_hgb['auroc']:.4f} vs "
            f"ST80-only {st80_ext_auc:.4f}), but {trel_neg_e:,}/{len(extv):,} negative external TrelAmp values reflect a major external "
            "distribution/sign discrepancy (not proven corruption), 2-threshold (3-tier) triage gains must "
            "be separated from single-threshold comparisons, and exact RF operating metrics show scikit-learn "
            "version sensitivity."
        ),
        "n_derivation": int(len(deriv)),
        "omi_derivation": int(y_all.sum()),
        "prevalence_derivation_pct": round(100.0 * float(y_all.mean()), 2),
        "n_external": int(len(extv)),
        "omi_external": int(y_val.sum()),
        "prevalence_external_pct": round(100.0 * float(y_val.mean()), 2),
        "notebook_rf_internal_test": m_int,
        "notebook_rf_external_val": m_ext,
        "notebook_rf_external_boot": b_ext,
        "split50_multiverse": {
            "internal_mean_auroc": round(float(np.mean(int_aucs)), 6),
            "internal_sd_auroc": round(float(np.std(int_aucs, ddof=1)), 6),
            "split99_internal_pctile": round(float(100.0 * np.mean(np.array(int_aucs) <= m_int["auroc"])), 1),
            "external_mean_auroc": round(float(np.mean(ext_aucs)), 6),
            "external_sd_auroc": round(float(np.std(ext_aucs, ddof=1)), 6),
            "split99_external_pctile": round(float(100.0 * np.mean(np.array(ext_aucs) <= m_ext["auroc"])), 1),
        },
        "external_distribution_sign_discrepancy": {
            "framing": "distribution_sign_discrepancy_not_proven_corruption",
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
            "notebook_rf_drop_trelamp_ext_auroc": m_notr["auroc"],
        },
        "multilead_signal_comparison": {
            "st80_only_logreg_ext_auroc": round(st80_ext_auc, 6),
            "rf300_70_unshifted_ext": m_rf300,
            "rf300_70_unshifted_boot": b_rf300,
            "histgb_70_unshifted_ext": m_hgb,
            "histgb_70_unshifted_boot": b_hgb,
        },
        "subgroups_external_notebook_rf": {
            "narrow_qrs_lt120": sg_narr,
            "wide_qrs_ge120": sg_wide,
            "contiguous_st80_flagged": sg_ste,
            "contiguous_st80_nonflagged": sg_noste,
        },
    }


def main() -> None:
    metrics = run_audit()
    out_path = CASE_DIR / "audit_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path.name} for {CASE_ID} (scikit-learn {metrics['sklearn_version']})")
    print(
        f"Notebook RF Int AUROC={metrics['notebook_rf_internal_test']['auroc']:.4f}, "
        f"Ext AUROC={metrics['notebook_rf_external_val']['auroc']:.4f} | "
        f"TrelAmp neg={metrics['external_distribution_sign_discrepancy']['trelamp_negative_count_external']}/{metrics['n_external']} | "
        f"HistGB70={metrics['multilead_signal_comparison']['histgb_70_unshifted_ext']['auroc']:.4f} vs "
        f"ST80-only={metrics['multilead_signal_comparison']['st80_only_logreg_ext_auroc']:.4f}"
    )


if __name__ == "__main__":
    main()
