#!/usr/bin/env python3
"""Independent offline audit reproduction script for Wave 2 case_19.

Audits Geady et al., Scientific Reports (2025) (PMC12311145, bhklab/MIRV).
Reads staged public SARC021 radiomics tables from DATA_DIR (default: `../data/case_19`)
and writes deterministic flat metrics to `audit_metrics.json` and safe aggregate
summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import io
import json
import os
import sys
import types
import warnings
from contextlib import redirect_stdout
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

CASE_ID = "case_19"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_19 data directory respecting env overrides and fallbacks."""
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


class _DummyMod(types.ModuleType):
    def __getattr__(self, _name: str) -> Any:
        def _f(*_a: Any, **_k: Any) -> Any:
            class _R:
                spines: dict[str, Any] = {}

                def configure(self, *_aa: Any, **_kk: Any) -> None:
                    pass

                def apply_and_annotate(self, *_aa: Any, **_kk: Any) -> None:
                    pass

            return _R()

        return _f


def _fit_cox(df: pd.DataFrame, dur: str, ev: str) -> CoxPHFitter:
    for pen in (0.0, 0.01, 0.1):
        try:
            return CoxPHFitter(penalizer=pen).fit(df, duration_col=dur, event_col=ev)
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    raise RuntimeError("CoxPHFitter failed across all penalizers")


def _pcorr_spearman_df_n3(
    x: pd.Series | np.ndarray, y: pd.Series | np.ndarray, z: pd.Series | np.ndarray
) -> tuple[float, float]:
    """Partial Spearman correlation controlling for 1 covariate z with exact df = n - 3."""
    xa, ya, za = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(z, dtype=float)
    n = len(xa)
    rx, ry, rz = stats.rankdata(xa), stats.rankdata(ya), stats.rankdata(za)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r = float(np.corrcoef(ex, ey)[0, 1])
    df = n - 3
    if df <= 0 or abs(r) >= 1.0:
        return r, 0.0 if abs(r) >= 1.0 else float("nan")
    t_stat = r * np.sqrt(df / (1.0 - r * r))
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df))
    return r, p_val


def _perm_null_sp(
    rad_red: pd.DataFrame, pids: np.ndarray, y: np.ndarray, n_perm: int = 200, seed: int = 42
) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    sub = rad_red.loc[rad_red.index.astype(str).isin(pids)].copy()
    sub.index = sub.index.astype(str)
    X = sub.values
    ks = sub.index.value_counts().reindex(pids).values.astype(int)
    re_, rc_ = np.empty(n_perm), np.empty(n_perm)
    for b in range(n_perm):
        perm = rng.permutation(len(X))
        me, mc, pos = [], [], 0
        for k in ks:
            pts = X[perm[pos : pos + k]]
            pos += k
            eu, co = [], []
            for i, j in combinations(range(k), 2):
                eu.append(np.linalg.norm(pts[i] - pts[j]))
                denom = np.linalg.norm(pts[i]) * np.linalg.norm(pts[j])
                co.append(1.0 - (np.dot(pts[i], pts[j]) / denom if denom > 0 else 0.0))
            me.append(max(eu))
            mc.append(max(co))
        re_[b] = stats.spearmanr(me, y)[0]
        rc_[b] = stats.spearmanr(mc, y)[0]
    return re_, rc_


def _mc_perm_p(null_arr: np.ndarray, obs: float) -> float:
    """Exact Monte Carlo permutation p-value using (exceedances + 1) / (B + 1)."""
    exceed = int(np.sum(np.abs(null_arr) >= abs(obs)))
    return float((exceed + 1) / (len(null_arr) + 1))


def _eval_tuning_cv_roc(df: pd.DataFrame, y_col: str) -> dict[str, tuple[float, float]]:
    """5-fold GridSearchCV.best_score_ (tuning-CV, not held-out validation)."""
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    pg = {"C": np.logspace(-3, 3, 7)}
    res: dict[str, tuple[float, float]] = {}
    specs = [
        ("base", ["CPCELL", "AGE", "BECOG", "Btotal"]),
        ("base_mirv", ["CPCELL", "AGE", "BECOG", "Btotal", "MaxEuclDist", "MaxTumorSim"]),
        ("base_mirv_rec", ["CPCELL", "AGE", "BECOG", "Btotal", "MaxEuclDist", "MaxTumorSim", "RECIST"]),
        ("base_k", ["CPCELL", "AGE", "BECOG", "Btotal", "K"]),
    ]
    for nm, fs in specs:
        gs = GridSearchCV(LogisticRegression(max_iter=1000), pg, cv=cv, scoring="roc_auc").fit(
            df[fs].values, df[y_col].values
        )
        res[nm] = (float(gs.best_score_), float(gs.cv_results_["std_test_score"][gs.best_index_]))
    return res


def _init_mirv_context(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    mirv_dir = d / "MIRV"

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for _m in ("seaborn", "statannotations", "statannotations.Annotator"):
        if _m not in sys.modules:
            sys.modules[_m] = _DummyMod(_m)
    scripts_dir = str(mirv_dir / "workflow/scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    plt.show = lambda *_a, **_k: None
    plt.savefig = lambda *_a, **_k: None
    if not hasattr(pd.Series, "append"):
        pd.Series.append = lambda self, other, **k: pd.concat([self, other], **k)

    from functionals import DataProcessing

    base_df = pd.read_csv(mirv_dir / "rawdata/SARC021/baseline-all.csv")
    surv_df = pd.read_csv(mirv_dir / "rawdata/SARC021/survival-all.csv")
    recist_df = pd.read_csv(mirv_dir / "rawdata/SARC021/recist-all.csv")
    ctdna_df = pd.read_csv(mirv_dir / "rawdata/SARC021/ctdna-lms.csv")
    for _d in (base_df, surv_df, recist_df, ctdna_df):
        _d["USUBJID"] = _d["USUBJID"].astype(str)

    return {
        "mirv_dir": mirv_dir,
        "DataProcessing": DataProcessing,
        "base_df": base_df,
        "surv_df": surv_df,
        "recist_df": recist_df,
        "ctdna_df": ctdna_df,
    }


def _run_dp(
    ctx: dict[str, Any],
    rad_path: Path,
    col_label: str,
    ctdna_ids: pd.Series | None = None,
    feat_mode: str = "author",
) -> tuple[pd.DataFrame, pd.DataFrame, int, float]:
    DataProcessing = ctx["DataProcessing"]
    dp = DataProcessing(
        patient_id="USUBJID", labels={"col": col_label, "pre": "baseline", "post": "cycle2"}, resp_thresh=33
    )
    with redirect_stdout(io.StringIO()):
        rv = dp.loadRadiomics(str(rad_path))
        rad0 = rv[0].copy()
        rad0["USUBJID"] = rad0["USUBJID"].astype(str)
        if ctdna_ids is not None:
            rad0 = rad0[rad0["USUBJID"].isin(ctdna_ids)]
        if feat_mode == "author":
            rad_red = dp.radiomicsFeatureReduction(rad0)
        else:
            var = rad0.var(numeric_only=True)
            cor_v = rad0.corr(method="spearman", numeric_only=True)["original_shape_VoxelVolume"]
            vt = np.percentile(var, 50)
            mask = (var >= vt) & (cor_v <= 0.1 if feat_mode == "unshifted_signed" else cor_v.abs() <= 0.1)
            sub = rad0[var.index[mask]].select_dtypes(include=[np.number])
            c2 = sub.corr()
            keep = ~(c2.mask(np.eye(len(c2), dtype=bool)).abs() > 0.7).any()
            kept = [c for c in keep.index[keep.values] if c != "original_shape_VoxelVolume"]
            rad_red = pd.DataFrame(
                StandardScaler().fit_transform(sub[kept].values), index=rad0["USUBJID"], columns=kept
            )
        resp = dp.calcResponseOutcomes(rv[1], rv[2]) if len(rv) == 3 else dp.calcResponseOutcomes(rv[1])
        resp["USUBJID"] = resp["USUBJID"].astype(str)
        out = dp.calcMIRVMetrics(rad_red, resp, sensitivity_analysis=True)
        out["USUBJID"] = out["USUBJID"].astype(str)
    import matplotlib.pyplot as plt
    plt.close("all")
    vrhos = [
        float(stats.spearmanr(rad0[c], rad0["original_shape_VoxelVolume"], nan_policy="omit")[0])
        for c in rad_red.columns
        if c in rad0.columns
    ]
    out["K"] = out["USUBJID"].map(rad_red.index.astype(str).value_counts())
    return out, rad_red, len(vrhos), float(np.max(np.abs(vrhos))) if vrhos else 0.0


def audit_survival_and_feature_filter(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit volume-filter bugs and 3-stage LMS overall survival (author, index-fix, full |rho|<=0.1 fix)."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _init_mirv_context(data_dir)
    mirv_dir, base_df, surv_df, recist_df = ctx["mirv_dir"], ctx["base_df"], ctx["surv_df"], ctx["recist_df"]
    metrics: dict[str, Any] = {}

    for mode in ("author", "unshifted_signed", "unshifted_abs"):
        out, _, nf, max_vr = _run_dp(
            ctx,
            mirv_dir / "procdata/SARC021/radiomics-all.csv",
            "diagnostics_Versions_PyRadiomics",
            feat_mode=mode,
        )
        m = (
            out.merge(surv_df[["USUBJID", "T_OS", "E_OS"]], on="USUBJID")
            .merge(base_df[["USUBJID", "CPCELL", "AGE", "BECOG", "ARM"]], on="USUBJID")
            .merge(recist_df[["USUBJID", "RECIST"]], on="USUBJID")
            .dropna(subset=["T_OS", "E_OS", "CPCELL", "AGE", "BECOG", "RECIST", "MaxTumorSim", "MaxEuclDist"])
        )
        rows = []
        for mc in ("MaxTumorSim", "MaxEuclDist"):
            for h in m["CPCELL"].unique():
                sub = m[m["CPCELL"] == h]
                med = sub[mc].median()
                lr = logrank_test(
                    sub[sub[mc] > med]["T_OS"],
                    sub[sub[mc] <= med]["T_OS"],
                    sub[sub[mc] > med]["E_OS"],
                    sub[sub[mc] <= med]["E_OS"],
                )
                cph = _fit_cox(sub[[mc, "T_OS", "E_OS"]], "T_OS", "E_OS")
                rows.append(
                    {
                        "mc": mc,
                        "h": h,
                        "n": len(sub),
                        "lr_p": float(lr.p_value),
                        "hr": float(np.exp(cph.params_[mc])),
                        "cp": float(cph.summary.loc[mc, "p"]),
                    }
                )
        rdf = pd.DataFrame(rows)
        rdf["fdr8"] = multipletests(rdf["lr_p"], method="fdr_bh")[1]
        lms = m[m["CPCELL"] == "Leiomyosarcoma"].copy()
        lms["logB"] = np.log1p(lms["Btotal"])
        c_cos = _fit_cox(lms[["MaxTumorSim", "T_OS", "E_OS", "AGE", "BECOG", "logB", "ARM", "K"]], "T_OS", "E_OS")
        c_euc = _fit_cox(lms[["MaxEuclDist", "T_OS", "E_OS", "AGE", "BECOG", "logB", "ARM", "K"]], "T_OS", "E_OS")
        rc = rdf[(rdf["h"] == "Leiomyosarcoma") & (rdf["mc"] == "MaxTumorSim")].iloc[0]
        re_row = rdf[(rdf["h"] == "Leiomyosarcoma") & (rdf["mc"] == "MaxEuclDist")].iloc[0]
        rho_k_cos = float(stats.spearmanr(m["MaxTumorSim"], m["K"])[0])

        metrics[f"surv_{mode}_n_full"] = int(len(m))
        metrics[f"surv_{mode}_n_lms"] = int(len(lms))
        metrics[f"surv_{mode}_n_feats"] = int(nf)
        metrics[f"surv_{mode}_max_vol_rho"] = round(max_vr, 4)
        metrics[f"surv_{mode}_rho_k_cos"] = round(rho_k_cos, 4)
        metrics[f"surv_{mode}_lms_maxcos_lr_p"] = round(float(rc["lr_p"]), 4)
        metrics[f"surv_{mode}_lms_maxcos_fdr8"] = round(float(rc["fdr8"]), 4)
        metrics[f"surv_{mode}_lms_maxcos_univ_hr"] = round(float(rc["hr"]), 4)
        metrics[f"surv_{mode}_lms_maxcos_univ_p"] = round(float(rc["cp"]), 4)
        metrics[f"surv_{mode}_lms_maxcos_adj_hr"] = round(float(np.exp(c_cos.params_["MaxTumorSim"])), 4)
        metrics[f"surv_{mode}_lms_maxcos_adj_p"] = round(float(c_cos.summary.loc["MaxTumorSim", "p"]), 4)
        metrics[f"surv_{mode}_lms_maxeuc_lr_p"] = round(float(re_row["lr_p"]), 4)
        metrics[f"surv_{mode}_lms_maxeuc_fdr8"] = round(float(re_row["fdr8"]), 4)
        metrics[f"surv_{mode}_lms_maxeuc_adj_hr"] = round(float(np.exp(c_euc.params_["MaxEuclDist"])), 4)
        metrics[f"surv_{mode}_lms_maxeuc_adj_p"] = round(float(c_euc.summary.loc["MaxEuclDist", "p"]), 4)

        if mode == "author":
            md = m.copy()
            md["AGE65"] = (md["AGE"] >= 65).astype(int)
            md["Bhi"] = (md["Btotal"] >= md["Btotal"].median()).astype(int)
            md["REC_ord"] = md["RECIST"].astype("category").cat.codes
            d_cp = pd.get_dummies(md["CPCELL"], drop_first=False, dtype=float)
            keep_cp = [c for c in d_cp.columns if c != "Leiomyosarcoma"]
            doh = pd.concat(
                [
                    md[["MaxTumorSim", "AGE65", "BECOG", "Bhi", "REC_ord", "T_OS", "E_OS"]].reset_index(drop=True),
                    d_cp[keep_cp].reset_index(drop=True),
                ],
                axis=1,
            )
            ixc = []
            for c in keep_cp:
                cn = f"ix_{c[:5]}"
                doh[cn] = doh[c] * doh["MaxTumorSim"]
                ixc.append(cn)
            lrt = 2.0 * (_fit_cox(doh, "T_OS", "E_OS").log_likelihood_ - _fit_cox(doh.drop(columns=ixc), "T_OS", "E_OS").log_likelihood_)
            metrics["surv_author_onehot_ix_lrt_p"] = round(float(1.0 - stats.chi2.cdf(lrt, 3)), 4)

    return metrics


def audit_lung_response_and_tuning_cv(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit lung volumetric response (TSRC & Vrange, n=85), partial |K, permutations, and 5-fold tuning-CV."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _init_mirv_context(data_dir)
    mirv_dir, base_df, recist_df = ctx["mirv_dir"], ctx["base_df"], ctx["recist_df"]
    metrics: dict[str, Any] = {"perm_b": 200}

    for mode in ("author", "unshifted_abs"):
        out, rred, nf, max_vr = _run_dp(ctx, mirv_dir / "procdata/SARC021/radiomics-lung.csv", "STUDY", feat_mode=mode)
        ct, p_ct = stats.spearmanr(out["MaxTumorSim"], out["Mixed Response"])
        ctk, p_ctk = _pcorr_spearman_df_n3(out["MaxTumorSim"], out["Mixed Response"], out["K"])
        cv, p_cv = stats.spearmanr(out["MaxTumorSim"], out["Vrange"])
        cvk, p_cvk = _pcorr_spearman_df_n3(out["MaxTumorSim"], out["Vrange"], out["K"])
        etk, p_etk = _pcorr_spearman_df_n3(out["MaxEuclDist"], out["Mixed Response"], out["K"])
        at, p_at = _pcorr_spearman_df_n3(out["AvgTumorSim"], out["Mixed Response"], out["K"])
        kt, p_kt = stats.spearmanr(out["K"], out["Mixed Response"])
        kv, p_kv = stats.spearmanr(out["K"], out["Vrange"])

        metrics[f"lung_{mode}_n"] = int(len(out))
        metrics[f"lung_{mode}_n_feats"] = int(nf)
        metrics[f"lung_{mode}_max_vol_rho"] = round(max_vr, 4)
        metrics[f"lung_{mode}_maxcos_tsrc_rho"] = round(float(ct), 4)
        metrics[f"lung_{mode}_maxcos_tsrc_p"] = round(float(p_ct), 6)
        metrics[f"lung_{mode}_maxcos_tsrc_partial_k_rho"] = round(float(ctk), 4)
        metrics[f"lung_{mode}_maxcos_tsrc_partial_k_p_dfn3"] = round(float(p_ctk), 6)
        metrics[f"lung_{mode}_maxcos_vrange_rho"] = round(float(cv), 4)
        metrics[f"lung_{mode}_maxcos_vrange_p"] = round(float(p_cv), 6)
        metrics[f"lung_{mode}_maxcos_vrange_partial_k_rho"] = round(float(cvk), 4)
        metrics[f"lung_{mode}_maxcos_vrange_partial_k_p_dfn3"] = round(float(p_cvk), 6)
        metrics[f"lung_{mode}_maxeuc_tsrc_partial_k_rho"] = round(float(etk), 4)
        metrics[f"lung_{mode}_maxeuc_tsrc_partial_k_p_dfn3"] = round(float(p_etk), 6)
        metrics[f"lung_{mode}_avgcos_tsrc_partial_k_rho"] = round(float(at), 4)
        metrics[f"lung_{mode}_avgcos_tsrc_partial_k_p_dfn3"] = round(float(p_at), 6)
        metrics[f"lung_{mode}_k_tsrc_rho"] = round(float(kt), 4)
        metrics[f"lung_{mode}_k_tsrc_p"] = round(float(p_kt), 6)
        metrics[f"lung_{mode}_k_vrange_rho"] = round(float(kv), 4)
        metrics[f"lung_{mode}_k_vrange_p"] = float(f"{float(p_kv):.4e}")

        if mode == "author":
            _, rc_t = _perm_null_sp(rred, out["USUBJID"].values, out["Mixed Response"].values, n_perm=200)
            re_v, rc_v = _perm_null_sp(rred, out["USUBJID"].values, out["Vrange"].values, n_perm=200)
            ev_obs, _ = stats.spearmanr(out["MaxEuclDist"], out["Vrange"])
            metrics["lung_author_perm_vrange_cos_p_plus1"] = round(_mc_perm_p(rc_v, float(cv)), 4)
            metrics["lung_author_perm_vrange_euc_p_plus1"] = round(_mc_perm_p(re_v, float(ev_obs)), 4)
            metrics["lung_author_perm_tsrc_cos_p_plus1"] = round(_mc_perm_p(rc_t, float(ct)), 4)

            dr = (
                out.merge(base_df[["USUBJID", "CPCELL", "AGE", "BECOG"]], on="USUBJID", how="left")
                .merge(recist_df[["USUBJID", "RECIST"]], on="USUBJID", how="left")
                .dropna()
            )
            dr["CPCELL"] = dr["CPCELL"].astype("category").cat.codes
            dr["AGE"] = (dr["AGE"] >= 65).astype(int)
            dr["BECOG"] = dr["BECOG"].astype("category").cat.codes
            dr["RECIST"] = pd.Categorical(dr["RECIST"], categories=["NE", "CR", "PR", "SD", "PD"], ordered=True).codes
            roc = _eval_tuning_cv_roc(dr, "Mixed Response")
            for k, (sc, sd) in roc.items():
                metrics[f"lung_author_tuning_cv_auc_{k}"] = round(sc, 4)
                metrics[f"lung_author_tuning_cv_auc_sd_{k}"] = round(sd, 4)

    return metrics


def audit_ctdna_liquid_biopsy(
    data_dir: Path | None = None,
    _ctx: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit pre-cycle-3 ctDNA liquid biopsy cohort (n=53, 13 positive), partial |K, permutations, and tuning-CV."""
    warnings.filterwarnings("ignore")
    ctx = _ctx if _ctx is not None else _init_mirv_context(data_dir)
    mirv_dir, base_df, recist_df, ctdna_df = ctx["mirv_dir"], ctx["base_df"], ctx["recist_df"], ctx["ctdna_df"]
    metrics: dict[str, Any] = {}

    for mode in ("author", "unshifted_abs"):
        out, rred, nf, max_vr = _run_dp(
            ctx,
            mirv_dir / "procdata/SARC021/radiomics-liqb.csv",
            "STUDY",
            ctdna_ids=ctdna_df["USUBJID"],
            feat_mode=mode,
        )
        m = out.merge(ctdna_df[["USUBJID", "Pretreatment_bin", "Pre-cycle3_bin"]], on="USUBJID")
        sub = m.dropna(subset=["Pre-cycle3_bin"])
        c3, p_c3 = stats.spearmanr(sub["MaxTumorSim"], sub["Pre-cycle3_bin"])
        c3k, p_c3k = _pcorr_spearman_df_n3(sub["MaxTumorSim"], sub["Pre-cycle3_bin"], sub["K"])
        e3, p_e3 = stats.spearmanr(sub["MaxEuclDist"], sub["Pre-cycle3_bin"])
        e3k, p_e3k = _pcorr_spearman_df_n3(sub["MaxEuclDist"], sub["Pre-cycle3_bin"], sub["K"])
        k3, p_k3 = stats.spearmanr(sub["K"], sub["Pre-cycle3_bin"])

        metrics[f"liqb_{mode}_n"] = int(len(sub))
        metrics[f"liqb_{mode}_pos_n"] = int(sub["Pre-cycle3_bin"].sum())
        metrics[f"liqb_{mode}_n_feats"] = int(nf)
        metrics[f"liqb_{mode}_max_vol_rho"] = round(max_vr, 4)
        metrics[f"liqb_{mode}_k_ctdna_rho"] = round(float(k3), 4)
        metrics[f"liqb_{mode}_k_ctdna_p"] = round(float(p_k3), 4)
        metrics[f"liqb_{mode}_maxcos_ctdna_rho"] = round(float(c3), 4)
        metrics[f"liqb_{mode}_maxcos_ctdna_p"] = round(float(p_c3), 4)
        metrics[f"liqb_{mode}_maxcos_ctdna_partial_k_rho"] = round(float(c3k), 4)
        metrics[f"liqb_{mode}_maxcos_ctdna_partial_k_p_dfn3"] = round(float(p_c3k), 4)
        metrics[f"liqb_{mode}_maxeuc_ctdna_rho"] = round(float(e3), 4)
        metrics[f"liqb_{mode}_maxeuc_ctdna_p"] = round(float(p_e3), 4)
        metrics[f"liqb_{mode}_maxeuc_ctdna_partial_k_rho"] = round(float(e3k), 4)
        metrics[f"liqb_{mode}_maxeuc_ctdna_partial_k_p_dfn3"] = round(float(p_e3k), 4)

        if mode == "author":
            re_, rc_ = _perm_null_sp(rred, sub["USUBJID"].values, sub["Pre-cycle3_bin"].values, n_perm=200)
            metrics["liqb_author_perm_ctdna_cos_p_plus1"] = round(_mc_perm_p(rc_, float(c3)), 4)
            metrics["liqb_author_perm_ctdna_euc_p_plus1"] = round(_mc_perm_p(re_, float(e3)), 4)

            dr = (
                sub.merge(base_df[["USUBJID", "CPCELL", "AGE", "BECOG"]], on="USUBJID", how="left")
                .merge(recist_df[["USUBJID", "RECIST"]], on="USUBJID", how="left")
                .dropna(subset=["CPCELL", "AGE", "BECOG", "RECIST"])
            )
            dr["CPCELL"] = dr["CPCELL"].astype("category").cat.codes
            dr["AGE"] = (dr["AGE"] >= 65).astype(int)
            dr["BECOG"] = dr["BECOG"].astype("category").cat.codes
            dr["RECIST"] = pd.Categorical(dr["RECIST"], categories=["NE", "CR", "PR", "SD", "PD"], ordered=True).codes
            roc = _eval_tuning_cv_roc(dr, "Pre-cycle3_bin")
            for k, (sc, sd) in roc.items():
                metrics[f"liqb_author_tuning_cv_auc_{k}"] = round(sc, 4)
                metrics[f"liqb_author_tuning_cv_auc_sd_{k}"] = round(sd, 4)

    return metrics


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    ctx = _init_mirv_context(data_dir)
    c1 = audit_survival_and_feature_filter(_ctx=ctx)
    c2 = audit_lung_response_and_tuning_cv(_ctx=ctx)
    c3 = audit_ctdna_liquid_biopsy(_ctx=ctx)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c3):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "sarc021_survival_full": {
                "eligible_n": c1["surv_author_n_full"],
                "evaluated_n": c1["surv_author_n_full"],
                "note": "397 SARC021 multi-metastatic soft-tissue sarcoma patients with complete survival, clinical, RECIST, and MIRV data.",
            },
            "sarc021_lms_survival": {
                "eligible_n": c1["surv_author_n_lms"],
                "evaluated_n": c1["surv_author_n_lms"],
                "note": "165 leiomyosarcoma (LMS) patients evaluated across 3 feature-selection regimes (author, unshifted_signed, unshifted_abs).",
            },
            "sarc021_lung_response": {
                "eligible_n": c2["lung_author_n"],
                "evaluated_n": c2["lung_author_n"],
                "note": "85 SARC021 patients with lung metastases evaluated for TSRC and Vrange (marginal df=83; partial |K df=82).",
            },
            "sarc021_ctdna_liqb": {
                "eligible_n": c3["liqb_author_n"],
                "evaluated_n": c3["liqb_author_n"],
                "events": c3["liqb_author_pos_n"],
                "non_events": c3["liqb_author_n"] - c3["liqb_author_pos_n"],
                "note": "53 SARC021 LMS liquid-biopsy patients with Pre-cycle 3 ctDNA status (13 positive, 40 negative; marginal df=51, partial |K df=50).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 200,
            "cv_folds": 5,
            "alpha": 0.05,
            "estimator": "Log-rank + BH-FDR8, multivariable Cox PH, exact partial Spearman |K (df=n-3), lesion-count-preserving permutation (B=200, (ex+1)/(B+1)), and 5-fold GridSearchCV LogisticRegression (tuning-CV)",
            "notes": "Three feature-selection regimes compared: author (shifted + signed<=0.1), unshifted_signed (index-fix + signed<=0.1), and unshifted_abs (index-fix + |rho|<=0.1).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_SURV_MAX_VOL_RHO_FIX",
                "label": "Survival feature filter max |rho_vol|: Author code vs full |rho|<=0.1 fix",
                "assumption_changed": "Align numeric column indices and enforce symmetric |rho| <= 0.10 against VoxelVolume",
                "baseline_value": c1["surv_author_max_vol_rho"],
                "perturbed_value": c1["surv_unshifted_abs_max_vol_rho"],
                "delta": round(c1["surv_unshifted_abs_max_vol_rho"] - c1["surv_author_max_vol_rho"], 6),
                "baseline_metric_key": "surv_author_max_vol_rho",
                "perturbed_metric_key": "surv_unshifted_abs_max_vol_rho",
                "p_value": None,
                "n_evaluated": c1["surv_author_n_full"],
                "direction_preserved": False,
                "note": "Fixing both bugs drops max |rho_vol| from 0.6609 (13 features) to 0.0920 (5 features), restoring compliance with the stated <=0.10 cap.",
            },
            {
                "check_id": "S2_LMS_MAXCOS_ADJ_HR_FIX",
                "label": "LMS MaxCos adjusted Cox HR: Author code vs full |rho|<=0.1 fix",
                "assumption_changed": "Re-evaluate multivariable LMS Cox PH (AGE+BECOG+logB+ARM+K) using volume-decorrelated features",
                "baseline_value": c1["surv_author_lms_maxcos_adj_hr"],
                "perturbed_value": c1["surv_unshifted_abs_lms_maxcos_adj_hr"],
                "delta": round(c1["surv_unshifted_abs_lms_maxcos_adj_hr"] - c1["surv_author_lms_maxcos_adj_hr"], 6),
                "baseline_metric_key": "surv_author_lms_maxcos_adj_hr",
                "perturbed_metric_key": "surv_unshifted_abs_lms_maxcos_adj_hr",
                "p_value": c1["surv_unshifted_abs_lms_maxcos_adj_p"],
                "p_value_metric_key": "surv_unshifted_abs_lms_maxcos_adj_p",
                "n_evaluated": c1["surv_author_n_lms"],
                "direction_preserved": False,
                "note": "Adjusted LMS MaxCos HR drops from 1.7232 (p=0.0363) to 0.8799 (p=0.4647), and log-rank p weakens from 0.0072 to 0.1682.",
            },
            {
                "check_id": "S3_LUNG_MAXCOS_TSRC_PARTIAL_K_FIX",
                "label": "Lung MaxCos vs TSRC partial |K rho (df=82): Author vs full |rho|<=0.1 fix",
                "assumption_changed": "Apply full volume-decorrelation bug fix while controlling for lesion count K",
                "baseline_value": c2["lung_author_maxcos_tsrc_partial_k_rho"],
                "perturbed_value": c2["lung_unshifted_abs_maxcos_tsrc_partial_k_rho"],
                "delta": round(c2["lung_unshifted_abs_maxcos_tsrc_partial_k_rho"] - c2["lung_author_maxcos_tsrc_partial_k_rho"], 6),
                "baseline_metric_key": "lung_author_maxcos_tsrc_partial_k_rho",
                "perturbed_metric_key": "lung_unshifted_abs_maxcos_tsrc_partial_k_rho",
                "p_value": c2["lung_unshifted_abs_maxcos_tsrc_partial_k_p_dfn3"],
                "p_value_metric_key": "lung_unshifted_abs_maxcos_tsrc_partial_k_p_dfn3",
                "n_evaluated": c2["lung_author_n"],
                "direction_preserved": True,
                "note": "Partial |K correlation strengthens from -0.2069 (p=0.05896) to -0.3618 (p=0.000720) after bug fixes.",
            },
            {
                "check_id": "S4_LUNG_MAXCOS_VRANGE_PARTIAL_K_FIX",
                "label": "Lung MaxCos vs Vrange partial |K rho (df=82): Author vs full |rho|<=0.1 fix",
                "assumption_changed": "Apply full volume-decorrelation bug fix while controlling for lesion count K",
                "baseline_value": c2["lung_author_maxcos_vrange_partial_k_rho"],
                "perturbed_value": c2["lung_unshifted_abs_maxcos_vrange_partial_k_rho"],
                "delta": round(c2["lung_unshifted_abs_maxcos_vrange_partial_k_rho"] - c2["lung_author_maxcos_vrange_partial_k_rho"], 6),
                "baseline_metric_key": "lung_author_maxcos_vrange_partial_k_rho",
                "perturbed_metric_key": "lung_unshifted_abs_maxcos_vrange_partial_k_rho",
                "p_value": c2["lung_unshifted_abs_maxcos_vrange_partial_k_p_dfn3"],
                "p_value_metric_key": "lung_unshifted_abs_maxcos_vrange_partial_k_p_dfn3",
                "n_evaluated": c2["lung_author_n"],
                "direction_preserved": True,
                "note": "Partial |K Vrange correlation remains nominally significant after bug fixes (+0.3109, p=0.003994).",
            },
            {
                "check_id": "S5_LIQB_MAXCOS_CTDNA_PARTIAL_K_FIX",
                "label": "ctDNA MaxCos partial |K rho (df=50): Author vs full |rho|<=0.1 fix",
                "assumption_changed": "Apply full volume-decorrelation bug fix while controlling for lesion count K",
                "baseline_value": c3["liqb_author_maxcos_ctdna_partial_k_rho"],
                "perturbed_value": c3["liqb_unshifted_abs_maxcos_ctdna_partial_k_rho"],
                "delta": round(c3["liqb_unshifted_abs_maxcos_ctdna_partial_k_rho"] - c3["liqb_author_maxcos_ctdna_partial_k_rho"], 6),
                "baseline_metric_key": "liqb_author_maxcos_ctdna_partial_k_rho",
                "perturbed_metric_key": "liqb_unshifted_abs_maxcos_ctdna_partial_k_rho",
                "p_value": c3["liqb_unshifted_abs_maxcos_ctdna_partial_k_p_dfn3"],
                "p_value_metric_key": "liqb_unshifted_abs_maxcos_ctdna_partial_k_p_dfn3",
                "n_evaluated": c3["liqb_author_n"],
                "direction_preserved": False,
                "note": "Partial |K ctDNA MaxCos is non-significant in both pipelines (+0.2020 p=0.1510 -> -0.0734 p=0.6049).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the deterministic offline audit for case_19 and write audit_metrics.json and intermediate_results.json."""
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
