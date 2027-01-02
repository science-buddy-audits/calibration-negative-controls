#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 Wave 2 case_13.

Audits Willis et al., Brain Communications (2024) (`PMC11487913`; Stage 2 Registered Report).
Reads public OSF datasets from DATA_DIR (default: ../data/case_13) and writes flat
deterministic metrics to `audit_metrics.json` and aggregate summaries to
`intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

CASE_ID = "case_13"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_13 data directory from explicit argument, env vars, or local fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            p = Path(env_val)
            if (p / "osf_36eug").is_dir():
                return p
            if (p / CASE_ID / "osf_36eug").is_dir():
                return p / CASE_ID
            return p
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _max_cluster_mass(t_vec: np.ndarray, t_thresh: float) -> float:
    best = 0.0
    cur = 0.0
    for val in np.abs(t_vec):
        if val >= t_thresh:
            cur += float(val)
            if cur > best:
                best = cur
        else:
            cur = 0.0
    return best


def _fit_paper_lmm(df: pd.DataFrame, metric: str, tp_col: str = "tp") -> tuple[float, float, float, pd.Series]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = smf.mixedlm(f"{metric} ~ {tp_col} + nodeID", df, groups=df["subjectID"]).fit(reml=True)
    return float(fit.params[tp_col]), float(fit.bse[tp_col]), float(fit.pvalues[tp_col]), fit.resid


def _lag1_residual_autocorr(df: pd.DataFrame, resid: pd.Series) -> float:
    tmp = df[["subjectID", "Timepoint", "nodeID"]].copy()
    tmp["r"] = resid.values
    acs: list[float] = []
    for _, grp in tmp.sort_values("nodeID").groupby(["subjectID", "Timepoint"]):
        v = grp["r"].to_numpy(dtype=float)
        if len(v) > 2 and np.std(v[:-1]) > 0 and np.std(v[1:]) > 0:
            acs.append(float(np.corrcoef(v[:-1], v[1:])[0, 1]))
    return float(np.median(acs))


def _ols_summary(df: pd.DataFrame, x_col: str, y_col: str) -> dict[str, Any]:
    sub = df[[x_col, y_col]].dropna()
    x = sub[x_col].to_numpy(dtype=float)
    y = sub[y_col].to_numpy(dtype=float)
    lr = stats.linregress(x, y)
    m = sm.OLS(y, sm.add_constant(x)).fit()
    p_two = float(lr.pvalue)
    p_one_pos = float(p_two / 2.0) if lr.slope > 0 else float(1.0 - p_two / 2.0)
    return {
        "n": int(len(sub)),
        "slope": round(float(lr.slope), 6),
        "r": round(float(lr.rvalue), 6),
        "r2": round(float(lr.rvalue ** 2), 6),
        "adj_r2": round(float(m.rsquared_adj), 6),
        "f_stat": round(float(m.fvalue), 5),
        "p_two_sided": round(p_two, 8),
        "p_one_sided_positive": round(p_one_pos, 8),
    }


def _load_neuro_tables(data_dir: Path | None = None) -> dict[str, Any]:
    base = resolve_data_dir(data_dir) / "osf_36eug"
    beh = pd.read_csv(base / "all_behaviour_Feb24.csv")
    chg = pd.read_csv(base / "change_all.csv")
    chgd = pd.read_csv(base / "change_all_distal.csv")
    dist = pd.read_csv(base / "hMT_distal_data_alltime.csv")
    comb = pd.read_csv(base / "combined_df.csv")

    d_tr = dist[dist["Timepoint"].isin(["Pre-Training", "Post-Training"])].copy()
    s_tr = sorted(
        set(d_tr[d_tr["Timepoint"] == "Pre-Training"]["subjectID"])
        & set(d_tr[d_tr["Timepoint"] == "Post-Training"]["subjectID"])
    )
    d_tr = d_tr[d_tr["subjectID"].isin(s_tr)].copy()
    d_tr["tp"] = (d_tr["Timepoint"] == "Post-Training").astype(int)

    comb_tr = comb[comb["Timepoint"].isin(["Pre-Training", "Post-Training"]) & comb["subjectID"].isin(s_tr)].copy()
    blind_tr = comb_tr[comb_tr["hemisphere"] == "blind"].copy()
    sight_tr = comb_tr[comb_tr["hemisphere"] == "sight"].copy()

    piv_b_pre = blind_tr[blind_tr["Timepoint"] == "Pre-Training"].pivot(index="subjectID", columns="nodeID", values="fa")
    piv_b_post = blind_tr[blind_tr["Timepoint"] == "Post-Training"].pivot(index="subjectID", columns="nodeID", values="fa")
    common_n = sorted(set(piv_b_pre.columns) & set(piv_b_post.columns))
    fa_mat_blind = (piv_b_post.loc[s_tr, common_n] - piv_b_pre.loc[s_tr, common_n]).to_numpy(dtype=float)

    piv_s_pre = sight_tr[sight_tr["Timepoint"] == "Pre-Training"].pivot(index="subjectID", columns="nodeID", values="fa")
    piv_s_post = sight_tr[sight_tr["Timepoint"] == "Post-Training"].pivot(index="subjectID", columns="nodeID", values="fa")
    fa_mat_sight = (piv_s_post.loc[s_tr, common_n] - piv_s_pre.loc[s_tr, common_n]).to_numpy(dtype=float)

    return {
        "beh": beh,
        "chg": chg,
        "chgd": chgd,
        "dist": dist,
        "d_tr": d_tr,
        "s_tr": s_tr,
        "blind_tr": blind_tr,
        "sight_tr": sight_tr,
        "fa_mat_blind": fa_mat_blind,
        "fa_mat_sight": fa_mat_sight,
    }


def audit_behavioral_and_registered_ols(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit behavioral vision gains (N=18 NDR, N=16 HVF) and preregistered H1-H3 OLS regressions."""
    t = _tables if _tables is not None else _load_neuro_tables(data_dir)
    beh, chg, chgd = t["beh"], t["chg"].copy(), t["chgd"].copy()

    beh_mri = beh[~beh["Subj"].astype(str).str.contains("R016|R021")].copy()
    t_ndr, p_ndr = stats.ttest_rel(
        beh_mri["pre_motion_improve_ndr"], beh_mri["post_motion_improve_ndr"], nan_policy="omit"
    )
    t_perc, p_perc = stats.ttest_rel(
        beh_mri["pre_motion_improve_perc"], beh_mri["post_motion_improve_perc"], nan_policy="omit"
    )
    ndr_mean_diff = float((beh_mri["post_motion_improve_ndr"] - beh_mri["pre_motion_improve_ndr"]).mean())

    hvf_sub = chg.dropna(subset=["area_improve_hvf"]).copy()
    _, p_hvf = stats.ttest_1samp(hvf_sub["area_improve_hvf"], 0.0)
    hvf_net = hvf_sub["area_improve_hvf"] - hvf_sub["area_worse_hvf"]
    t_hvf_net, p_hvf_net = stats.ttest_1samp(hvf_net, 0.0)
    hvf_ndr = _ols_summary(hvf_sub, "change_motion_improve_ndr", "area_improve_hvf")
    hvf_ndr_no_r011 = _ols_summary(
        hvf_sub[hvf_sub["Subj"] != "R011"], "change_motion_improve_ndr", "area_improve_hvf"
    )

    chg["change_motion_improve_ndr_pos"] = -chg["change_motion_improve_ndr"]
    chgd["change_motion_improve_ndr_pos"] = -chgd["change_motion_improve_ndr"]
    h1 = _ols_summary(chg, "change_fa_hMT", "change_motion_improve_ndr_pos")
    h2 = _ols_summary(chg, "change_fa_v1", "area_improve_hvf")
    h3 = _ols_summary(chg, "baseline_fa_hMT", "change_motion_improve_ndr_pos")
    distal_ndr = _ols_summary(chgd, "change_fa_hMT", "change_motion_improve_ndr_pos")

    return {
        "n_beh_mri": int(len(beh_mri)),
        "n_hvf": int(len(hvf_sub)),
        "c1_ndr_mean_diff": round(ndr_mean_diff, 4),
        "c1_ndr_paired_t": round(float(t_ndr), 4),
        "c1_ndr_paired_p": float(p_ndr),
        "c1_perc_paired_t": round(float(t_perc), 4),
        "c1_perc_paired_p": float(p_perc),
        "c2_hvf_mean_improve": round(float(hvf_sub["area_improve_hvf"].mean()), 4),
        "c2_hvf_p": round(float(p_hvf), 6),
        "c2_hvf_net_mean": round(float(hvf_net.mean()), 4),
        "c2_hvf_net_t": round(float(t_hvf_net), 4),
        "c2_hvf_net_p": round(float(p_hvf_net), 6),
        "c2_hvf_ndr_n": hvf_ndr["n"],
        "c2_hvf_ndr_r": hvf_ndr["r"],
        "c2_hvf_ndr_adj_r2": hvf_ndr["adj_r2"],
        "c2_hvf_ndr_f": hvf_ndr["f_stat"],
        "c2_hvf_ndr_p": hvf_ndr["p_two_sided"],
        "c2_hvf_ndr_no_r011_n": hvf_ndr_no_r011["n"],
        "c2_hvf_ndr_no_r011_r": hvf_ndr_no_r011["r"],
        "c2_hvf_ndr_no_r011_adj_r2": hvf_ndr_no_r011["adj_r2"],
        "c2_hvf_ndr_no_r011_p": hvf_ndr_no_r011["p_two_sided"],
        "h1_n": h1["n"],
        "h1_r": h1["r"],
        "h1_r2": h1["r2"],
        "h1_adj_r2": h1["adj_r2"],
        "h1_f": h1["f_stat"],
        "h1_p": h1["p_two_sided"],
        "h2_n": h2["n"],
        "h2_r": h2["r"],
        "h2_r2": h2["r2"],
        "h2_adj_r2": h2["adj_r2"],
        "h2_f": h2["f_stat"],
        "h2_p": h2["p_two_sided"],
        "h3_n": h3["n"],
        "h3_r": h3["r"],
        "h3_r2": h3["r2"],
        "h3_adj_r2": h3["adj_r2"],
        "h3_f": h3["f_stat"],
        "h3_p_two_sided": h3["p_two_sided"],
        "h3_p_one_sided_pos": h3["p_one_sided_positive"],
        "distal_fa_ndr_n": distal_ndr["n"],
        "distal_fa_ndr_r": distal_ndr["r"],
        "distal_fa_ndr_r2": distal_ndr["r2"],
        "distal_fa_ndr_adj_r2": distal_ndr["adj_r2"],
        "distal_fa_ndr_p": distal_ndr["p_two_sided"],
    }


def audit_distal_trained_5metrics(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit exploratory distal dLGN-hMT+ tractometry (V2->V3, N=16) across all 5 diffusion metrics."""
    t = _tables if _tables is not None else _load_neuro_tables(data_dir)
    d_tr, s_tr, blind_tr = t["d_tr"], t["s_tr"], t["blind_tr"]

    out: dict[str, Any] = {"n_distal_trained": len(s_tr)}
    for met in ("fa", "ndi", "odi", "md", "isovf"):
        b_lmm, se_lmm, p_lmm, res_lmm = _fit_paper_lmm(d_tr, met)
        resid_ac1 = _lag1_residual_autocorr(d_tr, res_lmm)

        piv_b_pre = blind_tr[blind_tr["Timepoint"] == "Pre-Training"].pivot(index="subjectID", columns="nodeID", values=met)
        piv_b_post = blind_tr[blind_tr["Timepoint"] == "Post-Training"].pivot(index="subjectID", columns="nodeID", values=met)
        common_n = sorted(set(piv_b_pre.columns) & set(piv_b_post.columns))
        diff_b = (piv_b_post.loc[s_tr, common_n] - piv_b_pre.loc[s_tr, common_n]).to_numpy(dtype=float)

        subj_means = np.nanmean(diff_b, axis=1)
        t_p, p_p = stats.ttest_1samp(subj_means, 0.0)
        _, p_w = stats.wilcoxon(subj_means)
        se_p = float(np.std(subj_means, ddof=1) / np.sqrt(len(subj_means)))
        diff_ac1s = [float(stats.pearsonr(row[:-1], row[1:])[0]) for row in diff_b if np.all(np.isfinite(row))]

        out[f"distal_{met}_mean_change"] = round(float(np.mean(subj_means)), 6)
        out[f"distal_{met}_lmm_beta"] = round(b_lmm, 6)
        out[f"distal_{met}_lmm_se"] = round(se_lmm, 6)
        out[f"distal_{met}_lmm_p"] = float(p_lmm)
        out[f"distal_{met}_lmm_resid_lag1_ac"] = round(resid_ac1, 4)
        out[f"distal_{met}_paired_se"] = round(se_p, 6)
        out[f"distal_{met}_se_inflation_ratio"] = round(se_p / se_lmm, 3)
        out[f"distal_{met}_paired_t"] = round(float(t_p), 5)
        out[f"distal_{met}_paired_p"] = round(float(p_p), 6)
        out[f"distal_{met}_wilcoxon_p"] = round(float(p_w), 6)
        out[f"distal_{met}_diff_median_lag1_ac"] = round(float(np.median(diff_ac1s)), 4)
    return out


def audit_did_and_exact_permutation(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit full-cohort blind-vs-sighted DiD and exact 2^16=65,536 sign-flip permutation on 26 FA nodes."""
    t = _tables if _tables is not None else _load_neuro_tables(data_dir)
    fa_mat_blind, fa_mat_sight = t["fa_mat_blind"], t["fa_mat_sight"]
    n_p = fa_mat_blind.shape[0]

    fa_blind_means = np.nanmean(fa_mat_blind, axis=1)
    fa_sight_means = np.nanmean(fa_mat_sight, axis=1)
    did_vec = fa_blind_means - fa_sight_means
    t_did, p_did = stats.ttest_1samp(did_vec, 0.0)

    t_crit = float(stats.t.ppf(0.975, df=n_p - 1))
    obs_mean = np.mean(fa_mat_blind, axis=0)
    obs_se = np.std(fa_mat_blind, axis=0, ddof=1) / np.sqrt(n_p)
    obs_t = obs_mean / obs_se
    obs_max_abs_t = float(np.max(np.abs(obs_t)))
    obs_cluster_mass = _max_cluster_mass(obs_t, t_crit)

    total_perms = 1 << n_p
    ge_max_t = 0
    ge_cluster = 0
    sum_sq = np.sum(fa_mat_blind ** 2, axis=0)[None, :]
    chunk = 4096
    for start in range(0, total_perms, chunk):
        idx = np.arange(start, min(start + chunk, total_perms), dtype=np.uint32)
        bits = ((idx[:, None] >> np.arange(n_p, dtype=np.uint32)) & 1).astype(np.float64)
        signs = 2.0 * bits - 1.0
        means = (signs @ fa_mat_blind) / n_p
        var = (sum_sq - n_p * (means ** 2)) / (n_p - 1)
        abs_t = np.abs(means / np.sqrt(np.maximum(var, 1e-18) / n_p))
        ge_max_t += int(np.sum(np.max(abs_t, axis=1) >= obs_max_abs_t - 1e-12))
        for row_t in abs_t:
            if _max_cluster_mass(row_t, t_crit) >= obs_cluster_mass - 1e-12:
                ge_cluster += 1

    return {
        "did_fa_n": n_p,
        "did_fa_mean": round(float(np.mean(did_vec)), 6),
        "did_fa_t": round(float(t_did), 5),
        "did_fa_p": round(float(p_did), 6),
        "perm_fa_total_patterns": total_perms,
        "perm_fa_obs_max_abs_t": round(obs_max_abs_t, 5),
        "perm_fa_fwer_p": round(ge_max_t / total_perms, 6),
        "perm_fa_t_cluster_thresh": round(t_crit, 5),
        "perm_fa_obs_cluster_mass": round(obs_cluster_mass, 5),
        "perm_fa_cluster_mass_p": round(ge_cluster / total_perms, 6),
    }


def audit_displacement_and_untrained_control(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit coordinate-unit centroid displacement sensitivity and untrained V1->V2 control period (N=8)."""
    t = _tables if _tables is not None else _load_neuro_tables(data_dir)
    d_tr, s_tr, blind_tr, sight_tr = t["d_tr"], t["s_tr"], t["blind_tr"], t["sight_tr"]
    fa_mat_blind, fa_mat_sight, dist = t["fa_mat_blind"], t["fa_mat_sight"], t["dist"]
    n_p = len(s_tr)

    coord_cols = ["x_coords", "y_coords", "z_coords"]
    bl_pre = blind_tr[blind_tr["Timepoint"] == "Pre-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    bl_post = blind_tr[blind_tr["Timepoint"] == "Post-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    si_pre = sight_tr[sight_tr["Timepoint"] == "Pre-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    si_post = sight_tr[sight_tr["Timepoint"] == "Post-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    bl_disp = np.linalg.norm((bl_post - bl_pre).to_numpy(dtype=float), axis=1)
    si_disp = np.linalg.norm((si_post - si_pre).to_numpy(dtype=float), axis=1)
    r_hemi_disp, p_hemi_disp = stats.pearsonr(bl_disp, si_disp)

    fa_blind_means = np.nanmean(fa_mat_blind, axis=1)
    fa_sight_means = np.nanmean(fa_mat_sight, axis=1)
    did_vec = fa_blind_means - fa_sight_means
    r_disp_fa, p_disp_fa = stats.pearsonr(bl_disp, fa_blind_means)

    loo_fa_ps, loo_did_ps = [], []
    for i in range(n_p):
        mask = np.ones(n_p, dtype=bool)
        mask[i] = False
        loo_fa_ps.append(round(float(stats.ttest_1samp(fa_blind_means[mask], 0.0)[1]), 6))
        loo_did_ps.append(round(float(stats.ttest_1samp(did_vec[mask], 0.0)[1]), 6))

    keep10 = bl_disp < 10.0
    kept_ids10 = [s_tr[i] for i in range(n_p) if keep10[i]]
    _, pk10 = stats.ttest_1samp(fa_blind_means[keep10], 0.0)
    _, pdk10 = stats.ttest_1samp(did_vec[keep10], 0.0)
    _, _, p_lmm10, _ = _fit_paper_lmm(d_tr[d_tr["subjectID"].isin(kept_ids10)], "fa")

    # Untrained control period V1 -> V2 (N=8 and N=7 excluding R012)
    d_un = dist[dist["Timepoint"].isin(["Pre-Baseline", "Pre-Training"])].copy()
    s_un = sorted(
        set(d_un[d_un["Timepoint"] == "Pre-Baseline"]["subjectID"])
        & set(d_un[d_un["Timepoint"] == "Pre-Training"]["subjectID"])
    )
    d_un = d_un[d_un["subjectID"].isin(s_un)].copy()
    d_un["tp"] = (d_un["Timepoint"] == "Pre-Training").astype(int)
    un_pre = d_un[d_un["Timepoint"] == "Pre-Baseline"].groupby("subjectID")[coord_cols].mean().loc[s_un]
    un_post = d_un[d_un["Timepoint"] == "Pre-Training"].groupby("subjectID")[coord_cols].mean().loc[s_un]
    un_disp = pd.Series(np.linalg.norm((un_post - un_pre).to_numpy(dtype=float), axis=1), index=s_un)
    s_un7 = [s for s in s_un if s != "R012"]

    out: dict[str, Any] = {
        "disp_r_vs_fa": round(float(r_disp_fa), 5),
        "disp_r2_vs_fa": round(float(r_disp_fa ** 2), 6),
        "disp_p_vs_fa": float(p_disp_fa),
        "disp_r_blind_vs_sight": round(float(r_hemi_disp), 4),
        "disp_p_blind_vs_sight": round(float(p_hemi_disp), 6),
        "disp_top3_values": [round(float(v), 3) for v in sorted(bl_disp, reverse=True)[:3]],
        "disp_loo_displacements": [round(float(v), 3) for v in bl_disp],
        "disp_loo_fa_changes": [round(float(v), 6) for v in fa_blind_means],
        "disp_loo_min_did_p": min(loo_did_ps),
        "disp_loo_max_did_p": max(loo_did_ps),
        "disp_loo_min_fa_p": min(loo_fa_ps),
        "disp_loo_max_fa_p": max(loo_fa_ps),
        "disp_lt10_n_kept": int(np.sum(keep10)),
        "disp_lt10_mean_fa_change": round(float(np.mean(fa_blind_means[keep10])), 6),
        "disp_lt10_fa_lmm_p": round(float(p_lmm10), 6),
        "disp_lt10_fa_paired_p": round(float(pk10), 6),
        "disp_lt10_did_paired_p": round(float(pdk10), 6),
        "n_distal_untrained": len(s_un),
        "untrained_r012_disp": round(float(un_disp.loc["R012"]), 3),
    }

    for met in ("md", "isovf", "fa", "ndi", "odi"):
        _, se_lmm, p_lmm, _ = _fit_paper_lmm(d_un, met)
        piv = d_un.pivot_table(index=["subjectID", "nodeID"], columns="Timepoint", values=met)
        dd = (piv["Pre-Training"] - piv["Pre-Baseline"]).unstack("nodeID").loc[s_un].mean(axis=1)
        _, p8 = stats.ttest_1samp(dd, 0.0)
        se8 = float(dd.std(ddof=1) / np.sqrt(len(dd)))
        r_u, _ = stats.pearsonr(un_disp.loc[s_un], dd)
        _, p7 = stats.ttest_1samp(dd.loc[s_un7], 0.0)
        out[f"untrained_{met}_mean_n8"] = round(float(dd.mean()), 6)
        out[f"untrained_{met}_lmm_p_n8"] = round(float(p_lmm), 6)
        out[f"untrained_{met}_se_ratio"] = round(se8 / se_lmm, 3)
        out[f"untrained_{met}_paired_p_n8"] = round(float(p8), 6)
        out[f"untrained_{met}_r_disp"] = round(float(r_u), 4)
        out[f"untrained_{met}_mean_no_r012"] = round(float(dd.loc[s_un7].mean()), 6)
        out[f"untrained_{met}_paired_p_no_r012"] = round(float(p7), 6)
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_neuro_tables(data_dir)
    c_beh = audit_behavioral_and_registered_ols(_tables=tables)
    c_dist = audit_distal_trained_5metrics(_tables=tables)
    c_perm = audit_did_and_exact_permutation(_tables=tables)
    c_disp = audit_displacement_and_untrained_control(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c_beh, c_dist, c_perm, c_disp):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "behavioral_mri": {
                "eligible_n": c_beh["n_beh_mri"],
                "evaluated_n": c_beh["n_beh_mri"],
                "note": "MRI behavioral cohort (N=18, excluding R016 and R021 per protocol); HVF subset evaluates N=16 (excluding R002 and R014).",
            },
            "distal_trained": {
                "eligible_n": c_dist["n_distal_trained"],
                "evaluated_n": c_dist["n_distal_trained"],
                "note": "Complete V2->V3 distal dLGN-hMT+ tractometry cohort (N=16 across 26 contiguous nodes 60-85; 14 overlapping with HVF).",
            },
            "distal_untrained": {
                "eligible_n": c_disp["n_distal_untrained"],
                "evaluated_n": c_disp["n_distal_untrained"],
                "note": "Untrained waiting-period V1->V2 distal tractometry control cohort (N=8; N=7 excluding R012 28.547-unit shift).",
            },
        },
        "model_settings_and_seeds": {
            "n_permutations": 65536,
            "alpha": 0.05,
            "estimator": "REML random-intercept MixedLM, participant-level paired t & Wilcoxon tests, exact 2^16 sign-flip permutation, OLS regressions",
            "notes": "Exact exhaustive bitmask enumeration of all 2^16 = 65,536 participant sign flips across 26 distal FA nodes (zero Monte Carlo variance).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_FA_LMM_VS_PAIRED_SE",
                "label": "Distal FA (N=16): paper random-intercept LMM SE vs participant-level paired SE",
                "assumption_changed": "Collapse 26 autocorrelated nodes (lag-1 AC=0.948) to participant-level paired differences",
                "baseline_value": c_dist["distal_fa_lmm_se"],
                "perturbed_value": c_dist["distal_fa_paired_se"],
                "delta": round(c_dist["distal_fa_paired_se"] - c_dist["distal_fa_lmm_se"], 6),
                "baseline_metric_key": "distal_fa_lmm_se",
                "perturbed_metric_key": "distal_fa_paired_se",
                "p_value": c_dist["distal_fa_paired_p"],
                "p_value_metric_key": "distal_fa_paired_p",
                "n_evaluated": c_dist["n_distal_trained"],
                "direction_preserved": False,
                "note": "Participant-level SE is 3.309x larger than LMM SE, shifting p from 5.68e-10 to 0.080618.",
            },
            {
                "check_id": "S2_NDI_LMM_VS_PAIRED_P",
                "label": "Distal NDI (N=16): paper random-intercept LMM p vs participant-level paired t p",
                "assumption_changed": "Account for within-scan node autocorrelation (lag-1 AC=0.9626) via participant-level paired t-test",
                "baseline_value": c_dist["distal_ndi_lmm_p"],
                "perturbed_value": c_dist["distal_ndi_paired_p"],
                "delta": round(c_dist["distal_ndi_paired_p"] - c_dist["distal_ndi_lmm_p"], 6),
                "baseline_metric_key": "distal_ndi_lmm_p",
                "perturbed_metric_key": "distal_ndi_paired_p",
                "p_value": c_dist["distal_ndi_paired_p"],
                "p_value_metric_key": "distal_ndi_paired_p",
                "n_evaluated": c_dist["n_distal_trained"],
                "direction_preserved": False,
                "note": "SE expands 3.145x and p shifts from 0.001144 to 0.317493.",
            },
            {
                "check_id": "S3_ODI_LMM_VS_PAIRED_P",
                "label": "Distal ODI (N=16): paper random-intercept LMM p vs participant-level paired t p",
                "assumption_changed": "Account for within-scan node autocorrelation (lag-1 AC=0.9334) via participant-level paired t-test",
                "baseline_value": c_dist["distal_odi_lmm_p"],
                "perturbed_value": c_dist["distal_odi_paired_p"],
                "delta": round(c_dist["distal_odi_paired_p"] - c_dist["distal_odi_lmm_p"], 6),
                "baseline_metric_key": "distal_odi_lmm_p",
                "perturbed_metric_key": "distal_odi_paired_p",
                "p_value": c_dist["distal_odi_paired_p"],
                "p_value_metric_key": "distal_odi_paired_p",
                "n_evaluated": c_dist["n_distal_trained"],
                "direction_preserved": False,
                "note": "SE expands 3.791x and p shifts from 1.17e-6 to 0.219315.",
            },
            {
                "check_id": "S4_FA_FULL_N16_VS_LT10_N13",
                "label": "Distal FA mean change: full N=16 vs excluding 3 participants with >=10 coord-unit shift (N=13)",
                "assumption_changed": "Exclude 3 participants (R013, R017, R023) with >=10 supplied CSV coordinate-unit centroid shifts",
                "baseline_value": c_dist["distal_fa_mean_change"],
                "perturbed_value": c_disp["disp_lt10_mean_fa_change"],
                "delta": round(c_disp["disp_lt10_mean_fa_change"] - c_dist["distal_fa_mean_change"], 6),
                "baseline_metric_key": "distal_fa_mean_change",
                "perturbed_metric_key": "disp_lt10_mean_fa_change",
                "p_value": c_disp["disp_lt10_fa_paired_p"],
                "p_value_metric_key": "disp_lt10_fa_paired_p",
                "n_evaluated": c_disp["disp_lt10_n_kept"],
                "direction_preserved": False,
                "note": "Mean FA change drops from +0.019008 to +0.003881 (LMM p=0.157062, paired p=0.510527, DiD p=0.084377).",
            },
            {
                "check_id": "S5_UNTRAINED_MD_N8_VS_NO_R012",
                "label": "Untrained V1->V2 distal MD change: N=8 vs excluding R012 (28.547 coord-unit shift, N=7)",
                "assumption_changed": "Exclude single extreme-shift participant R012 from untrained control period",
                "baseline_value": c_disp["untrained_md_mean_n8"],
                "perturbed_value": c_disp["untrained_md_mean_no_r012"],
                "delta": round(c_disp["untrained_md_mean_no_r012"] - c_disp["untrained_md_mean_n8"], 6),
                "baseline_metric_key": "untrained_md_mean_n8",
                "perturbed_metric_key": "untrained_md_mean_no_r012",
                "p_value": c_disp["untrained_md_paired_p_no_r012"],
                "p_value_metric_key": "untrained_md_paired_p_no_r012",
                "n_evaluated": c_disp["n_distal_untrained"] - 1,
                "direction_preserved": False,
                "note": "Excluding R012 reverses mean untrained MD change from +0.015238 to -0.013886 (paired p=0.104459).",
            },
            {
                "check_id": "S6_HVF_NDR_OLS_EXCL_R011",
                "label": "Behavioral HVF-vs-NDR OLS adj R^2: full N=16 vs excluding high-leverage R011 (N=15)",
                "assumption_changed": "Drop single high-leverage behavioral participant R011 from HVF ~ NDR regression",
                "baseline_value": c_beh["c2_hvf_ndr_adj_r2"],
                "perturbed_value": c_beh["c2_hvf_ndr_no_r011_adj_r2"],
                "delta": round(c_beh["c2_hvf_ndr_no_r011_adj_r2"] - c_beh["c2_hvf_ndr_adj_r2"], 6),
                "baseline_metric_key": "c2_hvf_ndr_adj_r2",
                "perturbed_metric_key": "c2_hvf_ndr_no_r011_adj_r2",
                "p_value": c_beh["c2_hvf_ndr_no_r011_p"],
                "p_value_metric_key": "c2_hvf_ndr_no_r011_p",
                "n_evaluated": c_beh["c2_hvf_ndr_no_r011_n"],
                "direction_preserved": False,
                "note": "HVF vs NDR correlation attenuates from p=0.035986 to p=0.107202 when excluding R011.",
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
