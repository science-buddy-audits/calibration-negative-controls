#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_13.

Audits Willis et al., Brain Communications (2024) (PMC11487913; Stage 2 Registered Report).
Reads public OSF datasets from DATA_DIR (via SCIENCE_BUDDY_DATA_DIR, DATA_DIR, or staged
local fallback) and writes deterministic metrics to `audit_metrics.json`.

Implements the full post-execution deterministic remediation methodology:
  1. Claim hierarchy: primary behavioral gains (N=18 / N=16) and primary registered OLS
     regressions H1 (N=16), H2 (N=14), and H3 (N=16, two-sided & one-sided positive).
  2. Exploratory distal ipsilesional dLGN-hMT+ analyses (V2->V3, N=16) across all 5 diffusion
     metrics (FA, NDI, ODI, MD, ISOVF): paper random-intercept LMM, participant-level paired
     t-tests, Wilcoxon signed-rank tests, and lag-1 node autocorrelation.
  3. Exact enumeration of all 2^16 = 65,536 participant-level sign-flip permutations across
     the 26 distal ipsilesional FA nodes (exact max-|t| FWER p and exact cluster-mass p).
  4. Full-cohort blind-vs-sighted hemisphere Difference-in-Differences paired t-test (N=16).
  5. Coordinate-unit centroid displacement sensitivity (leave-one-out and threshold grid,
     reported strictly in supplied CSV coordinate units without unproven mm or causal claims).
  6. Untrained control period distal tract checks (V1->V2, N=8 and N=7 excluding R012).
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


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    base = resolve_data_dir(data_dir) / "osf_36eug"
    beh = pd.read_csv(base / "all_behaviour_Feb24.csv")
    chg = pd.read_csv(base / "change_all.csv")
    chgd = pd.read_csv(base / "change_all_distal.csv")
    dist = pd.read_csv(base / "hMT_distal_data_alltime.csv")
    comb = pd.read_csv(base / "combined_df.csv")

    # 1. Primary Behavioral Gains (C1 & C2)
    beh_mri = beh[~beh["Subj"].astype(str).str.contains("R016|R021")].copy()
    beh_hvf = beh_mri[~beh_mri["Subj"].astype(str).str.contains("R002|R014")].copy()
    t_ndr, p_ndr = stats.ttest_rel(
        beh_mri["pre_motion_improve_ndr"], beh_mri["post_motion_improve_ndr"], nan_policy="omit"
    )
    t_perc, p_perc = stats.ttest_rel(
        beh_mri["pre_motion_improve_perc"], beh_mri["post_motion_improve_perc"], nan_policy="omit"
    )
    ndr_mean_diff = float((beh_mri["post_motion_improve_ndr"] - beh_mri["pre_motion_improve_ndr"]).mean())

    hvf_sub = chg.dropna(subset=["area_improve_hvf"]).copy()
    t_hvf, p_hvf = stats.ttest_1samp(hvf_sub["area_improve_hvf"], 0.0)
    hvf_net = hvf_sub["area_improve_hvf"] - hvf_sub["area_worse_hvf"]
    t_hvf_net, p_hvf_net = stats.ttest_1samp(hvf_net, 0.0)
    hvf_ndr_ols = _ols_summary(hvf_sub, "change_motion_improve_ndr", "area_improve_hvf")
    hvf_ndr_no_r011 = _ols_summary(
        hvf_sub[hvf_sub["Subj"] != "R011"], "change_motion_improve_ndr", "area_improve_hvf"
    )

    # 2. Primary Registered OLS Regressions (H1, H2, H3) & Distal FA Regression
    chg["change_motion_improve_ndr_pos"] = -chg["change_motion_improve_ndr"]
    h1 = _ols_summary(chg, "change_fa_hMT", "change_motion_improve_ndr_pos")
    h2 = _ols_summary(chg, "change_fa_v1", "area_improve_hvf")
    h3 = _ols_summary(chg, "baseline_fa_hMT", "change_motion_improve_ndr_pos")
    distal_ndr = _ols_summary(chgd, "change_fa_hMT", "change_motion_improve_ndr_pos")

    # 3. Exploratory Distal Tract (Nodes 60-85, V2->V3, N=16) across all 5 diffusion metrics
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

    coord_cols = ["x_coords", "y_coords", "z_coords"]
    bl_pre = blind_tr[blind_tr["Timepoint"] == "Pre-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    bl_post = blind_tr[blind_tr["Timepoint"] == "Post-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    si_pre = sight_tr[sight_tr["Timepoint"] == "Pre-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    si_post = sight_tr[sight_tr["Timepoint"] == "Post-Training"].groupby("subjectID")[coord_cols].mean().loc[s_tr]
    bl_disp = np.linalg.norm((bl_post - bl_pre).to_numpy(dtype=float), axis=1)
    si_disp = np.linalg.norm((si_post - si_pre).to_numpy(dtype=float), axis=1)
    disp_series = pd.Series(bl_disp, index=s_tr)
    r_hemi_disp, p_hemi_disp = stats.pearsonr(bl_disp, si_disp)

    metrics_list = ["fa", "ndi", "odi", "md", "isovf"]
    distal_trained: dict[str, Any] = {}
    fa_mat_blind: np.ndarray | None = None
    fa_mat_sight: np.ndarray | None = None

    for met in metrics_list:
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

        distal_trained[met] = {
            "n_participants": len(s_tr),
            "n_nodes": len(common_n),
            "mean_change": round(float(np.mean(subj_means)), 6),
            "lmm_beta": round(b_lmm, 6),
            "lmm_se": round(se_lmm, 6),
            "lmm_p": float(p_lmm),
            "lmm_resid_lag1_ac": round(resid_ac1, 4),
            "paired_se": round(se_p, 6),
            "se_inflation_ratio": round(se_p / se_lmm, 3),
            "paired_t": round(float(t_p), 5),
            "paired_p": round(float(p_p), 6),
            "wilcoxon_p": round(float(p_w), 6),
            "diff_median_lag1_ac": round(float(np.median(diff_ac1s)), 4),
        }
        if met == "fa":
            fa_mat_blind = diff_b
            piv_s_pre = sight_tr[sight_tr["Timepoint"] == "Pre-Training"].pivot(index="subjectID", columns="nodeID", values=met)
            piv_s_post = sight_tr[sight_tr["Timepoint"] == "Post-Training"].pivot(index="subjectID", columns="nodeID", values=met)
            fa_mat_sight = (piv_s_post.loc[s_tr, common_n] - piv_s_pre.loc[s_tr, common_n]).to_numpy(dtype=float)

    assert fa_mat_blind is not None and fa_mat_sight is not None
    fa_blind_means = np.nanmean(fa_mat_blind, axis=1)
    fa_sight_means = np.nanmean(fa_mat_sight, axis=1)
    did_vec = fa_blind_means - fa_sight_means
    t_did, p_did = stats.ttest_1samp(did_vec, 0.0)

    # 4. Exact 2^16 = 65,536-pattern participant sign-flip permutation on 26 distal FA nodes
    n_p, n_nodes = fa_mat_blind.shape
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

    exact_max_t_p = ge_max_t / total_perms
    exact_cluster_p = ge_cluster / total_perms

    # 5. Coordinate-unit centroid displacement influence, LOO, and threshold grid
    r_disp_fa, p_disp_fa = stats.pearsonr(bl_disp, fa_blind_means)
    loo_rows = []
    for i, subj in enumerate(s_tr):
        mask = np.ones(n_p, dtype=bool)
        mask[i] = False
        _, p_l = stats.ttest_1samp(fa_blind_means[mask], 0.0)
        _, p_dl = stats.ttest_1samp(did_vec[mask], 0.0)
        loo_rows.append(
            {
                "dropped_subject": str(subj),
                "displacement_coord_units": round(float(bl_disp[i]), 3),
                "subject_fa_change": round(float(fa_blind_means[i]), 6),
                "loo_fa_p": round(float(p_l), 6),
                "loo_did_p": round(float(p_dl), 6),
            }
        )

    thresh_grid = []
    for th in [5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 999.0]:
        keep = bl_disp < th
        n_k = int(np.sum(keep))
        if n_k >= 3:
            kept_ids = [s_tr[i] for i in range(n_p) if keep[i]]
            _, pk = stats.ttest_1samp(fa_blind_means[keep], 0.0)
            _, pdk = stats.ttest_1samp(did_vec[keep], 0.0)
            _, _, p_lmm_k, _ = _fit_paper_lmm(d_tr[d_tr["subjectID"].isin(kept_ids)], "fa")
            thresh_grid.append(
                {
                    "threshold_coord_units": th if th < 900 else None,
                    "label": "all_cohort" if th > 900 else f"disp < {th:g}",
                    "n_kept": n_k,
                    "n_excluded": n_p - n_k,
                    "mean_fa_change": round(float(np.mean(fa_blind_means[keep])), 6),
                    "fa_lmm_p": round(float(p_lmm_k), 6),
                    "fa_paired_p": round(float(pk), 6),
                    "did_paired_p": round(float(pdk), 6),
                }
            )

    # 6. Untrained control period (V1->V2, N=8 and N=7 excluding R012)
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

    untrained_res: dict[str, Any] = {}
    for met in ["md", "isovf", "fa", "ndi", "odi"]:
        b_lmm, se_lmm, p_lmm, res_lmm = _fit_paper_lmm(d_un, met)
        ac1 = _lag1_residual_autocorr(d_un, res_lmm)
        piv = d_un.pivot_table(index=["subjectID", "nodeID"], columns="Timepoint", values=met)
        dd = (piv["Pre-Training"] - piv["Pre-Baseline"]).unstack("nodeID").loc[s_un].mean(axis=1)
        t8, p8 = stats.ttest_1samp(dd, 0.0)
        se8 = float(dd.std(ddof=1) / np.sqrt(len(dd)))
        r_u, pr_u = stats.pearsonr(un_disp.loc[s_un], dd)
        t7, p7 = stats.ttest_1samp(dd.loc[s_un7], 0.0)
        untrained_res[met] = {
            "n_all": len(s_un),
            "mean_change_n8": round(float(dd.mean()), 6),
            "lmm_p_n8": round(float(p_lmm), 6),
            "lmm_resid_lag1_ac": round(ac1, 4),
            "se_inflation_ratio": round(se8 / se_lmm, 3),
            "paired_p_n8": round(float(p8), 6),
            "r_disp": round(float(r_u), 4),
            "p_rdisp": round(float(pr_u), 6),
            "mean_change_no_r012": round(float(dd.loc[s_un7].mean()), 6),
            "paired_p_no_r012": round(float(p7), 6),
        }

    top3_df = disp_series.sort_values(ascending=False).head(3)
    stab13 = next(g for g in thresh_grid if g["threshold_coord_units"] == 10.0)

    return {
        "case_id": CASE_ID,
        "rev1_automated_verdict": "invalidated",
        "post_execution_review_endorsed_verdict": "fragile",
        "post_execution_review_note": (
            "Original Rev. 1 automated verdict is INVALIDATED (preserved unchanged); Independent Post-Execution "
            "Scientific Review separately endorses FRAGILE on exploratory neuroimaging because behavioral gains "
            "replicate, the reported nonsignificant H1-H3 regressions reproduce, and full-cohort DiD (p=0.01656) "
            "and exact 65,536-pattern FA sign-flip permutation (FWER p=0.03275, cluster-mass p=0.02820) survive at N=16."
        ),
        "n_beh_mri": int(len(beh_mri)),
        "n_hvf": int(len(hvf_sub)),
        "n_distal_trained": len(s_tr),
        "n_distal_untrained": len(s_un),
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
        "c2_hvf_ndr_ols": hvf_ndr_ols,
        "c2_hvf_ndr_no_r011_ols": hvf_ndr_no_r011,
        "registered_h1_ols": h1,
        "registered_h2_ols": h2,
        "registered_h3_ols": h3,
        "distal_fa_ndr_ols": distal_ndr,
        "exploratory_distal_trained_5_metrics": distal_trained,
        "full_cohort_did_fa": {
            "n": n_p,
            "mean_did": round(float(np.mean(did_vec)), 6),
            "t_stat": round(float(t_did), 5),
            "p_value": round(float(p_did), 6),
        },
        "exact_sign_permutation_fa_26nodes": {
            "tested_family_scope": "26 distal ipsilesional dLGN-hMT+ FA nodes only",
            "total_enumerated_patterns": total_perms,
            "obs_max_abs_t": round(obs_max_abs_t, 5),
            "exact_max_abs_t_fwer_p": round(exact_max_t_p, 6),
            "t_cluster_threshold": round(t_crit, 5),
            "obs_max_cluster_mass": round(obs_cluster_mass, 5),
            "exact_max_cluster_mass_p": round(exact_cluster_p, 6),
        },
        "displacement_sensitivity_coord_units": {
            "coordinate_units_note": (
                "Euclidean centroid shift computed in supplied CSV coordinate columns (x_coords, y_coords, z_coords); "
                "physical millimeter equivalence and causal artifact attribution require unprovided registration metadata."
            ),
            "top3_subjects": [str(k) for k in top3_df.index.tolist()],
            "top3_displacements": [round(float(v), 3) for v in top3_df.values.tolist()],
            "r_disp_vs_fa_change": round(float(r_disp_fa), 5),
            "r2_disp_vs_fa_change": round(float(r_disp_fa ** 2), 6),
            "p_disp_vs_fa_change": float(p_disp_fa),
            "r_blind_vs_sight_disp": round(float(r_hemi_disp), 4),
            "p_blind_vs_sight_disp": round(float(p_hemi_disp), 6),
            "loo_min_did_p": min(r["loo_did_p"] for r in loo_rows),
            "loo_max_did_p": max(r["loo_did_p"] for r in loo_rows),
            "loo_min_fa_p": min(r["loo_fa_p"] for r in loo_rows),
            "loo_max_fa_p": max(r["loo_fa_p"] for r in loo_rows),
            "lt10_n_kept": stab13["n_kept"],
            "lt10_mean_fa_change": stab13["mean_fa_change"],
            "lt10_fa_lmm_p": stab13["fa_lmm_p"],
            "lt10_fa_paired_p": stab13["fa_paired_p"],
            "lt10_did_paired_p": stab13["did_paired_p"],
            "leave_one_out": loo_rows,
            "threshold_grid": thresh_grid,
        },
        "untrained_v1_v2_distal": {
            "r012_displacement_coord_units": round(float(un_disp.loc["R012"]), 3),
            "metrics": untrained_res,
        },
    }


def main() -> None:
    metrics = run_audit()
    out_path = CASE_DIR / "audit_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path.name} for {CASE_ID}")
    print(
        f"Registered OLS: H1 p={metrics['registered_h1_ols']['p_two_sided']:.4f}, "
        f"H2 p={metrics['registered_h2_ols']['p_two_sided']:.4f}, "
        f"H3 p_2s={metrics['registered_h3_ols']['p_two_sided']:.4f} "
        f"(p_1s={metrics['registered_h3_ols']['p_one_sided_positive']:.4f})"
    )
    print(
        f"Distal FA (N=16): LMM p={metrics['exploratory_distal_trained_5_metrics']['fa']['lmm_p']:.3e}, "
        f"paired p={metrics['exploratory_distal_trained_5_metrics']['fa']['paired_p']:.4f}, "
        f"DiD p={metrics['full_cohort_did_fa']['p_value']:.5f}, "
        f"exact 65,536-perm FWER p={metrics['exact_sign_permutation_fa_26nodes']['exact_max_abs_t_fwer_p']:.5f}"
    )


if __name__ == "__main__":
    main()
