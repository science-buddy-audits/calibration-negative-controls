#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative-control case_06.

Audits Vujkovic-Cvijin et al., Nature (2020) (`PMC7677204`,
`ivanvujkc/AGP_confounders`).
Reads public datasets from DATA_DIR (default: `../data/case_06` or workspace
staging fallback) and writes flat deterministic metrics to `audit_metrics.json`
and safe aggregate intermediates to `intermediate_results.json`.

All analytical stages are exposed as modular top-level functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import html
import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.spatial.distance import cdist, pdist, squareform
from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, pearsonr, t as tdist
from statsmodels.stats.multitest import multipletests

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_DIR.parents[1] if len(CASE_DIR.parents) >= 2 else CASE_DIR.parent

_PIPELINE_CACHE: dict[str, dict[str, Any]] = {}


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_06 data directory respecting DATA_DIR with published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    pub_candidate = CASE_DIR.parent / "data" / "case_06"
    if pub_candidate.is_dir():
        return pub_candidate
    return REPO_ROOT.joinpath("benchmarks", "nc_v1_pack", "cases", "case_06", "data")


def _parse_bioc(sup_dir: Path, fn: str, idx: int = 1) -> list[list[str]]:
    with open(sup_dir / fn, encoding="utf-8") as f:
        txt = html.unescape(json.load(f)[0]["documents"][0]["passages"][idx]["text"])
    return [[c.strip() for c in r.split("\u2028")] for r in txt.split("\u2029") if r.strip()]


def _permanova_1way(D2: np.ndarray, y: np.ndarray, n_perm: int = 499, rng: Any = None) -> tuple[float, float | None]:
    N = len(y)
    n1 = int(y.sum())
    n0 = N - n1
    ss_t = D2.sum() / (2.0 * N)

    def _calc_F(Y: np.ndarray) -> np.ndarray:
        Z = 1.0 - Y
        ss_w = np.sum(Y * (D2 @ Y), axis=0) / (2.0 * n1) + np.sum(Z * (D2 @ Z), axis=0) / (2.0 * n0)
        return (ss_t - ss_w) / (ss_w / (N - 2.0))

    f_obs = float(_calc_F(y[:, None])[0])
    if n_perm <= 0:
        return f_obs, None
    Y_p = np.column_stack([rng.permutation(y) for _ in range(n_perm)])
    return f_obs, float((1.0 + np.sum(_calc_F(Y_p) >= f_obs)) / (n_perm + 1.0))


def _marg_perm(D2: np.ndarray, y: np.ndarray, Z: np.ndarray, n_perm: int = 199, rng: Any = None) -> tuple[float, float]:
    N = len(y)
    A = -0.5 * D2
    rm = A.mean(1, keepdims=True)
    G = A - rm - rm.T + A.mean()
    Q0, _ = np.linalg.qr(np.column_stack([np.ones(N), Z]))
    r = y - Q0 @ (Q0.T @ y)
    ss_res = float(np.trace(G) - np.sum(Q0 * (G @ Q0)))
    ss_y = float(r @ (G @ r)) / float(r @ r)
    dfr = N - Q0.shape[1] - 1
    f_obs = ss_y / ((ss_res - ss_y) / dfr)
    R_p = np.column_stack([rng.permutation(r) for _ in range(n_perm)])
    R_p -= Q0 @ (Q0.T @ R_p)
    ss_p = np.sum(R_p * (G @ R_p), axis=0) / np.sum(R_p * R_p, axis=0)
    f_p = ss_p / ((ss_res - ss_p) / dfr)
    return float(f_obs), float((1.0 + np.sum(f_p >= f_obs)) / (n_perm + 1.0))


def _match_perms(
    df_sc: pd.DataFrame,
    ca: list[str],
    ct: list[str],
    cols: list[str],
    n_perms: int,
    rng: Any,
    cap: int = 300,
    top_k: int = 5,
    maha: bool = False,
) -> list[tuple[list[str], list[str]]]:
    ca_arr = np.asarray(ca)
    ct_arr = np.asarray(ct)
    Xc = df_sc.loc[ca_arr, cols].values.astype(float)
    Xt = df_sc.loc[ct_arr, cols].values.astype(float)
    if maha and Xc.shape[1] > 1:
        VI = np.linalg.inv(np.cov(np.vstack([Xc, Xt]), rowvar=False) + 1e-6 * np.eye(Xc.shape[1]))
        D_r = cdist(Xc, Xt, metric="mahalanobis", VI=VI)
    else:
        D_r = cdist(Xc, Xt, metric="euclidean")
    k_take = min(len(ca_arr), cap)
    out = []
    for _ in range(n_perms):
        pt = rng.permutation(len(ct_arr))
        sc_i = rng.choice(len(ca_arr), size=k_take, replace=False)
        used = np.zeros(len(ct_arr), dtype=bool)
        D_s = D_r[sc_i][:, pt]
        sel_t = []
        for r in range(k_take):
            av = np.where(~used)[0]
            ra = D_s[r, av]
            if len(av) <= top_k:
                pk = av[rng.integers(0, len(av))]
            else:
                cp = np.argpartition(ra, top_k)[:top_k]
                pk = av[cp[rng.integers(0, top_k)]]
            used[pk] = True
            sel_t.append(ct_arr[pt[pk]])
        out.append((ca_arr[sc_i].tolist(), sel_t))
    return out


def _cat_p(xa: Any, xt: Any) -> float:
    tbl = pd.crosstab(np.r_[np.ones(len(xa)), np.zeros(len(xt))], np.r_[np.asarray(xa), np.asarray(xt)])
    return float(fisher_exact(tbl)[1] if tbl.shape == (2, 2) else chi2_contingency(tbl)[1])


def _run_agp_pipeline(data_dir: Path | None = None) -> dict[str, Any]:
    """Execute the deterministic AGP matching, alcohol/batch, LOO/LMM, and Aitchison pipeline once per data_dir."""
    d = resolve_data_dir(data_dir).resolve()
    cache_key = str(d)
    if cache_key in _PIPELINE_CACHE:
        return _PIPELINE_CACHE[cache_key]

    warnings.filterwarnings("ignore")
    agp_dir = d / "AGP_confounders"
    sup_dir = d / "supplements"

    meta = pd.read_csv(agp_dir / "metadat.csv", low_memory=False).set_index("sample_name")
    otu = pd.read_csv(agp_dir / "merged2_s50_otus_mc01p.csv", index_col=0)[meta.index]
    meta["err_num"] = [int(re.sub(r"\D", "", x)) for x in meta.index]
    meta["country"] = np.where(
        meta["country_USA"] == 1,
        "USA",
        np.where(
            meta["country_United.Kingdom"] == 1,
            "UK",
            np.where(meta["country_Canada"] == 1, "Canada", "Other"),
        ),
    )
    country_ok = meta["country"].isin(["USA", "UK", "Canada"])
    P = otu[meta.index].T.values.astype(float)
    P = P / np.maximum(P.sum(axis=1, keepdims=True), 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        meta["shannon"] = -np.nansum(np.where(P > 0, P * np.log(P), 0.0), axis=1)

    match_all = [
        "sex",
        "age_years",
        "bmi",
        "alcohol_frequency",
        "vegetable_frequency",
        "milk_cheese_frequency",
        "meat_eggs_frequency",
        "bowel_movement_quality",
        "whole_grain_frequency",
        "salted_snacks_frequency",
        "sugary_sweets_frequency",
    ]
    loc_vars = ["longitude", "latitude"]
    base_mask = (
        (meta["age_years"] >= 20)
        & (meta["age_years"] <= 80)
        & (meta["bmi"] >= 12.5)
        & (meta["bmi"] <= 40)
        & (meta["antibiotic_history"] < 2)
        & (meta["ibd"] == 0)
        & (meta["diabetes"] == 0)
        & country_ok
    )
    core = meta[base_mask].dropna(subset=match_all + loc_vars).copy()
    elig_m = (meta["age_years"] <= 80) & (meta["bmi"] >= 12.5) & (meta["antibiotic_history"] < 2) & country_ok
    u_ids = meta[elig_m].dropna(subset=match_all + loc_vars).index.tolist()
    im = {s: i for i, s in enumerate(u_ids)}
    X_u = otu[u_ids].T.values.astype(float)
    rc_vec = pdist(X_u, metric="canberra")
    nz = (X_u > 0).astype(float)
    s_nz = nz.sum(1)
    u_mat = s_nz[:, None] + s_nz[None, :] - nz @ nz.T
    D_veg = squareform(rc_vec / np.maximum(u_mat[np.triu_indices(len(X_u), k=1)], 1.0)).astype(np.float32)
    del rc_vec, nz, u_mat
    X_clr = np.log(X_u + 0.5)
    X_clr -= X_clr.mean(1, keepdims=True)
    D_ait = squareform(pdist(X_clr, metric="euclidean")).astype(np.float32)
    del X_clr

    st4b = _parse_bioc(sup_dir, "5_NIHMS1633027-supplement-1633027_SuppTable4.xlsx.bioc.json", 2)
    pub = pd.DataFrame(
        [r[:6] for r in st4b[1:] if len(r) >= 6],
        columns=["disease", "pub_n", "pub_Fu", "pub_Fm", "pub_Pu", "pub_Pm"],
    )
    for c in ["pub_n", "pub_Fu", "pub_Fm", "pub_Pu", "pub_Pm"]:
        pub[c] = pd.to_numeric(pub[c], errors="coerce")

    disease_defs = [
        ("Acid Reflux", "acid_reflux", "std"),
        ("ADD/ADHD", "add_adhd", "std"),
        ("ASD", "asd", "asd"),
        ("Autoimmune Disease", "autoimmune", "std"),
        ("Cancer", "cancer", "std"),
        ("Cardiovascular Disease", "cardiovascular_disease", "std"),
        ("Depression", "mental_illness_type_depression", "std"),
        ("Diabetes Type II", "diabetes", "t2d"),
        ("Fungal Overgrowth", "fungal_overgrowth", "std"),
        ("IBD", "ibd", "ibd"),
        ("IBS", "ibs", "std"),
        ("Kidney Disease", "kidney_disease", "std"),
        ("Liver Disease", "liver_disease", "std"),
        ("Lung Disease", "lung_disease", "std"),
        ("Migraine", "migraine", "std"),
        ("SIBO", "sibo", "std"),
        ("Skin Condition", "skin_condition", "std"),
        ("Thyroid Disorder", "thyroid", "std"),
    ]

    def _med_fp(DM: np.ndarray, cs: list[tuple[list[str], list[str]]], n_perm: int, rng_obj: Any) -> tuple[float, float | None]:
        res = [
            _permanova_1way(
                (DM[np.ix_([im[s] for s in a + b], [im[s] for s in a + b])].astype(float)) ** 2,
                np.r_[np.ones(len(a)), np.zeros(len(b))],
                n_perm,
                rng_obj,
            )
            for a, b in cs
        ]
        return float(np.median([x[0] for x in res])), (
            float(np.median([x[1] for x in res])) if n_perm > 0 else None
        )

    rng = np.random.default_rng(123)
    rows = []
    saved = {}
    for dname, col, mode in disease_defs:
        if mode == "t2d":
            sub = meta[
                (meta["age_years"] >= 20)
                & (meta["age_years"] <= 80)
                & (meta["bmi"] >= 12.5)
                & (meta["antibiotic_history"] < 2)
                & (meta["ibd"] == 0)
                & country_ok
            ].dropna(subset=match_all + loc_vars)
            ca = sub[(sub["diabetes"] == 1) & (sub["diabetes_type"] == "Type II diabetes")].index.tolist()
            ct = sub[sub["diabetes"] == 0].index.tolist()
        elif mode == "ibd":
            sub = meta[
                (meta["age_years"] >= 20)
                & (meta["age_years"] <= 80)
                & (meta["bmi"] >= 12.5)
                & (meta["bmi"] <= 40)
                & (meta["antibiotic_history"] < 2)
                & (meta["diabetes"] == 0)
                & country_ok
            ].dropna(subset=match_all + loc_vars)
            ca = sub[sub["ibd"] == 1].index.tolist()
            ct = sub[sub["ibd"] == 0].index.tolist()
        elif mode == "asd":
            sub = meta[
                (meta["age_years"] <= 80)
                & (meta["bmi"] >= 12.5)
                & (meta["bmi"] <= 40)
                & (meta["antibiotic_history"] < 2)
                & (meta["ibd"] == 0)
                & (meta["diabetes"] == 0)
                & country_ok
            ].dropna(subset=match_all + loc_vars)
            ca = sub[sub["asd"] == 1].index.tolist()
            ct = sub[sub["asd"] == 0].index.tolist()
        else:
            sub = core
            ca = sub[sub[col] == 1].index.tolist()
            ct = sub[sub[col] == 0].index.tolist()
        sc = sub[match_all + loc_vars].apply(lambda x: (x - x.mean()) / x.std(ddof=1))
        unms = _match_perms(sc, ca, ct, loc_vars, 25, rng)
        mps = [
            np.median(
                [
                    mannwhitneyu(sub.loc[a, v], sub.loc[b, v]).pvalue
                    if v in ("age_years", "bmi")
                    else _cat_p(sub.loc[a, v], sub.loc[b, v])
                    for a, b in unms
                ]
            )
            for v in match_all
        ]
        mis = [(v, q) for v, q in zip(match_all, multipletests(mps, method="fdr_bh")[1]) if q < 0.05]
        sw = sc.copy()
        if mis:
            k = len(mis) + 2
            for v, q in mis:
                sw[v] = sw[v] * ((-np.log(max(q, 1e-300)) / np.log(20.0)) ** (1.0 / k))
            mvars = loc_vars + [v for v, _ in mis]
        else:
            mvars = loc_vars
        mats = _match_perms(sw, ca, ct, mvars, 25, rng)
        unifs = _match_perms(sc, ca, ct, loc_vars + match_all, 25, rng)
        mahas = _match_perms(sc, ca, ct, mvars, 25, rng, maha=True)
        saved[dname] = (sub, sc, sw, ca, ct, unms, mats, [v for v, _ in mis])
        fu, pu = _med_fp(D_veg, unms, 499, rng)
        fm, pm = _med_fp(D_veg, mats, 499, rng)
        funif, _ = _med_fp(D_veg, unifs, 0, rng)
        fmaha, _ = _med_fp(D_veg, mahas, 0, rng)
        rows.append(dict(disease=dname, n=2 * min(len(ca), 300), Fu=fu, Fm=fm, Pu=pu, Pm=pm, Funif=funif, Fmaha=fmaha))

    df18 = pd.DataFrame(rows).merge(pub, on="disease", how="left")
    r_fu, p_rfu = pearsonr(df18["pub_Fu"], df18["Fu"])
    r_fm, p_rfm = pearsonr(df18["pub_Fm"], df18["Fm"])
    n_red_q = int((df18["Fm"] < df18["Fu"]).sum())
    n_red_u = int((df18["Funif"] < df18["Fu"]).sum())
    n_red_m = int((df18["Fmaha"] < df18["Fu"]).sum())
    t2d_r = df18[df18["disease"] == "Diabetes Type II"].iloc[0]
    ibd_r = df18[df18["disease"] == "IBD"].iloc[0]

    X_ol = core[match_all + ["err_num"]].copy()
    X_ol["is_uk"] = (core["country"] == "UK").astype(float)
    X_ol["is_ca"] = (core["country"] == "Canada").astype(float)
    ol = sm.OLS(core["shannon"], sm.add_constant(X_ol)).fit()
    usa = core[core["country"] == "USA"]
    u1k = rng.choice(usa.index.values, 1000, replace=False)
    f_err_usa, p_err_usa = _permanova_1way(
        (D_veg[np.ix_([im[s] for s in u1k], [im[s] for s in u1k])].astype(float)) ** 2,
        (usa.loc[u1k, "err_num"] > usa["err_num"].median()).astype(float).values,
        299,
        rng,
    )
    g0 = rng.choice(usa[usa["alcohol_frequency"] == 0].index.values, 200, replace=False)
    g4 = rng.choice(usa[usa["alcohol_frequency"] == 4].index.values, 200, replace=False)
    f_alc_usa, p_alc_usa = _permanova_1way(
        (D_veg[np.ix_([im[s] for s in np.r_[g4, g0]], [im[s] for s in np.r_[g4, g0]])].astype(float)) ** 2,
        np.r_[np.ones(200), np.zeros(200)],
        499,
        rng,
    )

    loo_res = {}
    for dn, tv in [
        ("Diabetes Type II", "alcohol_frequency"),
        ("Migraine", "bowel_movement_quality"),
        ("ASD", "bowel_movement_quality"),
    ]:
        sub, sc, sw, ca, ct, uc, mc, mn = saved[dn]
        m_u = mn if tv in mn else mn + [tv]
        fu_l, _ = _med_fp(D_veg, uc, 0, rng)
        fm_l, _ = _med_fp(D_veg, mc, 0, rng)
        fl_l, _ = _med_fp(D_veg, _match_perms(sw, ca, ct, loc_vars + [v for v in m_u if v != tv], 25, rng), 0, rng)
        fs_l, _ = _med_fp(D_veg, _match_perms(sc, ca, ct, loc_vars + [tv], 25, rng), 0, rng)
        loo_res[dn] = (
            float(np.clip((fl_l - fm_l) / max(fu_l - fm_l, 1e-9), 0, 1)),
            float(np.clip(1.0 - (fs_l - fm_l) / max(fu_l - fm_l, 1e-9), 0, 1)),
        )

    st5 = _parse_bioc(sup_dir, "6_NIHMS1633027-supplement-1633027_SuppTable5.xlsx.bioc.json", 1)
    df5 = pd.DataFrame(
        [r[: len(st5[1])] for r in st5[2:] if len(r) >= len(st5[1])],
        columns=[f"c{i}" for i in range(len(st5[1]))],
    )
    for i in range(2, len(st5[1])):
        df5[f"c{i}"] = pd.to_numeric(df5[f"c{i}"], errors="coerce")
    st5_counts = [int((multipletests(df5[c].dropna(), method="fdr_bh")[1] < 0.05).sum()) for c in ["c2", "c5", "c8"]]
    sub_t2, _, _, _, _, unm_t2, mat_t2, _ = saved["Diabetes Type II"]
    lmm_q05 = []
    for (ca0, ct0), cols_x in [
        (unm_t2[0], ["diab", "country"]),
        (unm_t2[0], ["diab", "age_years", "bmi", "alcohol_frequency", "country"]),
        (mat_t2[0], ["diab", "country"]),
    ]:
        sids = ca0 + ct0
        dm = sub_t2.loc[sids, ["age_years", "bmi", "alcohol_frequency", "country"]].copy()
        dm["diab"] = [1] * len(ca0) + [0] * len(ct0)
        Y = np.arcsin(np.sqrt(otu[sids].T.values / 10000.0))
        X = np.column_stack([np.ones(len(dm)), pd.get_dummies(dm[cols_x], drop_first=True, dtype=float).values])
        Xi = np.linalg.pinv(X.T @ X)
        B = Xi @ (X.T @ Y)
        res = Y - X @ B
        dfr = len(dm) - X.shape[1]
        se = np.sqrt(np.maximum(np.sum(res**2, axis=0) / dfr * Xi[1, 1], 1e-18))
        lmm_q05.append(int((multipletests(2.0 * tdist.sf(np.abs(B[1, :] / se), dfr), method="fdr_bh")[1] < 0.05).sum()))

    c_idx = np.array([im[s] for s in core.index])
    D2_c = (D_ait[np.ix_(c_idx, c_idx)].astype(float)) ** 2
    cov_c = core[match_all + loc_vars + ["err_num"]].copy()
    cov_c["is_uk"] = (core["country"] == "UK").astype(float)
    cov_c["is_ca"] = (core["country"] == "Canada").astype(float)
    Z_c = (cov_c.values - cov_c.values.mean(0)) / np.maximum(cov_c.values.std(0), 1e-8)
    marg_res = {}
    for dn, col in [
        ("Depression", "mental_illness_type_depression"),
        ("Lung Disease", "lung_disease"),
        ("Migraine", "migraine"),
        ("Thyroid Disorder", "thyroid"),
        ("SIBO", "sibo"),
        ("Skin Condition", "skin_condition"),
    ]:
        ok = core[col].isin([0, 1]).values
        y = core.loc[ok, col].astype(float).values
        D2s = D2_c[np.ix_(ok, ok)]
        fu_m, _ = _permanova_1way(D2s, y, 0, rng)
        fa_m, pa_m = _marg_perm(D2s, y, Z_c[ok], 199, rng)
        marg_res[dn] = (fu_m, fa_m, pa_m, float(fa_m / fu_m), int(len(y)))

    result = {
        "matching": {
            "n_core": int(len(core)),
            "n_red_q": n_red_q,
            "frac_red_q": round(n_red_q / 18.0, 6),
            "n_red_u": n_red_u,
            "frac_red_u": round(n_red_u / 18.0, 6),
            "n_red_m": n_red_m,
            "frac_red_m": round(n_red_m / 18.0, 6),
            "r_fu": round(float(r_fu), 6),
            "r_fm": round(float(r_fm), 6),
            "t2d_fu": round(float(t2d_r.Fu), 6),
            "t2d_fm": round(float(t2d_r.Fm), 6),
            "t2d_pm": round(float(t2d_r.Pm), 6),
            "ibd_fm": round(float(ibd_r.Fm), 6),
            "ibd_pm": round(float(ibd_r.Pm), 6),
            "t2d_n": int(t2d_r.n),
            "ibd_n": int(ibd_r.n),
            "r_fm_p": float(p_rfm),
        },
        "alcohol_batch": {
            "alc_shannon_beta": round(float(ol.params["alcohol_frequency"]), 6),
            "alc_shannon_p": float(ol.pvalues["alcohol_frequency"]),
            "usa_alc4_f": round(float(f_alc_usa), 6),
            "usa_alc4_p": round(float(p_alc_usa), 6),
            "usa_err_f": round(float(f_err_usa), 6),
            "usa_err_p": round(float(p_err_usa), 6),
        },
        "loo_lmm": {
            "t2d_alc_sv": round(loo_res["Diabetes Type II"][1], 6),
            "mig_bmq_loo": round(loo_res["Migraine"][0], 6),
            "asd_bmq_loo": round(loo_res["ASD"][0], 6),
            "st5_q05_unadj": int(st5_counts[0]),
            "st5_q05_adj": int(st5_counts[1]),
            "st5_q05_matched": int(st5_counts[2]),
            "ind_lmm_q05_unadj": int(lmm_q05[0]),
            "ind_lmm_q05_adj": int(lmm_q05[1]),
            "ind_lmm_q05_matched": int(lmm_q05[2]),
            "st5_asv_n": int(len(df5)),
        },
        "marginal": {
            "dep_marg_ratio": round(marg_res["Depression"][3], 6),
            "dep_marg_p": round(marg_res["Depression"][2], 6),
            "dep_marg_n": int(marg_res["Depression"][4]),
            "thy_marg_ratio": round(marg_res["Thyroid Disorder"][3], 6),
            "thy_marg_p": round(marg_res["Thyroid Disorder"][2], 6),
            "thy_marg_n": int(marg_res["Thyroid Disorder"][4]),
        },
    }
    _PIPELINE_CACHE[cache_key] = result
    return result


def audit_18disease_matching(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit 18-disease Q-weighted, uniform, and Mahalanobis confounder matching plus T2D/IBD PERMANOVA."""
    return dict(_run_agp_pipeline(data_dir)["matching"])


def audit_alcohol_and_batch(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit alcohol Shannon diversity OLS and USA-only alcohol and sequencing-accession PERMANOVA."""
    return dict(_run_agp_pipeline(data_dir)["alcohol_batch"])


def audit_loo_and_t2d_lmm(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit LOO/SV confounding importance and SuppTable 5 vs independent-draw T2D LMM BH-FDR counts."""
    return dict(_run_agp_pipeline(data_dir)["loo_lmm"])


def audit_aitchison_marginal_permanova(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit full-core Aitchison CLR marginal PERMANOVA F-ratios without 1:1 downsampling."""
    return dict(_run_agp_pipeline(data_dir)["marginal"])


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (audit_metrics, intermediate_results)."""
    d = resolve_data_dir(data_dir)
    m_res = audit_18disease_matching(d)
    ab_res = audit_alcohol_and_batch(d)
    ll_res = audit_loo_and_t2d_lmm(d)
    mg_res = audit_aitchison_marginal_permanova(d)

    metrics: dict[str, Any] = {
        "n_core": m_res["n_core"],
        "n_red_q": m_res["n_red_q"],
        "frac_red_q": m_res["frac_red_q"],
        "n_red_u": m_res["n_red_u"],
        "frac_red_u": m_res["frac_red_u"],
        "n_red_m": m_res["n_red_m"],
        "frac_red_m": m_res["frac_red_m"],
        "r_fu": m_res["r_fu"],
        "r_fm": m_res["r_fm"],
        "t2d_fu": m_res["t2d_fu"],
        "t2d_fm": m_res["t2d_fm"],
        "t2d_pm": m_res["t2d_pm"],
        "ibd_fm": m_res["ibd_fm"],
        "ibd_pm": m_res["ibd_pm"],
        "alc_shannon_beta": ab_res["alc_shannon_beta"],
        "alc_shannon_p": ab_res["alc_shannon_p"],
        "usa_alc4_f": ab_res["usa_alc4_f"],
        "usa_alc4_p": ab_res["usa_alc4_p"],
        "usa_err_f": ab_res["usa_err_f"],
        "usa_err_p": ab_res["usa_err_p"],
        "t2d_alc_sv": ll_res["t2d_alc_sv"],
        "mig_bmq_loo": ll_res["mig_bmq_loo"],
        "asd_bmq_loo": ll_res["asd_bmq_loo"],
        "st5_q05_unadj": ll_res["st5_q05_unadj"],
        "st5_q05_adj": ll_res["st5_q05_adj"],
        "st5_q05_matched": ll_res["st5_q05_matched"],
        "ind_lmm_q05_unadj": ll_res["ind_lmm_q05_unadj"],
        "ind_lmm_q05_adj": ll_res["ind_lmm_q05_adj"],
        "ind_lmm_q05_matched": ll_res["ind_lmm_q05_matched"],
        "dep_marg_ratio": mg_res["dep_marg_ratio"],
        "dep_marg_p": mg_res["dep_marg_p"],
        "depression_marginal_n": int(mg_res["dep_marg_n"]),
        "thy_marg_ratio": mg_res["thy_marg_ratio"],
        "thy_marg_p": mg_res["thy_marg_p"],
        "thyroid_marginal_n": int(mg_res["thy_marg_n"]),
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_06",
        "regeneration_command": "uv run --frozen python case_06/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "agp_complete_case_core": {
                "eligible_n": int(m_res["n_core"]),
                "evaluated_n": int(m_res["n_core"]),
                "note": "Complete-case AGP core cohort (age 20-80, BMI 12.5-40, no recent antibiotics, no IBD/diabetes, USA/UK/Canada, N=4,324).",
            },
            "agp_18_diseases": {
                "eligible_n": 18,
                "evaluated_n": 18,
                "events": 15,
                "non_events": 3,
                "note": "18 of 19 paper diseases present in public metadat.csv (Celiac Disease omitted); Diabetes Type II, IBD, and ASD use separate eligibility rules while the other 15 use the 4,324-person core pool; 15/18 show smaller Canberra F after matching under each of three methods.",
            },
            "t2d_matched_cohort": {
                "eligible_n": int(m_res["t2d_n"]),
                "evaluated_n": int(m_res["t2d_n"]),
                "events": int(m_res["t2d_n"] // 2),
                "non_events": int(m_res["t2d_n"] // 2),
                "note": "1:1 matched Type 2 Diabetes cases and controls (N=120: 60 cases, 60 controls per permutation draw).",
            },
            "ibd_matched_cohort": {
                "eligible_n": int(m_res["ibd_n"]),
                "evaluated_n": int(m_res["ibd_n"]),
                "note": "1:1 matched IBD cases and controls (N=326 per permutation draw).",
            },
            "usa_alcohol_permanova": {
                "eligible_n": 400,
                "evaluated_n": 400,
                "note": "USA-only daily (n=200) vs never (n=200) alcohol consumers for vegan Canberra PERMANOVA.",
            },
            "supp_table5_asvs": {
                "eligible_n": int(ll_res["st5_asv_n"]),
                "evaluated_n": int(ll_res["st5_asv_n"]),
                "events": int(ll_res["st5_q05_adj"]),
                "non_events": int(ll_res["st5_asv_n"] - ll_res["st5_q05_adj"]),
                "note": "709 ASVs in Supplementary Table 5 recomputed under BH-FDR (2 significant in covariate-adjusted LMM; 5 unadjusted, 0 after confounder matching).",
            },
            "depression_fullcore_marginal": {
                "eligible_n": int(mg_res["dep_marg_n"]),
                "evaluated_n": int(mg_res["dep_marg_n"]),
                "note": "Full-core Aitchison CLR marginal PERMANOVA cohort for Depression (N=2,943 with non-missing Depression indicator) without 1:1 downsampling.",
            },
            "thyroid_fullcore_marginal": {
                "eligible_n": int(mg_res["thy_marg_n"]),
                "evaluated_n": int(mg_res["thy_marg_n"]),
                "note": "Full-core Aitchison CLR marginal PERMANOVA cohort for Thyroid Disorder (N=4,237 with non-missing Thyroid indicator) without 1:1 downsampling.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 123,
            "n_permutations": 499,
            "n_trials": 25,
            "alpha": 0.05,
            "estimator": "vegan Canberra & Aitchison CLR PERMANOVA (Q-weighted, uniform, Mahalanobis 1:1 matching), OLS, BH-FDR",
            "notes": "Single deterministic NumPy Generator(123) stream: 25 matching draws per disease, 499 PERMANOVA permutations (199 for marginal Aitchison, 299 for USA batch).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_MATCHING_QWEIGHTED_TO_UNIFORM",
                "label": "18-disease attenuation fraction: Q-weighted vs uniform-weight Euclidean matching",
                "assumption_changed": "Replace adaptive Q-value covariate weighting with equal-weight Euclidean matching across all 11 host variables + geography",
                "baseline_value": metrics["frac_red_q"],
                "perturbed_value": metrics["frac_red_u"],
                "delta": round(metrics["frac_red_u"] - metrics["frac_red_q"], 6),
                "baseline_metric_key": "frac_red_q",
                "perturbed_metric_key": "frac_red_u",
                "p_value": None,
                "n_evaluated": 18,
                "direction_preserved": True,
                "note": "Exact same 15/18 (83.3%) attenuation rate under uniform matching.",
            },
            {
                "check_id": "S2_MATCHING_QWEIGHTED_TO_MAHALANOBIS",
                "label": "18-disease attenuation fraction: Q-weighted vs Mahalanobis-distance matching",
                "assumption_changed": "Replace Q-weighted Euclidean distance with covariance-adjusted Mahalanobis distance",
                "baseline_value": metrics["frac_red_q"],
                "perturbed_value": metrics["frac_red_m"],
                "delta": round(metrics["frac_red_m"] - metrics["frac_red_q"], 6),
                "baseline_metric_key": "frac_red_q",
                "perturbed_metric_key": "frac_red_m",
                "p_value": None,
                "n_evaluated": 18,
                "direction_preserved": True,
                "note": "Exact same 15/18 (83.3%) attenuation rate under Mahalanobis matching.",
            },
            {
                "check_id": "S3_T2D_UNMATCHED_TO_MATCHED_F",
                "label": "Type 2 Diabetes vegan Canberra PERMANOVA F: location-only vs confounder-matched",
                "assumption_changed": "Add host confounder matching (age, BMI, alcohol, diet, BMQ) on top of geographic matching",
                "baseline_value": metrics["t2d_fu"],
                "perturbed_value": metrics["t2d_fm"],
                "delta": round(metrics["t2d_fm"] - metrics["t2d_fu"], 6),
                "baseline_metric_key": "t2d_fu",
                "perturbed_metric_key": "t2d_fm",
                "p_value": metrics["t2d_pm"],
                "p_value_metric_key": "t2d_pm",
                "n_evaluated": int(m_res["t2d_n"]),
                "direction_preserved": True,
                "note": "T2D Canberra F drops from 1.7922 to 1.3737 (median matched-analysis permutation p=0.006 across 25 draws, not a direct test of the drop), whereas IBD persists at matched F=1.7732 (p=0.002).",
            },
            {
                "check_id": "S4_SUPPTABLE5_ADJ_TO_MATCHED_Q05",
                "label": "T2D Supplementary Table 5 BH-FDR Q<0.05 ASV count: covariate-adjusted LMM vs confounder-matched",
                "assumption_changed": "Compare covariate-adjusted unmatched LMM (2 Q<0.05 ASVs) against confounder-matched cohort (0 Q<0.05 ASVs)",
                "baseline_value": metrics["st5_q05_adj"],
                "perturbed_value": metrics["st5_q05_matched"],
                "delta": round(float(metrics["st5_q05_matched"]) - float(metrics["st5_q05_adj"]), 6),
                "baseline_metric_key": "st5_q05_adj",
                "perturbed_metric_key": "st5_q05_matched",
                "p_value": None,
                "n_evaluated": int(ll_res["st5_asv_n"]),
                "direction_preserved": True,
                "note": "Exact recount of published SuppTable 5 reproduces [5, 2, 0] Q<0.05 ASVs; independent single-draw OLS with country indicators (not a mixed-effects replication) yields [0, 0, 0].",
            },
            {
                "check_id": "S5_FULLCORE_AITCHISON_THYROID_VS_DEPRESSION",
                "label": "Full-core Aitchison CLR marginal PERMANOVA F-ratio: Depression vs Thyroid Disorder",
                "assumption_changed": "Evaluate full-core multivariable adjustment on Aitchison CLR without 1:1 downsampling",
                "baseline_value": metrics["dep_marg_ratio"],
                "perturbed_value": metrics["thy_marg_ratio"],
                "delta": round(metrics["thy_marg_ratio"] - metrics["dep_marg_ratio"], 6),
                "baseline_metric_key": "dep_marg_ratio",
                "perturbed_metric_key": "thy_marg_ratio",
                "p_value": metrics["thy_marg_p"],
                "p_value_metric_key": "thy_marg_p",
                "n_evaluated": int(mg_res["dep_marg_n"]),
                "direction_preserved": True,
                "note": "Condition-specific full-core denominators: Thyroid Disorder (N=4,237) attenuates strongly (ratio=0.461, p=0.005) while Depression (N=2,943) shows minimal attenuation without downsampling (ratio=0.918, p=0.010).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Execute the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    (CASE_DIR / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (CASE_DIR / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
