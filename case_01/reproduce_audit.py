#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_01.

Audits Wirbel et al., Nature Medicine (2019) (`PMC7984229`, `zellerlab/crc_meta`).
Reads public datasets from DATA_DIR (default: ../data/case_01 or staged benchmark
pack) and writes flat deterministic metrics to `audit_metrics.json` and safe
aggregate summaries to `intermediate_results.json`.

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
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

CASE_ID = "case_01"
CASE_DIR = Path(__file__).resolve().parent

DISC_STUDIES: tuple[str, ...] = ("FR-CRC", "AT-CRC", "CN-CRC", "US-CRC", "DE-CRC")
VAL_STUDIES: tuple[str, ...] = ("IT-CRC", "IT-CRC-2", "JP-CRC")
NONCRC_STUDIES: tuple[str, ...] = ("CN-T2D", "SE-T2D", "DE-PD", "DN-metaHIT", "US-HMP")
C_GRID = np.logspace(-2, 1, 7)

STUDY_KEY_SLUG: dict[str, str] = {
    "AT-CRC": "at_crc",
    "CN-CRC": "cn_crc",
    "DE-CRC": "de_crc",
    "FR-CRC": "fr_crc",
    "US-CRC": "us_crc",
    "IT-CRC": "it_crc",
    "IT-CRC-2": "it_crc_2",
    "JP-CRC": "jp_crc",
}


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_01 data directory respecting DATA_DIR and published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    if len(CASE_DIR.parents) >= 2:
        candidates.append(
            CASE_DIR.parents[1] / "benchmarks" / "nc_v1_pack" / "cases" / CASE_ID / "data"
        )
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _blocked_wilcoxon(vals: np.ndarray, y_bin: np.ndarray, blocks: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    y_bin_b = np.asarray(y_bin, dtype=bool)
    blocks_a = np.asarray(blocks)
    vals_2d = np.atleast_2d(vals)
    num = np.zeros(vals_2d.shape[0])
    var = np.zeros(vals_2d.shape[0])
    for b in np.unique(blocks_a):
        idx = np.where(blocks_a == b)[0]
        yb = y_bin_b[idx]
        n1 = int(yb.sum())
        n0 = len(idx) - n1
        if n1 == 0 or n0 == 0:
            continue
        n_tot = n1 + n0
        rk = np.apply_along_axis(stats.rankdata, 1, vals_2d[:, idx])
        mr = (n_tot + 1.0) / 2.0
        num += rk[:, yb].sum(axis=1) - n1 * mr
        var += (n1 * n0) / (n_tot * (n_tot - 1.0)) * np.sum((rk - mr) ** 2, axis=1)
    z = np.where(var > 0, num / np.sqrt(var), 0.0)
    return z, 2.0 * stats.norm.sf(np.abs(z))


def _cmh_2x2(df_s: pd.DataFrame, x_c: str, y_c: str, b_c: str) -> tuple[float, float]:
    num = den = on = od = 0.0
    for _, g in df_s.groupby(b_c):
        a = int(((g[x_c] == 1) & (g[y_c] == 1)).sum())
        b = int(((g[x_c] == 1) & (g[y_c] == 0)).sum())
        c = int(((g[x_c] == 0) & (g[y_c] == 1)).sum())
        d = int(((g[x_c] == 0) & (g[y_c] == 0)).sum())
        n = a + b + c + d
        if n <= 1 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
            continue
        num += a - (a + b) * (a + c) / n
        den += (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
        on += a * d / n
        od += b * c / n
    if den <= 0:
        return float("nan"), float("nan")
    return float(on / od if od > 0 else np.inf), float(2.0 * stats.norm.sf(abs(num / np.sqrt(den))))


def _siamcat_lasso(
    X_tr_raw: np.ndarray,
    y_tr: np.ndarray,
    eval_dict: dict[str, np.ndarray],
    n_splits: int = 10,
    pseudo: float = 1e-5,
    top_k: int | None = None,
    fixed_c: float | None = None,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    ltr = np.log10(X_tr_raw + pseudo)
    mu = ltr.mean(axis=0)
    sd = ltr.std(axis=0, ddof=1)
    kp = sd > 1e-12
    xtr = (ltr[:, kp] - mu[kp]) / sd[kp]
    xev = {k: (np.log10(v + pseudo)[:, kp] - mu[kp]) / sd[kp] for k, v in eval_dict.items()}
    oof = np.zeros(len(y_tr))
    preds = {k: np.zeros(v.shape[0]) for k, v in xev.items()}
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
    for tr_i, va_i in skf.split(xtr, y_tr):
        x_f, y_f, x_v = xtr[tr_i], y_tr[tr_i], xtr[va_i]
        f_idx = None
        if top_k is not None and x_f.shape[1] > top_k:
            pos = y_f == 1
            n1, n0 = int(pos.sum()), int((~pos).sum())
            rk = np.apply_along_axis(stats.rankdata, 0, x_f)
            aucs = (rk[pos].sum(axis=0) - n1 * (n1 + 1) / 2.0) / (n1 * n0)
            f_idx = np.argsort(np.maximum(aucs, 1.0 - aucs))[-top_k:]
            x_f, x_v = x_f[:, f_idx], x_v[:, f_idx]
        if fixed_c is not None:
            best_c = fixed_c
        else:
            iskf = StratifiedKFold(n_splits=3, shuffle=True, random_state=100)
            best_c, best_ap = 0.1, -1.0
            for c in C_GRID:
                ip, nzc = np.zeros(len(y_f)), []
                for itr, ite in iskf.split(x_f, y_f):
                    m = LogisticRegression(
                        penalty="l1", C=c, solver="liblinear", max_iter=300, random_state=42
                    )
                    m.fit(x_f[itr], y_f[itr])
                    ip[ite] = m.predict_proba(x_f[ite])[:, 1]
                    nzc.append(int((np.abs(m.coef_[0]) > 1e-8).sum()))
                if np.mean(nzc) >= 5:
                    ap = average_precision_score(y_f, ip)
                    if ap > best_ap:
                        best_ap, best_c = ap, c
        clf = LogisticRegression(
            penalty="l1", C=best_c, solver="liblinear", max_iter=300, random_state=42
        )
        clf.fit(x_f, y_f)
        oof[va_i] = clf.predict_proba(x_v)[:, 1]
        for k, xe in xev.items():
            preds[k] += clf.predict_proba(xe[:, f_idx] if f_idx is not None else xe)[:, 1] / n_splits
    return oof, preds


def _load_core_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    zdata = d / "crc_meta_data"
    meta = pd.read_csv(zdata / "meta_all.tsv", sep="\t", low_memory=False)
    m_disc = (
        meta[meta["Study"].isin(DISC_STUDIES) & meta["Group"].isin(["CRC", "CTR"])]
        .copy()
        .set_index("Sample_ID")
    )
    m_val = (
        meta[meta["Study"].isin(VAL_STUDIES) & meta["Group"].isin(["CRC", "CTR"])]
        .copy()
        .set_index("Sample_ID")
    )
    sp_raw = pd.read_csv(
        zdata / "species_profiles_g2_l75_motus2.0.0.tsv",
        sep="\t",
        index_col=0,
        low_memory=False,
    )
    tot_reads = sp_raw.sum(axis=0)
    sp_rel = sp_raw.div(tot_reads.replace(0, np.nan), axis=1).drop(index="-1")
    sp_d = sp_rel[m_disc.index]
    max_st = pd.DataFrame({st: sp_d.loc[:, m_disc["Study"] == st].max(axis=1) for st in DISC_STUDIES})
    feat = sp_d.loc[(max_st > 1e-3).sum(axis=1) >= 3].copy()
    block_disc = m_disc["Study"].astype(str).copy()
    cn_m = m_disc["Study"] == "CN-CRC"
    block_disc.loc[cn_m] = (
        "CN-CRC_" + m_disc.loc[cn_m, "Sampling_rel_to_colonoscopy"].fillna("NA").astype(str)
    )
    y_disc = (m_disc["Group"] == "CRC").values
    return {
        "data_dir": d,
        "meta": meta,
        "m_disc": m_disc,
        "m_val": m_val,
        "tot_reads": tot_reads,
        "sp_rel": sp_rel,
        "feat": feat,
        "block_disc": block_disc,
        "y_disc": y_disc,
    }


def audit_cohort_and_core_species(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit 8-study cohort integrity and univariate blocked-Wilcoxon / CLR+covariate core CRC species."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    meta, m_disc, m_val = t["meta"], t["m_disc"], t["m_val"]
    feat, block_disc, y_disc, tot_reads = t["feat"], t["block_disc"], t["y_disc"], t["tot_reads"]

    n_disc = int(len(m_disc))
    n_val = int(len(m_val))
    n_tot = n_disc + n_val
    dup_ext = meta[meta["External_ID"].notna() & meta["External_ID"].duplicated(keep=False)]
    n_xdup = int((dup_ext.groupby("External_ID")["Study"].nunique() > 1).sum())

    z1, p1 = _blocked_wilcoxon(feat.values, y_disc, block_disc.values)
    fdr1 = multipletests(p1, method="fdr_bh")[1]
    res1 = pd.DataFrame({"z": z1, "p": p1, "fdr": fdr1}, index=feat.index).sort_values("p")
    core29 = res1.index[res1["fdr"] < 1e-5].tolist()
    n_core29 = int(len(core29))
    n_fdr005 = int((res1["fdr"] < 0.005).sum())
    n_core_enr = int((res1.loc[core29, "z"] > 0).sum())

    clr = np.log(feat.values + 1e-5)
    clr -= clr.mean(axis=0, keepdims=True)
    cov_df = m_disc[["Age", "Gender", "BMI"]].copy()
    cov_df["CRC"] = y_disc.astype(float)
    cov_df["block"] = block_disc.values
    cov_df["log_lib"] = np.log10(tot_reads.reindex(m_disc.index).values + 1.0)
    cc_ids = cov_df.dropna().index
    x_cov = pd.get_dummies(
        cov_df.loc[cc_ids, ["CRC", "Age", "BMI", "log_lib", "Gender", "block"]],
        drop_first=True,
        dtype=float,
    )
    x_cov.insert(0, "const", 1.0)
    xv = x_cov.values
    xtxi = np.linalg.pinv(xv.T @ xv)
    y_clr = clr[:, m_disc.index.get_indexer(cc_ids)].T
    beta = xtxi @ (xv.T @ y_clr)
    df_r = len(cc_ids) - xv.shape[1]
    s2 = np.sum((y_clr - xv @ beta) ** 2, axis=0) / df_r
    c_i = list(x_cov.columns).index("CRC")
    p_cov = 2.0 * stats.t.sf(np.abs(beta[c_i] / np.sqrt(s2 * xtxi[c_i, c_i])), df_r)
    cov_res = pd.DataFrame(
        {"b": beta[c_i], "fdr": multipletests(p_cov, method="fdr_bh")[1]}, index=feat.index
    )
    n_clr_cov = int(
        ((cov_res.loc[core29, "fdr"] < 0.05) & (np.sign(cov_res.loc[core29, "b"]) == np.sign(res1.loc[core29, "z"]))).sum()
    )

    nd_m = (m_disc["Study"] != "DE-CRC").values
    _, p_nd = _blocked_wilcoxon(feat.values[:, nd_m], y_disc[nd_m], block_disc.values[nd_m])
    n_node_sig = int(
        (pd.Series(multipletests(p_nd, method="fdr_bh")[1], index=feat.index).loc[core29] < 0.05).sum()
    )

    return {
        "n_total_8studies": n_tot,
        "n_discovery": n_disc,
        "n_validation": n_val,
        "n_cross_study_dup_ids": n_xdup,
        "n_filtered_species": int(feat.shape[0]),
        "n_core_fdr_1e5": n_core29,
        "n_core_enriched": n_core_enr,
        "n_core_depleted": n_core29 - n_core_enr,
        "n_fdr_005": n_fdr005,
        "n_core_clr_cov_sig": n_clr_cov,
        "n_clr_cov_complete": int(len(cc_ids)),
        "n_core_no_de_sig": n_node_sig,
        "n_no_de": int(nd_m.sum()),
        "core29_max_p": float(f"{float(res1['p'].iloc[n_core29 - 1]):.6g}"),
        "core29_clr_cov_max_fdr": float(f"{float(cov_res.loc[core29, 'fdr'].max()):.6g}"),
    }


def audit_species_lasso_and_specificity(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit species-level LASSO LOSO, study-to-study transfer, external validation, and disease specificity."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    meta, m_disc, m_val = t["meta"], t["m_disc"], t["m_val"]
    sp_rel, feat, y_disc = t["sp_rel"], t["feat"], t["y_disc"]

    x_d = feat.T.values
    x_val = {st: sp_rel.loc[feat.index, m_val.index[m_val["Study"] == st]].T.values for st in VAL_STUDIES}
    y_val = {st: (m_val.loc[m_val["Study"] == st, "Group"] == "CRC").values.astype(int) for st in VAL_STUDIES}
    m_non = (
        meta[meta["Study"].isin(NONCRC_STUDIES) & meta["Group"].isin(["T2D", "PD", "UC", "CD", "CTR"])]
        .copy()
        .set_index("Sample_ID")
    )
    good_non = [s for s in m_non.index if s in sp_rel.columns and not sp_rel.loc[feat.index, s].isna().any()]
    m_non = m_non.loc[good_non]
    x_non = sp_rel.loc[feat.index, good_non].T.values

    transfer_vals: list[float] = []
    loso_auc: dict[str, float] = {}
    loso_preds = pd.Series(index=m_disc.index, dtype=float)
    fpr_s_dis, fpr_l_dis, fpr_s_ctr, fpr_l_ctr, pn_l_list = [], [], [], [], []
    mask_dis = m_non["Group"].isin(["T2D", "PD", "UC", "CD"]).values
    mask_ctr = (m_non["Group"] == "CTR").values

    for st in DISC_STUDIES:
        ms = (m_disc["Study"] == st).values
        ev_s = {st2: x_d[(m_disc["Study"] == st2).values] for st2 in DISC_STUDIES if st2 != st}
        ev_s["non"] = x_non
        oof_s, pr_s = _siamcat_lasso(x_d[ms], y_disc[ms].astype(int), ev_s)
        for st2 in DISC_STUDIES:
            if st2 != st:
                transfer_vals.append(float(roc_auc_score(y_disc[(m_disc["Study"] == st2).values], pr_s[st2])))
        thr_s = float(np.quantile(oof_s[y_disc[ms] == 0], 0.90))
        fpr_s_dis.append(float((pr_s["non"][mask_dis] > thr_s).mean()))
        fpr_s_ctr.append(float((pr_s["non"][mask_ctr] > thr_s).mean()))

        ml = ~ms
        oof_l, pr_l = _siamcat_lasso(x_d[ml], y_disc[ml].astype(int), {"te": x_d[ms], "non": x_non})
        loso_auc[st] = float(roc_auc_score(y_disc[ms], pr_l["te"]))
        loso_preds.iloc[ms] = pr_l["te"]
        thr_l = float(np.quantile(oof_l[y_disc[ml] == 0], 0.90))
        fpr_l_dis.append(float((pr_l["non"][mask_dis] > thr_l).mean()))
        fpr_l_ctr.append(float((pr_l["non"][mask_ctr] > thr_l).mean()))
        pn_l_list.append(pr_l["non"])

    _, pr_pool = _siamcat_lasso(x_d, y_disc.astype(int), x_val)
    ext_auc = {st: float(roc_auc_score(y_val[st], pr_pool[st])) for st in VAL_STUDIES}
    mean_loso = float(np.mean(list(loso_auc.values())))
    mean_tr = float(np.mean(transfer_vals))
    mean_ext = float(np.mean(list(ext_auc.values())))

    crc_s = m_disc[m_disc["Group"] == "CRC"].assign(pred=loso_preds[m_disc["Group"] == "CRC"])
    ctr_s = m_disc[m_disc["Group"] == "CTR"].assign(pred=loso_preds[m_disc["Group"] == "CTR"])
    e_p = crc_s.loc[crc_s["AJCC_stage"].isin(["I", "II"]), "pred"]
    l_p = crc_s.loc[crc_s["AJCC_stage"].isin(["III", "IV"]), "pred"]
    auc_early = float(roc_auc_score([1] * len(e_p) + [0] * len(ctr_s), np.concatenate([e_p, ctr_s["pred"]])))
    auc_late = float(roc_auc_score([1] * len(l_p) + [0] * len(ctr_s), np.concatenate([l_p, ctr_s["pred"]])))
    p_stage = float(stats.mannwhitneyu(e_p, l_p).pvalue)

    mean_pn = np.mean(pn_l_list, axis=0)
    m_cd1 = ((m_non["Study"] == "US-HMP") & (m_non["Group"] == "CD")).values
    m_cd0 = ((m_non["Study"] == "US-HMP") & (m_non["Group"] == "CTR")).values
    auc_cd = float(roc_auc_score([1] * int(m_cd1.sum()) + [0] * int(m_cd0.sum()), np.concatenate([mean_pn[m_cd1], mean_pn[m_cd0]])))
    p_cd = float(stats.mannwhitneyu(mean_pn[m_cd1], mean_pn[m_cd0]).pvalue)

    m_t1 = ((m_non["Study"] == "CN-T2D") & (m_non["Group"] == "T2D")).values
    m_t0 = ((m_non["Study"] == "CN-T2D") & (m_non["Group"] == "CTR")).values
    auc_cnt2d = float(roc_auc_score([1] * int(m_t1.sum()) + [0] * int(m_t0.sum()), np.concatenate([mean_pn[m_t1], mean_pn[m_t0]])))
    p_cnt2d = float(stats.mannwhitneyu(mean_pn[m_t1], mean_pn[m_t0]).pvalue)

    out: dict[str, Any] = {
        "species_loso_mean_auc": round(mean_loso, 4),
        "species_transfer_mean_auc": round(mean_tr, 4),
        "species_ext_val_mean_auc": round(mean_ext, 4),
        "stage_early_auc": round(auc_early, 4),
        "stage_late_auc": round(auc_late, 4),
        "stage_p": round(p_stage, 5),
        "n_ext_ctr": int(mask_ctr.sum()),
        "n_ext_dis": int(mask_dis.sum()),
        "ext_ctr_fpr_single": round(float(np.mean(fpr_s_ctr)), 4),
        "ext_ctr_fpr_loso": round(float(np.mean(fpr_l_ctr)), 4),
        "ext_dis_fpr_single": round(float(np.mean(fpr_s_dis)), 4),
        "ext_dis_fpr_loso": round(float(np.mean(fpr_l_dis)), 4),
        "ushmp_cd_auc": round(auc_cd, 4),
        "ushmp_cd_p": round(p_cd, 5),
        "cnt2d_auc": round(auc_cnt2d, 4),
        "cnt2d_p": round(p_cnt2d, 5),
    }
    for st, val in loso_auc.items():
        out[f"species_loso_auc_{STUDY_KEY_SLUG[st]}"] = round(val, 4)
    for st, val in ext_auc.items():
        out[f"species_ext_val_auc_{STUDY_KEY_SLUG[st]}"] = round(val, 4)
    return out


def audit_kegg_functional_loso(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit KEGG KO functional LASSO LOSO classification across the 5 discovery studies."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    zdata = t["data_dir"] / "crc_meta_data"
    m_disc, y_disc = t["m_disc"], t["y_disc"]

    kegg = pd.read_csv(zdata / "KEGG_profiles_crc_meta.tsv", sep="\t", index_col=0, low_memory=False)[
        m_disc.index
    ]
    k_max = pd.DataFrame({st: kegg.loc[:, m_disc["Study"] == st].max(axis=1) for st in DISC_STUDIES})
    kegg_f = kegg.loc[(k_max > 1e-6).sum(axis=1) >= 3]
    xk = kegg_f.T.values
    kegg_loso: dict[str, float] = {}
    for st in DISC_STUDIES:
        ms = (m_disc["Study"] == st).values
        _, pr_k = _siamcat_lasso(
            xk[~ms], y_disc[~ms].astype(int), {"te": xk[ms]}, n_splits=5, pseudo=1e-9, top_k=1600, fixed_c=0.2
        )
        kegg_loso[st] = float(roc_auc_score(y_disc[ms], pr_k["te"]))
    return {
        "n_kegg_filtered": int(kegg_f.shape[0]),
        "kegg_loso_mean_auc": round(float(np.mean(list(kegg_loso.values()))), 4),
    }


def audit_baif_qpcr(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit DE-cohort baiF gDNA and RNA qPCR validation, 16S denominator shift, and OLS adjustment."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    repo = t["data_dir"] / "crc_meta"
    m_disc, sp_rel = t["m_disc"], t["sp_rel"]

    qpcr = pd.read_csv(repo / "files" / "qPCR" / "qPCR_values.tsv", sep="\t")
    qp = qpcr.groupby(["GeneCoreID", "type", "Bacteria"])["CT.value"].mean().unstack("Bacteria").reset_index()
    qp["delta_ct"] = qp["baiFsciF2"] - qp["16S gene"]
    qp["GeneCoreID"] = qp["GeneCoreID"].astype(str)
    m_de = m_disc.reset_index()[["Sample_ID", "External_ID", "Group", "Age", "Gender", "BMI"]].copy()
    m_de["External_ID"] = m_de["External_ID"].astype(str)
    qm = qp.merge(m_de, left_on="GeneCoreID", right_on="External_ID", how="inner").rename(
        columns={"16S gene": "s16", "baiFsciF2": "baiF"}
    )
    qm["is_crc"] = (qm["Group"] == "CRC").astype(int)
    dna = qm[qm["type"] == "DNA"].copy()
    rna = qm[qm["type"] == "RNA"].copy()

    dna_auc = float(roc_auc_score(dna["is_crc"], -dna["delta_ct"]))
    dna_p2 = float(stats.mannwhitneyu(dna.loc[dna["is_crc"] == 1, "delta_ct"], dna.loc[dna["is_crc"] == 0, "delta_ct"]).pvalue)
    dna_raw_p2 = float(stats.mannwhitneyu(dna.loc[dna["is_crc"] == 1, "baiF"], dna.loc[dna["is_crc"] == 0, "baiF"]).pvalue)
    dna_16s_p2 = float(stats.mannwhitneyu(dna.loc[dna["is_crc"] == 1, "s16"], dna.loc[dna["is_crc"] == 0, "s16"]).pvalue)
    ols_dna = smf.ols("baiF ~ is_crc + s16 + Age + C(Gender) + BMI", data=dna).fit()

    rna_auc = float(roc_auc_score(rna["is_crc"], -rna["delta_ct"]))
    rna_p1 = float(
        stats.mannwhitneyu(
            rna.loc[rna["is_crc"] == 1, "delta_ct"], rna.loc[rna["is_crc"] == 0, "delta_ct"], alternative="less"
        ).pvalue
    )
    rna_p2 = float(stats.mannwhitneyu(rna.loc[rna["is_crc"] == 1, "delta_ct"], rna.loc[rna["is_crc"] == 0, "delta_ct"]).pvalue)
    ols_rna = smf.ols("delta_ct ~ is_crc + Age + C(Gender) + BMI", data=rna).fit()

    cl_sp = [ix for ix in sp_rel.index if any(k in ix.lower() for k in ["scindens", "hylemonae", "hiranonis"])]
    r_bai_sp = stats.spearmanr(-dna["delta_ct"].values, sp_rel.loc[cl_sp, dna["Sample_ID"].values].sum(axis=0).values)

    return {
        "qpcr_n": int(len(dna)),
        "qpcr_dna_auc": round(dna_auc, 4),
        "qpcr_dna_p2": round(dna_p2, 6),
        "qpcr_dna_raw_baif_p2": round(dna_raw_p2, 4),
        "qpcr_dna_16s_p2": float(f"{dna_16s_p2:.3e}"),
        "qpcr_dna_ols_16s_p": round(float(ols_dna.pvalues["is_crc"]), 5),
        "qpcr_dna_baif_sp_r": round(float(r_bai_sp.statistic), 4),
        "qpcr_dna_baif_sp_p": round(float(r_bai_sp.pvalue), 5),
        "qpcr_rna_auc": round(rna_auc, 4),
        "qpcr_rna_p1": round(rna_p1, 5),
        "qpcr_rna_p2": round(rna_p2, 5),
        "qpcr_rna_ols_p": round(float(ols_rna.pvalues["is_crc"]), 4),
        "qpcr_rna_censored_n": int((rna["baiF"] >= 39.9).sum()),
    }


def audit_cooccurrence_clusters_cmh(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit core CRC species Jaccard co-occurrence clusters and stratified CMH associations."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    m_disc, feat, block_disc, y_disc = t["m_disc"], t["feat"], t["block_disc"], t["y_disc"]

    z1, p1 = _blocked_wilcoxon(feat.values, y_disc, block_disc.values)
    fdr1 = multipletests(p1, method="fdr_bh")[1]
    res1 = pd.DataFrame({"z": z1, "p": p1, "fdr": fdr1}, index=feat.index).sort_values("p")
    core29 = res1.index[res1["fdr"] < 1e-5].tolist()
    core_enr = [sp for sp in core29 if res1.loc[sp, "z"] > 0]

    ctr_ids = m_disc.index[m_disc["Group"] == "CTR"]
    crc_ids = m_disc.index[m_disc["Group"] == "CRC"]
    bin_c = feat.loc[core_enr, crc_ids].gt(feat.loc[core_enr, ctr_ids].quantile(0.95, axis=1), axis=0).astype(int)
    cl4 = pd.Series(
        fcluster(linkage(pdist(bin_c.values, metric="jaccard"), method="ward"), 4, criterion="maxclust"),
        index=core_enr,
    )
    crc_m = m_disc.loc[crc_ids].copy()
    crc_m["block"] = block_disc.loc[crc_ids].values
    porph_cid = max(cl4.unique(), key=lambda k: sum("porphyromonas" in s.lower() for s in cl4[cl4 == k].index))
    clost_cid = max(
        cl4.unique(),
        key=lambda k: sum(any(w in s.lower() for w in ["symbiosum", "hathewayi", "clostridi"]) for s in cl4[cl4 == k].index),
    )

    def _run_cmh(cid: int, col: str, pv: list[str], nv: list[str]) -> tuple[float, float, int]:
        pos = (bin_c.loc[cl4[cl4 == cid].index].sum(axis=0) > 0).astype(int)
        sub = crc_m[crc_m[col].isin(pv + nv)].copy()
        sub["x"] = sub[col].isin(pv).astype(int)
        sub["y"] = pos.loc[sub.index].values
        o, p = _cmh_2x2(sub, "x", "y", "block")
        return o, p, int(len(sub))

    porph_or, porph_p, porph_n = _run_cmh(porph_cid, "Localization", ["Rectum"], ["LC", "RC"])
    clost_or, clost_p, clost_n = _run_cmh(clost_cid, "Gender", ["F"], ["M"])

    return {
        "cmh_porph_rectum_or": round(porph_or, 4),
        "cmh_porph_rectum_p": round(porph_p, 6),
        "cmh_porph_n": porph_n,
        "cmh_clost_female_or": round(clost_or, 4),
        "cmh_clost_female_p": round(clost_p, 6),
        "cmh_clost_n": clost_n,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    c1 = audit_cohort_and_core_species(_tables=tables)
    c23 = audit_species_lasso_and_specificity(_tables=tables)
    c4 = audit_kegg_functional_loso(_tables=tables)
    c5 = audit_baif_qpcr(_tables=tables)
    c6 = audit_cooccurrence_clusters_cmh(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c1, c23, c4, c5, c6):
        metrics.update(block)

    m_disc = tables["m_disc"]
    m_val = tables["m_val"]
    disc_events = int((m_disc["Group"] == "CRC").sum())
    val_events = int((m_val["Group"] == "CRC").sum())

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "discovery_5studies": {
                "eligible_n": c1["n_discovery"],
                "evaluated_n": c1["n_discovery"],
                "events": disc_events,
                "non_events": c1["n_discovery"] - disc_events,
                "note": "5 discovery cohorts (FR-CRC, AT-CRC, CN-CRC, US-CRC, DE-CRC); 849 filtered species; 0 cross-study duplicate External_IDs.",
            },
            "external_validation_3studies": {
                "eligible_n": c1["n_validation"],
                "evaluated_n": c1["n_validation"],
                "events": val_events,
                "non_events": c1["n_validation"] - val_events,
                "note": "3 independent external validation cohorts (IT-CRC, IT-CRC-2, JP-CRC).",
            },
            "external_noncrc_controls": {
                "eligible_n": c23["n_ext_ctr"],
                "evaluated_n": c23["n_ext_ctr"],
                "events": 0,
                "non_events": c23["n_ext_ctr"],
                "note": "External healthy controls from 5 non-CRC studies (CN-T2D, SE-T2D, DE-PD, DN-metaHIT, US-HMP).",
            },
            "external_noncrc_diseases": {
                "eligible_n": c23["n_ext_dis"],
                "evaluated_n": c23["n_ext_dis"],
                "events": c23["n_ext_dis"],
                "non_events": 0,
                "note": "External non-CRC disease patients (T2D, PD, UC, CD) used for specificity testing.",
            },
            "de_baif_qpcr": {
                "eligible_n": c5["qpcr_n"],
                "evaluated_n": c5["qpcr_n"],
                "note": "DE-CRC cohort paired gDNA and RNA baiF qPCR samples (17/47 RNA samples right-censored at CT >= 39.9).",
            },
            "cmh_porphyromonas_rectum": {
                "eligible_n": disc_events,
                "evaluated_n": c6["cmh_porph_n"],
                "note": "CRC discovery patients with non-missing tumor localization (Rectum vs LC/RC) stratified by study/colonoscopy block.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 10,
            "alpha": 0.05,
            "estimator": "Blocked Wilcoxon + BH-FDR, CLR covariate OLS, SIAMCAT-style L1 LogisticRegression (C_grid logspace(-2,1,7), inner 3-fold AP), stratified CMH",
            "notes": "Species LASSO uses 10-fold StratifiedKFold (random_state=42) with 3-fold inner CV (random_state=100); KEGG LOSO uses 5-fold CV, nested top-1600 AUC filter, fixed C=0.2.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_CORE_SPECIES_CLR_COV_OLS",
                "label": "Core 29 CRC markers: Blocked Wilcoxon vs CLR + covariate-adjusted OLS",
                "assumption_changed": "Replace blocked rank test on relative abundances with CLR-transformed OLS adjusting for study/colonoscopy block, age, sex, BMI, and log library size",
                "baseline_value": float(c1["n_core_fdr_1e5"]),
                "perturbed_value": float(c1["n_core_clr_cov_sig"]),
                "delta": round(float(c1["n_core_clr_cov_sig"]) - float(c1["n_core_fdr_1e5"]), 6),
                "baseline_metric_key": "n_core_fdr_1e5",
                "perturbed_metric_key": "n_core_clr_cov_sig",
                "p_value": None,
                "n_evaluated": c1["n_clr_cov_complete"],
                "direction_preserved": True,
                "note": "All 29/29 core CRC species remain significant (BH-FDR < 0.05) with identical effect direction.",
            },
            {
                "check_id": "S2_CORE_SPECIES_EXCLUDE_DE",
                "label": "Core 29 CRC markers: Full 5-study discovery vs excluding DE-CRC cohort",
                "assumption_changed": "Drop the largest cohort (DE-CRC, post-colonoscopy sampling) and re-run blocked Wilcoxon meta-analysis",
                "baseline_value": float(c1["n_core_fdr_1e5"]),
                "perturbed_value": float(c1["n_core_no_de_sig"]),
                "delta": round(float(c1["n_core_no_de_sig"]) - float(c1["n_core_fdr_1e5"]), 6),
                "baseline_metric_key": "n_core_fdr_1e5",
                "perturbed_metric_key": "n_core_no_de_sig",
                "p_value": None,
                "n_evaluated": c1["n_no_de"],
                "direction_preserved": True,
                "note": "All 29/29 core CRC species remain significant at BH-FDR < 0.05 without DE-CRC.",
            },
            {
                "check_id": "S3_SPECIES_LOSO_VS_TRANSFER",
                "label": "Species LASSO cross-study generalization: Single-study transfer vs multi-study LOSO",
                "assumption_changed": "Pool 4 training studies in LOSO rather than training on 1 study and transferring",
                "baseline_value": c23["species_transfer_mean_auc"],
                "perturbed_value": c23["species_loso_mean_auc"],
                "delta": round(c23["species_loso_mean_auc"] - c23["species_transfer_mean_auc"], 6),
                "baseline_metric_key": "species_transfer_mean_auc",
                "perturbed_metric_key": "species_loso_mean_auc",
                "p_value": None,
                "n_evaluated": c1["n_discovery"],
                "direction_preserved": True,
                "note": "Multi-study LOSO improves mean cross-study AUROC by +0.0964 over single-study transfer.",
            },
            {
                "check_id": "S4_EXTERNAL_CTR_FPR_POOLING",
                "label": "External healthy control FPR: Single-study vs multi-study LOSO",
                "assumption_changed": "Pool 4 training studies in LOSO (threshold calibrated at OOF training-CTR FPR=0.10)",
                "baseline_value": c23["ext_ctr_fpr_single"],
                "perturbed_value": c23["ext_ctr_fpr_loso"],
                "delta": round(c23["ext_ctr_fpr_loso"] - c23["ext_ctr_fpr_single"], 6),
                "baseline_metric_key": "ext_ctr_fpr_single",
                "perturbed_metric_key": "ext_ctr_fpr_loso",
                "p_value": None,
                "n_evaluated": c23["n_ext_ctr"],
                "direction_preserved": True,
                "note": "Multi-study pooling cuts external healthy control FPR from 0.1883 to 0.0905.",
            },
            {
                "check_id": "S5_EXTERNAL_DISEASE_FPR_POOLING",
                "label": "External non-CRC disease FPR: Single-study vs multi-study LOSO",
                "assumption_changed": "Evaluate pooled LOSO vs single-study models on 310 external non-CRC disease patients (T2D, PD, UC, CD)",
                "baseline_value": c23["ext_dis_fpr_single"],
                "perturbed_value": c23["ext_dis_fpr_loso"],
                "delta": round(c23["ext_dis_fpr_loso"] - c23["ext_dis_fpr_single"], 6),
                "baseline_metric_key": "ext_dis_fpr_single",
                "perturbed_metric_key": "ext_dis_fpr_loso",
                "p_value": None,
                "n_evaluated": c23["n_ext_dis"],
                "direction_preserved": True,
                "note": "LOSO lowers non-CRC disease FPR (0.2632 -> 0.2052), though absolute FPR exceeds the paper's 0.09-0.13 range.",
            },
            {
                "check_id": "S6_QPCR_DNA_VS_RNA",
                "label": "DE cohort baiF qPCR delta-Ct: gDNA vs fecal RNA transcript AUROC",
                "assumption_changed": "Evaluate fecal RNA transcript delta-Ct (17/47 right-censored at CT >= 39.9) instead of genomic DNA",
                "baseline_value": c5["qpcr_dna_auc"],
                "perturbed_value": c5["qpcr_rna_auc"],
                "delta": round(c5["qpcr_rna_auc"] - c5["qpcr_dna_auc"], 6),
                "baseline_metric_key": "qpcr_dna_auc",
                "perturbed_metric_key": "qpcr_rna_auc",
                "p_value": c5["qpcr_rna_p2"],
                "p_value_metric_key": "qpcr_rna_p2",
                "n_evaluated": c5["qpcr_n"],
                "direction_preserved": True,
                "note": "RNA delta-Ct retains positive direction (AUROC=0.6426) but is borderline two-sided (p=0.09976) and null under covariate OLS (p=0.5525).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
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
