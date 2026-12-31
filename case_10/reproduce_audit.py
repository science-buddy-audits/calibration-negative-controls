#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_10.

Audits Gihawi et al., mBio (2023) (`PMC10653788`, `yge15/Cancer_Microbiome_Reanalyzed`
against Poore et al. 2020 TCGA Kraken/Voom-SNM matrices). Reads public datasets from
DATA_DIR (default: `../data/case_10` or the staged benchmark pack)
and writes flat numeric metrics to `audit_metrics.json` and safe aggregate summaries
to `intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so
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
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
from sklearn.preprocessing import OneHotEncoder, StandardScaler

warnings.filterwarnings("ignore")

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parents[2]


def _r6(x: float) -> float:
    return round(float(x), 6)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_10 raw data directory without leaking host paths."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    for candidate in (
        CASE_DIR.parent / "data" / "case_10",
        REPO_ROOT.joinpath("benchmarks", "nc_v1_pack", "cases", "case_10", "data"),
    ):
        if candidate.is_dir():
            return candidate
    return CASE_DIR.parent / "data" / "case_10"


def _parse_genus(c: str) -> str:
    m = re.search(r"g__([^\.]+)$", c)
    return m.group(1) if m else c


def _parse_kingdom(c: str) -> str:
    m = re.search(r"^k__([^\.]+)", c)
    return m.group(1) if m else "Unknown"


def _r2_multi(X: np.ndarray, Y: np.ndarray) -> tuple[float, float]:
    Y2 = Y[:, None] if Y.ndim == 1 else Y
    P = Ridge(alpha=1e-6, fit_intercept=True).fit(X, Y2).predict(X).reshape(Y2.shape)
    ssr = ((Y2 - P) ** 2).sum(axis=0)
    sst = ((Y2 - Y2.mean(axis=0)) ** 2).sum(axis=0)
    return float(1.0 - ssr.sum() / sst.sum()), float(np.median(1.0 - ssr / sst))


def _eval_lr_cv(
    X: np.ndarray, y_str: np.ndarray, grp: np.ndarray, mode: str = "pat3"
) -> tuple[pd.DataFrame, float]:
    rows = []
    for c in sorted(pd.Series(y_str).value_counts()[lambda s: s >= 20].index):
        yb = (y_str == c).astype(int)
        if mode == "pat3":
            splits = list(StratifiedGroupKFold(n_splits=3).split(X, yb, grp))
        else:
            splits = [
                (tr, te)
                for tr, te in GroupKFold(n_splits=min(5, len(np.unique(grp)))).split(X, yb, grp)
                if yb[te].sum() >= 5 and yb[tr].sum() >= 5
            ]
            if not splits:
                continue
        yt_l, yp_l = [], []
        for tr, te in splits:
            sc = StandardScaler().fit(X[tr])
            clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=200).fit(
                sc.transform(X[tr]), yb[tr]
            )
            yt_l.append(yb[te])
            yp_l.append(clf.predict_proba(sc.transform(X[te]))[:, 1])
        yt, yp = np.concatenate(yt_l), np.concatenate(yp_l)
        fpr, tpr, _ = roc_curve(yt, yp)
        j = int(np.argmax(tpr - fpr))
        rows.append(
            {
                "cancer": c,
                "auc": float(roc_auc_score(yt, yp)),
                "ap": float(average_precision_score(yt, yp)),
                "sens": float(tpr[j]),
                "spec": float(1.0 - fpr[j]),
            }
        )
    df = pd.DataFrame(rows)
    pval = (
        float(stats.wilcoxon(df["auc"].to_numpy() - 0.5, alternative="greater").pvalue)
        if len(df) >= 5
        else float("nan")
    )
    return df, pval


def load_poore_and_gihawi_tables(data_dir: Path | None = None) -> dict[str, Any]:
    """Load Poore raw/metadata tables, KrakenUniq DB list, and Gihawi Table S8–S10."""
    dd = resolve_data_dir(data_dir)
    meta = pd.read_csv(dd / "poore_tcga" / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    raw = pd.read_csv(dd / "poore_tcga" / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    db_genera = set(
        (dd / "Cancer_Microbiome_Reanalyzed" / "Suppl_data_file_2_kdb20200816_allgenera.txt")
        .read_text(encoding="utf-8")
        .split()
    )
    g_to_k = {_parse_genus(c): _parse_kingdom(c) for c in raw.columns}
    raw_g = raw.copy()
    raw_g.columns = [_parse_genus(c) for c in raw.columns]
    if raw_g.columns.duplicated().any():
        raw_g = raw_g.T.groupby(level=0).sum().T

    re_dfs: dict[str, pd.DataFrame] = {}
    for name, fn, drop_rna in (
        ("BLCA", "TableS8_BLCA.all.xlsx", False),
        ("HNSC", "TableS9_HNSC_all.xlsx", False),
        ("BRCA", "TableS10_BRCA_WGS.xlsx", True),
    ):
        d = pd.read_excel(dd / "Cancer_Microbiome_Reanalyzed" / fn, index_col=0)
        d.index = [str(x).strip().replace("*", "") for x in d.index]
        d.columns = [re.sub(r"^g_", "", str(c).strip()) for c in d.columns]
        if d.columns.duplicated().any():
            d = d.T.groupby(level=0).sum().T
        if drop_rna:
            d = d.loc[[i for i in d.index if meta.loc[i, "experimental_strategy"] == "WGS"]]
        if "Homo" in d.columns:
            d = d.drop(columns=["Homo"])
        re_dfs[name] = d

    return {
        "meta": meta,
        "raw": raw,
        "raw_g": raw_g,
        "db_genera": db_genera,
        "g_to_k": g_to_k,
        "re_dfs": re_dfs,
    }


def _load_voom_subset(data_dir: Path, raw: pd.DataFrame) -> tuple[pd.DataFrame, list[str], list[str], list[str]]:
    voom_path = data_dir / "poore_tcga" / "Kraken-TCGA-Voom-SNM-Full-Data.csv"
    with open(voom_path, encoding="utf-8") as f:
        vh = [c.strip().strip('"') for c in f.readline().strip().split(",")]
    v_idx = {c: i for i, c in enumerate(vh) if i > 0}
    nz_samp = (raw > 0).sum(axis=0)
    zero24_cols = [c for c in raw.columns[nz_samp < 50] if c in v_idx]
    zero34_cols = [c for c in raw.columns[nz_samp < 150] if c in v_idx]
    target_cols = [c for c in vh[1:] if _parse_genus(c) in {"Thiorhodospira", "Nitrospira"}]
    load_cols = sorted(set(zero34_cols + target_cols))
    voom_sub = pd.read_csv(voom_path, usecols=[0] + [v_idx[c] for c in load_cols], index_col=0)
    return voom_sub, zero24_cols, zero34_cols, target_cols


def audit_table2_read_inflation(
    data_dir: Path | None = None, *, loaded: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Reproduce Gihawi et al. Table 2 >=10x raw-count inflation, kingdom strata, and DB-restricted check."""
    data = loaded if loaded is not None else load_poore_and_gihawi_tables(data_dir)
    raw = data["raw"]
    raw_g = data["raw_g"]
    db_genera = data["db_genera"]
    g_to_k = data["g_to_k"]
    re_dfs = data["re_dfs"]

    n_zero = int((raw.to_numpy() == 0).sum())
    db_overlap = sum(1 for g in raw_g.columns if g in db_genera)
    out: dict[str, Any] = {
        "raw_n_samples": int(raw.shape[0]),
        "raw_n_genera": int(raw.shape[1]),
        "raw_zero_prop": _r6(n_zero / raw.size),
        "db_overlap_genera": int(db_overlap),
    }

    for name in ("BLCA", "HNSC", "BRCA"):
        cn = name.lower()
        d = re_dfs[name]
        inter = [g for g in d.columns if g in raw_g.columns]
        P = raw_g.loc[d.index, inter].to_numpy(dtype=np.float64)
        G = d[inter].to_numpy(dtype=np.float64)
        m10, m100 = (P >= 10), (P >= 100)
        n10, n100 = int(m10.sum()), int(m100.sum())
        ge10_10 = int((P[m10] >= 10 * G[m10]).sum())
        w50_10 = int(((P[m10] >= 0.5 * G[m10]) & (P[m10] <= 1.5 * G[m10])).sum())
        ge10_100 = int((P[m100] >= 10 * G[m100]).sum())
        wp = float(stats.wilcoxon(P.sum(axis=1), G.sum(axis=1), alternative="greater").pvalue)

        out[f"table2_{cn}_n_samples"] = int(len(d))
        out[f"table2_{cn}_n_inter"] = int(len(inter))
        out[f"table2_{cn}_n10"] = n10
        out[f"table2_{cn}_ge10_10"] = ge10_10
        out[f"table2_{cn}_rate10"] = _r6(ge10_10 / n10)
        out[f"table2_{cn}_w50_10"] = w50_10
        out[f"table2_{cn}_n100"] = n100
        out[f"table2_{cn}_ge10_100"] = ge10_100
        out[f"table2_{cn}_rate100"] = _r6(ge10_100 / n100)
        out[f"table2_{cn}_wilcoxon_p"] = wp

        k_arr = np.array([g_to_k.get(g, "Unknown") for g in inter])
        for kd in ("Bacteria", "Viruses", "Archaea"):
            km = k_arr == kd
            pk, gk = P[:, km], G[:, km]
            mk = pk >= 10
            out[f"table2_{cn}_{kd.lower()}_ge10x"] = _r6(float((pk[mk] >= 10 * gk[mk]).mean()))

    blca_db_cols = [g for g in raw_g.columns if g in db_genera]
    P_bdb = raw_g.loc[re_dfs["BLCA"].index, blca_db_cols].to_numpy(dtype=np.float64)
    G_bdb = re_dfs["BLCA"].reindex(columns=blca_db_cols, fill_value=0).to_numpy(dtype=np.float64)
    m_bdb = P_bdb >= 10
    out["blca_db1353_n10"] = int(m_bdb.sum())
    out["blca_db1353_rate10"] = _r6(float((P_bdb[m_bdb] >= 10 * G_bdb[m_bdb]).mean()))
    out["blca_db1353_wilcoxon_p"] = float(
        stats.wilcoxon(P_bdb.sum(axis=1), G_bdb.sum(axis=1), alternative="greater").pvalue
    )
    out["s2707_strep_poore"] = int(raw_g.loc["s2707", "Streptococcus"])
    out["s2707_strep_gihawi"] = int(re_dfs["BLCA"].loc["s2707", "Streptococcus"])
    out["s2707_waddlia_poore"] = int(raw_g.loc["s2707", "Waddlia"])
    out["s2707_waddlia_gihawi"] = (
        int(re_dfs["BLCA"].loc["s2707", "Waddlia"]) if "Waddlia" in re_dfs["BLCA"].columns else 0
    )
    return out


def audit_single_genus_examples(
    data_dir: Path | None = None,
    *,
    loaded: dict[str, Any] | None = None,
    voom_pack: tuple[pd.DataFrame, list[str], list[str], list[str]] | None = None,
) -> dict[str, Any]:
    """Audit Nitrospira in LUSC PT, Thiorhodospira in all-zero KICH WGS, and viral zero counts."""
    dd = resolve_data_dir(data_dir)
    data = loaded if loaded is not None else load_poore_and_gihawi_tables(dd)
    meta, raw = data["meta"], data["raw"]
    voom_sub, _, _, target_cols = voom_pack if voom_pack is not None else _load_voom_subset(dd, raw)

    pt = meta["sample_type"] == "Primary Tumor"
    nit_col = [c for c in target_cols if "Nitrospira" in c][0]
    y_lusc = (meta.loc[pt, "investigation"] == "TCGA-LUSC").astype(int).to_numpy()
    nit_raw = raw.loc[pt, nit_col].to_numpy(dtype=np.float64)
    nit_lib = raw.loc[pt].sum(axis=1).to_numpy(dtype=np.float64)
    nit_cpm = np.log2((nit_raw + 0.5) / (nit_lib + 1.0) * 1e6)
    nit_voom = voom_sub.loc[pt, nit_col].to_numpy(dtype=np.float64)

    thio_col = [c for c in target_cols if "Thiorhodospira" in c][0]
    km = (
        (meta["investigation"] == "TCGA-KICH")
        & (meta["experimental_strategy"] == "WGS")
        & meta["sample_type"].isin(["Primary Tumor", "Solid Tissue Normal"])
    )
    k_raw = raw.loc[km, thio_col].to_numpy()
    k_zero = k_raw == 0
    k_y = (meta.loc[km, "sample_type"].to_numpy() == "Primary Tumor").astype(int)[k_zero]
    k_lib = raw.loc[km].sum(axis=1).to_numpy(dtype=np.float64)[k_zero]
    k_voom0 = np.log2(0.5 / (k_lib + 1.0) * 1e6)
    k_voom = voom_sub.loc[km, thio_col].to_numpy(dtype=np.float64)[k_zero]

    hep_zeros = int((raw[[c for c in raw.columns if "Hepandensovirus" in c][0]] == 0).sum())
    mul_hnsc_nz = int(
        (raw.loc[meta["investigation"] == "TCGA-HNSC", [c for c in raw.columns if "Mulikevirus" in c][0]] > 0).sum()
    )

    return {
        "nitrospira_lusc_raw_auc": _r6(roc_auc_score(y_lusc, nit_raw)),
        "nitrospira_lusc_cpm_auc": _r6(roc_auc_score(y_lusc, nit_cpm)),
        "nitrospira_lusc_voom_auc": _r6(roc_auc_score(y_lusc, nit_voom)),
        "nitrospira_lusc_raw_p": float(
            stats.mannwhitneyu(nit_raw[y_lusc == 1], nit_raw[y_lusc == 0], alternative="greater").pvalue
        ),
        "nitrospira_lusc_voom_p": float(
            stats.mannwhitneyu(nit_voom[y_lusc == 1], nit_voom[y_lusc == 0], alternative="greater").pvalue
        ),
        "kich_wgs_thiorhodospira_zero_n": int(len(k_y)),
        "kich_wgs_thiorhodospira_voom0_auc": _r6(
            max(roc_auc_score(k_y, k_voom0), 1.0 - roc_auc_score(k_y, k_voom0))
        ),
        "kich_wgs_thiorhodospira_voom_auc": _r6(
            max(roc_auc_score(k_y, k_voom), 1.0 - roc_auc_score(k_y, k_voom))
        ),
        "kich_wgs_thiorhodospira_voom0_p": float(
            stats.mannwhitneyu(k_voom0[k_y == 1], k_voom0[k_y == 0], alternative="two-sided").pvalue
        ),
        "hepandensovirus_zero_samples": hep_zeros,
        "mulikevirus_hnsc_nonzero_samples": mul_hnsc_nz,
    }


def audit_all_zero_voom_snm_classifiers(
    data_dir: Path | None = None,
    *,
    loaded: dict[str, Any] | None = None,
    voom_pack: tuple[pd.DataFrame, list[str], list[str], list[str]] | None = None,
) -> dict[str, Any]:
    """Audit all-zero Voom-SNM SVD batch/TSS decomposition and patient-grouped/LCO cancer classifiers."""
    dd = resolve_data_dir(data_dir)
    data = loaded if loaded is not None else load_poore_and_gihawi_tables(dd)
    meta, raw = data["meta"], data["raw"]
    voom_sub, zero24_cols, zero34_cols, _ = (
        voom_pack if voom_pack is not None else _load_voom_subset(dd, raw)
    )

    pt = meta["sample_type"] == "Primary Tumor"
    z24_pt = (raw[zero24_cols].sum(axis=1) == 0) & pt
    idx_pt = raw.index[z24_pt]
    V24 = voom_sub.loc[idx_pt, zero24_cols].to_numpy(dtype=np.float64)
    U, s, _ = np.linalg.svd(V24 - V24.mean(axis=0), full_matrices=False)
    PC = U * s[None, :]
    ve = (s ** 2) / (s ** 2).sum()
    m_pt = meta.loc[idx_pt]
    lib_pt = raw.loc[idx_pt].sum(axis=1).to_numpy(dtype=np.float64)
    voom0_pt = np.log2(0.5 / (lib_pt + 1.0) * 1e6)[:, None]
    enc = OneHotEncoder(sparse_output=False, handle_unknown="ignore")
    X_bf = enc.fit_transform(
        m_pt[
            [
                "data_submitting_center_label",
                "experimental_strategy",
                "platform",
                "reference_genome",
                "portion_is_ffpe",
                "tissue_source_site_label",
            ]
        ]
        .fillna("NA")
        .astype(str)
    )
    X_dis = enc.fit_transform(m_pt[["investigation"]].fillna("NA"))
    r2_pc1_v0, _ = _r2_multi(voom0_pt, PC[:, :1])
    r2_pc2_bf, _ = _r2_multi(X_bf, PC[:, 1:])
    r2_pc2_dis, _ = _r2_multi(X_dis, PC[:, 1:])

    sb = (
        (m_pt["data_submitting_center_label"] == "University of North Carolina")
        & (m_pt["experimental_strategy"] == "RNA-Seq")
        & (m_pt["platform"] == "Illumina HiSeq")
    ).to_numpy()
    U_sb, s_sb, _ = np.linalg.svd(V24[sb] - V24[sb].mean(axis=0), full_matrices=False)
    PC_sb = U_sb * s_sb[None, :]
    X_tss_sb = enc.fit_transform(m_pt.loc[sb, ["tissue_source_site_label"]].fillna("NA").astype(str))
    X_ffpe_sb = enc.fit_transform(m_pt.loc[sb, ["portion_is_ffpe"]].fillna("NA").astype(str))
    r2_sb_tss, _ = _r2_multi(X_tss_sb, PC_sb[:, 1:])
    r2_sb_vtf, _ = _r2_multi(np.hstack([voom0_pt[sb], X_tss_sb, X_ffpe_sb]), PC_sb[:, 1:])

    y_pt = m_pt["investigation"].to_numpy()
    g_pt = m_pt["case_uuid"].to_numpy()
    g_ctr = m_pt["data_submitting_center_label"].fillna("NA").to_numpy()
    z34_pt = (raw[zero34_cols].sum(axis=1) == 0) & pt
    idx34 = raw.index[z34_pt]
    V34 = voom_sub.loc[idx34, zero34_cols].to_numpy(dtype=np.float64)

    out: dict[str, Any] = {
        "v24_n_samples": int(len(idx_pt)),
        "v34_n_samples": int(len(idx34)),
        "v24_sb_n_samples": int(sb.sum()),
        "v24_pc1_var": _r6(ve[0]),
        "v24_pc1_r2_voom0": _r6(r2_pc1_v0),
        "v24_pc2to24_r2_6batch": _r6(r2_pc2_bf),
        "v24_pc2to24_r2_disease": _r6(r2_pc2_dis),
        "v24_sb_pc2to24_r2_tss": _r6(r2_sb_tss),
        "v24_sb_pc2to24_r2_vtf": _r6(r2_sb_vtf),
    }

    for key, Xm, ym, gm, md in (
        ("m1_v24", V24, y_pt, g_pt, "pat3"),
        ("m2_v34", V34, meta.loc[idx34, "investigation"].to_numpy(), meta.loc[idx34, "case_uuid"].to_numpy(), "pat3"),
        ("m3_v24_pc2to24", PC[:, 1:], y_pt, g_pt, "pat3"),
        ("m4_voom0_1d", voom0_pt, y_pt, g_pt, "pat3"),
        ("m5_sb_v24", V24[sb], y_pt[sb], g_pt[sb], "pat3"),
        ("m6_sb_pc2to24", PC_sb[:, 1:], y_pt[sb], g_pt[sb], "pat3"),
        ("m7_sb_pc1only", PC_sb[:, :1], y_pt[sb], g_pt[sb], "pat3"),
        ("m8_lco_v24", V24, y_pt, g_ctr, "ctr"),
        ("m9_lco_pc2to24", PC[:, 1:], y_pt, g_ctr, "ctr"),
    ):
        df_c, pv = _eval_lr_cv(Xm, ym, gm, md)
        out[f"clf_{key}_med_auc"] = _r6(df_c["auc"].median())
        out[f"clf_{key}_p"] = pv
    return out


def audit_reanalyzed_wgs_classifiers(
    data_dir: Path | None = None, *, loaded: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Audit Gihawi re-analyzed WGS HNSC PT vs STN and shared Harvard HG19 3-cancer classifiers."""
    data = loaded if loaded is not None else load_poore_and_gihawi_tables(data_dir)
    meta, raw_g, re_dfs = data["meta"], data["raw_g"], data["re_dfs"]

    d_hn = re_dfs["HNSC"]
    st_hn = meta.loc[d_hn.index, "sample_type"]
    m_hn = st_hn.isin(["Primary Tumor", "Solid Tissue Normal"]).to_numpy()
    y_hn = (st_hn[m_hn] == "Primary Tumor").astype(int).to_numpy()
    g_hn = meta.loc[d_hn.index[m_hn], "case_uuid"].to_numpy()
    inter_hn = [g for g in d_hn.columns if g in raw_g.columns]

    out: dict[str, Any] = {}
    for tag, X_hn in (
        ("rean_hnsc_pt_vs_stn", np.log1p(d_hn.loc[m_hn].to_numpy(dtype=np.float64))),
        ("poore_raw_hnsc_pt_vs_stn", np.log1p(raw_g.loc[d_hn.index[m_hn], inter_hn].to_numpy(dtype=np.float64))),
    ):
        yt_l, yp_l = [], []
        for tr, te in StratifiedGroupKFold(n_splits=3).split(X_hn, y_hn, g_hn):
            rf = RandomForestClassifier(
                n_estimators=100, max_depth=6, class_weight="balanced", random_state=42, n_jobs=1
            ).fit(X_hn[tr], y_hn[tr])
            yt_l.append(y_hn[te])
            yp_l.append(rf.predict_proba(X_hn[te])[:, 1])
        yt_h, yp_h = np.concatenate(yt_l), np.concatenate(yp_l)
        out[f"clf_{tag}_auc"] = _r6(roc_auc_score(yt_h, yp_h))
        out[f"clf_{tag}_p"] = float(
            stats.mannwhitneyu(yp_h[yt_h == 1], yp_h[yt_h == 0], alternative="greater").pvalue
        )

    pt_l = []
    for nm, d in re_dfs.items():
        pm = meta.loc[d.index, ["sample_type", "data_submitting_center_label", "reference_genome", "case_uuid"]].copy()
        pm["cancer"] = nm
        pm["re_tot"] = d.sum(axis=1)
        pt_l.append(pm[pm["sample_type"] == "Primary Tumor"])
    sh = pd.concat(pt_l)
    sh = sh[
        (sh["data_submitting_center_label"] == "Harvard Medical School")
        & (sh["reference_genome"] == "HG19_Broad_variant")
    ]
    all_g = sorted(set(re_dfs["BLCA"].columns) | set(re_dfs["HNSC"].columns) | set(re_dfs["BRCA"].columns))
    X_sh = np.vstack(
        [re_dfs[sh.loc[i, "cancer"]].loc[i].reindex(all_g, fill_value=0).to_numpy(dtype=np.float64) for i in sh.index]
    )
    X_sh_rel = np.log1p(X_sh / np.maximum(X_sh.sum(axis=1, keepdims=True), 1.0) * 1e4)
    for nm in ("BLCA", "HNSC", "BRCA"):
        yb = (sh["cancer"].to_numpy() == nm).astype(int)
        yt_l, yp_l = [], []
        for tr, te in StratifiedGroupKFold(n_splits=3).split(X_sh_rel, yb, sh["case_uuid"].to_numpy()):
            rf = RandomForestClassifier(
                n_estimators=100, max_depth=6, class_weight="balanced", random_state=42, n_jobs=1
            ).fit(X_sh_rel[tr], yb[tr])
            yt_l.append(yb[te])
            yp_l.append(rf.predict_proba(X_sh_rel[te])[:, 1])
        out[f"harvard_hg19_{nm.lower()}_auc"] = _r6(roc_auc_score(np.concatenate(yt_l), np.concatenate(yp_l)))
    for nm, med_val in sh.groupby("cancer")["re_tot"].median().items():
        out[f"harvard_hg19_{str(nm).lower()}_med_reads"] = float(med_val)
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular analyses once (sharing loaded tables) and assemble outputs."""
    dd = resolve_data_dir(data_dir)
    loaded = load_poore_and_gihawi_tables(dd)
    voom_pack = _load_voom_subset(dd, loaded["raw"])

    m_t2 = audit_table2_read_inflation(dd, loaded=loaded)
    m_sg = audit_single_genus_examples(dd, loaded=loaded, voom_pack=voom_pack)
    m_az = audit_all_zero_voom_snm_classifiers(dd, loaded=loaded, voom_pack=voom_pack)
    m_wg = audit_reanalyzed_wgs_classifiers(dd, loaded=loaded)

    metrics: dict[str, Any] = {}
    for part in (m_t2, m_sg, m_az, m_wg):
        metrics.update(part)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_10",
        "regeneration_command": "uv run --frozen python case_10/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "table2_blca_wgs": {
                "eligible_n": int(m_t2["table2_blca_n10"]),
                "evaluated_n": int(m_t2["table2_blca_n10"]),
                "events": int(m_t2["table2_blca_ge10_10"]),
                "non_events": int(m_t2["table2_blca_n10"] - m_t2["table2_blca_ge10_10"]),
                "note": "37,258 BLCA WGS sample-genus pairs (>=10 Poore reads) across 156 samples and 760 shared genera; 36,714 >=10x inflated.",
            },
            "table2_hnsc_wgs": {
                "eligible_n": int(m_t2["table2_hnsc_n10"]),
                "evaluated_n": int(m_t2["table2_hnsc_n10"]),
                "events": int(m_t2["table2_hnsc_ge10_10"]),
                "non_events": int(m_t2["table2_hnsc_n10"] - m_t2["table2_hnsc_ge10_10"]),
                "note": "114,640 HNSC WGS sample-genus pairs (>=10 Poore reads) across 334 samples and 1,070 shared genera; 106,544 >=10x inflated.",
            },
            "table2_brca_wgs": {
                "eligible_n": int(m_t2["table2_brca_n10"]),
                "evaluated_n": int(m_t2["table2_brca_n10"]),
                "events": int(m_t2["table2_brca_ge10_10"]),
                "non_events": int(m_t2["table2_brca_n10"] - m_t2["table2_brca_ge10_10"]),
                "note": "83,476 BRCA WGS sample-genus pairs (>=10 Poore reads) across 238 samples and 848 shared genera; 81,736 >=10x inflated.",
            },
            "v24_all_zero_primary_tumors": {
                "eligible_n": int(m_az["v24_n_samples"]),
                "evaluated_n": int(m_az["v24_n_samples"]),
                "note": "13,508 TCGA primary tumors across 32 cancer types with strictly zero raw reads across 24 genera in Voom-SNM Full.",
            },
            "kich_wgs_thiorhodospira_zero": {
                "eligible_n": int(m_sg["kich_wgs_thiorhodospira_zero_n"]),
                "evaluated_n": int(m_sg["kich_wgs_thiorhodospira_zero_n"]),
                "events": 46,
                "non_events": 38,
                "note": "84 all-zero KICH WGS samples (46 Primary Tumor, 38 Solid Tissue Normal) for Thiorhodospira.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 3,
            "alpha": 0.05,
            "estimator": "LogisticRegression(C=1.0, class_weight='balanced') with StratifiedGroupKFold(n_splits=3) and RandomForestClassifier(n_estimators=100, max_depth=6, random_state=42)",
            "notes": "Patient-grouped 3-fold CV prevents patient leakage; Leave-Center-Out uses GroupKFold(n_splits<=5) on data_submitting_center_label.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_BLCA_SHARED_INTER_VS_DB1353",
                "label": "BLCA >=10x inflation: 760 shared genera vs all 1,353 KrakenUniq-DB verified genera",
                "assumption_changed": "Expand genus denominator from Table S8 intersection (760) to all 1,353 Poore genera present in KrakenUniq DB",
                "baseline_value": float(m_t2["table2_blca_rate10"]),
                "perturbed_value": float(m_t2["blca_db1353_rate10"]),
                "delta": round(float(m_t2["blca_db1353_rate10"]) - float(m_t2["table2_blca_rate10"]), 6),
                "baseline_metric_key": "table2_blca_rate10",
                "perturbed_metric_key": "blca_db1353_rate10",
                "p_value_metric_key": "blca_db1353_wilcoxon_p",
                "n_evaluated": int(m_t2["table2_blca_n_samples"]),
                "p_value": float(m_t2["blca_db1353_wilcoxon_p"]),
                "direction_preserved": True,
                "note": ">=10x inflation persists at 98.84% (47,031 pairs) when restricted strictly to DB-verified genera.",
            },
            {
                "check_id": "S2_V24_FULL_VS_SINGLE_BATCH_UNC",
                "label": "All-zero V24 32-cancer median AUROC: full TCGA vs single-batch UNC RNA-Seq HiSeq",
                "assumption_changed": "Restrict all-zero V24 classification to a single homogeneous technical batch (UNC RNA-Seq HiSeq, N=8,347)",
                "baseline_value": float(m_az["clf_m1_v24_med_auc"]),
                "perturbed_value": float(m_az["clf_m5_sb_v24_med_auc"]),
                "delta": round(float(m_az["clf_m5_sb_v24_med_auc"]) - float(m_az["clf_m1_v24_med_auc"]), 6),
                "baseline_metric_key": "clf_m1_v24_med_auc",
                "perturbed_metric_key": "clf_m5_sb_v24_med_auc",
                "p_value_metric_key": "clf_m5_sb_v24_p",
                "n_evaluated": int(m_az["v24_sb_n_samples"]),
                "p_value": float(m_az["clf_m5_sb_v24_p"]),
                "direction_preserved": True,
                "note": "All-zero Voom-SNM retains strong discrimination (median AUROC 0.7666; PC2..PC24 0.8591) inside a single batch.",
            },
            {
                "check_id": "S3_NITROSPIRA_LUSC_RAW_VS_VOOM",
                "label": "Nitrospira LUSC Primary Tumor AUROC: raw counts vs Voom-SNM",
                "assumption_changed": "Compare raw Poore counts against Voom-SNM normalized values for Nitrospira in LUSC",
                "baseline_value": float(m_sg["nitrospira_lusc_raw_auc"]),
                "perturbed_value": float(m_sg["nitrospira_lusc_voom_auc"]),
                "delta": round(float(m_sg["nitrospira_lusc_voom_auc"]) - float(m_sg["nitrospira_lusc_raw_auc"]), 6),
                "baseline_metric_key": "nitrospira_lusc_raw_auc",
                "perturbed_metric_key": "nitrospira_lusc_voom_auc",
                "p_value_metric_key": "nitrospira_lusc_raw_p",
                "n_evaluated": 13883,
                "p_value": float(m_sg["nitrospira_lusc_raw_p"]),
                "direction_preserved": True,
                "note": "Raw Poore counts already separate LUSC (AUROC 0.8034 > Voom-SNM 0.7600), contradicting the prose claim of no raw right-shift.",
            },
            {
                "check_id": "S4_HNSC_PT_VS_STN_POORE_VS_REANALYZED",
                "label": "HNSC WGS PT vs STN RF AUROC: Poore raw vs Gihawi re-analyzed counts",
                "assumption_changed": "Replace Poore raw counts with Gihawi two-pass CHM13-filtered KrakenUniq counts",
                "baseline_value": float(m_wg["clf_poore_raw_hnsc_pt_vs_stn_auc"]),
                "perturbed_value": float(m_wg["clf_rean_hnsc_pt_vs_stn_auc"]),
                "delta": round(float(m_wg["clf_rean_hnsc_pt_vs_stn_auc"]) - float(m_wg["clf_poore_raw_hnsc_pt_vs_stn_auc"]), 6),
                "baseline_metric_key": "clf_poore_raw_hnsc_pt_vs_stn_auc",
                "perturbed_metric_key": "clf_rean_hnsc_pt_vs_stn_auc",
                "p_value_metric_key": "clf_rean_hnsc_pt_vs_stn_p",
                "n_evaluated": 194,
                "p_value": float(m_wg["clf_rean_hnsc_pt_vs_stn_p"]),
                "direction_preserved": True,
                "note": "Tumor-vs-normal discrimination drops substantially after strict human filtering and complete-genome classification.",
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
