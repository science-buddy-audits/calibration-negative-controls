#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_25.

Audits Torta et al., Nature Communications (2024) (PMC11449902, ils-ceramide-ring-trial).
Reads all 39 active laboratory Excel workbooks (34 unique laboratories) from DATA_DIR
(via SCIENCE_BUDDY_DATA_DIR, DATA_DIR, or ../data/case_25 fallback), computes consensus
SRM 1950 concentrations, intra/inter-lab CVs, calibration stoichiometry, authentic vs
non-authentic IS normalization, SRM 1950 recalibration (including LOO), matched paired
fold changes, and lab-clustered protocol outlier inference. Writes flat deterministic
metrics to `audit_metrics.json` and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable `audit_*()` functions so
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
import openpyxl
import pandas as pd
from scipy import stats
import statsmodels.api as sm

CASE_ID = "case_25"
CASE_DIR = Path(__file__).resolve().parent

RANGES = {
    "Calibration Line 1": "B7:Z12",
    "Calibration Line 2": "B18:Z23",
    "NIST SRM": "B29:Z34",
    "NIST hTAG": "B38:Z43",
    "NIST T1D": "B47:Z52",
    "NIST YAA": "B56:Z61",
}
NA_STRS = {
    "", "N/F", "NA", "N/A", "NF", "<LOD", "not inj", "N.D.", "-", "ND",
    "failed inj", "n/a", "NaN", "nan",
}
CER = {1: "cer16_0", 2: "cer18_0", 3: "cer24_0", 4: "cer24_1"}
MATS = ["NIST SRM", "NIST hTAG", "NIST T1D", "NIST YAA"]


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_25 data directory respecting env overrides and fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("SCIENCE_BUDDY_DATA_DIR") or os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _to_float(v: Any) -> float:
    if v is None:
        return np.nan
    if isinstance(v, (int, float)):
        return float(v)
    s = str(v).strip()
    if s in NA_STRS:
        return np.nan
    try:
        return float(s.replace(",", "."))
    except Exception:
        return np.nan


def _load_lab(repo: Path, lab_id: str, protocol: str) -> pd.DataFrame | None:
    prefs = (
        ("Report Template Standard #", "Report Template Preferred #")
        if protocol == "SOP"
        else ("Report Template Preferred #", "Report Template Standard #")
    )
    fpath = next(
        (repo / "data/reports" / f"{p}{lab_id}.xlsx" for p in prefs if (repo / "data/reports" / f"{p}{lab_id}.xlsx").exists()),
        None,
    )
    if fpath is None:
        return None
    wb = openpyxl.load_workbook(fpath, data_only=True, read_only=True)
    sh = (
        "LC-MRM - Intra Assay QC Res"
        if "LC-MRM - Intra Assay QC Res" in wb.sheetnames
        else [s for s in wb.sheetnames if "Intra Assay QC" in s or "LC-MRM" in s][0]
    )
    rows_all = list(wb[sh].iter_rows(min_row=1, max_row=65, min_col=1, max_col=26, values_only=True))
    wb.close()
    recs = []
    for st, rstr in RANGES.items():
        m = re.match(r"([A-Z]+)(\d+):([A-Z]+)(\d+)", rstr)
        assert m is not None
        r1, r2 = int(m.group(2)), int(m.group(4))
        c1 = openpyxl.utils.column_index_from_string(m.group(1))
        c2 = openpyxl.utils.column_index_from_string(m.group(3))
        for ri in range(r1 - 1, min(r2, len(rows_all))):
            if len(rows_all[ri]) < c2:
                continue
            vals = rows_all[ri][c1 - 1 : c2]
            smp = str(vals[0]).strip() if vals[0] is not None else f"{st}_{ri}"
            for cid in range(1, 5):
                for rep in range(1, 4):
                    recs.append(
                        (
                            lab_id,
                            protocol,
                            st,
                            smp,
                            cid,
                            rep,
                            _to_float(vals[1 + (cid - 1) * 3 + (rep - 1)]),
                            _to_float(vals[13 + (cid - 1) * 3 + (rep - 1)]),
                        )
                    )
    return pd.DataFrame(
        recs,
        columns=["LabId", "Protocol", "SampleType", "Sample", "ceramideId", "replicate", "area_l", "area_h"],
    )


def _tukey_mask(s: pd.Series) -> pd.Series:
    q1, q3 = np.percentile(s, [25, 75])
    iqr = q3 - q1
    return (s >= q1 - 1.5 * iqr) & (s <= q3 + 1.5 * iqr)


def _fit_cal(cal_df: pd.DataFrame, wmode: str = "inv_x2", zero_int: bool = False) -> pd.DataFrame:
    rows = []
    for keys, g in cal_df.groupby(["LabId", "ceramideId", "SampleType"]):
        if len(g) < 3:
            continue
        x, y = g["Concentration"].to_numpy(), g["ratio"].to_numpy()
        w = 1.0 / (x**2) if wmode == "inv_x2" else (1.0 / x if wmode == "inv_x" else np.ones_like(x))
        X = x[:, None] if zero_int else sm.add_constant(x)
        mod = sm.WLS(y, X, weights=w).fit()
        b = 0.0 if zero_int else float(mod.params[0])
        a = float(mod.params[0] if zero_int else mod.params[1])
        rows.append((keys[0], keys[1], keys[2], a, b))
    return pd.DataFrame(rows, columns=["LabId", "ceramideId", "SampleType", "Slope", "Intercept"])


def _calc_conc(nist_df: pd.DataFrame, coef_df: pd.DataFrame) -> pd.DataFrame:
    m = nist_df.merge(coef_df, on=["LabId", "ceramideId"], how="inner", suffixes=("", "_cal"))
    m["C_MP"] = (2.0 * m["ratio"] - m["Intercept"]) / m["Slope"]
    m["C_SP"] = 2.0 * m["ratio"] * m["ISConc"]
    idx_cols = ["LabId", "Protocol", "SampleType", "Sample", "ceramideId", "ceramideName", "replicate"]
    piv = m.pivot_table(index=idx_cols, columns="SampleType_cal", values=["C_MP", "C_SP"])
    out = piv.index.to_frame(index=False)
    for col in ["C_MP", "C_SP"]:
        c1 = (
            piv[(col, "Calibration Line 1")].to_numpy()
            if (col, "Calibration Line 1") in piv.columns
            else np.full(len(out), np.nan)
        )
        c2 = (
            piv[(col, "Calibration Line 2")].to_numpy()
            if (col, "Calibration Line 2") in piv.columns
            else np.full(len(out), np.nan)
        )
        out[col] = np.where(np.isfinite(c1) & np.isfinite(c2), (c1 + c2) / 2.0, np.where(np.isfinite(c1), c1, c2))
    return out


def _load_ring_trial_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    repo = d / "ils-ceramide-ring-trial"

    cal_def = pd.read_csv(repo / "data/definitions/calibrationLineConcentrations.csv")
    is_def = pd.read_csv(repo / "data/definitions/labeledISConcentrations.csv")
    prot_def = pd.read_csv(repo / "data/definitions/LabProtocolDetails_Manuscript.csv")
    instr_def = pd.read_csv(repo / "data/definitions/instruments.csv")
    cal_long = cal_def.melt(
        id_vars=["ceramideName", "ceramideId", "Unit"],
        value_vars=[f"STD {i}" for i in range(1, 7)],
        var_name="Sample",
        value_name="Concentration",
    )
    cal_long["ceramideId"] = cal_long["ceramideId"].astype(int)
    is_def["ceramideId"] = is_def["ceramideId"].astype(int)
    prot_def["LabId"] = prot_def["LabId"].astype(str).str.strip()
    instr_def["LabId"] = instr_def["LabId"].astype(str).str.strip()

    def_txt = (repo / "R/definitions.R").read_text(errors="replace")
    def_nc = "\n".join(line.split("#")[0] for line in def_txt.splitlines())
    std_ids = re.findall(r'"([^"]+)"', re.search(r"standardReportsToInclude\s*<-\s*c\((.*?)\)", def_nc, re.S).group(1))
    pref_ids = re.findall(r'"([^"]+)"', re.search(r"preferredReportsToInclude\s*<-\s*c\((.*?)\)", def_nc, re.S).group(1))

    raw = pd.concat(
        [_load_lab(repo, i, "SOP") for i in std_ids] + [_load_lab(repo, i, "OTHER") for i in pref_ids],
        ignore_index=True,
    )
    raw = raw.merge(
        is_def[["ceramideId", "ceramideName", "Concentration"]].rename(columns={"Concentration": "ISConc"}),
        on="ceramideId",
        how="left",
    )
    mask_drop = (
        ((raw.LabId == "14") & (raw.Sample == "STD 5") & (raw.replicate == 1))
        | ((raw.LabId == "14") & (raw.replicate == 3) & (raw.ceramideId == 3) & (raw.SampleType == "Calibration Line 1"))
        | ((raw.LabId == "16") & (raw.Sample == "STD 6") & (raw.replicate == 1) & (raw.ceramideId == 1) & (raw.SampleType == "Calibration Line 1"))
        | ((raw.LabId == "16") & (raw.Sample == "STD 6") & (raw.replicate == 2) & (raw.ceramideId == 2) & (raw.SampleType == "Calibration Line 2"))
        | ((raw.LabId == "32") & (raw.Sample.isin(["STD 4", "STD 5", "STD 6"])) & (raw.ceramideId.isin([1, 2])) & (raw.SampleType.str.startswith("Calibration Line")))
    )
    raw_f = raw[~mask_drop].copy()

    cal = raw_f[raw_f.SampleType.str.startswith("Calibration Line")].copy()
    cal["Sample"] = cal["Sample"].str.replace(r"\s+", " ", regex=True).str.strip()
    cal = cal.merge(cal_long[["ceramideId", "Sample", "Concentration"]], on=["ceramideId", "Sample"], how="left")
    cal["ratio"] = cal["area_l"] / cal["area_h"]
    cal = cal.dropna(subset=["ratio", "Concentration"])
    cal = cal[np.isfinite(cal["ratio"]) & (cal["Concentration"] > 0)]

    nist = raw_f[raw_f.SampleType.str.startswith("NIST")].copy()
    nist["ratio"] = nist["area_l"] / nist["area_h"]
    nist = nist.dropna(subset=["ratio"])
    nist = nist[np.isfinite(nist["ratio"])]

    coef_w2 = _fit_cal(cal, "inv_x2", False)
    conc = _calc_conc(nist, coef_w2)
    lab_agg = conc.groupby(["LabId", "Protocol", "SampleType", "ceramideId", "ceramideName"], as_index=False).agg(
        MP=("C_MP", "mean"), SP=("C_SP", "mean"), MP_sd=("C_MP", "std")
    )
    lab_agg["intra_CV_MP"] = 100.0 * lab_agg["MP_sd"] / lab_agg["MP"]
    lab_agg = lab_agg.merge(prot_def[["LabId", "LabNum", "LC", "MassAnalyzerType"]], on="LabId", how="left").merge(
        instr_def[["LabId", "Vendor"]], on="LabId", how="left"
    )
    srm_ref = {
        cid: float(lab_agg[(lab_agg.SampleType == "NIST SRM") & (lab_agg.ceramideId == cid)].pipe(lambda x: x[_tukey_mask(x["MP"])]["MP"].mean()))
        for cid in [1, 2, 3, 4]
    }
    return {
        "raw_f": raw_f,
        "cal_long": cal_long,
        "is_def": is_def,
        "instr_def": instr_def,
        "std_ids": std_ids,
        "pref_ids": pref_ids,
        "coef_w2": coef_w2,
        "lab_agg": lab_agg,
        "srm_ref": srm_ref,
    }


def audit_srm1950_consensus_and_stoichiometry(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit SRM 1950 consensus concentrations, inter/intra-lab CVs, stoichiometry K, and SOP vs OTHER means."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_ring_trial_tables(data_dir)
    lab_agg, coef_w2, is_def, instr_def = t["lab_agg"], t["coef_w2"], t["is_def"], t["instr_def"]

    metrics: dict[str, Any] = {
        "n_active_workbooks": int(lab_agg["LabId"].nunique()),
        "n_sop_workbooks": int(len(t["std_ids"])),
        "n_other_workbooks": int(len(t["pref_ids"])),
        "n_unique_labs": int(lab_agg["LabNum"].nunique()),
    }

    for cid in [1, 2, 3, 4]:
        slug = CER[cid]
        sub = lab_agg[(lab_agg.SampleType == "NIST SRM") & (lab_agg.ceramideId == cid)]
        sf = sub[_tukey_mask(sub["MP"])]
        sp_f = sub[_tukey_mask(sub["SP"])]
        m_mp, sd_mp, n_mp = float(sf.MP.mean()), float(sf.MP.std(ddof=1)), int(len(sf))
        cv_mp = 100.0 * sd_mp / m_mp
        icv = float(sf.intra_CV_MP.median())
        m_sp = float(sp_f.SP.mean())
        u_sf = sf.groupby("LabNum")["MP"].mean()
        metrics[f"srm_{slug}_mp_mean_uM"] = round(m_mp, 4)
        metrics[f"srm_{slug}_mp_inter_cv_pct"] = round(cv_mp, 2)
        metrics[f"srm_{slug}_mp_intra_cv_pct"] = round(icv, 2)
        metrics[f"srm_{slug}_mp_n"] = n_mp
        metrics[f"srm_{slug}_mp_n_unique_labs"] = int(u_sf.shape[0])
        metrics[f"srm_{slug}_uniq34_cv_pct"] = round(float(100.0 * u_sf.std(ddof=1) / u_sf.mean()), 2)
        metrics[f"srm_{slug}_sp_mp_ratio"] = round(m_sp / m_mp, 4)

    coef_k = coef_w2.merge(
        is_def[["ceramideId", "Concentration"]].rename(columns={"Concentration": "ISConc"}), on="ceramideId"
    ).merge(instr_def[["LabId", "Vendor"]], on="LabId", how="left")
    coef_k["K"] = coef_k["Slope"] * coef_k["ISConc"]
    k_lab = coef_k.groupby(["LabId", "ceramideId", "Vendor"], as_index=False)["K"].mean()
    for cid in [1, 2, 3, 4]:
        slug = CER[cid]
        g = k_lab[k_lab.ceramideId == cid]
        gf = g[_tukey_mask(g["K"])]
        vc = gf.Vendor.value_counts()
        top_v = vc[vc >= 3].index.tolist()
        pv = float(stats.kruskal(*[gf[gf.Vendor == v]["K"].to_numpy() for v in top_v]).pvalue)
        metrics[f"stoich_{slug}_K"] = round(float(gf.K.mean()), 4)
        metrics[f"stoich_{slug}_n"] = int(len(gf))
        metrics[f"stoich_{slug}_vendor_kw_p"] = round(pv, 4)

    sop_p_flt, sop_p_unf = [], []
    for mat in MATS:
        for cid in [1, 2, 3, 4]:
            sub = lab_agg[(lab_agg.SampleType == mat) & (lab_agg.ceramideId == cid)]
            sf = sub[_tukey_mask(sub["MP"])]
            sop_p_flt.append(float(stats.ttest_ind(sf[sf.Protocol == "SOP"].MP, sf[sf.Protocol == "OTHER"].MP, equal_var=False).pvalue))
            sop_p_unf.append(float(stats.ttest_ind(sub[sub.Protocol == "SOP"].MP, sub[sub.Protocol == "OTHER"].MP, equal_var=False).pvalue))
    metrics["sop_vs_other_min_welch_p_flt"] = round(min(sop_p_flt), 4)
    metrics["sop_vs_other_min_welch_p_unf"] = round(min(sop_p_unf), 4)
    return metrics


def audit_nonauthentic_is_normalization(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit authentic vs non-authentic IS normalization (Cer 24:0 normalized to D7-Cer 16:0 IS1)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_ring_trial_tables(data_dir)
    raw_f, cal_long, lab_agg = t["raw_f"], t["cal_long"], t["lab_agg"]

    sub3 = lab_agg[(lab_agg.SampleType == "NIST SRM") & (lab_agg.ceramideId == 3)]
    sf3 = sub3[_tukey_mask(sub3["MP"])]
    auth_cv_c3 = round(float(100.0 * sf3.MP.std(ddof=1) / sf3.MP.mean()), 2)
    keep_c3 = set(sf3["LabId"])

    h_piv = raw_f.pivot_table(
        index=["LabId", "Protocol", "SampleType", "Sample", "replicate"], columns="ceramideId", values="area_h"
    ).reset_index()
    h_piv.columns = ["LabId", "Protocol", "SampleType", "Sample", "replicate", "h1", "h2", "h3", "h4"]
    rm = raw_f.merge(h_piv, on=["LabId", "Protocol", "SampleType", "Sample", "replicate"], how="left")

    sc = rm[(rm.ceramideId == 3) & (rm.SampleType.str.startswith("Calibration Line"))].copy()
    sc["Sample"] = sc["Sample"].str.replace(r"\s+", " ", regex=True).str.strip()
    sc = sc.merge(cal_long[["ceramideId", "Sample", "Concentration"]], on=["ceramideId", "Sample"], how="left")
    sc["ratio"] = sc["area_l"] / sc["h1"]
    sc = sc.dropna(subset=["ratio", "Concentration"])
    sc = sc[np.isfinite(sc["ratio"]) & (sc["Concentration"] > 0)]
    sn = rm[(rm.ceramideId == 3) & (rm.SampleType == "NIST SRM")].copy()
    sn["ratio"] = sn["area_l"] / sn["h1"]
    sn = sn.dropna(subset=["ratio"])
    sn = sn[np.isfinite(sn["ratio"])]
    la_is1 = _calc_conc(sn, _fit_cal(sc)).groupby("LabId")["C_MP"].mean()
    la_is1 = la_is1[la_is1.index.isin(keep_c3)].dropna()
    c3_is1_mean = float(la_is1.mean())
    c3_is1_cv = float(100.0 * la_is1.std(ddof=1) / c3_is1_mean)
    return {
        "cer24_0_nonauth_is1_mean_uM": round(c3_is1_mean, 4),
        "cer24_0_nonauth_is1_cv_pct": round(c3_is1_cv, 2),
        "cer24_0_nonauth_is1_n": int(len(la_is1)),
        "cer24_0_nonauth_to_auth_cv_ratio": round(c3_is1_cv / auth_cv_c3, 2),
    }


def audit_srm1950_recalibration(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit SRM 1950 recalibration CV reductions across DB, hTAG, and YAA (unfiltered, filtered, and LOO)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_ring_trial_tables(data_dir)
    lab_agg, srm_ref = t["lab_agg"], t["srm_ref"]

    metrics: dict[str, Any] = {}
    for mat, mslug in [("NIST T1D", "db"), ("NIST hTAG", "htag"), ("NIST YAA", "yaa")]:
        folds, flt_folds, loo_cvs = [], [], []
        for cid in [1, 2, 3, 4]:
            s0 = lab_agg[(lab_agg.SampleType == "NIST SRM") & (lab_agg.ceramideId == cid)][["LabId", "MP"]].rename(columns={"MP": "srm"})
            s1 = lab_agg[(lab_agg.SampleType == mat) & (lab_agg.ceramideId == cid)][["LabId", "MP"]].rename(columns={"MP": "rm"})
            m = s0.merge(s1, on="LabId").dropna()
            m["recal"] = (m["rm"] / m["srm"]) * srm_ref[cid]
            keep0 = _tukey_mask(m["srm"])
            m["loo"] = [(row.rm / row.srm) * m[(m.index != idx) & keep0]["srm"].mean() for idx, row in m.iterrows()]
            mf = m[_tukey_mask(m["rm"]) & keep0]
            cv_pre = 100.0 * m.rm.std(ddof=1) / m.rm.mean()
            cv_post = 100.0 * m.recal.std(ddof=1) / m.recal.mean()
            cv_loo = 100.0 * m.loo.std(ddof=1) / m.loo.mean()
            folds.append(cv_pre / cv_post)
            loo_cvs.append(cv_loo)
            flt_folds.append((100.0 * mf.rm.std(ddof=1) / mf.rm.mean()) / (100.0 * mf.recal.std(ddof=1) / mf.recal.mean()))
        metrics[f"recal_{mslug}_mean_fold"] = round(float(np.mean(folds)), 2)
        metrics[f"recal_{mslug}_min_fold"] = round(float(min(folds)), 2)
        metrics[f"recal_{mslug}_max_fold"] = round(float(max(folds)), 2)
        metrics[f"recal_{mslug}_flt_mean_fold"] = round(float(np.mean(flt_folds)), 2)
        metrics[f"recal_{mslug}_flt_min_fold"] = round(float(min(flt_folds)), 2)
        metrics[f"recal_{mslug}_flt_max_fold"] = round(float(max(flt_folds)), 2)
        metrics[f"recal_{mslug}_max_loo_cv_pct"] = round(float(max(loo_cvs)), 2)
    return metrics


def audit_matched_paired_fold_changes(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit matched paired fold changes on Tukey-filtered intersections (hTAG, YAA, DB vs SRM 1950)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_ring_trial_tables(data_dir)
    lab_agg = t["lab_agg"]

    metrics: dict[str, Any] = {}
    for mat, mslug in [("NIST hTAG", "htag"), ("NIST YAA", "yaa"), ("NIST T1D", "db")]:
        pvals = []
        for cid in [1, 2, 3, 4]:
            slug = CER[cid]
            s0 = lab_agg[(lab_agg.SampleType == "NIST SRM") & (lab_agg.ceramideId == cid)]
            s1 = lab_agg[(lab_agg.SampleType == mat) & (lab_agg.ceramideId == cid)]
            s0f, s1f = s0[_tukey_mask(s0["MP"])], s1[_tukey_mask(s1["MP"])]
            mf = s0f[["LabId", "MP"]].merge(s1f[["LabId", "MP"]], on="LabId", suffixes=("_s", "_r"))
            pf = float(stats.ttest_rel(mf.MP_r, mf.MP_s).pvalue)
            fc_matched_ratio_means = float(mf.MP_r.mean() / mf.MP_s.mean())
            fc_matched_gmean = float(np.exp(np.mean(np.log(mf.MP_r / mf.MP_s))))
            pvals.append(pf)
            metrics[f"{mslug}_vs_srm_{slug}_matched_fc"] = round(fc_matched_ratio_means, 4)
            metrics[f"{mslug}_vs_srm_{slug}_matched_gmean_fc"] = round(fc_matched_gmean, 4)
            metrics[f"{mslug}_vs_srm_{slug}_paired_p"] = float(f"{pf:.4e}")
            metrics[f"{mslug}_vs_srm_{slug}_matched_n"] = int(len(mf))
        metrics[f"{mslug}_vs_srm_max_paired_p"] = float(f"{max(pvals):.4e}")
    return metrics


def audit_protocol_outlier_clustering(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit SOP vs OTHER Tukey outlier rates with lab-clustered LPM/logit and workbook-level MWU."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_ring_trial_tables(data_dir)
    lab_agg = t["lab_agg"]

    cell_rows = []
    for mat in MATS:
        for cid in [1, 2, 3, 4]:
            sub = lab_agg[(lab_agg.SampleType == mat) & (lab_agg.ceramideId == cid)].copy()
            km = _tukey_mask(sub["MP"])
            sub["is_outlier"] = (~km).astype(int)
            cell_rows.append(sub[["LabId", "LabNum", "Protocol", "LC", "SampleType", "ceramideId", "is_outlier"]])
    cells = pd.concat(cell_rows, ignore_index=True)

    sop_cells = cells[cells["Protocol"] == "SOP"]
    oth_cells = cells[cells["Protocol"] == "OTHER"]
    fia_cells = cells[cells["LC"] == "FIA"]
    sop_pct = round(100.0 * float(sop_cells["is_outlier"].mean()), 2)
    oth_pct = round(100.0 * float(oth_cells["is_outlier"].mean()), 2)

    cells["is_other"] = (cells["Protocol"] == "OTHER").astype(float)
    cl_ols = sm.OLS(cells["is_outlier"], sm.add_constant(cells[["is_other"]])).fit(
        cov_type="cluster", cov_kwds={"groups": cells["LabNum"]}
    )
    cl_glm = sm.GLM(cells["is_outlier"], sm.add_constant(cells[["is_other"]]), family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": cells["LabNum"]}
    )
    wb_rates = cells.groupby(["LabId", "LabNum", "Protocol"], as_index=False)["is_outlier"].mean()
    mwu_wb_p = float(
        stats.mannwhitneyu(
            wb_rates.loc[wb_rates["Protocol"] == "OTHER", "is_outlier"],
            wb_rates.loc[wb_rates["Protocol"] == "SOP", "is_outlier"],
            alternative="two-sided",
        ).pvalue
    )
    return {
        "outlier_cell_total_n": int(len(cells)),
        "outlier_cell_total_out_n": int(cells["is_outlier"].sum()),
        "outlier_cell_sop_out_n": int(sop_cells["is_outlier"].sum()),
        "outlier_cell_sop_n": int(len(sop_cells)),
        "outlier_cell_sop_pct": sop_pct,
        "outlier_cell_other_out_n": int(oth_cells["is_outlier"].sum()),
        "outlier_cell_other_n": int(len(oth_cells)),
        "outlier_cell_other_pct": oth_pct,
        "outlier_cell_fia_pct": round(100.0 * float(fia_cells["is_outlier"].mean()), 2),
        "outlier_rate_other_to_sop_ratio": round(oth_pct / sop_pct, 2),
        "outlier_lab_clustered_lpm_diff_pp": round(float(cl_ols.params["is_other"]) * 100.0, 2),
        "outlier_lab_clustered_lpm_p": round(float(cl_ols.pvalues["is_other"]), 4),
        "outlier_lab_clustered_logit_or": round(float(np.exp(cl_glm.params["is_other"])), 3),
        "outlier_lab_clustered_logit_p": round(float(cl_glm.pvalues["is_other"]), 4),
        "outlier_workbook_mwu_p": round(mwu_wb_p, 4),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_ring_trial_tables(data_dir)
    c1 = audit_srm1950_consensus_and_stoichiometry(_tables=tables)
    c2 = audit_nonauthentic_is_normalization(_tables=tables)
    c3 = audit_srm1950_recalibration(_tables=tables)
    c4 = audit_matched_paired_fold_changes(_tables=tables)
    c5 = audit_protocol_outlier_clustering(_tables=tables)

    metrics: dict[str, Any] = {}
    for blk in (c1, c2, c3, c4, c5):
        metrics.update(blk)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "srm1950_cer16_0_retained": {
                "eligible_n": c1["n_active_workbooks"],
                "evaluated_n": c1["srm_cer16_0_mp_n"],
                "note": "39 active laboratory workbooks (34 distinct labs: 23 SOP, 16 OTHER); 34 workbooks (30 unique labs) retained after Tukey 1.5xIQR filtering for Cer 16:0.",
            },
            "stoichiometry_cer16_0": {
                "eligible_n": c1["n_active_workbooks"],
                "evaluated_n": c1["stoich_cer16_0_n"],
                "note": "36 Tukey-filtered laboratory calibration curves for Cer 16:0 stoichiometry K = Slope * ISConc.",
            },
            "srm1950_cer24_0_nonauth": {
                "eligible_n": c1["n_active_workbooks"],
                "evaluated_n": c2["cer24_0_nonauth_is1_n"],
                "note": "34 Tukey-retained SRM 1950 workbooks for Cer 24:0 evaluated under both authentic D7-Cer 24:0 and non-authentic D7-Cer 16:0 (IS1).",
            },
            "recalibration_all_39_workbooks": {
                "eligible_n": c1["n_active_workbooks"],
                "evaluated_n": c1["n_active_workbooks"],
                "note": "All 39 active workbooks evaluated for SRM 1950 recalibration across RM 8231 pools (DB, hTAG, YAA), including leave-one-workbook-out rescaling.",
            },
            "matched_paired_htag_cer24_0": {
                "eligible_n": c1["n_active_workbooks"],
                "evaluated_n": c4["htag_vs_srm_cer24_0_matched_n"],
                "note": "34 matched Tukey-retained workbooks present in both NIST hTAG and NIST SRM 1950 for Cer 24:0.",
            },
            "outlier_cells_624": {
                "eligible_n": c5["outlier_cell_total_n"],
                "evaluated_n": c5["outlier_cell_total_n"],
                "events": c5["outlier_cell_total_out_n"],
                "non_events": c5["outlier_cell_total_n"] - c5["outlier_cell_total_out_n"],
                "note": "624 workbook-matrix-analyte cells (39 workbooks x 4 matrices x 4 ceramides): 368 SOP cells (36 outliers) vs 256 OTHER cells (70 outliers), clustered on 34 unique LabNum IDs.",
            },
        },
        "model_settings_and_seeds": {
            "estimator": "1/x^2 weighted least-squares calibration curves, Tukey 1.5xIQR outlier filtering, Welch two-sample t-test, Kruskal-Wallis vendor test, paired t-test, LabNum-clustered OLS/Binomial GLM, workbook-level Mann-Whitney U",
            "alpha": 0.05,
            "notes": "Fully deterministic analytical recomputation from all 39 raw Excel workbooks; no stochastic resampling.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_UNIQUE_LAB_DEDUP_CER16",
                "label": "SRM 1950 Cer 16:0 inter-lab CV: 34 retained workbooks vs 30 unique laboratories",
                "assumption_changed": "Average multi-workbook submissions to 1 value per unique LabNum before computing inter-lab CV",
                "baseline_value": c1["srm_cer16_0_mp_inter_cv_pct"],
                "perturbed_value": c1["srm_cer16_0_uniq34_cv_pct"],
                "delta": round(c1["srm_cer16_0_uniq34_cv_pct"] - c1["srm_cer16_0_mp_inter_cv_pct"], 6),
                "baseline_metric_key": "srm_cer16_0_mp_inter_cv_pct",
                "perturbed_metric_key": "srm_cer16_0_uniq34_cv_pct",
                "p_value": None,
                "n_evaluated": c1["srm_cer16_0_mp_n_unique_labs"],
                "direction_preserved": True,
                "note": "Deduplicating multi-workbook labs leaves inter-lab CV virtually unchanged (13.69% -> 13.62%).",
            },
            {
                "check_id": "S2_CER24_0_AUTH_VS_NONAUTH_IS",
                "label": "SRM 1950 Cer 24:0 inter-lab CV: Authentic D7-Cer 24:0 vs non-authentic D7-Cer 16:0",
                "assumption_changed": "Replace authentic D7-Cer 24:0 internal standard with mismatched D7-Cer 16:0 (IS1)",
                "baseline_value": c1["srm_cer24_0_mp_inter_cv_pct"],
                "perturbed_value": c2["cer24_0_nonauth_is1_cv_pct"],
                "delta": round(c2["cer24_0_nonauth_is1_cv_pct"] - c1["srm_cer24_0_mp_inter_cv_pct"], 6),
                "baseline_metric_key": "srm_cer24_0_mp_inter_cv_pct",
                "perturbed_metric_key": "cer24_0_nonauth_is1_cv_pct",
                "p_value": None,
                "n_evaluated": c2["cer24_0_nonauth_is1_n"],
                "direction_preserved": False,
                "note": "Mismatched IS inflates Cer 24:0 inter-lab CV 5.16-fold (11.29% -> 58.28%).",
            },
            {
                "check_id": "S3_RECAL_DB_UNFILTERED_VS_FILTERED",
                "label": "SRM 1950 recalibration DB CV fold reduction: Unfiltered (39 wb) vs Tukey-filtered",
                "assumption_changed": "Apply Tukey 1.5xIQR outlier filtering before measuring SRM 1950 recalibration CV fold reduction",
                "baseline_value": c3["recal_db_mean_fold"],
                "perturbed_value": c3["recal_db_flt_mean_fold"],
                "delta": round(c3["recal_db_flt_mean_fold"] - c3["recal_db_mean_fold"], 6),
                "baseline_metric_key": "recal_db_mean_fold",
                "perturbed_metric_key": "recal_db_flt_mean_fold",
                "p_value": None,
                "n_evaluated": c1["n_active_workbooks"],
                "direction_preserved": True,
                "note": "Substantial CV reduction persists even after Tukey filtering (6.23x unfiltered -> 2.85x filtered; max LOO CV 5.69%).",
            },
            {
                "check_id": "S4_OUTLIER_RATE_SOP_VS_OTHER",
                "label": "Multi-point Tukey outlier rate: SOP cells vs OTHER protocol cells",
                "assumption_changed": "Compare OTHER in-house protocol cells (n=256) against SOP cells (n=368) with LabNum-clustered logit",
                "baseline_value": c5["outlier_cell_sop_pct"],
                "perturbed_value": c5["outlier_cell_other_pct"],
                "delta": round(c5["outlier_cell_other_pct"] - c5["outlier_cell_sop_pct"], 6),
                "baseline_metric_key": "outlier_cell_sop_pct",
                "perturbed_metric_key": "outlier_cell_other_pct",
                "p_value": c5["outlier_lab_clustered_logit_p"],
                "p_value_metric_key": "outlier_lab_clustered_logit_p",
                "n_evaluated": c5["outlier_cell_total_n"],
                "direction_preserved": True,
                "note": "OTHER has 2.80x higher raw cell outlier rate (27.34% vs 9.78%); lab-clustered logit p=0.1487 vs workbook MWU p=0.0216.",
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
