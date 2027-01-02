#!/usr/bin/env python3
"""Deterministic offline reproduction & stress-test audit for Case 29:
Saltz et al., Cell Reports (2018) — PMC5943714.

Reads the official NCI GDC TILMap publication tables from DATA_DIR
(defaulting to the staged data/case_29/ archive) and writes audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"

INDEX_PAIRS: list[tuple[str, str]] = [
    ("Ball_Hall", "Ball_Hall_Adjusted"),
    ("Banfeld_Raftery", "Banfeld_Raftery_Adjusted"),
    ("C_index", "C_index_Adjusted"),
    ("Det_Ratio", "Det_Ratio_Adjusted"),
]


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the local data/case_29/ directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    if os.environ.get("DATA_DIR"):
        return Path(os.environ["DATA_DIR"])
    repo_root = HERE.parent.parent
    candidates = [
        HERE / "data",
        repo_root / "data" / "case_29",
    ]
    for cand in candidates:
        if (cand / "gdc_tilmap" / "TILMap_TableS1.xlsx").is_file():
            return cand
    raise FileNotFoundError("Could not locate gdc_tilmap/TILMap_TableS1.xlsx; set DATA_DIR.")


def load_tables(data_dir: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load Table S1, TIL-Pattern-Labels.csv, and Adjusted_indices_October_23_2017.tsv."""
    gdc = resolve_data_dir(data_dir) / "gdc_tilmap"
    s1 = pd.read_excel(
        gdc / "TILMap_TableS1.xlsx",
        keep_default_na=True,
        na_values=["", "NA", "NaN", "nan"],
    )
    s1_raw = pd.read_excel(gdc / "TILMap_TableS1.xlsx", keep_default_na=False)
    s1["Global_Pattern"] = s1_raw["Global_Pattern"].replace({"": np.nan, "NA": np.nan})
    pat = pd.read_csv(gdc / "TIL-Pattern-Labels.csv", keep_default_na=False)
    adj_df = pd.read_csv(gdc / "Adjusted_indices_October_23_2017.tsv", sep="\t", low_memory=False)

    s1["total_patches"] = np.where(
        s1["til_percentage"] > 0,
        s1["Number of TIL Patches"] / (s1["til_percentage"] / 100.0),
        np.nan,
    )
    s1["log_area"] = np.log10(s1["total_patches"])
    s1["log_til"] = np.log10(s1["til_percentage"].clip(lower=1e-4))
    s1["TSS"] = s1["ParticipantBarcode"].str.slice(5, 7)
    s1["mol_til"] = s1["Leukocyte Fraction"] * s1["Lymphocytes"]
    return s1, pat, adj_df


def _fit_cox(
    df: pd.DataFrame,
    col: str,
    extra: list[str] | None = None,
    strata: str | None = None,
) -> dict[str, Any]:
    cols = ["OS_time", "OS", col] + (extra or []) + ([strata] if strata else [])
    sub = df[cols].dropna().copy()
    sub = sub[sub["OS_time"] >= 0]
    ev = int(sub["OS"].sum())
    if len(sub) < 20 or ev < 5 or sub[col].std() == 0:
        return {"hr": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n": int(len(sub)), "ev": ev}
    sub["z"] = (sub[col] - sub[col].mean()) / sub[col].std()
    use = ["OS_time", "OS", "z"] + (extra or []) + ([strata] if strata else [])
    for pen in (0.0, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen)
            cph.fit(sub[use], duration_col="OS_time", event_col="OS", strata=strata)
            hr = float(np.exp(cph.params_["z"]))
            lo, hi = [float(v) for v in np.exp(cph.confidence_intervals_.loc["z"].values)]
            p = float(cph.summary.loc["z", "p"])
            if np.isfinite(hr) and np.isfinite(p):
                return {
                    "hr": round(hr, 6),
                    "ci_lo": round(lo, 6),
                    "ci_hi": round(hi, 6),
                    "p": p,
                    "n": int(len(sub)),
                    "ev": ev,
                }
        except Exception:
            continue
    return {"hr": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n": int(len(sub)), "ev": ev}


def _run_52_cox(s1: pd.DataFrame, mode: str) -> pd.DataFrame:
    rows = []
    for st, g in s1.groupby("Study"):
        for rc, ac in INDEX_PAIRS:
            if mode == "paper_adj":
                res = _fit_cox(g, ac)
            elif mode == "winsor1_99":
                sub = g[["OS_time", "OS", ac]].dropna().copy()
                if len(sub) >= 20:
                    q1, q99 = sub[ac].quantile([0.01, 0.99])
                    sub["w"] = sub[ac].clip(q1, q99)
                    res = _fit_cox(sub, "w")
                else:
                    res = {"hr": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n": int(len(sub)), "ev": 0}
            elif mode == "wres_ltil_larea":
                sub = g[["OS_time", "OS", rc, "log_til", "log_area"]].dropna().copy()
                if len(sub) >= 20:
                    sub["wr"] = sm.OLS(sub[rc], sm.add_constant(sub[["log_til", "log_area"]])).fit().resid
                    res = _fit_cox(sub, "wr")
                else:
                    res = {"hr": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n": int(len(sub)), "ev": 0}
            else:
                raise ValueError(f"Unknown mode: {mode}")
            rows.append({"Study": st, "Index": ac, **res})
    df = pd.DataFrame(rows)
    df["p_bh"] = multipletests(df["p"].fillna(1.0), method="fdr_bh")[1]
    return df


def _extract_row(df: pd.DataFrame, study: str, index_col: str) -> dict[str, Any]:
    r = df[(df["Study"] == study) & (df["Index"] == index_col)].iloc[0]
    return {
        "hr": round(float(r["hr"]), 6),
        "ci_lo": round(float(r["ci_lo"]), 6),
        "ci_hi": round(float(r["ci_hi"]), 6),
        "p": float(r["p"]),
        "p_bh": round(float(r["p_bh"]), 6),
        "n": int(r["n"]),
        "ev": int(r["ev"]),
    }


def _fisher_enrich(df: pd.DataFrame, gcol: str, pcol: str, target_g: str, target_p: str) -> dict[str, Any]:
    sub = df[[gcol, pcol]].dropna()
    sub = sub[sub[pcol] != "Indeterminate"]
    ct = pd.crosstab(sub[gcol], sub[pcol])
    tot = int(ct.values.sum())
    rs, cs = ct.sum(axis=1), ct.sum(axis=0)
    rows = []
    for r in ct.index:
        for c in ct.columns:
            a = int(ct.loc[r, c])
            _, p = stats.fisher_exact([[a, int(rs[r]) - a], [int(cs[c]) - a, tot - int(rs[r]) - int(cs[c]) + a]])
            rows.append({"g": r, "pat": c, "obs": a, "exp": float(rs[r] * cs[c] / tot), "p": float(p)})
    res = pd.DataFrame(rows)
    res["p_bh"] = multipletests(res["p"], method="fdr_bh")[1]
    m = res[(res["g"] == target_g) & (res["pat"] == target_p)].iloc[0]
    return {"obs": int(m.obs), "exp": round(float(m.exp), 2), "p": float(m.p), "p_bh": float(m.p_bh), "n": tot}


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    s1, pat, adj_df = load_tables(data_dir)

    # C1: Spatial TIL fraction across 13 tumor types
    study_means = {
        str(k): round(float(v), 4)
        for k, v in s1.groupby("Study")["til_percentage"].mean().sort_values(ascending=False).items()
    }
    stad_mean = float(s1[s1["Study"] == "STAD"]["til_percentage"].mean())
    read_mean = float(s1[s1["Study"] == "READ"]["til_percentage"].mean())
    lusc_mean = float(s1[s1["Study"] == "LUSC"]["til_percentage"].mean())
    uvm_mean = float(s1[s1["Study"] == "UVM"]["til_percentage"].mean())

    # C2: Spatial vs Molecular TIL correlation
    sub_blca = s1[s1["Study"] == "BLCA"][["til_percentage", "mol_til"]].dropna()
    rho_blca, p_blca = stats.spearmanr(sub_blca["til_percentage"], sub_blca["mol_til"])
    sub_uvm = s1[s1["Study"] == "UVM"][["til_percentage", "mol_til"]].dropna()
    rho_uvm, p_uvm = stats.spearmanr(sub_uvm["til_percentage"], sub_uvm["mol_til"])

    # C3: Raw clustering correlations, ANCOVA reverse-engineering & residual confounding
    bh_ce = s1[["Ball_Hall", "CE_mean"]].dropna()
    rho_bh_ce, p_bh_ce = stats.spearmanr(bh_ce["Ball_Hall"], bh_ce["CE_mean"])
    br_nc = s1[["Banfeld_Raftery", "number_of_clusters"]].dropna()
    rho_br_nc, p_br_nc = stats.spearmanr(br_nc["Banfeld_Raftery"], br_nc["number_of_clusters"])

    sub_bh = s1[["Ball_Hall", "Ball_Hall_Adjusted", "til_percentage", "Study"]].dropna()
    d_bh = sub_bh["Ball_Hall"] - sub_bh["Ball_Hall_Adjusted"]
    x_fe = pd.get_dummies(sub_bh[["til_percentage", "Study"]], drop_first=True, dtype=float)
    r2_ancova_bh = float(
        np.corrcoef(d_bh, sm.OLS(sub_bh["Ball_Hall"], sm.add_constant(x_fe)).fit().fittedvalues)[0, 1] ** 2
    )

    merged_adj = pd.merge(
        s1[["ParticipantBarcode", "Ball_Hall_Adjusted"]],
        adj_df[["ParticipantBarcode", "Ball_Hall_Adjusted"]],
        on="ParticipantBarcode",
    ).dropna()
    max_diff_adj = float(np.max(np.abs(merged_adj["Ball_Hall_Adjusted_x"] - merged_adj["Ball_Hall_Adjusted_y"])))

    brca_g = s1[s1["Study"] == "BRCA"]
    skcm_g = s1[s1["Study"] == "SKCM"]
    brca_bh_til_df = brca_g[["Ball_Hall_Adjusted", "til_percentage"]].dropna()
    rho_brca_bh_til, p_brca_bh_til = stats.spearmanr(brca_bh_til_df["Ball_Hall_Adjusted"], brca_bh_til_df["til_percentage"])
    skcm_br_area_df = skcm_g[["Banfeld_Raftery_Adjusted", "total_patches"]].dropna()
    rho_skcm_br_area, p_skcm_br_area = stats.spearmanr(
        skcm_br_area_df["Banfeld_Raftery_Adjusted"], skcm_br_area_df["total_patches"]
    )
    brca_bh_area_df = brca_g[["Ball_Hall_Adjusted", "total_patches"]].dropna()
    rho_brca_bh_area, p_brca_bh_area = stats.spearmanr(
        brca_bh_area_df["Ball_Hall_Adjusted"], brca_bh_area_df["total_patches"]
    )
    skcm_br_til_df = skcm_g[["Banfeld_Raftery_Adjusted", "til_percentage"]].dropna()
    rho_skcm_br_til, p_skcm_br_til = stats.spearmanr(
        skcm_br_til_df["Banfeld_Raftery_Adjusted"], skcm_br_til_df["til_percentage"]
    )

    tss_vc = brca_g["TSS"].value_counts()
    brca_tss = brca_g[brca_g["TSS"].isin(tss_vc[tss_vc >= 5].index)][["log_area", "TSS"]].dropna()
    ss_tot = float(((brca_tss["log_area"] - brca_tss["log_area"].mean()) ** 2).sum())
    ss_bet = float(
        sum(len(gr) * (gr["log_area"].mean() - brca_tss["log_area"].mean()) ** 2 for _, gr in brca_tss.groupby("TSS"))
    )
    r2_brca_tss_area = ss_bet / ss_tot

    # C4: 52-test survival multiverse & targeted diagnostics
    m_base = _run_52_cox(s1, "paper_adj")
    m_win = _run_52_cox(s1, "winsor1_99")
    m_nl = _run_52_cox(s1, "wres_ltil_larea")

    base_bh_cnt = int((m_base["p_bh"] < 0.05).sum())
    win_bh_cnt = int((m_win["p_bh"] < 0.05).sum())
    nl_bh_cnt = int((m_nl["p_bh"] < 0.05).sum())

    brca_base = _extract_row(m_base, "BRCA", "Ball_Hall_Adjusted")
    skcm_base = _extract_row(m_base, "SKCM", "Banfeld_Raftery_Adjusted")
    brca_win = _extract_row(m_win, "BRCA", "Ball_Hall_Adjusted")
    skcm_win = _extract_row(m_win, "SKCM", "Banfeld_Raftery_Adjusted")
    brca_nl = _extract_row(m_nl, "BRCA", "Ball_Hall_Adjusted")
    skcm_nl = _extract_row(m_nl, "SKCM", "Banfeld_Raftery_Adjusted")

    # Model D: TSS-stratified Cox (informative TSS strata with >= 1 event)
    brca_tss_ev = brca_g.groupby("TSS")["OS"].sum()
    brca_tss_sub = brca_g[brca_g["TSS"].isin(brca_tss_ev[brca_tss_ev >= 1].index)]
    brca_tss_cox = _fit_cox(brca_tss_sub, "Ball_Hall_Adjusted", strata="TSS")

    skcm_tss_ev = skcm_g.groupby("TSS")["OS"].sum()
    skcm_tss_sub = skcm_g[skcm_g["TSS"].isin(skcm_tss_ev[skcm_tss_ev >= 1].index)]
    skcm_tss_cox = _fit_cox(skcm_tss_sub, "Banfeld_Raftery_Adjusted", strata="TSS")

    # Model E: SKCM Immune Subtype missingness audit
    skcm_imm_sub = skcm_g[skcm_g["Immune Subtype"].notna()]
    skcm_imm_un = _fit_cox(skcm_imm_sub, "Banfeld_Raftery_Adjusted")
    skcm_imm_st = _fit_cox(skcm_imm_sub, "Banfeld_Raftery_Adjusted", strata="Immune Subtype")

    # Model F: Matched simple-density baseline (log_til)
    brca_ltil = _fit_cox(brca_g, "log_til")
    skcm_ltil = _fit_cox(skcm_g, "log_til")

    # C5: Global structural patterns & Fisher enrichments
    pat_counts = {str(k): int(v) for k, v in pat["PatternLabels"].value_counts().items()}
    f_brca = _fisher_enrich(s1, "Study", "Global_Pattern", "BRCA", "Non-Brisk Focal")
    f_skcm = _fisher_enrich(s1, "Study", "Global_Pattern", "SKCM", "Brisk Band-like")
    f_c3 = _fisher_enrich(s1, "Immune Subtype", "Global_Pattern", "C3", "Brisk Band-like")

    # C6: Brisk vs Non-Brisk molecular Lymphocytes (OLS adjusting for Study + til_percentage)
    s1["Brisk_bin"] = s1["Global_Pattern"].map(
        {
            "Brisk Diffuse": 1.0,
            "Brisk Band-like": 1.0,
            "Non-Brisk Multifocal": 0.0,
            "Non-Brisk Focal": 0.0,
        }
    )
    sg6 = s1[["Lymphocytes", "Brisk_bin", "Study", "til_percentage"]].dropna()
    x6 = pd.get_dummies(sg6[["Brisk_bin", "Study", "til_percentage"]], drop_first=True, dtype=float)
    m6 = sm.OLS(sg6["Lymphocytes"], sm.add_constant(x6)).fit()
    c6_beta = float(m6.params["Brisk_bin"])
    c6_p = float(m6.pvalues["Brisk_bin"])
    c6_n = int(len(sg6))

    metrics: dict[str, Any] = {
        "n_table_s1": int(len(s1)),
        "n_studies": int(s1["Study"].nunique()),
        "n_pattern_labels": int(len(pat)),
        "n_adjusted_tsv": int(len(adj_df)),
        "max_adj_diff": max_diff_adj,
        "stad_til_mean": round(stad_mean, 4),
        "read_til_mean": round(read_mean, 4),
        "lusc_til_mean": round(lusc_mean, 4),
        "uvm_til_mean": round(uvm_mean, 4),
        "study_til_means": study_means,
        "blca_mol_rho": round(float(rho_blca), 4),
        "blca_mol_p": float(p_blca),
        "blca_mol_n": int(len(sub_blca)),
        "uvm_mol_rho": round(float(rho_uvm), 4),
        "uvm_mol_p": float(p_uvm),
        "uvm_mol_n": int(len(sub_uvm)),
        "bh_ce_rho": round(float(rho_bh_ce), 4),
        "bh_ce_p": float(p_bh_ce),
        "bh_ce_n": int(len(bh_ce)),
        "br_ncl_rho": round(float(rho_br_nc), 4),
        "br_ncl_p": float(p_br_nc),
        "br_ncl_n": int(len(br_nc)),
        "ancova_r2_bh": round(r2_ancova_bh, 6),
        "ancova_n": int(len(sub_bh)),
        "brca_bh_adj_til_rho": round(float(rho_brca_bh_til), 4),
        "brca_bh_adj_til_p": float(p_brca_bh_til),
        "brca_bh_adj_til_n": int(len(brca_bh_til_df)),
        "brca_bh_adj_area_rho": round(float(rho_brca_bh_area), 4),
        "brca_bh_adj_area_p": float(p_brca_bh_area),
        "skcm_br_adj_area_rho": round(float(rho_skcm_br_area), 4),
        "skcm_br_adj_area_p": float(p_skcm_br_area),
        "skcm_br_adj_area_n": int(len(skcm_br_area_df)),
        "skcm_br_adj_til_rho": round(float(rho_skcm_br_til), 4),
        "skcm_br_adj_til_p": float(p_skcm_br_til),
        "brca_tss_log_area_r2": round(r2_brca_tss_area, 4),
        "brca_tss_log_area_n": int(len(brca_tss)),
        "paper_reported_bh_sig_count": 5,
        "base_bh_sig_count": base_bh_cnt,
        "winsor_bh_sig_count": win_bh_cnt,
        "nl_area_bh_sig_count": nl_bh_cnt,
        "brca_base": brca_base,
        "skcm_base": skcm_base,
        "brca_winsor": brca_win,
        "skcm_winsor": skcm_win,
        "brca_nl": brca_nl,
        "skcm_nl": skcm_nl,
        "brca_tss": brca_tss_cox,
        "skcm_tss": skcm_tss_cox,
        "skcm_imm_unstrat": skcm_imm_un,
        "skcm_imm_strat": skcm_imm_st,
        "brca_log_til": brca_ltil,
        "skcm_log_til": skcm_ltil,
        "pattern_counts_5202": pat_counts,
        "c5_brca_non_brisk_focal": f_brca,
        "c5_skcm_brisk_band_like": f_skcm,
        "c5_immune_c3_brisk_band_like": f_c3,
        "c6_ols_lymph_beta": round(c6_beta, 5),
        "c6_ols_lymph_p": c6_p,
        "c6_ols_lymph_n": c6_n,
    }
    return metrics


def main() -> None:
    metrics = run_audit()
    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} ({len(metrics)} top-level keys)")


if __name__ == "__main__":
    main()
