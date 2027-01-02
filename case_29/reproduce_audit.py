#!/usr/bin/env python3
"""Deterministic offline reproduction & stress-test audit for Case 29:
Saltz et al., Cell Reports (2018) — PMC5943714.

Reads the official NCI GDC TILMap publication tables from DATA_DIR
(defaulting to ../data/case_29) and writes flat deterministic metrics to
`audit_metrics.json` and aggregate summaries to `intermediate_results.json`.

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
import statsmodels.api as sm
from lifelines import CoxPHFitter
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CASE_ID = "case_29"
HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "audit_metrics.json"
OUT_INTER = HERE / "intermediate_results.json"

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
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        if os.environ.get(env_key):
            return Path(os.environ[env_key])
    candidates = [
        HERE.parent / "data" / CASE_ID,
        HERE / "data",
        HERE.parent.parent / "data" / CASE_ID,
    ]
    for cand in candidates:
        if (cand / "gdc_tilmap" / "TILMap_TableS1.xlsx").is_file():
            return cand
    return candidates[0]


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


def audit_spatial_til_and_molecular(
    data_dir: Path | None = None,
    _tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit pan-cancer spatial TIL fractions across 13 tumor types and spatial-molecular concordance."""
    s1, pat, adj_df = _tables if _tables is not None else load_tables(data_dir)
    merged_adj = pd.merge(
        s1[["ParticipantBarcode", "Ball_Hall_Adjusted"]],
        adj_df[["ParticipantBarcode", "Ball_Hall_Adjusted"]],
        on="ParticipantBarcode",
    ).dropna()
    max_diff_adj = float(np.max(np.abs(merged_adj["Ball_Hall_Adjusted_x"] - merged_adj["Ball_Hall_Adjusted_y"])))

    sub_blca = s1[s1["Study"] == "BLCA"][["til_percentage", "mol_til"]].dropna()
    rho_blca, p_blca = stats.spearmanr(sub_blca["til_percentage"], sub_blca["mol_til"])
    sub_uvm = s1[s1["Study"] == "UVM"][["til_percentage", "mol_til"]].dropna()
    rho_uvm, p_uvm = stats.spearmanr(sub_uvm["til_percentage"], sub_uvm["mol_til"])

    return {
        "n_table_s1": int(len(s1)),
        "n_studies": int(s1["Study"].nunique()),
        "n_pattern_labels": int(len(pat)),
        "n_adjusted_tsv": int(len(adj_df)),
        "max_adj_diff": max_diff_adj,
        "stad_til_mean": round(float(s1[s1["Study"] == "STAD"]["til_percentage"].mean()), 4),
        "read_til_mean": round(float(s1[s1["Study"] == "READ"]["til_percentage"].mean()), 4),
        "lusc_til_mean": round(float(s1[s1["Study"] == "LUSC"]["til_percentage"].mean()), 4),
        "skcm_til_mean": round(float(s1[s1["Study"] == "SKCM"]["til_percentage"].mean()), 4),
        "brca_til_mean": round(float(s1[s1["Study"] == "BRCA"]["til_percentage"].mean()), 4),
        "uvm_til_mean": round(float(s1[s1["Study"] == "UVM"]["til_percentage"].mean()), 4),
        "blca_mol_rho": round(float(rho_blca), 4),
        "blca_mol_p": float(p_blca),
        "blca_mol_n": int(len(sub_blca)),
        "uvm_mol_rho": round(float(rho_uvm), 4),
        "uvm_mol_p": float(p_uvm),
        "uvm_mol_n": int(len(sub_uvm)),
    }


def audit_clustering_residualization(
    data_dir: Path | None = None,
    _tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit raw clustering metric correlations, ANCOVA reverse-engineering, and residual tissue-area/TSS confounding."""
    s1, _, _ = _tables if _tables is not None else load_tables(data_dir)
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

    return {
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
    }


def audit_survival_multiverse(
    data_dir: Path | None = None,
    _tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit 52-test pan-cancer Cox survival multiverse, TSS stratification, and simple log_til baselines."""
    s1, _, _ = _tables if _tables is not None else load_tables(data_dir)
    brca_g = s1[s1["Study"] == "BRCA"]
    skcm_g = s1[s1["Study"] == "SKCM"]

    m_base = _run_52_cox(s1, "paper_adj")
    m_win = _run_52_cox(s1, "winsor1_99")
    m_nl = _run_52_cox(s1, "wres_ltil_larea")

    brca_base = _extract_row(m_base, "BRCA", "Ball_Hall_Adjusted")
    skcm_base = _extract_row(m_base, "SKCM", "Banfeld_Raftery_Adjusted")
    brca_win = _extract_row(m_win, "BRCA", "Ball_Hall_Adjusted")
    skcm_win = _extract_row(m_win, "SKCM", "Banfeld_Raftery_Adjusted")
    brca_nl = _extract_row(m_nl, "BRCA", "Ball_Hall_Adjusted")
    skcm_nl = _extract_row(m_nl, "SKCM", "Banfeld_Raftery_Adjusted")

    brca_tss_ev = brca_g.groupby("TSS")["OS"].sum()
    brca_tss_sub = brca_g[brca_g["TSS"].isin(brca_tss_ev[brca_tss_ev >= 1].index)]
    brca_tss_cox = _fit_cox(brca_tss_sub, "Ball_Hall_Adjusted", strata="TSS")

    skcm_tss_ev = skcm_g.groupby("TSS")["OS"].sum()
    skcm_tss_sub = skcm_g[skcm_g["TSS"].isin(skcm_tss_ev[skcm_tss_ev >= 1].index)]
    skcm_tss_cox = _fit_cox(skcm_tss_sub, "Banfeld_Raftery_Adjusted", strata="TSS")

    skcm_imm_sub = skcm_g[skcm_g["Immune Subtype"].notna()]
    skcm_imm_un = _fit_cox(skcm_imm_sub, "Banfeld_Raftery_Adjusted")
    skcm_imm_st = _fit_cox(skcm_imm_sub, "Banfeld_Raftery_Adjusted", strata="Immune Subtype")

    brca_ltil = _fit_cox(brca_g, "log_til")
    skcm_ltil = _fit_cox(skcm_g, "log_til")

    out: dict[str, Any] = {
        "paper_reported_bh_sig_count": 5,
        "base_bh_sig_count": int((m_base["p_bh"] < 0.05).sum()),
        "winsor_bh_sig_count": int((m_win["p_bh"] < 0.05).sum()),
        "nl_area_bh_sig_count": int((m_nl["p_bh"] < 0.05).sum()),
    }
    for prefix, rec in (
        ("brca_base", brca_base),
        ("skcm_base", skcm_base),
        ("brca_winsor", brca_win),
        ("skcm_winsor", skcm_win),
        ("brca_nl", brca_nl),
        ("skcm_nl", skcm_nl),
        ("brca_tss", brca_tss_cox),
        ("skcm_tss", skcm_tss_cox),
        ("skcm_imm_unstrat", skcm_imm_un),
        ("skcm_imm_strat", skcm_imm_st),
        ("brca_log_til", brca_ltil),
        ("skcm_log_til", skcm_ltil),
    ):
        for k, v in rec.items():
            out[f"{prefix}_{k}"] = v
    return out


def audit_global_patterns_and_lymphocytes(
    data_dir: Path | None = None,
    _tables: tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Audit global structural pattern counts (N=5,202), Fisher enrichments, and molecular lymphocyte OLS."""
    s1, pat, _ = _tables if _tables is not None else load_tables(data_dir)
    pat_counts = {str(k): int(v) for k, v in pat["PatternLabels"].value_counts().items()}
    f_brca = _fisher_enrich(s1, "Study", "Global_Pattern", "BRCA", "Non-Brisk Focal")
    f_skcm = _fisher_enrich(s1, "Study", "Global_Pattern", "SKCM", "Brisk Band-like")
    f_c3 = _fisher_enrich(s1, "Immune Subtype", "Global_Pattern", "C3", "Brisk Band-like")

    s1_c = s1.copy()
    s1_c["Brisk_bin"] = s1_c["Global_Pattern"].map(
        {
            "Brisk Diffuse": 1.0,
            "Brisk Band-like": 1.0,
            "Non-Brisk Multifocal": 0.0,
            "Non-Brisk Focal": 0.0,
        }
    )
    sg6 = s1_c[["Lymphocytes", "Brisk_bin", "Study", "til_percentage"]].dropna()
    x6 = pd.get_dummies(sg6[["Brisk_bin", "Study", "til_percentage"]], drop_first=True, dtype=float)
    m6 = sm.OLS(sg6["Lymphocytes"], sm.add_constant(x6)).fit()

    return {
        "pat_count_brisk_diffuse": pat_counts.get("Brisk Diffuse", 0),
        "pat_count_brisk_band_like": pat_counts.get("Brisk Band-like", 0),
        "pat_count_non_brisk_multifocal": pat_counts.get("Non-Brisk Multifocal", 0),
        "pat_count_non_brisk_focal": pat_counts.get("Non-Brisk Focal", 0),
        "pat_count_none": pat_counts.get("None", 0),
        "pat_count_indeterminate": pat_counts.get("Indeterminate", 0),
        "c5_brca_nbf_obs": f_brca["obs"],
        "c5_brca_nbf_exp": f_brca["exp"],
        "c5_brca_nbf_p": f_brca["p"],
        "c5_brca_nbf_p_bh": f_brca["p_bh"],
        "c5_brca_nbf_n": f_brca["n"],
        "c5_skcm_bbl_obs": f_skcm["obs"],
        "c5_skcm_bbl_exp": f_skcm["exp"],
        "c5_skcm_bbl_p": f_skcm["p"],
        "c5_skcm_bbl_p_bh": f_skcm["p_bh"],
        "c5_immune_c3_bbl_obs": f_c3["obs"],
        "c5_immune_c3_bbl_exp": f_c3["exp"],
        "c5_immune_c3_bbl_p": f_c3["p"],
        "c5_immune_c3_bbl_p_bh": f_c3["p_bh"],
        "c5_immune_c3_bbl_n": f_c3["n"],
        "c6_ols_lymph_beta": round(float(m6.params["Brisk_bin"]), 5),
        "c6_ols_lymph_p": float(m6.pvalues["Brisk_bin"]),
        "c6_ols_lymph_n": int(len(sg6)),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = load_tables(data_dir)
    c12 = audit_spatial_til_and_molecular(_tables=tables)
    c3 = audit_clustering_residualization(_tables=tables)
    c4 = audit_survival_multiverse(_tables=tables)
    c56 = audit_global_patterns_and_lymphocytes(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c12, c3, c4, c56):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "pancancer_table_s1": {
                "eligible_n": c12["n_table_s1"],
                "evaluated_n": c12["n_table_s1"],
                "note": "All 4,612 TCGA participants across 13 tumor types in TILMap_TableS1.xlsx.",
            },
            "blca_spatial_molecular": {
                "eligible_n": c12["n_table_s1"],
                "evaluated_n": c12["blca_mol_n"],
                "note": "BLCA participants with both spatial til_percentage and molecular TIL fraction.",
            },
            "pancancer_ancova": {
                "eligible_n": c12["n_table_s1"],
                "evaluated_n": c3["ancova_n"],
                "note": "Participants with non-missing Ball_Hall, Ball_Hall_Adjusted, til_percentage, and Study.",
            },
            "brca_os_survival": {
                "eligible_n": c4["brca_log_til_n"],
                "evaluated_n": c4["brca_base_n"],
                "events": c4["brca_base_ev"],
                "non_events": c4["brca_base_n"] - c4["brca_base_ev"],
                "note": "BRCA participants with non-missing OS and Ball_Hall_Adjusted (130 OS events; TSS-stratified N=873).",
            },
            "skcm_os_survival": {
                "eligible_n": c4["skcm_log_til_n"],
                "evaluated_n": c4["skcm_base_n"],
                "events": c4["skcm_base_ev"],
                "non_events": c4["skcm_base_n"] - c4["skcm_base_ev"],
                "note": "SKCM participants with non-missing OS and Banfeld_Raftery_Adjusted (177 OS events; TSS-stratified N=357).",
            },
            "global_pattern_enrichment": {
                "eligible_n": c12["n_table_s1"],
                "evaluated_n": c56["c5_brca_nbf_n"],
                "note": "Table S1 participants with non-Indeterminate Global_Pattern labels (5,202 slides in TIL-Pattern-Labels.csv).",
            },
            "molecular_lymphocyte_ols": {
                "eligible_n": c12["n_table_s1"],
                "evaluated_n": c56["c6_ols_lymph_n"],
                "note": "Table S1 participants with Brisk vs Non-Brisk Global_Pattern, Study, til_percentage, and molecular Lymphocytes.",
            },
        },
        "model_settings_and_seeds": {
            "alpha": 0.05,
            "estimator": "lifelines.CoxPHFitter (1-SD z-scored, penalizer ladder 0.0/0.01/0.1), statsmodels OLS, BH-FDR across 52 tests, two-sided Fisher exact & Spearman tests",
            "notes": "Table S1 omits clinical age and sex covariates; Models A-F evaluate Table S1 OS directly with within-cancer log_til+log_area residualization and TSS stratification.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_52TEST_BH_NONLINEAR_AREA",
                "label": "52-test BH<0.05 survival count: Table S1 baseline vs log_til+log_area residualized",
                "assumption_changed": "Residualize each raw clustering index within cancer type on log_til and log_area before fitting 52 Cox models",
                "baseline_value": float(c4["base_bh_sig_count"]),
                "perturbed_value": float(c4["nl_area_bh_sig_count"]),
                "delta": round(float(c4["nl_area_bh_sig_count"]) - float(c4["base_bh_sig_count"]), 6),
                "baseline_metric_key": "base_bh_sig_count",
                "perturbed_metric_key": "nl_area_bh_sig_count",
                "p_value": None,
                "n_evaluated": 52,
                "direction_preserved": False,
                "note": "FDR-significant survival associations drop from 1/52 on Table S1 (vs 5/52 reported with age/sex) to 0/52 after nonlinear density and tissue-area adjustment.",
            },
            {
                "check_id": "S2_BRCA_BALL_HALL_NONLINEAR_AREA",
                "label": "BRCA Ball_Hall OS HR: Table S1 baseline vs log_til+log_area residualized",
                "assumption_changed": "Residualize BRCA Ball_Hall on log_til and log_area",
                "baseline_value": c4["brca_base_hr"],
                "perturbed_value": c4["brca_nl_hr"],
                "delta": round(c4["brca_nl_hr"] - c4["brca_base_hr"], 6),
                "baseline_metric_key": "brca_base_hr",
                "perturbed_metric_key": "brca_nl_hr",
                "p_value": c4["brca_nl_p"],
                "p_value_metric_key": "brca_nl_p",
                "n_evaluated": c4["brca_nl_n"],
                "direction_preserved": True,
                "note": "BRCA Ball_Hall attenuates from HR=1.177 (p=0.00324, BH=0.084) to non-significant HR=1.098 (p=0.146, BH=0.823).",
            },
            {
                "check_id": "S3_BRCA_BALL_HALL_TSS_STRATA",
                "label": "BRCA Ball_Hall_Adjusted OS HR: unstratified vs TSS-stratified",
                "assumption_changed": "Stratify baseline hazard by TCGA Tissue Source Site (TSS)",
                "baseline_value": c4["brca_base_hr"],
                "perturbed_value": c4["brca_tss_hr"],
                "delta": round(c4["brca_tss_hr"] - c4["brca_base_hr"], 6),
                "baseline_metric_key": "brca_base_hr",
                "perturbed_metric_key": "brca_tss_hr",
                "p_value": c4["brca_tss_p"],
                "p_value_metric_key": "brca_tss_p",
                "n_evaluated": c4["brca_tss_n"],
                "direction_preserved": True,
                "note": "Hospital-site stratification attenuates BRCA Ball_Hall_Adjusted to null (HR=1.097, p=0.181).",
            },
            {
                "check_id": "S4_SKCM_BANFELD_NONLINEAR_AREA",
                "label": "SKCM Banfeld_Raftery OS HR: Table S1 baseline vs log_til+log_area residualized",
                "assumption_changed": "Residualize SKCM Banfeld_Raftery on log_til and log_area",
                "baseline_value": c4["skcm_base_hr"],
                "perturbed_value": c4["skcm_nl_hr"],
                "delta": round(c4["skcm_nl_hr"] - c4["skcm_base_hr"], 6),
                "baseline_metric_key": "skcm_base_hr",
                "perturbed_metric_key": "skcm_nl_hr",
                "p_value": c4["skcm_nl_p"],
                "p_value_metric_key": "skcm_nl_p",
                "n_evaluated": c4["skcm_nl_n"],
                "direction_preserved": True,
                "note": "SKCM retains nominal significance (HR=0.758, p=0.00171) but misses BH<0.05 (BH=0.089) and is weaker than simple log_til (HR=0.738, p=8.34e-6).",
            },
            {
                "check_id": "S5_SKCM_BANFELD_TSS_STRATA",
                "label": "SKCM Banfeld_Raftery_Adjusted OS HR: unstratified vs TSS-stratified",
                "assumption_changed": "Stratify SKCM baseline hazard by TCGA Tissue Source Site (TSS)",
                "baseline_value": c4["skcm_base_hr"],
                "perturbed_value": c4["skcm_tss_hr"],
                "delta": round(c4["skcm_tss_hr"] - c4["skcm_base_hr"], 6),
                "baseline_metric_key": "skcm_base_hr",
                "perturbed_metric_key": "skcm_tss_hr",
                "p_value": c4["skcm_tss_p"],
                "p_value_metric_key": "skcm_tss_p",
                "n_evaluated": c4["skcm_tss_n"],
                "direction_preserved": True,
                "note": "SKCM Banfeld_Raftery_Adjusted strengthens under TSS stratification (HR=0.698, p=0.000478).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    OUT_JSON.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    OUT_INTER.write_text(json.dumps(intermediates, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON.name} ({len(metrics)} flat keys) and {OUT_INTER.name}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
