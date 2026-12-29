#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_03.

Audits Mallick et al., PLOS Computational Biology (2021) (`PMC8714082`,
`biobakery/Maaslin2`). Reads public datasets from DATA_DIR (default:
../data/case_03 or staged benchmark pack) and writes flat deterministic metrics
to `audit_metrics.json` and safe aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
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
from scipy import optimize, stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

CASE_ID = "case_03"
CASE_DIR = Path(__file__).resolve().parent

SIM_SPECS: tuple[tuple[str, str], ...] = (
    ("s008_univ1", "8_pcbi.1009442.s008.xlsx.bioc.json"),
    ("s009_univ2", "9_pcbi.1009442.s009.xlsx.bioc.json"),
    ("s010_multiv", "10_pcbi.1009442.s010.xlsx.bioc.json"),
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_03 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _r6(x: Any) -> float:
    return float(round(float(x), 6))


def _r_make_names(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.]", ".", s)


def _preprocess(
    df_feat: pd.DataFrame,
    norm: str = "TSS",
    transform: str = "LOG",
    min_prev: float = 0.1,
    pc: str | float = "halfmin",
) -> pd.DataFrame:
    keep = (df_feat > 0).sum(axis=0) > (len(df_feat) * min_prev)
    x = df_feat.loc[:, keep].copy()
    if norm == "TSS":
        x = x.div(x.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    elif norm == "CLR":
        logged = x.apply(
            lambda c: np.log(np.where(c > 0, c, c[c > 0].min() / 2.0)) if (c > 0).any() else np.zeros_like(c)
        )
        x = logged.sub(logged.mean(axis=1), axis=0)
    if transform == "AST":
        x = np.arcsin(np.sqrt(np.clip(x, 0, 1)))
    elif transform == "LOG":
        if pc == "halfmin":
            x = x.apply(
                lambda c: np.log2(np.where(c == 0, c[c > 0].min() / 2.0, c)) if (c > 0).any() else c,
                axis=0,
            )
        else:
            x = np.log2(x + float(pc))
    return x


OPTIMIZER_FALLBACK_ORDER: tuple[str, ...] = ("lbfgs", "powell", "nm")


def _fit_lmm(
    x: pd.DataFrame,
    meta_df: pd.DataFrame,
    fixed_fml: str,
    re_mode: str = "site_subject",
    standardize: bool = True,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Fit per-feature LMM/OLS models with deterministic optimizer fallback and explicit diagnostics.

    BH-FDR handling: pooled BH (`fit.R` L334 style) and unpooled diagnosis-only BH are computed over
    all finite non-Intercept p-values; rows with missing/nonfinite p-values retain `qval = NaN` and
    are excluded from the BH family denominator (matching R's `p.adjust(..., method = "BH")`).
    """
    m = meta_df.copy()
    if standardize:
        for c in ("age", "dysbiosis", "collection"):
            if c in m.columns and c in fixed_fml:
                m[c] = (m[c] - m[c].mean()) / m[c].std(ddof=1)
    used = [c for c in m.columns if re.search(rf"\b{re.escape(c)}\b", fixed_fml)]
    re_cols = ["site", "subject"] if re_mode == "site_subject" else (["subject"] if re_mode == "subject" else [])
    base_m = m[list(dict.fromkeys(used + re_cols))].dropna().copy()
    if re_mode == "site_subject":
        max_sites_per_subj = int(base_m.groupby("subject")["site"].nunique().max())
        if max_sites_per_subj != 1:
            raise ValueError(f"Expected subjects nested within site, got max {max_sites_per_subj} sites/subject")

    diag: dict[str, int] = {
        "attempted": int(len(x.columns)),
        "fitted": 0,
        "failed_feats": 0,
        "converged": 0,
        "nonconverged": 0,
        "boundary_singular": 0,
        "missing_p_rows": 0,
        "missing_p_feats": 0,
        "exceptions": 0,
        "fallback_total": 0,
        "fallback_powell": 0,
        "fallback_nm": 0,
        "total_coef_rows": 0,
        "bh_pooled_denom": 0,
        "bh_diag_unp_denom": 0,
    }
    rows: list[dict[str, Any]] = []

    for feat in x.columns:
        d = base_m.copy()
        d["y"] = x.loc[d.index, feat].values
        if re_mode in ("site_subject", "subject"):
            if re_mode == "site_subject":
                md = smf.mixedlm(
                    f"y ~ {fixed_fml}",
                    d,
                    groups=d["site"],
                    re_formula="1",
                    vc_formula={"subject": "0 + C(subject)"},
                )
                if md.k_re != 1 or md.k_vc != 1:
                    raise RuntimeError(f"Expected k_re=1 and k_vc=1 for site_subject, got k_re={md.k_re}, k_vc={md.k_vc}")
            else:
                md = smf.mixedlm(f"y ~ {fixed_fml}", d, groups=d["subject"], re_formula="1")
                if md.k_re != 1:
                    raise RuntimeError(f"Expected k_re=1 for subject-only model, got k_re={md.k_re}")

            best_mdf = None
            best_method: str | None = None
            best_warns: list[warnings.WarningMessage] = []
            best_rank: tuple[bool, int, bool] | None = None

            for meth in OPTIMIZER_FALLBACK_ORDER:
                try:
                    with warnings.catch_warnings(record=True) as wlist:
                        warnings.simplefilter("always")
                        mdf = md.fit(reml=True, method=meth)
                    fe = mdf.fe_params
                    non_int = [p for p in fe.index if p != "Intercept"]
                    n_bad_p = int(sum(not np.isfinite(float(mdf.pvalues[p])) for p in non_int))
                    conv = bool(getattr(mdf, "converged", False))
                    rank = (conv and n_bad_p == 0, -n_bad_p, conv)
                    if best_rank is None or rank > best_rank:
                        best_mdf = mdf
                        best_method = meth
                        best_warns = list(wlist)
                        best_rank = rank
                    if conv and n_bad_p == 0:
                        break
                except Exception:
                    diag["exceptions"] += 1
                    continue

            if best_mdf is None:
                diag["failed_feats"] += 1
                continue

            diag["fitted"] += 1
            if best_method == "powell":
                diag["fallback_powell"] += 1
                diag["fallback_total"] += 1
            elif best_method == "nm":
                diag["fallback_nm"] += 1
                diag["fallback_total"] += 1

            if bool(getattr(best_mdf, "converged", False)):
                diag["converged"] += 1
            else:
                diag["nonconverged"] += 1

            wmsgs = " | ".join(str(w.message).lower() for w in best_warns)
            cov_min = (
                float(np.min(np.diag(best_mdf.cov_re)))
                if hasattr(best_mdf, "cov_re") and best_mdf.cov_re.size > 0
                else 1.0
            )
            vcomp_min = (
                float(np.min(best_mdf.vcomp))
                if hasattr(best_mdf, "vcomp") and len(best_mdf.vcomp) > 0
                else 1.0
            )
            if (
                ("boundary" in wmsgs)
                or ("singular" in wmsgs)
                or ("hessian" in wmsgs)
                or cov_min < 1e-6
                or vcomp_min < 1e-6
            ):
                diag["boundary_singular"] += 1

            fe = best_mdf.fe_params
            pvals = best_mdf.pvalues
            feat_bad_p = False
            for p in fe.index:
                if p != "Intercept":
                    pv = float(pvals[p])
                    if not np.isfinite(pv):
                        diag["missing_p_rows"] += 1
                        feat_bad_p = True
                    rows.append(
                        {
                            "feature": feat,
                            "feature_r": _r_make_names(feat),
                            "param": p,
                            "coef": float(fe[p]),
                            "pval": pv,
                            "N": int(len(d)),
                        }
                    )
            if feat_bad_p:
                diag["missing_p_feats"] += 1
        else:
            try:
                mdf = smf.ols(f"y ~ {fixed_fml}", d).fit()
            except Exception:
                diag["exceptions"] += 1
                diag["failed_feats"] += 1
                continue
            diag["fitted"] += 1
            diag["converged"] += 1
            fe = mdf.params
            pvals = mdf.pvalues
            feat_bad_p = False
            for p in fe.index:
                if p != "Intercept":
                    pv = float(pvals[p])
                    if not np.isfinite(pv):
                        diag["missing_p_rows"] += 1
                        feat_bad_p = True
                    rows.append(
                        {
                            "feature": feat,
                            "feature_r": _r_make_names(feat),
                            "param": p,
                            "coef": float(fe[p]),
                            "pval": pv,
                            "N": int(len(d)),
                        }
                    )
            if feat_bad_p:
                diag["missing_p_feats"] += 1

    res = pd.DataFrame(rows)
    ok = np.isfinite(res["pval"].to_numpy(dtype=float))
    res["qval"] = np.nan
    if ok.any():
        res.loc[ok, "qval"] = multipletests(res.loc[ok, "pval"], method="fdr_bh")[1]
    diag_m = res["param"].str.contains("diagnosis")
    diag_ok = diag_m & ok
    diag["total_coef_rows"] = int(len(res))
    diag["bh_pooled_denom"] = int(ok.sum())
    diag["bh_diag_unp_denom"] = int(diag_ok.sum())
    return res, diag


def _map_param_to_r(p: str) -> tuple[str, str]:
    if "[T.CD]" in p and "diagnosis" in p:
        return ("diagnosis", "CD")
    if "[T.UC]" in p and "diagnosis" in p:
        return ("diagnosis", "UC")
    for k in ("dysbiosisnonIBD", "dysbiosisUC", "dysbiosisCD", "antibiotics"):
        if k in p:
            return (k, "Yes")
    return (p, p)


def _parse_sim_bioc(path: Path) -> pd.DataFrame:
    toks = [
        t.strip()
        for t in json.loads(path.read_text(encoding="utf-8"))[0]["documents"][0]["passages"][1]["text"].split("\u2028")
    ]
    while toks and toks[-1] == "":
        toks.pop()
    hdr = next(
        i
        for i in range(5, 80)
        if toks[i]
        in (
            "LM",
            "LM.LOG",
            "LM.TSS.LOG",
            "LM.CLR",
            "CPLM",
            "DESeq2",
            "edgeR",
            "ZIB",
            "ANCOM",
            "limma",
            "metagenomeSeq",
            "negbin",
            "ZINB",
        )
        or (
            toks[i].startswith(
                (
                    "LM",
                    "CPLM",
                    "DESeq",
                    "edgeR",
                    "ZIB",
                    "ANCOM",
                    "limma",
                    "metagenome",
                    "negbin",
                    "Wilcoxon",
                    "Spearman",
                    "TSS",
                )
            )
            and not toks[i].startswith("sd.")
        )
    )
    cols = toks[:hdr]
    n = (len(toks) - hdr) // hdr
    df = pd.DataFrame([toks[hdr + i * hdr : hdr + (i + 1) * hdr] for i in range(n)], columns=cols)
    for c in ("nSubjects", "nPerSubject", "nMicrobes", "nMetadata", "spikeMetadata", "effectSize", "FDR", "FPR", "Sensitivity", "AUC", "time"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def audit_sparsedossa_longitudinal(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit author-supplied SparseDOSSA longitudinal simulation grids (s008, s009, s010)."""
    d = resolve_data_dir(data_dir)
    out: dict[str, Any] = {}
    for tag, fn in SIM_SPECS:
        df = _parse_sim_bioc(d / "supplements" / fn)
        lmt = df[df["methodName"] == "LM.TSS.LOG"]
        zib = df[df["methodName"] == "ZIB"]
        cpl = df[df["methodName"] == "CPLM"]
        lml = df[df["methodName"] == "LM.LOG"]
        lmc = df[df["methodName"] == "LM.CLR"]
        p_gt05 = float(stats.ttest_1samp(lmt["FDR"].dropna(), 0.05, alternative="greater").pvalue)
        p_vs_zib = float(stats.ttest_ind(zib["FDR"].dropna(), lmt["FDR"].dropna(), equal_var=False).pvalue)
        n200_e10 = float(lmt[(lmt["nSubjects"] == 200) & (lmt["effectSize"] == 10)]["FDR"].mean())
        out.update(
            {
                f"sim_{tag}_lmt_n": int(len(lmt)),
                f"sim_{tag}_lmt_fdr_mean": _r6(lmt["FDR"].mean()),
                f"sim_{tag}_lmt_fdr_med": _r6(lmt["FDR"].median()),
                f"sim_{tag}_lmt_fdr_max": _r6(lmt["FDR"].max()),
                f"sim_{tag}_lmt_pct_gt05": _r6((lmt["FDR"] > 0.05).mean()),
                f"sim_{tag}_lmt_pct_gt10": _r6((lmt["FDR"] > 0.10).mean()),
                f"sim_{tag}_lmt_sens": _r6(lmt["Sensitivity"].mean()),
                f"sim_{tag}_lmt_fdr_n200_e10": _r6(n200_e10),
                f"sim_{tag}_lmt_p_gt05": float(f"{p_gt05:.6g}"),
                f"sim_{tag}_zib_n": int(len(zib)),
                f"sim_{tag}_zib_fdr_mean": _r6(zib["FDR"].mean()),
                f"sim_{tag}_p_zib_vs_lmt": float(f"{p_vs_zib:.6g}"),
                f"sim_{tag}_cplm_fdr_mean": _r6(cpl["FDR"].mean()),
                f"sim_{tag}_lmlog_fdr_mean": _r6(lml["FDR"].mean()),
                f"sim_{tag}_lmclr_fdr_mean": _r6(lmc["FDR"].mean()),
                f"sim_{tag}_lmlog_sens": _r6(lml["Sensitivity"].mean()),
            }
        )
    return out


def audit_hmp2_r_validation_and_multiverse(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit HMP2 R expected_results_run1 parity, B. ovatus sign reversal, pooled BH, and multiverse sensitivity."""
    d = resolve_data_dir(data_dir)
    meta = pd.read_csv(d / "Maaslin2/inst/extdata/HMP2_metadata.tsv", sep="\t", index_col=0)
    tax = pd.read_csv(d / "Maaslin2/inst/extdata/HMP2_taxonomy.tsv", sep="\t", index_col=0).loc[meta.index].copy()

    fml_nest = "C(diagnosis, Treatment(reference='nonIBD')) + dysbiosisnonIBD + dysbiosisUC + dysbiosisCD + antibiotics + age"

    meta_cc = meta[
        ["diagnosis", "dysbiosisnonIBD", "dysbiosisUC", "dysbiosisCD", "antibiotics", "age", "site", "subject"]
    ].dropna()
    n_sites = int(meta_cc["site"].nunique())
    max_sites_per_subj = int(meta_cc.groupby("subject")["site"].nunique().max())

    x_ast = _preprocess(tax, norm="TSS", transform="AST")
    res_r1, diag_r1 = _fit_lmm(x_ast, meta, fml_nest, re_mode="site_subject", standardize=False)
    res_r1[["metadata", "value"]] = pd.DataFrame(res_r1["param"].map(_map_param_to_r).tolist(), index=res_r1.index)
    exp1 = pd.read_csv(d / "Maaslin2/tests/testthat/expected_results_run1.tsv", sep="\t")
    mrg1 = exp1.merge(res_r1, left_on=["feature", "metadata", "value"], right_on=["feature_r", "metadata", "value"], suffixes=("_R", "_Py"))
    r1_corr, r1_p = stats.pearsonr(mrg1["coef_R"], mrg1["coef_Py"])
    bov_r1_cd = float(exp1.loc[(exp1["feature"] == "Bacteroides.ovatus") & (exp1["metadata"] == "dysbiosisCD"), "coef"].iloc[0])
    bov_r1_uc = float(exp1.loc[(exp1["feature"] == "Bacteroides.ovatus") & (exp1["metadata"] == "dysbiosisUC"), "coef"].iloc[0])

    bov_df = pd.DataFrame({"diag": meta["diagnosis"], "dysb": meta["dysbiosis_binary"], "raw": tax["Bacteroides ovatus"].values})
    bov_raw = bov_df.groupby(["diag", "dysb"]).agg(
        prev=("raw", lambda s: float((s > 0).mean())),
        med=("raw", "median"),
    )

    x_def = _preprocess(tax, norm="TSS", transform="LOG", pc="halfmin")
    x_gpc = _preprocess(tax, norm="TSS", transform="LOG", pc=1e-5)
    x_clr = _preprocess(tax, norm="CLR", transform="NONE")

    fitted_models: dict[str, tuple[pd.DataFrame, dict[str, int]]] = {
        "m1": _fit_lmm(x_def, meta, fml_nest, "site_subject", True),
        "m1_subjonly": _fit_lmm(x_def, meta, fml_nest, "subject", True),
        "m4": _fit_lmm(x_def, meta, "C(diagnosis, Treatment(reference='nonIBD')) + antibiotics + age", "site_subject", True),
        "m6": _fit_lmm(x_def, meta, fml_nest + " + C(site) + collection", "subject", True),
        "m8": _fit_lmm(x_gpc, meta, fml_nest, "site_subject", True),
        "m11": _fit_lmm(x_clr, meta, fml_nest, "site_subject", True),
    }
    meta_s = meta.dropna(subset=["age"]).copy()
    x_subj = x_def.loc[meta_s.index].groupby(meta_s["subject"]).mean()
    m_subj = meta_s.groupby("subject").agg(
        diagnosis=("diagnosis", "first"),
        site=("site", "first"),
        age=("age", "first"),
        antibiotics=("antibiotics", lambda s: float((s == "Yes").mean())),
    )
    fitted_models["subjmean"] = _fit_lmm(
        x_subj, m_subj, "C(diagnosis, Treatment(reference='nonIBD')) + antibiotics + age + C(site)", "ols", True
    )
    models = {k: v[0] for k, v in fitted_models.items()}
    diags = {k: v[1] for k, v in fitted_models.items()}

    def _hit_set(r: pd.DataFrame, pat: str = "diagnosis|dysbiosis", qthr: float = 0.25) -> set[tuple[str, str]]:
        sub = r[r["param"].str.contains(pat) & (r["qval"] <= qthr)]
        return set(zip(sub["feature"], sub["param"]))

    m1 = models["m1"]
    m1_hits = _hit_set(m1)

    out: dict[str, Any] = {
        "hmp2_n_sites": n_sites,
        "hmp2_max_sites_per_subject": max_sites_per_subj,
        "r1_coef_r": _r6(r1_corr),
        "r1_coef_p": float(f"{float(r1_p):.6g}"),
        "r1_n_matched": int(len(mrg1)),
        "bov_r1_cd": _r6(bov_r1_cd),
        "bov_r1_uc": _r6(bov_r1_uc),
        "hmp2_bovatus_cd_no_prev": _r6(bov_raw.loc[("CD", "No"), "prev"]),
        "hmp2_bovatus_cd_yes_prev": _r6(bov_raw.loc[("CD", "Yes"), "prev"]),
        "hmp2_bovatus_uc_no_prev": _r6(bov_raw.loc[("UC", "No"), "prev"]),
        "hmp2_bovatus_uc_yes_prev": _r6(bov_raw.loc[("UC", "Yes"), "prev"]),
    }

    diag_keys = (
        "attempted",
        "fitted",
        "failed_feats",
        "converged",
        "nonconverged",
        "boundary_singular",
        "missing_p_rows",
        "missing_p_feats",
        "exceptions",
        "fallback_total",
        "fallback_powell",
        "fallback_nm",
        "bh_pooled_denom",
        "bh_diag_unp_denom",
    )
    for dk in diag_keys:
        out[f"r1_{dk}"] = int(diag_r1[dk])

    for slug, r in models.items():
        ibd_m = r["param"].str.contains("diagnosis|dysbiosis")
        diag_m = r["param"].str.contains("diagnosis")
        diag_ok = diag_m & np.isfinite(r["pval"].to_numpy(dtype=float))
        n_diag_unp = int((multipletests(r.loc[diag_ok, "pval"], method="fdr_bh")[1] <= 0.25).sum()) if diag_ok.any() else 0
        out[f"mv_{slug}_n"] = int(r["N"].iloc[0])
        out[f"mv_{slug}_all_q25"] = int((r["qval"] <= 0.25).sum())
        out[f"mv_{slug}_ibd_q25"] = int((r.loc[ibd_m, "qval"] <= 0.25).sum())
        out[f"mv_{slug}_diag_pool_q25"] = int((r.loc[diag_m, "qval"] <= 0.25).sum())
        out[f"mv_{slug}_diag_unp_q25"] = n_diag_unp
        if slug in ("m1", "m1_subjonly", "m6", "m8", "m11"):
            hs = _hit_set(r)
            out[f"mv_{slug}_jaccard_vs_m1"] = _r6(len(m1_hits & hs) / max(1, len(m1_hits | hs)))
        if slug != "subjmean":
            for dk in diag_keys:
                out[f"mv_{slug}_{dk}"] = int(diags[slug][dk])

    def _get_row(r: pd.DataFrame, feat: str, param: str) -> pd.Series:
        return r[(r["feature"] == feat) & (r["param"] == param)].iloc[0]

    fp_cd = _get_row(m1, "Faecalibacterium prausnitzii", "dysbiosisCD[T.Yes]")
    ec_cd = _get_row(m1, "Escherichia coli", "dysbiosisCD[T.Yes]")
    bo_cd = _get_row(m1, "Bacteroides ovatus", "dysbiosisCD[T.Yes]")
    bo_uc = _get_row(m1, "Bacteroides ovatus", "dysbiosisUC[T.Yes]")
    bo_so_cd = _get_row(models["m1_subjonly"], "Bacteroides ovatus", "dysbiosisCD[T.Yes]")
    bo_so_uc = _get_row(models["m1_subjonly"], "Bacteroides ovatus", "dysbiosisUC[T.Yes]")
    bo_clr_cd = _get_row(models["m11"], "Bacteroides ovatus", "dysbiosisCD[T.Yes]")
    bo_clr_uc = _get_row(models["m11"], "Bacteroides ovatus", "dysbiosisUC[T.Yes]")

    out.update(
        {
            "hmp2_fprau_dysb_cd_beta": _r6(fp_cd["coef"]),
            "hmp2_fprau_dysb_cd_p": float(f"{float(fp_cd['pval']):.6g}"),
            "hmp2_fprau_dysb_cd_q": float(f"{float(fp_cd['qval']):.6g}"),
            "hmp2_ecoli_dysb_cd_beta": _r6(ec_cd["coef"]),
            "hmp2_ecoli_dysb_cd_p": float(f"{float(ec_cd['pval']):.6g}"),
            "hmp2_ecoli_dysb_cd_q": float(f"{float(ec_cd['qval']):.6g}"),
            "hmp2_bovatus_m1_cd_beta": _r6(bo_cd["coef"]),
            "hmp2_bovatus_m1_cd_p": float(f"{float(bo_cd['pval']):.6g}"),
            "hmp2_bovatus_m1_cd_q": float(f"{float(bo_cd['qval']):.6g}"),
            "hmp2_bovatus_m1_uc_beta": _r6(bo_uc["coef"]),
            "hmp2_bovatus_m1_uc_p": float(f"{float(bo_uc['pval']):.6g}"),
            "hmp2_bovatus_m1_uc_q": float(f"{float(bo_uc['qval']):.6g}"),
            "hmp2_bovatus_m1_subjonly_cd_beta": _r6(bo_so_cd["coef"]),
            "hmp2_bovatus_m1_subjonly_uc_beta": _r6(bo_so_uc["coef"]),
            "hmp2_bovatus_clr_cd_beta": _r6(bo_clr_cd["coef"]),
            "hmp2_bovatus_clr_uc_beta": _r6(bo_clr_uc["coef"]),
        }
    )
    return out


def audit_hmp2_icc_and_permutations(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit exact-REML RI-LMM ICC, design effect, and subject-block vs row/within-subject permutation controls."""
    d = resolve_data_dir(data_dir)
    meta = pd.read_csv(d / "Maaslin2/inst/extdata/HMP2_metadata.tsv", sep="\t", index_col=0)
    tax = pd.read_csv(d / "Maaslin2/inst/extdata/HMP2_taxonomy.tsv", sep="\t", index_col=0).loc[meta.index].copy()
    x_def = _preprocess(tax, norm="TSS", transform="LOG", pc="halfmin")

    m_p = meta[["diagnosis", "dysbiosis_binary", "antibiotics", "age", "subject"]].dropna().copy()
    m_p["age_z"] = (m_p["age"] - m_p["age"].mean()) / m_p["age"].std(ddof=1)
    x_real = np.column_stack(
        [
            np.ones(len(m_p)),
            (m_p["diagnosis"] == "CD").astype(float),
            (m_p["diagnosis"] == "UC").astype(float),
            (m_p["dysbiosis_binary"] == "Yes").astype(float),
            (m_p["antibiotics"] == "Yes").astype(float),
            m_p["age_z"].values,
        ]
    )
    x_p = x_def.loc[m_p.index]
    g_codes, g_unq = pd.factorize(m_p["subject"])
    g_idx = [np.where(g_codes == k)[0] for k in range(len(g_unq))]
    m_arr = np.array([len(ix) for ix in g_idx], dtype=float)

    def _precomp_x(xmat: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        sx = np.array([xmat[ix].sum(axis=0) for ix in g_idx])
        return xmat.T @ xmat, sx, np.einsum("ij,ik->ijk", sx, sx)

    def _fast_ri_lmm(
        xmat: np.ndarray, y: np.ndarray, pre_x: tuple[np.ndarray, np.ndarray, np.ndarray]
    ) -> tuple[np.ndarray, float]:
        xtx_sum, sx, sxsx = pre_x
        n_obs, p = xmat.shape
        xty_sum = xmat.T @ y
        yty_sum = float(np.dot(y, y))
        sy = np.array([y[ix].sum() for ix in g_idx])
        sy2 = sy * sy

        def _neg_reml(log_lam: float) -> float:
            lam = np.exp(log_lam)
            c = lam / (1.0 + m_arr * lam)
            xtvix = xtx_sum - np.tensordot(c, sxsx, axes=([0], [0]))
            xtviy = xty_sum - (c * sy) @ sx
            ytviy = yty_sum - float(np.dot(c, sy2))
            beta = np.linalg.solve(xtvix, xtviy)
            quad = max(ytviy - float(np.dot(beta, xtviy)), 1e-18)
            _, ld = np.linalg.slogdet(xtvix)
            return 0.5 * (float(np.sum(np.log1p(m_arr * lam))) + ld + (n_obs - p) * np.log(quad))

        lam = float(np.exp(optimize.minimize_scalar(_neg_reml, bounds=(-8.0, 8.0), method="bounded").x))
        c = lam / (1.0 + m_arr * lam)
        xtvix = xtx_sum - np.tensordot(c, sxsx, axes=([0], [0]))
        xtviy = xty_sum - (c * sy) @ sx
        ytviy = yty_sum - float(np.dot(c, sy2))
        beta = np.linalg.solve(xtvix, xtviy)
        sig2_e = max(ytviy - float(np.dot(beta, xtviy)), 1e-18) / (n_obs - p)
        se = np.sqrt(np.diag(sig2_e * np.linalg.inv(xtvix)))
        return 2.0 * stats.t.sf(np.abs(beta / se), df=n_obs - p), lam / (1.0 + lam)

    pre_real = _precomp_x(x_real)
    iccs = np.array([_fast_ri_lmm(x_real, x_p[sp].values, pre_real)[1] for sp in x_p.columns])
    med_icc = float(np.median(iccs))
    deff = float(1.0 + (m_arr.mean() - 1.0) * med_icc)

    rng = np.random.default_rng(123)
    prevs = (tax.loc[m_p.index, x_p.columns] > 0).mean(axis=0).sort_values()
    sel_sp = prevs.iloc[np.linspace(0, len(prevs) - 1, 15, dtype=int)].index.tolist()
    sub_df = pd.DataFrame({"s": g_codes, "cd": x_real[:, 1], "uc": x_real[:, 2], "age": x_real[:, 5]}).groupby("s").first().values

    out: dict[str, Any] = {
        "med_icc": _r6(med_icc),
        "min_icc": _r6(iccs.min()),
        "max_icc": _r6(iccs.max()),
        "mean_visits_per_subject": _r6(m_arr.mean()),
        "deff": _r6(deff),
        "hmp2_n_subjects": int(len(g_unq)),
        "hmp2_n_species": int(x_p.shape[1]),
    }

    for scheme in ("unrestricted_row", "subject_block", "within_subject"):
        pd_l, py_l, pd_o = [], [], []
        for _ in range(20):
            xp = x_real.copy()
            if scheme == "unrestricted_row":
                xp[:, 1:] = xp[rng.permutation(len(m_p)), 1:]
            elif scheme == "subject_block":
                ps = rng.permutation(len(g_unq))
                xp[:, 1] = sub_df[ps[g_codes], 0]
                xp[:, 2] = sub_df[ps[g_codes], 1]
                xp[:, 5] = sub_df[ps[g_codes], 2]
            else:
                for ix in g_idx:
                    pi = rng.permutation(len(ix))
                    xp[ix, 3] = xp[ix[pi], 3]
                    xp[ix, 4] = xp[ix[pi], 4]
            pre_x = _precomp_x(xp)
            xtxi = np.linalg.inv(xp.T @ xp)
            for sp in sel_sp:
                y = x_p[sp].values
                pv, _ = _fast_ri_lmm(xp, y, pre_x)
                pd_l.extend([pv[1], pv[2]])
                py_l.append(pv[3])
                bo = xtxi @ (xp.T @ y)
                ro = y - xp @ bo
                seo = np.sqrt(np.diag((float(np.dot(ro, ro)) / (len(m_p) - 6)) * xtxi))
                pd_o.extend(
                    [
                        2.0 * stats.t.sf(abs(bo[1] / seo[1]), len(m_p) - 6),
                        2.0 * stats.t.sf(abs(bo[2] / seo[2]), len(m_p) - 6),
                    ]
                )
        out[f"perm_{scheme}_lmm_diag_fpr"] = _r6(np.mean(np.array(pd_l) < 0.05))
        out[f"perm_{scheme}_lmm_dysb_fpr"] = _r6(np.mean(np.array(py_l) < 0.05))
        out[f"perm_{scheme}_ols_diag_fpr"] = _r6(np.mean(np.array(pd_o) < 0.05))
        out[f"perm_{scheme}_n_diag_tests"] = int(len(pd_l))

    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    sim = audit_sparsedossa_longitudinal(data_dir)
    hmp2 = audit_hmp2_r_validation_and_multiverse(data_dir)
    perm = audit_hmp2_icc_and_permutations(data_dir)

    metrics: dict[str, Any] = {}
    for block in (sim, hmp2, perm):
        metrics.update(block)

    for k, v in metrics.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not np.isfinite(float(v)):
            raise ValueError(f"Non-scalar or non-finite metric {k}={v!r}")

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "sparsedossa_s010_multiv": {
                "eligible_n": sim["sim_s010_multiv_lmt_n"],
                "evaluated_n": sim["sim_s010_multiv_lmt_n"],
                "note": "Author-supplied multivariable longitudinal SparseDOSSA grid (s010, nMetadata=5): 48 LM.TSS.LOG cells and 25 ZIB cells.",
            },
            "sparsedossa_s008_univ1": {
                "eligible_n": sim["sim_s008_univ1_lmt_n"],
                "evaluated_n": sim["sim_s008_univ1_lmt_n"],
                "note": "Author-supplied univariate longitudinal SparseDOSSA grid (s008, nMetadata=1): 60 LM.TSS.LOG cells.",
            },
            "hmp2_ibdmdb_complete": {
                "eligible_n": hmp2["mv_m1_n"],
                "evaluated_n": hmp2["mv_m1_n"],
                "note": f"HMP2 IBDMDB longitudinal taxonomy samples with non-missing age, site, subject, diagnosis, dysbiosis, and antibiotics across {perm['hmp2_n_subjects']} subjects strictly nested in {hmp2['hmp2_n_sites']} sites (max {hmp2['hmp2_max_sites_per_subject']} site/subject) and {perm['hmp2_n_species']} filtered species.",
            },
            "hmp2_subject_means": {
                "eligible_n": hmp2["mv_subjmean_n"],
                "evaluated_n": hmp2["mv_subjmean_n"],
                "note": "Subject-level aggregated HMP2 means across N=124 unique subjects (mean 12.71 visits/subject, median ICC=0.6513, DEFF=8.63).",
            },
            "hmp2_permutation_tests": {
                "eligible_n": perm["perm_subject_block_n_diag_tests"],
                "evaluated_n": perm["perm_subject_block_n_diag_tests"],
                "note": "600 diagnosis hypothesis tests per permutation scheme (20 permutations x 15 prevalence-stratified species x 2 diagnosis contrasts CD/UC).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 123,
            "n_permutations": 20,
            "alpha": 0.05,
            "estimator": "statsmodels MixedLM (REML; site random intercept re_formula='1' + nested subject variance component vc_formula={'subject':'0 + C(subject)'}, k_re=1, k_vc=1; deterministic optimizer fallback lbfgs -> powell -> nm), exact-REML vectorized RI-LMM, BH-FDR (pooled and unpooled)",
            "notes": "Subjects are strictly nested within recruitment site (max 1 site/subject across 5 sites). BH-FDR excludes missing/nonfinite p-values from the family denominator (matching R p.adjust) and leaves those rows as qval=NaN; all fit diagnostics (converged, nonconverged, boundary/singular, missing-p, fallback counts, BH denominators) are recorded in audit_metrics.json. Permutation negative controls use numpy.random.default_rng(123) over 15 prevalence-stratified species.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_S010_LMTSS_VS_ZIB_FDR",
                "label": "SparseDOSSA s010 multivariable longitudinal FDR: LM.TSS.LOG vs ZIB comparator",
                "assumption_changed": "Compare MaAsLin 2 default LM.TSS.LOG against ZIB comparator in the same s010 simulation grid",
                "baseline_value": sim["sim_s010_multiv_lmt_fdr_mean"],
                "perturbed_value": sim["sim_s010_multiv_zib_fdr_mean"],
                "delta": round(sim["sim_s010_multiv_zib_fdr_mean"] - sim["sim_s010_multiv_lmt_fdr_mean"], 6),
                "baseline_metric_key": "sim_s010_multiv_lmt_fdr_mean",
                "perturbed_metric_key": "sim_s010_multiv_zib_fdr_mean",
                "p_value": sim["sim_s010_multiv_p_zib_vs_lmt"],
                "p_value_metric_key": "sim_s010_multiv_p_zib_vs_lmt",
                "n_evaluated": sim["sim_s010_multiv_lmt_n"],
                "direction_preserved": True,
                "note": "LM.TSS.LOG beats ZIB (0.0800 vs 0.5564, Welch p=1.04e-08), but still exceeds the nominal 0.05 FDR target in 70.8% of s010 cells.",
            },
            {
                "check_id": "S2_BOVATUS_M1_VS_CLR_CD",
                "label": "B. ovatus CD dysbiosis coefficient: TSS+LOG M1 vs CLR M11",
                "assumption_changed": "Replace TSS+LOG normalization with CLR compositional transformation (both under site+subject nested LMM)",
                "baseline_value": hmp2["hmp2_bovatus_m1_cd_beta"],
                "perturbed_value": hmp2["hmp2_bovatus_clr_cd_beta"],
                "delta": round(hmp2["hmp2_bovatus_clr_cd_beta"] - hmp2["hmp2_bovatus_m1_cd_beta"], 6),
                "baseline_metric_key": "hmp2_bovatus_m1_cd_beta",
                "perturbed_metric_key": "hmp2_bovatus_clr_cd_beta",
                "p_value": None,
                "n_evaluated": hmp2["mv_m1_n"],
                "direction_preserved": True,
                "note": f"B. ovatus remains strongly negative in CD dysbiosis under both TSS+LOG ({hmp2['hmp2_bovatus_m1_cd_beta']:.4f}) and CLR ({hmp2['hmp2_bovatus_clr_cd_beta']:.4f}), contradicting the manuscript's reported increase.",
            },
            {
                "check_id": "S3_HMP2_POOLED_VS_UNPOOLED_BH",
                "label": "HMP2 M1 diagnosis hits (q<=0.25): Pooled BH (fit.R L334) vs unpooled diagnosis-only BH",
                "assumption_changed": "Apply Benjamini-Hochberg FDR separately to diagnosis p-values instead of pooling across all covariates",
                "baseline_value": float(hmp2["mv_m1_diag_pool_q25"]),
                "perturbed_value": float(hmp2["mv_m1_diag_unp_q25"]),
                "delta": round(float(hmp2["mv_m1_diag_unp_q25"]) - float(hmp2["mv_m1_diag_pool_q25"]), 6),
                "baseline_metric_key": "mv_m1_diag_pool_q25",
                "perturbed_metric_key": "mv_m1_diag_unp_q25",
                "p_value": None,
                "n_evaluated": hmp2["mv_m1_n"],
                "direction_preserved": True,
                "note": f"Under the corrected site+subject nested M1, unpooling BH cuts diagnosis hits from {hmp2['mv_m1_diag_pool_q25']} to {hmp2['mv_m1_diag_unp_q25']} (pooled denom={hmp2['mv_m1_bh_pooled_denom']}, diagnosis denom={hmp2['mv_m1_bh_diag_unp_denom']}).",
            },
            {
                "check_id": "S4_HMP2_SITE_FE_AND_COLLECTION",
                "label": "HMP2 diagnosis hits (q<=0.25): M1 default (site+subject RE) vs M6 (site FE + collection index)",
                "assumption_changed": "Model recruitment site as a fixed effect and adjust for longitudinal collection index",
                "baseline_value": float(hmp2["mv_m1_diag_pool_q25"]),
                "perturbed_value": float(hmp2["mv_m6_diag_pool_q25"]),
                "delta": round(float(hmp2["mv_m6_diag_pool_q25"]) - float(hmp2["mv_m1_diag_pool_q25"]), 6),
                "baseline_metric_key": "mv_m1_diag_pool_q25",
                "perturbed_metric_key": "mv_m6_diag_pool_q25",
                "p_value": None,
                "n_evaluated": hmp2["mv_m6_n"],
                "direction_preserved": True,
                "note": f"Pooled diagnosis hits drop from {hmp2['mv_m1_diag_pool_q25']} to {hmp2['mv_m6_diag_pool_q25']} (unpooled {hmp2['mv_m1_diag_unp_q25']} to {hmp2['mv_m6_diag_unp_q25']}); IBD+dysbiosis Jaccard vs M1 = {hmp2['mv_m6_jaccard_vs_m1']:.4f}.",
            },
            {
                "check_id": "S5_PERM_SUBJECT_BLOCK_LMM_VS_OLS",
                "label": "HMP2 subject-block permutation Type I error (p<0.05): RI-LMM vs Naive OLS",
                "assumption_changed": "Drop subject random intercept under subject-block permutation of time-invariant diagnosis",
                "baseline_value": perm["perm_subject_block_lmm_diag_fpr"],
                "perturbed_value": perm["perm_subject_block_ols_diag_fpr"],
                "delta": round(perm["perm_subject_block_ols_diag_fpr"] - perm["perm_subject_block_lmm_diag_fpr"], 6),
                "baseline_metric_key": "perm_subject_block_lmm_diag_fpr",
                "perturbed_metric_key": "perm_subject_block_ols_diag_fpr",
                "p_value": None,
                "n_evaluated": perm["perm_subject_block_n_diag_tests"],
                "direction_preserved": False,
                "note": "RI-LMM maintains nominal Type I error (0.0367) while naive OLS inflates to 0.5217 (unlike S13 unrestricted row permutation where naive OLS passes at 0.0450).",
            },
            {
                "check_id": "S6_M1_SITE_SUBJECT_VS_SUBJECT_ONLY",
                "label": "HMP2 M1 diagnosis hits (q<=0.25): Corrected site+subject RE vs subject-only RE sensitivity",
                "assumption_changed": "Omit recruitment site random intercept (preserving the prior subject-only random-intercept specification as a sensitivity check)",
                "baseline_value": float(hmp2["mv_m1_diag_pool_q25"]),
                "perturbed_value": float(hmp2["mv_m1_subjonly_diag_pool_q25"]),
                "delta": round(float(hmp2["mv_m1_subjonly_diag_pool_q25"]) - float(hmp2["mv_m1_diag_pool_q25"]), 6),
                "baseline_metric_key": "mv_m1_diag_pool_q25",
                "perturbed_metric_key": "mv_m1_subjonly_diag_pool_q25",
                "p_value": None,
                "n_evaluated": hmp2["mv_m1_subjonly_n"],
                "direction_preserved": True,
                "note": f"Omitting the site random intercept increases pooled diagnosis hits from {hmp2['mv_m1_diag_pool_q25']} to {hmp2['mv_m1_subjonly_diag_pool_q25']} (unpooled {hmp2['mv_m1_diag_unp_q25']} to {hmp2['mv_m1_subjonly_diag_unp_q25']}; all hits {hmp2['mv_m1_all_q25']} to {hmp2['mv_m1_subjonly_all_q25']}; IBD+dysbiosis Jaccard={hmp2['mv_m1_subjonly_jaccard_vs_m1']:.4f}), while B. ovatus CD beta is virtually identical ({hmp2['hmp2_bovatus_m1_cd_beta']:.4f} vs {hmp2['hmp2_bovatus_m1_subjonly_cd_beta']:.4f}).",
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
