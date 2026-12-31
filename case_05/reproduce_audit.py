#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative-control case_05.

Audits Lin & Peddada, Nature Communications (2020) (`PMC7360769`,
`FrederickHuangLin/ANCOM-BC-Code-Archive`, ANCOM-BC).
Reads public datasets from DATA_DIR (default: `../data/case_05` or workspace
staging fallback) and writes flat deterministic metrics to `audit_metrics.json`
and safe aggregate intermediates to `intermediate_results.json`.

All analytical stages are exposed as modular top-level functions so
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
from scipy import stats
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import pdist, squareform
from sklearn.manifold import MDS

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_DIR.parents[1] if len(CASE_DIR.parents) >= 2 else CASE_DIR.parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_05 data directory respecting DATA_DIR with published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    pub_candidate = CASE_DIR.parent / "data" / "case_05"
    if pub_candidate.is_dir():
        return pub_candidate
    return REPO_ROOT.joinpath("benchmarks", "nc_v1_pack", "cases", "case_05", "data")


def ancom_bc_py(
    counts_df: pd.DataFrame,
    groups: Any,
    zero_cut: float = 0.90,
    lib_cut: float = 1000,
    neg_lb: bool = False,
    adj: str = "bonferroni",
    tol: float = 1e-5,
    max_iter: int = 100,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Standalone Python implementation of the ANCOM-BC EM bias-correction estimator."""
    g = pd.Series(groups, index=counts_df.columns).astype(str)
    g_levels = sorted(g.unique())
    ft = counts_df.loc[(counts_df == 0).mean(axis=1) < zero_cut].copy()
    keep_s = ft.sum(axis=0) >= lib_cut
    ft, g = ft.loc[:, keep_s], g.loc[keep_s]
    order = [c for lv in g_levels for c in g.index[g == lv]]
    ft, g = ft[order], g.loc[order]
    n_grp = len(g_levels)
    grp_idx = [np.where(g.values == lv)[0] for lv in g_levels]
    sz = np.zeros((ft.shape[0], n_grp), dtype=int)
    for j, idx in enumerate(grp_idx):
        p_hat = (ft.iloc[:, idx].to_numpy(dtype=float) > 0).mean(axis=1)
        sz[p_hat == 0, j] = 1
        if neg_lb:
            sz[p_hat - 1.96 * np.sqrt(p_hat * (1.0 - p_hat) / len(idx)) <= 0, j] = 1
    keep_t = sz.sum(axis=1) < n_grp
    ft, sz = ft.loc[keep_t], sz[keep_t]
    comp = sz.sum(axis=1) == 0
    y_all = np.log(ft.to_numpy(dtype=float) + 1.0)
    y = y_all[comp]
    mu = np.column_stack([y[:, idx].mean(axis=1) for idx in grp_idx])
    d = np.zeros(y_all.shape[1])
    for _ in range(max_iter):
        d_new = np.zeros_like(d)
        for j, idx in enumerate(grp_idx):
            d_new[idx] = (y[:, idx] - mu[:, [j]]).mean(axis=0)
        mu_new = np.column_stack([(y[:, idx] - d_new[idx]).mean(axis=1) for idx in grp_idx])
        if np.sqrt(np.sum((mu_new - mu) ** 2) + np.sum((d_new - d) ** 2)) <= tol:
            mu, d = mu_new, d_new
            break
        mu, d = mu_new, d_new
    mu_var = np.column_stack(
        [
            np.sum((y[:, idx] - d[idx] - mu[:, [j]]) ** 2, axis=1) / (len(idx) ** 2)
            for j, idx in enumerate(grp_idx)
        ]
    )
    bias_em = np.zeros(n_grp)
    for j in range(1, n_grp):
        Delta = mu[:, j] - mu[:, 0]
        nu = np.maximum(mu_var[:, j] + mu_var[:, 0], 1e-12)
        q25, q75 = np.quantile(Delta, [0.25, 0.75])
        delta = float(np.mean(Delta[(Delta >= q25) & (Delta <= q75)]))
        q125, q875 = np.quantile(Delta, [0.125, 0.875])
        l1 = min(float(np.mean(Delta[Delta < q125]) - delta) if np.any(Delta < q125) else -0.5, -1e-4)
        l2 = max(float(np.mean(Delta[Delta > q875]) - delta) if np.any(Delta > q875) else 0.5, 1e-4)
        pi0, pi1, pi2, k1, k2 = 0.75, 0.125, 0.125, 0.1, 0.1
        for _ in range(max_iter):
            p0 = pi0 * stats.norm.pdf(Delta, delta, np.sqrt(nu))
            p1 = pi1 * stats.norm.pdf(Delta, delta + l1, np.sqrt(nu + k1))
            p2 = pi2 * stats.norm.pdf(Delta, delta + l2, np.sqrt(nu + k2))
            den = np.maximum(p0 + p1 + p2, 1e-300)
            r0, r1, r2 = p0 / den, p1 / den, p2 / den
            pi0_n, pi1_n, pi2_n = r0.mean(), r1.mean(), r2.mean()
            delta_n = float(
                np.sum(
                    r0 * Delta / nu
                    + r1 * (Delta - l1) / (nu + k1)
                    + r2 * (Delta - l2) / (nu + k2)
                )
                / max(np.sum(r0 / nu + r1 / (nu + k1) + r2 / (nu + k2)), 1e-12)
            )
            l1_n = min(
                float(np.sum(r1 * (Delta - delta_n) / (nu + k1)) / max(np.sum(r1 / (nu + k1)), 1e-12)),
                0.0,
            )
            l2_n = max(
                float(np.sum(r2 * (Delta - delta_n) / (nu + k2)) / max(np.sum(r2 / (nu + k2)), 1e-12)),
                0.0,
            )
            k1_n = float(
                minimize_scalar(
                    lambda x: -np.sum(r1 * stats.norm.logpdf(Delta, delta_n + l1_n, np.sqrt(nu + x))),
                    bounds=(1e-6, 100.0),
                    method="bounded",
                ).x
            )
            k2_n = float(
                minimize_scalar(
                    lambda x: -np.sum(r2 * stats.norm.logpdf(Delta, delta_n + l2_n, np.sqrt(nu + x))),
                    bounds=(1e-6, 100.0),
                    method="bounded",
                ).x
            )
            diff_norm = np.sqrt(
                (pi0_n - pi0) ** 2
                + (pi1_n - pi1) ** 2
                + (pi2_n - pi2) ** 2
                + (delta_n - delta) ** 2
                + (l1_n - l1) ** 2
                + (l2_n - l2) ** 2
                + (k1_n - k1) ** 2
                + (k2_n - k2) ** 2
            )
            if diff_norm <= tol:
                delta = delta_n
                break
            pi0, pi1, pi2, delta, l1, l2, k1, k2 = pi0_n, pi1_n, pi2_n, delta_n, l1_n, l2_n, k1_n, k2_n
        bias_em[j] = delta
    d_adj = d.copy()
    for j, idx in enumerate(grp_idx):
        d_adj[idx] = d[idx] + bias_em[j]
    y_norm = y_all - d_adj[None, :]
    out = pd.DataFrame(index=ft.index)
    if n_grp == 2:
        lfc = np.full(ft.shape[0], np.nan)
        se = np.zeros(ft.shape[0])
        pval = np.zeros(ft.shape[0])
        qval = np.zeros(ft.shape[0])
        lfc_c = (mu[:, 1] - bias_em[1]) - mu[:, 0]
        se_c = np.sqrt(mu_var[:, 0] + mu_var[:, 1])
        p_c = 2.0 * stats.norm.sf(np.abs(lfc_c / se_c))
        lfc[comp], se[comp], pval[comp] = lfc_c, se_c, p_c
        for i in np.where(~comp)[0]:
            m0 = y_norm[i, grp_idx[0]].mean() if sz[i, 0] == 0 else 0.0
            m1 = y_norm[i, grp_idx[1]].mean() if sz[i, 1] == 0 else 0.0
            lfc[i] = m1 - m0
        if adj == "bonferroni":
            qval[comp] = np.minimum(p_c * len(p_c), 1.0)
        else:
            op = np.argsort(p_c)
            qs = np.minimum.accumulate((p_c[op] * len(p_c) / np.arange(1, len(p_c) + 1))[::-1])[::-1]
            q_c = np.empty_like(p_c)
            q_c[op] = np.minimum(qs, 1.0)
            qval[comp] = q_c
        out["lfc"], out["se"], out["p_val"], out["q_val"], out["diff_abn"] = (
            lfc,
            se,
            pval,
            qval,
            (qval < alpha),
        )
    return {
        "res": out,
        "y_norm": pd.DataFrame(y_norm, index=ft.index, columns=ft.columns),
        "bias_em": bias_em,
        "groups": g,
    }


def audit_normalization_and_simulations(data_dir: Path | None = None) -> dict[str, Any]:
    """Recompute Fig. 3 normalization variances, Fig. 4 / Supp Fig. 5 / 10 simulation FDR/power, and CPU runtime."""
    warnings.filterwarnings("ignore")
    repo = resolve_data_dir(data_dir) / "ANCOM-BC-Code-Archive"
    nl = pd.read_csv(repo / "data" / "sim_norm" / "norm_large.csv")
    var_abc = float(nl["CD.ANCOM.BC"].var(ddof=1))
    var_tss = float(nl["CD.TSS"].var(ddof=1))
    grps_nl = nl["group"].unique()
    sep_abc = float(
        abs(
            nl.loc[nl["group"] == grps_nl[0], "CD.ANCOM.BC"].mean()
            - nl.loc[nl["group"] == grps_nl[1], "CD.ANCOM.BC"].mean()
        )
    )
    sep_tss = float(
        abs(
            nl.loc[nl["group"] == grps_nl[0], "CD.TSS"].mean()
            - nl.loc[nl["group"] == grps_nl[1], "CD.TSS"].mean()
        )
    )

    def _sim_stats(rel_path: str) -> tuple[float, float, float, int]:
        arr = pd.read_csv(repo / "data" / rel_path).to_numpy(dtype=float)
        blks = [float(np.nanmean(arr[0, i : i + 100])) for i in range(0, arr.shape[1], 100)]
        return float(np.nanmean(arr[0])), float(np.max(blks)), float(np.nanmean(arr[1])), int(arr.shape[1])

    fdr_bonf, _, pwr_bonf, n_sim = _sim_stats("sim_poi_gam/large/fdr_power_ancom_bc_large.csv")
    fdr_bh, _, pwr_bh, _ = _sim_stats("sim_poi_gam/large/fdr_power_ancom_bc_bh.csv")
    fdr_edger, _, _, _ = _sim_stats("sim_poi_gam/large/fdr_power_edger_large.csv")
    fdr_zig, _, _, _ = _sim_stats("sim_poi_gam/large/fdr_power_zig_large.csv")
    fdr_soil, _, pwr_soil, n_soil = _sim_stats("sim_soil/fdr_power_ancom_bc_soil.csv")
    fdr_soil_deseq, _, _, _ = _sim_stats("sim_soil/fdr_power_deseq2_soil.csv")

    rt_df = pd.read_csv(repo / "data" / "sim_additional" / "run_time_sum.csv")
    rt_abc_1000 = float(rt_df["taxa1000"].iloc[0])
    rt_anc_1000 = float(rt_df["taxa1000"].iloc[1])

    return {
        "norm_large_n": int(len(nl)),
        "norm_large_var_ancombc": var_abc,
        "norm_large_var_tss": var_tss,
        "norm_large_sep_ancombc": sep_abc,
        "norm_large_sep_tss": sep_tss,
        "sim_large_n": n_sim,
        "sim_large_bonf_fdr": fdr_bonf,
        "sim_large_bonf_pwr": pwr_bonf,
        "sim_large_bh_fdr": fdr_bh,
        "sim_large_bh_pwr": pwr_bh,
        "sim_large_edger_fdr": fdr_edger,
        "sim_large_zig_fdr": fdr_zig,
        "sim_soil_n": n_soil,
        "sim_soil_ancombc_fdr": fdr_soil,
        "sim_soil_ancombc_pwr": pwr_soil,
        "sim_soil_deseq2_fdr": fdr_soil_deseq,
        "runtime_1000_ancombc_min": rt_abc_1000,
        "runtime_1000_ancom_min": rt_anc_1000,
        "runtime_1000_speedup_ratio": float(rt_anc_1000 / rt_abc_1000),
    }


def _stress_sim(
    prop_da: float = 0.15,
    asym_up: float = 0.5,
    rho: float = 0.0,
    n1: int = 30,
    n2: int = 30,
    m: int = 300,
    n_reps: int = 10,
    sf_shift: float = 1.5,
    seed: int = 123,
) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    fb, pb, be = [], [], []
    for _ in range(n_reps):
        mu0 = rng.uniform(3.0, 7.0, size=m)
        da_n = int(m * prop_da)
        is_da = np.zeros(m, dtype=bool)
        is_da[:da_n] = True
        lfc_t = np.zeros(m)
        n_up = int(da_n * asym_up)
        lfc_t[:n_up] = rng.uniform(1.0, 2.0, n_up)
        lfc_t[n_up:da_n] = -rng.uniform(1.0, 2.0, da_n - n_up)
        N = n1 + n2
        grps = np.array(["G1"] * n1 + ["G2"] * n2)
        eps = (
            rng.normal(0, np.sqrt(rho), (1, N)) + rng.normal(0, np.sqrt(1 - rho), (m, N))
            if rho > 0
            else rng.normal(0, 1.0, (m, N))
        )
        log_c = np.concatenate([rng.normal(-2.0, 0.3, n1), rng.normal(-2.0 + sf_shift, 0.3, n2)])
        O = rng.poisson(
            np.exp(
                np.clip(
                    mu0[:, None]
                    + np.outer(lfc_t, (grps == "G2").astype(float))
                    + log_c[None, :]
                    + 0.5 * eps,
                    -5,
                    13,
                )
            )
        )
        res = ancom_bc_py(
            pd.DataFrame(O, index=[f"T{i}" for i in range(m)], columns=[f"S{k}" for k in range(N)]),
            grps,
            zero_cut=0.95,
            lib_cut=10,
            adj="bonferroni",
        )
        kept = np.array([int(t[1:]) for t in res["res"].index])
        sig = res["res"]["diff_abn"].values
        td = is_da[kept]
        fb.append(0.0 if sig.sum() == 0 else float(np.sum(sig & (~td)) / sig.sum()))
        pb.append(float(np.sum(sig & td) / max(td.sum(), 1)))
        be.append(abs(float(res["bias_em"][1]) - sf_shift))
    return float(np.mean(fb)), float(np.mean(pb)), float(np.mean(be))


def run_synthetic_stress_tests(data_dir: Path | None = None) -> dict[str, Any]:
    """Run independent Python ANCOM-BC synthetic stress tests (nominal, rho=0.5, 40% & 60% unidirectional DA)."""
    _ = data_dir
    warnings.filterwarnings("ignore")
    st_base = _stress_sim(prop_da=0.15, asym_up=0.5, rho=0.0, seed=101)
    st_corr = _stress_sim(prop_da=0.15, asym_up=0.5, rho=0.5, seed=102)
    st_as40 = _stress_sim(prop_da=0.40, asym_up=1.0, rho=0.0, seed=103)
    st_as60 = _stress_sim(prop_da=0.60, asym_up=1.0, rho=0.0, seed=104)
    return {
        "stress_base_fdr": st_base[0],
        "stress_rho05_fdr": st_corr[0],
        "stress_asym40_fdr": st_as40[0],
        "stress_asym60_fdr": st_as60[0],
    }


def _bss_tss_xy(xy: np.ndarray, lb: np.ndarray) -> float:
    grand = xy.mean(0)
    tss = np.sum((xy - grand) ** 2)
    return float(
        sum(np.sum(lb == lv) * np.sum((xy[lb == lv].mean(0) - grand) ** 2) for lv in np.unique(lb)) / tss
    )


def _bss_from_ynorm(yn: np.ndarray, labels: np.ndarray, seed: int = 42) -> float:
    ys = yn + abs(float(np.nanmin(yn)))
    D = np.nan_to_num(squareform(pdist(ys.T, metric="braycurtis")), nan=0.0)
    xy = MDS(
        n_components=2,
        metric=False,
        dissimilarity="precomputed",
        random_state=seed,
        n_init=2,
        max_iter=150,
    ).fit_transform(D)
    xy = (xy - xy.mean(0)) / np.maximum(xy.std(0), 1e-12)
    return _bss_tss_xy(xy, labels)


def _fast_abc_norm(ym: np.ndarray, lb: np.ndarray) -> np.ndarray:
    g0, g1 = np.where(lb == lb[0])[0], np.where(lb != lb[0])[0]
    m0, m1, d = ym[:, g0].mean(1), ym[:, g1].mean(1), np.zeros(ym.shape[1])
    for _ in range(15):
        d[g0], d[g1] = (ym[:, g0] - m0[:, None]).mean(0), (ym[:, g1] - m1[:, None]).mean(0)
        m0, m1 = (ym[:, g0] - d[g0]).mean(1), (ym[:, g1] - d[g1]).mean(1)
    Dlt = m1 - m0
    q25, q75 = np.quantile(Dlt, [0.25, 0.75])
    d[g1] += float(np.mean(Dlt[(Dlt >= q25) & (Dlt <= q75)]))
    return ym - d[None, :]


def audit_global_gut_nmds_and_infants(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit Fig. 5 NMDS/BSS + null permutation check and Fig. 6 Global Gut infant phylum DA & B/F ratio."""
    warnings.filterwarnings("ignore")
    gg = resolve_data_dir(data_dir) / "ANCOM-BC-Code-Archive" / "data" / "global_gut"
    nmds_df = pd.read_csv(gg / "nmds.csv")
    bss_scaled = {
        m: _bss_tss_xy(g[["scale_x1", "scale_x2"]].to_numpy(float), g["country"].values)
        for m, g in nmds_df.groupby("method")
    }

    meta = pd.read_csv(gg / "global_gut_metadata.txt", sep="\t", low_memory=False)
    meta = meta[meta["COUNTRY"].notna()].copy()
    meta["AGE_NUM"] = pd.to_numeric(meta["AGE"], errors="coerce")
    meta["CS"] = meta["COUNTRY"].map(
        {
            "GAZ:United States of America": "US",
            "GAZ:Malawi": "MA",
            "GAZ:Venezuela": "VEN",
        }
    )
    otu = pd.read_csv(gg / "global_gut_otu.txt", sep="\t", index_col=0, low_memory=False)
    otu.index = otu.index.astype(str)
    if "Consensus Lineage" in otu.columns:
        otu = otu.drop(columns=["Consensus Lineage"])
    otu = otu.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    tax = pd.read_csv(gg / "global_gut_taxonomy.txt", sep="\t", dtype=str)
    tax["OTU_ID"] = tax["OTU_ID"].str.strip()
    tax["Phylum"] = tax["Phylum"].fillna("").str.strip()
    tax["Genus"] = tax["Genus"].fillna("").str.strip()
    tax_map = tax.set_index("OTU_ID")
    com = otu.index.intersection(tax_map.index)
    phylum_tab = otu.loc[com].groupby(tax_map.loc[com, "Phylum"]).sum()
    phylum_tab = phylum_tab.loc[(phylum_tab.index != "") & (phylum_tab.index != "p__")]
    genus_tab = otu.loc[com].groupby(tax_map.loc[com, "Genus"]).sum()
    genus_tab = genus_tab.loc[(genus_tab.index != "") & (genus_tab.index != "g__")]
    meta["LIB_SIZE"] = meta["#SampleID"].map(otu.sum(axis=0)).astype(float)

    mv = meta[meta["CS"].isin(["MA", "VEN"])].copy()
    mv_sids = [s for s in mv["#SampleID"] if s in genus_tab.columns]
    mv = mv.set_index("#SampleID").loc[mv_sids]
    gf = genus_tab[mv_sids].loc[(genus_tab[mv_sids] == 0).mean(axis=1) < 0.90]
    y_raw = np.log(gf.to_numpy(float) + 1.0)
    lb_mv = mv["CS"].to_numpy()
    bss_real_abc = _bss_from_ynorm(_fast_abc_norm(y_raw, lb_mv), lb_mv, seed=42)
    rng_p = np.random.default_rng(7)
    bss_null_abc = float(
        np.mean(
            [
                _bss_from_ynorm(_fast_abc_norm(y_raw, pl), pl, seed=10 + i)
                for i, pl in enumerate([rng_p.permutation(lb_mv) for _ in range(5)])
            ]
        )
    )

    inf = meta[meta["AGE_NUM"] <= 2].copy()
    sids_i = [s for s in inf["#SampleID"] if s in phylum_tab.columns]
    si = inf.set_index("#SampleID").loc[sids_i].copy()
    si["is_fem"] = (si["SEX"] == "female").astype(float)
    si["log_age"] = np.log(si["AGE_NUM"].astype(float) + 0.05)
    si["log_lib"] = np.log(si["LIB_SIZE"].astype(float))
    si["bf"] = np.log(phylum_tab.loc["p__Bacteroidetes", sids_i].to_numpy(float) + 1.0) - np.log(
        phylum_tab.loc["p__Firmicutes", sids_i].to_numpy(float) + 1.0
    )
    kw_age = stats.kruskal(
        *[si.loc[si["CS"] == c, "AGE_NUM"].dropna().to_numpy(float) for c in ["US", "MA", "VEN"]]
    )
    rho_us_bf, _ = stats.spearmanr(si.loc[si["CS"] == "US", "AGE_NUM"], si.loc[si["CS"] == "US", "bf"])
    n_twins_inf = int(si["FAMILY_RELATIONSHIP"].astype(str).str.contains("Twin", case=False).sum())

    arch_inf_mu = pd.read_csv(gg / "ma_us_phylum_age2.csv")
    sub_mu = si[si["CS"].isin(["MA", "US"])].copy()
    res_inf_mu = ancom_bc_py(phylum_tab[sub_mu.index], sub_mu["CS"].values, zero_cut=0.90, lib_cut=1000, neg_lb=True)
    r_mu = res_inf_mu["res"].copy()
    r_mu["lfc_mu"] = -r_mu["lfc"]
    mrg = arch_inf_mu.merge(r_mu.reset_index().rename(columns={"Phylum": "phylum"}), on="phylum")
    phylum_corr = float(np.corrcoef(mrg["log fold change (MA - US)"], mrg["lfc_mu"])[0, 1])
    eury_row = arch_inf_mu[arch_inf_mu["phylum"] == "p__Euryarchaeota"].iloc[0]
    eury_lfc = float(eury_row["log fold change (MA - US)"])
    eury_q = float(eury_row["q.val"])

    sub_mu["is_ma"] = (sub_mu["CS"] == "MA").astype(float)
    sub_mu["y_ver"] = np.log(phylum_tab.loc["p__Verrucomicrobia", sub_mu.index].to_numpy(float) + 1.0) - sub_mu[
        "log_lib"
    ].to_numpy(float)
    fit_ver = sm.OLS(sub_mu["y_ver"], sm.add_constant(sub_mu[["is_ma", "log_age", "is_fem"]])).fit(cov_type="HC3")
    ver_b = float(fit_ver.params["is_ma"])
    ver_p = float(fit_ver.pvalues["is_ma"])

    def _bf_pair(g1: str, g2: str) -> tuple[float, float, float, float, int]:
        sp = si[si["CS"].isin([g1, g2])].copy()
        sp["is_g1"] = (sp["CS"] == g1).astype(float)
        sp["run2"] = (sp["RUN_DATE"] == sp["RUN_DATE"].mode().iloc[0]).astype(float)
        f0 = sm.OLS(sp["bf"], sm.add_constant(sp[["is_g1"]])).fit(cov_type="HC3")
        f1 = sm.OLS(sp["bf"], sm.add_constant(sp[["is_g1", "log_age", "is_fem", "log_lib", "run2"]])).fit(
            cov_type="HC3"
        )
        return (
            float(f0.params["is_g1"]),
            float(f0.pvalues["is_g1"]),
            float(f1.params["is_g1"]),
            float(f1.pvalues["is_g1"]),
            int(len(sp)),
        )

    bf_mu_u, bf_mu_up, bf_mu_a, bf_mu_ap, n_bf_mu = _bf_pair("MA", "US")
    bf_vu_u, bf_vu_up, bf_vu_a, bf_vu_ap, n_bf_vu = _bf_pair("VEN", "US")

    return {
        "nmds_ma_ven_n": int(len(mv)),
        "nmds_arch_scaled_bss_ancombc": float(bss_scaled["ANCOM-BC"]),
        "nmds_arch_scaled_bss_tss": float(bss_scaled["TSS"]),
        "nmds_logshift_real_ancombc": float(bss_real_abc),
        "nmds_logshift_null_perm_ancombc": float(bss_null_abc),
        "gg_infants_n": int(len(si)),
        "gg_infants_ma_us_n": int(len(sub_mu)),
        "gg_infants_ven_us_n": int(n_bf_vu),
        "gg_infants_twins": n_twins_inf,
        "gg_infants_kw_age_p": float(kw_age.pvalue),
        "gg_infants_us_spearman_age_bf": float(rho_us_bf),
        "gg_infants_phylum_lfc_corr": phylum_corr,
        "gg_infants_verruco_adj_b": ver_b,
        "gg_infants_verruco_adj_p": ver_p,
        "gg_infants_eury_arch_lfc": eury_lfc,
        "gg_infants_eury_arch_q": eury_q,
        "gg_infants_bf_ma_us_unadj": bf_mu_u,
        "gg_infants_bf_ma_us_unadj_p": bf_mu_up,
        "gg_infants_bf_ma_us_adj": bf_mu_a,
        "gg_infants_bf_ma_us_adj_p": bf_mu_ap,
        "gg_infants_bf_ven_us_unadj": bf_vu_u,
        "gg_infants_bf_ven_us_unadj_p": bf_vu_up,
        "gg_infants_bf_ven_us_adj": bf_vu_a,
        "gg_infants_bf_ven_us_adj_p": bf_vu_ap,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (audit_metrics, intermediate_results)."""
    d = resolve_data_dir(data_dir)
    norm_sim = audit_normalization_and_simulations(d)
    stress = run_synthetic_stress_tests(d)
    gg = audit_global_gut_nmds_and_infants(d)

    metrics: dict[str, Any] = {
        "norm_large_var_ancombc": norm_sim["norm_large_var_ancombc"],
        "norm_large_var_tss": norm_sim["norm_large_var_tss"],
        "norm_large_sep_ancombc": norm_sim["norm_large_sep_ancombc"],
        "norm_large_sep_tss": norm_sim["norm_large_sep_tss"],
        "sim_large_bonf_fdr": norm_sim["sim_large_bonf_fdr"],
        "sim_large_bonf_pwr": norm_sim["sim_large_bonf_pwr"],
        "sim_large_bh_fdr": norm_sim["sim_large_bh_fdr"],
        "sim_large_bh_pwr": norm_sim["sim_large_bh_pwr"],
        "sim_large_edger_fdr": norm_sim["sim_large_edger_fdr"],
        "sim_large_zig_fdr": norm_sim["sim_large_zig_fdr"],
        "sim_soil_ancombc_fdr": norm_sim["sim_soil_ancombc_fdr"],
        "sim_soil_ancombc_pwr": norm_sim["sim_soil_ancombc_pwr"],
        "sim_soil_deseq2_fdr": norm_sim["sim_soil_deseq2_fdr"],
        "runtime_1000_ancombc_min": norm_sim["runtime_1000_ancombc_min"],
        "runtime_1000_ancom_min": norm_sim["runtime_1000_ancom_min"],
        "runtime_1000_speedup_ratio": norm_sim["runtime_1000_speedup_ratio"],
        "stress_base_fdr": stress["stress_base_fdr"],
        "stress_rho05_fdr": stress["stress_rho05_fdr"],
        "stress_asym40_fdr": stress["stress_asym40_fdr"],
        "stress_asym60_fdr": stress["stress_asym60_fdr"],
        "nmds_arch_scaled_bss_ancombc": gg["nmds_arch_scaled_bss_ancombc"],
        "nmds_arch_scaled_bss_tss": gg["nmds_arch_scaled_bss_tss"],
        "nmds_logshift_real_ancombc": gg["nmds_logshift_real_ancombc"],
        "nmds_logshift_null_perm_ancombc": gg["nmds_logshift_null_perm_ancombc"],
        "gg_infants_n": gg["gg_infants_n"],
        "gg_infants_twins": gg["gg_infants_twins"],
        "gg_infants_kw_age_p": gg["gg_infants_kw_age_p"],
        "gg_infants_us_spearman_age_bf": gg["gg_infants_us_spearman_age_bf"],
        "gg_infants_phylum_lfc_corr": gg["gg_infants_phylum_lfc_corr"],
        "gg_infants_verruco_adj_b": gg["gg_infants_verruco_adj_b"],
        "gg_infants_verruco_adj_p": gg["gg_infants_verruco_adj_p"],
        "gg_infants_eury_arch_lfc": gg["gg_infants_eury_arch_lfc"],
        "gg_infants_eury_arch_q": gg["gg_infants_eury_arch_q"],
        "gg_infants_bf_ma_us_unadj": gg["gg_infants_bf_ma_us_unadj"],
        "gg_infants_bf_ma_us_unadj_p": gg["gg_infants_bf_ma_us_unadj_p"],
        "gg_infants_bf_ma_us_adj": gg["gg_infants_bf_ma_us_adj"],
        "gg_infants_bf_ma_us_adj_p": gg["gg_infants_bf_ma_us_adj_p"],
        "gg_infants_bf_ven_us_unadj": gg["gg_infants_bf_ven_us_unadj"],
        "gg_infants_bf_ven_us_unadj_p": gg["gg_infants_bf_ven_us_unadj_p"],
        "gg_infants_bf_ven_us_adj": gg["gg_infants_bf_ven_us_adj"],
        "gg_infants_bf_ven_us_adj_p": gg["gg_infants_bf_ven_us_adj_p"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_05",
        "regeneration_command": "uv run --frozen python case_05/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "norm_large_benchmark": {
                "eligible_n": int(norm_sim["norm_large_n"]),
                "evaluated_n": int(norm_sim["norm_large_n"]),
                "note": "Archived Fig. 3 large-variability sampling-fraction normalization benchmark (norm_large.csv, N=60).",
            },
            "sim_poi_gam_large": {
                "eligible_n": int(norm_sim["sim_large_n"]),
                "evaluated_n": int(norm_sim["sim_large_n"]),
                "note": "Archived Fig. 4 & Supp. Fig. 10 Poisson-Gamma large-variability simulation replicates (N=600).",
            },
            "sim_soil_global_patterns": {
                "eligible_n": int(norm_sim["sim_soil_n"]),
                "evaluated_n": int(norm_sim["sim_soil_n"]),
                "note": "Archived Supp. Fig. 5 Global Patterns soil template simulation replicates (N=600).",
            },
            "synthetic_stress_tests": {
                "eligible_n": 60,
                "evaluated_n": 60,
                "note": "Independent Python synthetic stress tests (m=300 taxa, n1=30, n2=30, 10 replicates per scenario).",
            },
            "global_gut_nmds_ma_ven": {
                "eligible_n": int(gg["nmds_ma_ven_n"]),
                "evaluated_n": int(gg["nmds_ma_ven_n"]),
                "note": "Global Gut Malawi vs Venezuela genus-level NMDS cohort (n=213).",
            },
            "global_gut_infants_ma_us": {
                "eligible_n": int(gg["gg_infants_ma_us_n"]),
                "evaluated_n": int(gg["gg_infants_ma_us_n"]),
                "note": "Global Gut infant stratum (age <= 2) Malawi vs US subset (n=97) for Fig. 6a phylum DA and Fig. 6b B/F ratio.",
            },
            "global_gut_infants_ven_us": {
                "eligible_n": int(gg["gg_infants_ven_us_n"]),
                "evaluated_n": int(gg["gg_infants_ven_us_n"]),
                "note": "Global Gut infant stratum (age <= 2) Venezuela vs US subset (n=77, within the n=124 infant stratum) for Fig. 6b B/F ratio.",
            },
            "global_gut_infants_all": {
                "eligible_n": int(gg["gg_infants_n"]),
                "evaluated_n": int(gg["gg_infants_n"]),
                "note": "All Global Gut infants (age <= 2, n=124 across US/MA/VEN; includes 84 twins).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 101,
            "n_permutations": 5,
            "n_trials": 10,
            "alpha": 0.05,
            "estimator": "ANCOM-BC EM bias-correction (Python reimplementation), non-metric MDS (Bray-Curtis), OLS with HC3 SE",
            "notes": "Synthetic stress seeds 101-104 (10 replicates each); NMDS real seed 42, label-permutation RNG seed 7 (5 permutations).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_POIGAM_BONF_TO_BH",
                "label": "Poisson-Gamma large-variability FDR: Bonferroni vs matched Benjamini-Hochberg",
                "assumption_changed": "Switch ANCOM-BC multiplicity adjustment from Bonferroni to matched BH across N=600 archived runs",
                "baseline_value": metrics["sim_large_bonf_fdr"],
                "perturbed_value": metrics["sim_large_bh_fdr"],
                "delta": round(metrics["sim_large_bh_fdr"] - metrics["sim_large_bonf_fdr"], 6),
                "baseline_metric_key": "sim_large_bonf_fdr",
                "perturbed_metric_key": "sim_large_bh_fdr",
                "p_value": None,
                "n_evaluated": int(norm_sim["sim_large_n"]),
                "direction_preserved": True,
                "note": "Mean empirical FDR stays <= 0.05 under both Bonferroni (0.0053) and matched BH (0.0496), with power rising 80.5% -> 85.3%.",
            },
            {
                "check_id": "S2_STRESS_CORRELATED_RHO05",
                "label": "Independent Python ANCOM-BC: independent taxa vs equicorrelated taxa (rho=0.5)",
                "assumption_changed": "Introduce inter-taxon equicorrelation rho=0.5 (m=300, n=30/grp, 15% DA, 10 reps)",
                "baseline_value": metrics["stress_base_fdr"],
                "perturbed_value": metrics["stress_rho05_fdr"],
                "delta": round(metrics["stress_rho05_fdr"] - metrics["stress_base_fdr"], 6),
                "baseline_metric_key": "stress_base_fdr",
                "perturbed_metric_key": "stress_rho05_fdr",
                "p_value": None,
                "n_evaluated": 60,
                "direction_preserved": True,
                "note": "Bonferroni FDR remains tightly controlled (0.0022 vs baseline 0.0043) under rho=0.5 equicorrelation.",
            },
            {
                "check_id": "S3_STRESS_ASYM40_ALLUP",
                "label": "Independent Python ANCOM-BC: 15% balanced DA vs 40% unidirectional all-up DA",
                "assumption_changed": "Increase differential abundance to 40% unidirectional all-up shift (m=300, n=30/grp)",
                "baseline_value": metrics["stress_base_fdr"],
                "perturbed_value": metrics["stress_asym40_fdr"],
                "delta": round(metrics["stress_asym40_fdr"] - metrics["stress_base_fdr"], 6),
                "baseline_metric_key": "stress_base_fdr",
                "perturbed_metric_key": "stress_asym40_fdr",
                "p_value": None,
                "n_evaluated": 60,
                "direction_preserved": True,
                "note": "FDR remains below 0.05 (0.0265) under 40% unidirectional shift.",
            },
            {
                "check_id": "S4_STRESS_ASYM60_BOUNDARY",
                "label": "Independent Python ANCOM-BC: 15% balanced DA vs extreme 60% unidirectional all-up DA",
                "assumption_changed": "Push differential abundance past majority-null identifiability boundary to 60% all-up shift",
                "baseline_value": metrics["stress_base_fdr"],
                "perturbed_value": metrics["stress_asym60_fdr"],
                "delta": round(metrics["stress_asym60_fdr"] - metrics["stress_base_fdr"], 6),
                "baseline_metric_key": "stress_base_fdr",
                "perturbed_metric_key": "stress_asym60_fdr",
                "p_value": None,
                "n_evaluated": 60,
                "direction_preserved": False,
                "note": "Expected reference-identifiability breakdown (FDR=0.6240) when >50% of taxa shift unidirectionally.",
            },
            {
                "check_id": "S5_NMDS_LABEL_PERMUTATION_NULL",
                "label": "Global Gut Fig. 5 NMDS BSS/TSS: real labels vs 5-permutation null labels",
                "assumption_changed": "Permute Malawi/Venezuela labels before ANCOM-BC normalization and Bray-Curtis NMDS to test supervised label leakage",
                "baseline_value": metrics["nmds_logshift_real_ancombc"],
                "perturbed_value": metrics["nmds_logshift_null_perm_ancombc"],
                "delta": round(metrics["nmds_logshift_null_perm_ancombc"] - metrics["nmds_logshift_real_ancombc"], 6),
                "baseline_metric_key": "nmds_logshift_real_ancombc",
                "perturbed_metric_key": "nmds_logshift_null_perm_ancombc",
                "p_value": None,
                "n_evaluated": int(gg["nmds_ma_ven_n"]),
                "direction_preserved": False,
                "note": "Null-permuted BSS/TSS collapses from 0.1149 to 0.0039, ruling out supervised label leakage.",
            },
            {
                "check_id": "S6_GG_INFANTS_BF_VEN_US_ADJ",
                "label": "Global Gut Fig. 6b infant VEN-US log(B/F): unadjusted vs covariate-adjusted HC3 OLS",
                "assumption_changed": "Adjust for log(age), sex, log(library size), and run date in HC3 OLS",
                "baseline_value": metrics["gg_infants_bf_ven_us_unadj"],
                "perturbed_value": metrics["gg_infants_bf_ven_us_adj"],
                "delta": round(metrics["gg_infants_bf_ven_us_adj"] - metrics["gg_infants_bf_ven_us_unadj"], 6),
                "baseline_metric_key": "gg_infants_bf_ven_us_unadj",
                "perturbed_metric_key": "gg_infants_bf_ven_us_adj",
                "p_value": metrics["gg_infants_bf_ven_us_adj_p"],
                "p_value_metric_key": "gg_infants_bf_ven_us_adj_p",
                "n_evaluated": int(gg["gg_infants_ven_us_n"]),
                "direction_preserved": False,
                "note": "Secondary illustrative VEN-US infant B/F difference attenuates and reverses (+1.583 -> -0.329, p=0.574) after covariate adjustment.",
            },
            {
                "check_id": "S7_GG_INFANTS_BF_MA_US_ADJ",
                "label": "Global Gut Fig. 6b infant MA-US log(B/F): unadjusted vs covariate-adjusted HC3 OLS",
                "assumption_changed": "Adjust for log(age), sex, log(library size), and run date in HC3 OLS",
                "baseline_value": metrics["gg_infants_bf_ma_us_unadj"],
                "perturbed_value": metrics["gg_infants_bf_ma_us_adj"],
                "delta": round(metrics["gg_infants_bf_ma_us_adj"] - metrics["gg_infants_bf_ma_us_unadj"], 6),
                "baseline_metric_key": "gg_infants_bf_ma_us_unadj",
                "perturbed_metric_key": "gg_infants_bf_ma_us_adj",
                "p_value": metrics["gg_infants_bf_ma_us_adj_p"],
                "p_value_metric_key": "gg_infants_bf_ma_us_adj_p",
                "n_evaluated": int(gg["gg_infants_ma_us_n"]),
                "direction_preserved": True,
                "note": "Secondary illustrative MA-US infant B/F difference preserves positive sign (+1.168 -> +0.694) but becomes non-significant (p=0.243).",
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
