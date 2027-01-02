#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_09.

Audits Li et al., Genome Biology (2022) (`PMC8922736`, `xihuimeijing/DEGs_Analysis_FDR`,
Zenodo `6326786`). Reads public datasets from DATA_DIR (default: `../data/case_09`
or the staged benchmark pack) and writes flat numeric metrics to
`audit_metrics.json` and safe aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parents[2]
TAB = "\t"
TCGA_COHORTS: tuple[str, ...] = (
    "TCGA-BRCA",
    "TCGA-KIRC",
    "TCGA-LIHC",
    "TCGA-LUAD",
    "TCGA-PRAD",
    "TCGA-THCA",
)


def _r6(x: float) -> float:
    return round(float(x), 6)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_09 raw data directory without leaking host paths."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    for candidate in (
        CASE_DIR.parent / "data" / "case_09",
        REPO_ROOT.joinpath("benchmarks", "nc_v1_pack", "cases", "case_09", "data"),
    ):
        if candidate.is_dir():
            return candidate
    return CASE_DIR.parent / "data" / "case_09"


def _filter_by_expr_approx(
    cnt: np.ndarray, min_count: int = 10, min_prop: float = 0.7, min_total: int = 15
) -> np.ndarray:
    lib = cnt.sum(axis=0)
    cpm = cnt / lib[None, :] * 1e6
    cpm_cut = min_count / (np.median(lib) / 1e6)
    return ((cpm >= cpm_cut).sum(axis=1) >= min_prop * (cnt.shape[1] // 2)) & (
        cnt.sum(axis=1) >= min_total
    )


def _wilcox_fast(mat: np.ndarray, g1: np.ndarray, g2: np.ndarray) -> np.ndarray:
    n1, n2 = int(g1.sum()), int(g2.sum())
    n = n1 + n2
    r = stats.rankdata(mat, axis=1)
    u1 = r[:, g1].sum(axis=1) - n1 * (n1 + 1) / 2.0
    rs = np.sort(r, axis=1)
    eq = np.diff(rs, axis=1) == 0
    if eq.any():
        m = rs.shape[0]
        pad = np.concatenate(
            [np.zeros((m, 1), dtype=bool), eq, np.zeros((m, 1), dtype=bool)], axis=1
        )
        d = np.diff(pad.astype(np.int8), axis=1)
        r_idx, starts = np.where(d == 1)
        _, ends = np.where(d == -1)
        t = (ends - starts + 1).astype(np.float64)
        tie = np.bincount(r_idx, weights=t ** 3 - t, minlength=m)
    else:
        tie = np.zeros(rs.shape[0])
    var_u = (n1 * n2 / 12.0) * ((n + 1) - tie / (n * (n - 1)))
    z = (u1 - n1 * n2 / 2.0) / np.sqrt(np.maximum(var_u, 1e-12))
    return 2.0 * stats.norm.sf(np.abs(z))


def _nb_mom_tests(
    cnt: np.ndarray,
    lib: np.ndarray,
    g1: np.ndarray,
    g2: np.ndarray,
    winsor_q: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    x = cnt / (lib / np.median(lib))[None, :]
    if winsor_q is not None:
        x = np.clip(
            x,
            np.quantile(x, winsor_q, axis=1, keepdims=True),
            np.quantile(x, 1.0 - winsor_q, axis=1, keepdims=True),
        )
    x1, x2 = x[:, g1], x[:, g2]
    n1, n2 = x1.shape[1], x2.shape[1]
    m1, m2 = x1.mean(axis=1), x2.mean(axis=1)
    mu = (n1 * m1 + n2 * m2) / (n1 + n2)
    ss = ((x1 - m1[:, None]) ** 2).sum(axis=1) + ((x2 - m2[:, None]) ** 2).sum(axis=1)
    alpha = np.maximum((ss / (n1 + n2 - 2) - mu) / np.maximum(mu ** 2, 1e-8), 1e-4)
    p_wald = 2.0 * stats.norm.sf(
        np.abs((m1 - m2) / np.sqrt(np.maximum((mu + alpha * mu ** 2) * (1.0 / n1 + 1.0 / n2), 1e-12)))
    )
    lfc = np.log((m1 + 0.5) / (m2 + 0.5))
    se_log = np.sqrt((1.0 / np.maximum(mu, 0.5) + alpha) * (1.0 / n1 + 1.0 / n2))
    p_nblog = 2.0 * stats.norm.sf(np.abs(lfc / np.maximum(se_log, 1e-12)))
    return p_wald, p_nblog


def audit_pipeline_scripts(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit author R and shell pipeline scripts using an evidence-based taxonomy.

    Separates:
      - confirmed implementation discrepancies (TCGA real-data NOISeq -s=l at L286 vs -s=n at L308)
      - documented methodological choices (DESeq2 without filterByExpr, matching manuscript Methods)
      - sensitivity concerns (edgeR without robust=TRUE)
      - unresolved provenance inconsistencies (1st-3rd vs 1000Perm plotting filenames)
    """
    repo = resolve_data_dir(data_dir) / "DEGs_Analysis_FDR"
    dp_lines = (repo / "dataProcessing.sh").read_text(errors="replace").splitlines()
    deg_lines = (repo / "scripts/DEGs.R").read_text(errors="replace").splitlines()
    syn_txt = (repo / "syntheticdata.R").read_text(errors="replace")
    fig1_txt = (repo / "figure1Plots.R").read_text(errors="replace")
    sfig1_txt = (repo / "scripts_plot/Figure 1.R").read_text(errors="replace")
    sfig6_txt = (repo / "scripts_plot/Fig S6-17.R").read_text(errors="replace")

    has_tcga_real_noiseq_s_l = any(
        ("TCGA-" in l and "NOISeq" in l and "-s=l" in l) for l in dp_lines
    )
    has_tcga_perm_noiseq_s_n = any(
        ("shuffledLabel." in l and "NOISeq" in l and "-s=n" in l) for l in dp_lines
    )
    noiseq_tcga_real_s_l_discrepancy = bool(has_tcga_real_noiseq_s_l and has_tcga_perm_noiseq_s_n)

    m_ds = re.search(r"mydeseq2\s*=.*?return\(", syn_txt, re.S)
    deseq2_no_filter_by_expr_choice = bool(
        m_ds and "filterByExpr" not in m_ds.group(0) and "filterByExpr" in syn_txt
    )
    edger_no_robust_sensitivity = not any(
        re.search(r"glmQLFit.*robust\s*=\s*T", l) and not l.lstrip().startswith("#")
        for l in deg_lines + syn_txt.splitlines()
    )
    perm_1st3rd_vs_1000perm_provenance = (
        ("1st-3rd" in fig1_txt) and ("1st-3rd" not in sfig1_txt) and ("1000Perm" in sfig6_txt)
    )
    return {
        "confirmed_implementation_discrepancy_count": int(noiseq_tcga_real_s_l_discrepancy),
        "methodological_choice_count": int(deseq2_no_filter_by_expr_choice),
        "sensitivity_concern_count": int(edger_no_robust_sensitivity),
        "unresolved_provenance_inconsistency_count": int(perm_1st3rd_vs_1000perm_provenance),
        "noiseq_tcga_real_s_l_discrepancy": bool(noiseq_tcga_real_s_l_discrepancy),
        "deseq2_no_filter_by_expr_choice": bool(deseq2_no_filter_by_expr_choice),
        "edger_no_robust_sensitivity": bool(edger_no_robust_sensitivity),
        "perm_1st3rd_vs_1000perm_provenance": bool(perm_1st3rd_vs_1000perm_provenance),
    }


def audit_tcga_donor_pairing(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit exact donor-ID tumor-normal pairing across all 6 staged TCGA cohorts."""
    z_tcga = resolve_data_dir(data_dir) / "zenodo" / "permuted_datasets_TCGA.zip"
    total_samples = 0
    total_paired = 0
    with zipfile.ZipFile(z_tcga, "r") as zf:
        znames = zf.namelist()
        for c in TCGA_COHORTS:
            rc_name = [n for n in znames if n.endswith(f"{c}.normal-tumor.pair.rawCount.tsv")][0]
            with zf.open(rc_name) as f:
                hdr = f.readline().decode("utf-8", errors="replace").strip().split(TAB)[1:]
            pats = pd.Series([s[:12] for s in hdr])
            vc = pats.value_counts()
            total_samples += len(hdr)
            total_paired += int((pats.map(vc) == 2).sum())
    return {
        "tcga_6cohort_total_samples": int(total_samples),
        "tcga_6cohort_paired_donors": int(total_paired // 2),
        "tcga_6cohort_prop_paired": _r6(total_paired / total_samples),
    }


def audit_example_and_tcga_permutations(data_dir: Path | None = None) -> dict[str, Any]:
    """Evaluate RMarkdown example permutations, TCGA-LIHC/LUAD permutation strata, and variance ratios."""
    dd = resolve_data_dir(data_dir)
    ex_dir = dd / "DEGs_Analysis_FDR" / "RMarkdown_Wilcoxon" / "examples"
    ex_cnt = pd.read_csv(ex_dir / "examples.countMatrix.tsv", sep=TAB, index_col=0)
    ex_cond = pd.read_csv(ex_dir / "examples.conditions.tsv", sep=TAB, header=None).iloc[0].values
    ex_cpm = ex_cnt.values / ex_cnt.values.sum(axis=0)[None, :] * 1e6
    rng_ex = np.random.default_rng(42)
    ex_fp_w = []
    for _ in range(200):
        pm = rng_ex.permutation(ex_cond)
        p1, p2 = pm == "condition1", pm == "condition2"
        ex_fp_w.append(int((multipletests(_wilcox_fast(ex_cpm, p1, p2), method="fdr_bh")[1] < 0.05).sum()))
    ex_mean_fp_w = _r6(float(np.mean(ex_fp_w)))

    z_tcga = dd / "zenodo" / "permuted_datasets_TCGA.zip"
    rng = np.random.default_rng(123)
    tcga_res: dict[str, Any] = {}
    with zipfile.ZipFile(z_tcga, "r") as zf:
        znames = zf.namelist()
        for tcga in ("TCGA-LIHC", "TCGA-LUAD"):
            rc_name = [n for n in znames if n.endswith(f"{tcga}.normal-tumor.pair.rawCount.tsv")][0]
            cd_name = [n for n in znames if n.endswith(f"{tcga}.conditions.tsv")][0]
            pm_name = [n for n in znames if n.endswith(f"{tcga}.permutedConditionLabel.1000.tsv")][0]
            with zf.open(rc_name) as f:
                df = pd.read_csv(f, sep=TAB, index_col=0)
            with zf.open(cd_name) as f:
                real_c = np.array(f.read().decode("utf-8").strip().split(TAB))
            with zf.open(pm_name) as f:
                prm = np.array([l.split(TAB) for l in f.read().decode("utf-8").strip().splitlines()])
            cnt_all = df.values.astype(np.float64)
            lib = cnt_all.sum(axis=0)
            keep = _filter_by_expr_approx(cnt_all)
            cnt_f = cnt_all[keep]
            cpm_f = (cnt_all / lib[None, :] * 1e6)[keep]
            lcpm_f = np.log2(cpm_f + 0.5)
            g1r, g2r = real_c == "normal", real_c == "tumor"
            ft_r = multipletests(
                stats.ttest_ind(lcpm_f[:, g1r], lcpm_f[:, g2r], axis=1, equal_var=False).pvalue,
                method="fdr_bh",
            )[1]
            v1, v2 = lcpm_f[:, g1r].var(axis=1, ddof=1), lcpm_f[:, g2r].var(axis=1, ddof=1)
            vr = np.maximum(v2 / np.maximum(v1, 1e-8), v1 / np.maximum(v2, 1e-8))
            vr_welch_nonsig = _r6(float(np.mean(vr[ft_r >= 0.05] > 2.0)))

            r1 = (prm[:, g1r] == "normal").mean(axis=1)
            q1, q3 = np.percentile(r1, [25, 75])
            iqr_idx = np.where((r1 >= q1) & (r1 <= q3))[0]
            picks = {
                "iqr": rng.choice(iqr_idx, size=15, replace=False),
                "rand": rng.choice(np.arange(len(prm)), size=15, replace=False),
                "ext": np.argsort(np.abs(r1 - 0.5))[::-1][:15],
            }
            strata: dict[str, Any] = {}
            for sname, pidxs in picks.items():
                d: dict[str, list[int]] = {"wilc": [], "nbl": []}
                for pi in pidxs:
                    g1, g2 = prm[pi] == "normal", prm[pi] == "tumor"
                    pw = _wilcox_fast(cpm_f, g1, g2)
                    _, pnl = _nb_mom_tests(cnt_f, lib, g1, g2)
                    d["wilc"].append(int((multipletests(pw, method="fdr_bh")[1] < 0.01).sum()))
                    d["nbl"].append(int((multipletests(pnl, method="fdr_bh")[1] < 0.01).sum()))
                strata[sname] = {k: _r6(float(np.mean(v))) for k, v in d.items()}

            pat_ids = np.array([c[:12] for c in df.columns])
            pair_idx = [(np.where(pat_ids == p)[0][0], np.where(pat_ids == p)[0][1]) for p in np.unique(pat_ids)]
            dp_nbl = []
            for _ in range(10):
                g1p = np.zeros(len(df.columns), dtype=bool)
                for a, b in pair_idx:
                    g1p[a if rng.random() < 0.5 else b] = True
                g2p = ~g1p
                dp_nbl.append(int((multipletests(_nb_mom_tests(cnt_f, lib, g1p, g2p)[1], method="fdr_bh")[1] < 0.01).sum()))
            strata["paired_nbl"] = _r6(float(np.mean(dp_nbl)))
            tcga_res[tcga] = {"vr_gt2_welch_nonsig": vr_welch_nonsig, "strata": strata}

    wilc_tcga_bal_fp = _r6(
        float(
            np.mean(
                [
                    tcga_res["TCGA-LIHC"]["strata"]["iqr"]["wilc"],
                    tcga_res["TCGA-LIHC"]["strata"]["rand"]["wilc"],
                    tcga_res["TCGA-LUAD"]["strata"]["iqr"]["wilc"],
                    tcga_res["TCGA-LUAD"]["strata"]["rand"]["wilc"],
                ]
            )
        )
    )
    nbl_tcga_bal_fp = _r6(
        float(
            np.mean(
                [
                    tcga_res["TCGA-LIHC"]["strata"]["iqr"]["nbl"],
                    tcga_res["TCGA-LIHC"]["strata"]["rand"]["nbl"],
                    tcga_res["TCGA-LUAD"]["strata"]["iqr"]["nbl"],
                    tcga_res["TCGA-LUAD"]["strata"]["rand"]["nbl"],
                ]
            )
        )
    )
    return {
        "example_wilc_200perm_mean_fp": ex_mean_fp_w,
        "tcga_iqr_rand_wilc_mean_fp": wilc_tcga_bal_fp,
        "tcga_iqr_rand_nblog_mean_fp": nbl_tcga_bal_fp,
        "luad_extreme_overlap_wilc_mean_fp": tcga_res["TCGA-LUAD"]["strata"]["ext"]["wilc"],
        "luad_paired_flip_nblog_mean_fp": tcga_res["TCGA-LUAD"]["strata"]["paired_nbl"],
        "lihc_welch_nonsig_lcpm_var_ratio_gt2": tcga_res["TCGA-LIHC"]["vr_gt2_welch_nonsig"],
        "luad_welch_nonsig_lcpm_var_ratio_gt2": tcga_res["TCGA-LUAD"]["vr_gt2_welch_nonsig"],
    }


def _exact_nb_tie_adj_rank_prob(mu: float, r1: float, r2: float) -> float:
    """Compute exact P(X > Y) + 0.5 * P(X == Y) for X ~ NB(mu, r1), Y ~ NB(mu, r2)."""
    p1 = r1 / (r1 + mu)
    p2 = r2 / (r2 + mu)
    k_max = max(int(stats.nbinom.ppf(1.0 - 1e-10, r1, p1)), int(stats.nbinom.ppf(1.0 - 1e-10, r2, p2)))
    k = np.arange(k_max + 1)
    pmf1 = stats.nbinom.pmf(k, r1, p1)
    pmf2 = stats.nbinom.pmf(k, r2, p2)
    cdf2_prev = np.concatenate([[0.0], np.cumsum(pmf2)[:-1]])
    return float(np.sum(pmf1 * cdf2_prev) + 0.5 * np.sum(pmf1 * pmf2))


def simulate_heteroskedastic_nb_null(data_dir: Path | None = None) -> dict[str, Any]:
    """Run equal-mean unequal-dispersion estimand-sensitivity stress test AND exchangeable null control.

    1) Estimand-sensitivity stress test (NOT Wilcoxon Type I error or exchangeable-null FDR):
       X ~ NB(mu=100, size=5.0 [disp=0.2]) vs Y ~ NB(mu=100, size=0.5 [disp=2.0]), where the
       exact tie-adjusted rank probability P(X > Y) + 0.5 * P(X == Y) is ~0.657953 (far from 0.5).
       Evaluates 1 simulated family x 1,000 genes at n=50/group and n=200/group (seed=42).
    2) Matched-distribution exchangeable null control:
       X, Y ~ NB(mu=100, size=1.0 [disp=1.0]) identically distributed (P(X > Y) + 0.5 * P(X == Y) = 0.5).
       Evaluates 20 independent families x 1,000 genes at n=50/group (seed=109), reporting both
       per-gene rejection proportion and family-level empirical FDR mean(any_BH_discovery).
    """
    _ = data_dir
    mu, r1, r2 = 100.0, 5.0, 0.5
    m_het = 1000
    rng_het = np.random.default_rng(42)
    out: dict[str, Any] = {
        "het_nb_tie_adj_rank_prob": _r6(_exact_nb_tie_adj_rank_prob(mu, r1, r2)),
        "het_nb_n_genes_per_family": int(m_het),
        "het_nb_n_independent_families": 1,
    }
    for n_per in (50, 200):
        x1 = rng_het.negative_binomial(r1, r1 / (r1 + mu), size=(m_het, n_per))
        x2 = rng_het.negative_binomial(r2, r2 / (r2 + mu), size=(m_het, n_per))
        g1h = np.array([True] * n_per + [False] * n_per)
        pw = _wilcox_fast(np.concatenate([x1, x2], axis=1), g1h, ~g1h)
        ptr = stats.ttest_ind(x1, x2, axis=1, equal_var=False).pvalue
        out[f"het_nb_n{n_per}_wilc_bh05"] = _r6(float((multipletests(pw, method="fdr_bh")[1] < 0.05).mean()))
        out[f"het_nb_n{n_per}_welch_raw_bh05"] = _r6(float((multipletests(ptr, method="fdr_bh")[1] < 0.05).mean()))

    # Matched-distribution exchangeable null control: 20 independent families x 1,000 genes (n=50/group)
    n_families, m_exch, n_per_exch, r_null = 20, 1000, 50, 1.0
    p_null = r_null / (r_null + mu)
    rng_exch = np.random.default_rng(109)
    g1e = np.array([True] * n_per_exch + [False] * n_per_exch)
    wilc_gene_rej, wilc_any_disc = [], []
    welch_gene_rej, welch_any_disc = [], []
    for _ in range(n_families):
        x1 = rng_exch.negative_binomial(r_null, p_null, size=(m_exch, n_per_exch))
        x2 = rng_exch.negative_binomial(r_null, p_null, size=(m_exch, n_per_exch))
        pw = _wilcox_fast(np.concatenate([x1, x2], axis=1), g1e, ~g1e)
        ptr = stats.ttest_ind(x1, x2, axis=1, equal_var=False).pvalue
        rw = multipletests(pw, method="fdr_bh")[1] < 0.05
        rt = multipletests(ptr, method="fdr_bh")[1] < 0.05
        wilc_gene_rej.append(float(rw.mean()))
        wilc_any_disc.append(float(rw.any()))
        welch_gene_rej.append(float(rt.mean()))
        welch_any_disc.append(float(rt.any()))

    out.update(
        {
            "exch_nb_n_genes_per_family": int(m_exch),
            "exch_nb_n_independent_families": int(n_families),
            "exch_nb_n50_wilc_per_gene_rej": _r6(float(np.mean(wilc_gene_rej))),
            "exch_nb_n50_wilc_family_fdr": _r6(float(np.mean(wilc_any_disc))),
            "exch_nb_n50_welch_raw_per_gene_rej": _r6(float(np.mean(welch_gene_rej))),
            "exch_nb_n50_welch_raw_family_fdr": _r6(float(np.mean(welch_any_disc))),
        }
    )
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular analyses and assemble flat audit_metrics and intermediate_results."""
    dd = resolve_data_dir(data_dir)
    m_code = audit_pipeline_scripts(dd)
    m_pair = audit_tcga_donor_pairing(dd)
    m_perm = audit_example_and_tcga_permutations(dd)
    m_het = simulate_heteroskedastic_nb_null(dd)

    metrics: dict[str, Any] = {}
    for part in (m_code, m_pair, m_perm, m_het):
        metrics.update(part)

    n_samples = int(m_pair["tcga_6cohort_total_samples"])
    n_tumor = int(m_pair["tcga_6cohort_paired_donors"])
    n_normal = n_samples - n_tumor

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_09",
        "regeneration_command": "uv run --frozen python case_09/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "tcga_6cohort_paired_audit": {
                "eligible_n": n_samples,
                "evaluated_n": n_samples,
                "events": n_tumor,
                "non_events": n_normal,
                "note": "Consistent sample-level unit across all 6 staged TCGA normal-tumor cohorts: 802 samples = 401 tumor + 401 matched normal samples from 401 exact donor pairs (100% paired, analyzed unpaired).",
            },
            "tcga_lihc_luad_permutations": {
                "eligible_n": 214,
                "evaluated_n": 214,
                "note": "TCGA-LIHC (N=100) and TCGA-LUAD (N=114) evaluated across IQR, random, extreme-overlap (15 perms each), and paired sign-flip (10 perms) strata using Wilcoxon and a Python MOM NB-Log proxy (not R DESeq2/edgeR).",
            },
            "example_100gene_matrix": {
                "eligible_n": 114,
                "evaluated_n": 114,
                "note": "RMarkdown example matrix (100 genes x 114 samples) evaluated across 200 random label permutations.",
            },
            "heteroskedastic_nb_simulation": {
                "eligible_n": int(m_het["het_nb_n_genes_per_family"]),
                "evaluated_n": int(m_het["het_nb_n_genes_per_family"]),
                "n_repeated_evaluations": int(m_het["het_nb_n_independent_families"]),
                "note": "Estimand-sensitivity stress test (NOT exchangeable-null Type I error/FDR): 1 simulated family x 1,000 genes per sample-size setting (n=50 and n=200/group; NB mu=100, size=5.0 [disp=0.2] vs size=0.5 [disp=2.0], exact tie-adjusted rank probability P(X>Y)+0.5*P(X==Y)=0.657953).",
            },
            "exchangeable_nb_null_control": {
                "eligible_n": int(m_het["exch_nb_n_genes_per_family"]),
                "evaluated_n": int(m_het["exch_nb_n_genes_per_family"]),
                "n_repeated_evaluations": int(m_het["exch_nb_n_independent_families"]),
                "note": "Matched-distribution identical-distribution null check: 20 independent families x 1,000 genes (n=50/group; identical NB(mu=100, size=1.0) in both groups, P(X>Y)+0.5*P(X==Y)=0.5), yielding 0 discoveries across all 20 families (finite empirical observation, not universal FDR proof).",
            },
            "pipeline_script_checks": {
                "eligible_n": 4,
                "evaluated_n": 4,
                "events": int(m_code["confirmed_implementation_discrepancy_count"]),
                "non_events": 4 - int(m_code["confirmed_implementation_discrepancy_count"]),
                "note": "4 audited script checks in xihuimeijing/DEGs_Analysis_FDR: 1 confirmed implementation discrepancy (dataProcessing.sh L286 TCGA real-data NOISeq -s=l vs L308 -s=n), 1 documented methodological choice (DESeq2 without filterByExpr), 1 sensitivity concern (edgeR without robust=TRUE), and 1 unresolved provenance inconsistency (1st-3rd vs 1000Perm plot filenames).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 200,
            "n_trials": 1000,
            "alpha": 0.05,
            "estimator": "Wilcoxon rank-sum, Welch t-test, and Python method-of-moments Negative Binomial log-Wald proxy (distinct from R Bioconductor DESeq2/edgeR)",
            "notes": "Example 200-perm and heteroskedastic NB estimand-sensitivity stress test (1 family x 1,000 genes/setting) use default_rng(42); exchangeable NB null control (20 independent families x 1,000 genes) uses default_rng(109); TCGA permutation strata use default_rng(123); BH-FDR thresholds 0.01 (TCGA) and 0.05 (example/sim).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_HET_NB_WILCOXON_VS_WELCH_N50",
                "label": "Estimand-sensitivity stress test (n=50/grp, equal-mean unequal-dispersion NB): Wilcoxon vs Welch raw t-test",
                "assumption_changed": "Test mean equality (Welch raw t-test) vs stochastic equality (Wilcoxon) when NB(mu=100, size=5.0 vs 0.5) has exact tie-adjusted rank prob 0.657953",
                "baseline_value": float(m_het["het_nb_n50_wilc_bh05"]),
                "perturbed_value": float(m_het["het_nb_n50_welch_raw_bh05"]),
                "delta": round(float(m_het["het_nb_n50_welch_raw_bh05"]) - float(m_het["het_nb_n50_wilc_bh05"]), 6),
                "baseline_metric_key": "het_nb_n50_wilc_bh05",
                "perturbed_metric_key": "het_nb_n50_welch_raw_bh05",
                "n_evaluated": 1000,
                "p_value": None,
                "direction_preserved": False,
                "note": "In 1 simulated family of 1,000 equal-mean heteroskedastic genes (P(X>Y)+0.5*P(X==Y)=0.657953), Wilcoxon rejects 73.1% at BH<0.05 vs 1.5% for Welch raw t-test (estimand sensitivity, not exchangeable-null Type I error).",
            },
            {
                "check_id": "S1B_EXCH_NULL_VS_HET_STRESS_WILC_N50",
                "label": "Wilcoxon BH<0.05 rejection: matched-distribution exchangeable null (20 fam x 1,000 genes) vs unequal-dispersion stress test",
                "assumption_changed": "Shift from identical NB(mu=100, size=1.0) null (rank prob 0.5) to unequal-dispersion NB(mu=100, size=5.0 vs 0.5, rank prob 0.657953)",
                "baseline_value": float(m_het["exch_nb_n50_wilc_per_gene_rej"]),
                "perturbed_value": float(m_het["het_nb_n50_wilc_bh05"]),
                "delta": round(float(m_het["het_nb_n50_wilc_bh05"]) - float(m_het["exch_nb_n50_wilc_per_gene_rej"]), 6),
                "baseline_metric_key": "exch_nb_n50_wilc_per_gene_rej",
                "perturbed_metric_key": "het_nb_n50_wilc_bh05",
                "n_evaluated": 1000,
                "p_value": None,
                "direction_preserved": False,
                "note": "Under the matched-distribution identical-distribution null (20 independent families x 1,000 genes at n=50/group), Wilcoxon yielded 0 discoveries (0/20 families; finite empirical observation rather than universal FDR proof).",
            },
            {
                "check_id": "S2_LUAD_BALANCED_VS_EXTREME_OVERLAP_WILC",
                "label": "TCGA-LUAD Wilcoxon mean discoveries: balanced IQR/random vs 15 extreme-overlap shuffles",
                "assumption_changed": "Evaluate top-15 extreme-overlap shuffles (|r1 - 0.5|) instead of balanced IQR/random shuffles",
                "baseline_value": float(m_perm["tcga_iqr_rand_wilc_mean_fp"]),
                "perturbed_value": float(m_perm["luad_extreme_overlap_wilc_mean_fp"]),
                "delta": round(float(m_perm["luad_extreme_overlap_wilc_mean_fp"]) - float(m_perm["tcga_iqr_rand_wilc_mean_fp"]), 6),
                "baseline_metric_key": "tcga_iqr_rand_wilc_mean_fp",
                "perturbed_metric_key": "luad_extreme_overlap_wilc_mean_fp",
                "n_evaluated": 114,
                "p_value": None,
                "direction_preserved": False,
                "note": "Across the 15 extreme-overlap TCGA-LUAD shuffles, Wilcoxon yielded 14 zeros and one result of 144 discoveries (mean 9.6, median 0)—rejections under residual tumor-normal signal, not verified false positives.",
            },
            {
                "check_id": "S3_LUAD_BALANCED_VS_PAIRED_FLIP_NBLOG",
                "label": "TCGA-LUAD approximate Python NB-Log proxy mean discoveries: balanced vs 10 within-pair sign-flips",
                "assumption_changed": "Respect exact donor pairing via 10 within-pair sign-flip shuffles using the approximate Python NB-Log count proxy (not R DESeq2/edgeR)",
                "baseline_value": float(m_perm["tcga_iqr_rand_nblog_mean_fp"]),
                "perturbed_value": float(m_perm["luad_paired_flip_nblog_mean_fp"]),
                "delta": round(float(m_perm["luad_paired_flip_nblog_mean_fp"]) - float(m_perm["tcga_iqr_rand_nblog_mean_fp"]), 6),
                "baseline_metric_key": "tcga_iqr_rand_nblog_mean_fp",
                "perturbed_metric_key": "luad_paired_flip_nblog_mean_fp",
                "n_evaluated": 114,
                "p_value": None,
                "direction_preserved": False,
                "note": "10 within-pair sign-flips averaged 2.1 discoveries under the approximate Python NB-Log count proxy vs 0.0 on balanced shuffles (distinct from R DESeq2/edgeR).",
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
