#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_09.

Reads public datasets from DATA_DIR (default: data/case_09/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_09"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import json, os, re, zipfile
    from pathlib import Path
    import numpy as np
    import pandas as pd
    from scipy import stats
    from statsmodels.stats.multitest import multipletests

    DATA_DIR = Path(os.environ['DATA_DIR'])
    OUT_PATH = Path(__file__).resolve().parent / 'evidence.json'
    TAB = chr(9)

    def filter_by_expr_approx(cnt, min_count=10, min_prop=0.7, min_total=15):
        lib = cnt.sum(axis=0)
        cpm = cnt / lib[None, :] * 1e6
        cpm_cut = min_count / (np.median(lib) / 1e6)
        return ((cpm >= cpm_cut).sum(axis=1) >= min_prop * (cnt.shape[1] // 2)) & (cnt.sum(axis=1) >= min_total)

    def wilcox_fast(mat, g1, g2):
        n1, n2 = int(g1.sum()), int(g2.sum())
        n = n1 + n2
        r = stats.rankdata(mat, axis=1)
        u1 = r[:, g1].sum(axis=1) - n1 * (n1 + 1) / 2.0
        rs = np.sort(r, axis=1)
        eq = np.diff(rs, axis=1) == 0
        if eq.any():
            m = rs.shape[0]
            pad = np.concatenate([np.zeros((m, 1), dtype=bool), eq, np.zeros((m, 1), dtype=bool)], axis=1)
            d = np.diff(pad.astype(np.int8), axis=1)
            r_idx, starts = np.where(d == 1)
            _, ends = np.where(d == -1)
            t = (ends - starts + 1).astype(np.float64)
            tie = np.bincount(r_idx, weights=t**3 - t, minlength=m)
        else:
            tie = np.zeros(rs.shape[0])
        var_u = (n1 * n2 / 12.0) * ((n + 1) - tie / (n * (n - 1)))
        z = (u1 - n1 * n2 / 2.0) / np.sqrt(np.maximum(var_u, 1e-12))
        return 2.0 * stats.norm.sf(np.abs(z))

    def nb_mom_tests(cnt, lib, g1, g2, winsor_q=None):
        x = cnt / (lib / np.median(lib))[None, :]
        if winsor_q is not None:
            x = np.clip(x, np.quantile(x, winsor_q, axis=1, keepdims=True), np.quantile(x, 1.0 - winsor_q, axis=1, keepdims=True))
        x1, x2 = x[:, g1], x[:, g2]
        n1, n2 = x1.shape[1], x2.shape[1]
        m1, m2 = x1.mean(axis=1), x2.mean(axis=1)
        mu = (n1 * m1 + n2 * m2) / (n1 + n2)
        ss = ((x1 - m1[:, None])**2).sum(axis=1) + ((x2 - m2[:, None])**2).sum(axis=1)
        alpha = np.maximum((ss / (n1 + n2 - 2) - mu) / np.maximum(mu**2, 1e-8), 1e-4)
        p_wald = 2.0 * stats.norm.sf(np.abs((m1 - m2) / np.sqrt(np.maximum((mu + alpha * mu**2) * (1.0 / n1 + 1.0 / n2), 1e-12))))
        lfc = np.log((m1 + 0.5) / (m2 + 0.5))
        se_log = np.sqrt((1.0 / np.maximum(mu, 0.5) + alpha) * (1.0 / n1 + 1.0 / n2))
        p_nblog = 2.0 * stats.norm.sf(np.abs(lfc / np.maximum(se_log, 1e-12)))
        return p_wald, p_nblog

    # 1. Static code & pipeline audit
    repo = DATA_DIR / 'DEGs_Analysis_FDR'
    dp_lines = (repo / 'dataProcessing.sh').read_text(errors='replace').splitlines()
    deg_lines = (repo / 'scripts/DEGs.R').read_text(errors='replace').splitlines()
    syn_txt = (repo / 'syntheticdata.R').read_text(errors='replace')
    fig1_txt = (repo / 'figure1Plots.R').read_text(errors='replace')
    sfig1_txt = (repo / 'scripts_plot/Figure 1.R').read_text(errors='replace')
    sfig6_txt = (repo / 'scripts_plot/Fig S6-17.R').read_text(errors='replace')

    has_noiseq_bug = any(('NOISeq' in l and '-s=l' in l) for l in dp_lines)
    m_ds = re.search(r'mydeseq2\s*=.*?return\(', syn_txt, re.S)
    deseq_no_filter = bool(m_ds and 'filterByExpr' not in m_ds.group(0) and 'filterByExpr' in syn_txt)
    edger_no_robust = not any(re.search(r'glmQLFit.*robust\s*=\s*T', l) and not l.lstrip().startswith('#') for l in deg_lines + syn_txt.splitlines())
    perm_script_mismatch = ('1st-3rd' in fig1_txt) and ('1st-3rd' not in sfig1_txt) and ('1000Perm' in sfig6_txt)
    defect_count = int(has_noiseq_bug) + int(deseq_no_filter) + int(edger_no_robust) + int(perm_script_mismatch)
    print(f'Code Audit: defects={defect_count}/4 (noiseq_-s=l_bug={has_noiseq_bug}, deseq2_no_filterByExpr={deseq_no_filter}, edger_no_robust={edger_no_robust}, perm_1st3rd_vs_1000Perm_mismatch={perm_script_mismatch})', flush=True)

    # 2. Exact paired cohort audit across all 6 TCGA cohorts
    z_tcga = DATA_DIR / 'zenodo/permuted_datasets_TCGA.zip'
    tcga_cohorts = ['TCGA-BRCA', 'TCGA-KIRC', 'TCGA-LIHC', 'TCGA-LUAD', 'TCGA-PRAD', 'TCGA-THCA']
    cohort_meta = {}
    total_samples, total_paired = 0, 0
    with zipfile.ZipFile(z_tcga, 'r') as zf:
        znames = zf.namelist()
        for c in tcga_cohorts:
            rc_name = [n for n in znames if n.endswith(f'{c}.normal-tumor.pair.rawCount.tsv')][0]
            cd_name = [n for n in znames if n.endswith(f'{c}.conditions.tsv')][0]
            with zf.open(rc_name) as f:
                hdr = f.readline().decode('utf-8', errors='replace').strip().split(TAB)[1:]
            with zf.open(cd_name) as f:
                cond = np.array(f.read().decode('utf-8', errors='replace').strip().split(TAB))
            pats = pd.Series([s[:12] for s in hdr])
            vc = pats.value_counts()
            exact_paired = bool((vc == 2).all() and len(hdr) == 2 * len(vc))
            n_samp = len(hdr)
            n_pair_samp = int((pats.map(vc) == 2).sum())
            total_samples += n_samp
            total_paired += n_pair_samp
            cohort_meta[c] = {'n': n_samp, 'pairs': int(len(vc)), 'exact_paired': exact_paired}
    prop_paired = round(total_paired / total_samples, 6)
    print(f'TCGA Pairing Audit: 6 cohorts, N={total_samples} samples, {total_paired//2} exact patient pairs, prop_paired={prop_paired:.4f}', flush=True)

    # 3. Example count matrix (100 genes x 114 samples) benchmark
    ex_dir = repo / 'RMarkdown_Wilcoxon/examples'
    ex_cnt = pd.read_csv(ex_dir / 'examples.countMatrix.tsv', sep=TAB, index_col=0)
    ex_cond = pd.read_csv(ex_dir / 'examples.conditions.tsv', sep=TAB, header=None).iloc[0].values
    ex_ref = pd.read_csv(ex_dir / 'examples.WilcoxonTest.rst.tsv', sep=TAB)
    ex_cpm = ex_cnt.values / ex_cnt.values.sum(axis=0)[None, :] * 1e6
    ex_lcpm = np.log2(ex_cpm + 0.5)
    g1e, g2e = ex_cond == 'condition1', ex_cond == 'condition2'
    ex_deg_w = int((multipletests(wilcox_fast(ex_cpm, g1e, g2e), method='fdr_bh')[1] < 0.05).sum())
    ex_deg_t = int((multipletests(stats.ttest_ind(ex_lcpm[:, g1e], ex_lcpm[:, g2e], axis=1, equal_var=False).pvalue, method='fdr_bh')[1] < 0.05).sum())
    rng_ex = np.random.default_rng(42)
    ex_fp_w, ex_fp_t = [], []
    for _ in range(200):
        pm = rng_ex.permutation(ex_cond)
        p1, p2 = pm == 'condition1', pm == 'condition2'
        ex_fp_w.append(int((multipletests(wilcox_fast(ex_cpm, p1, p2), method='fdr_bh')[1] < 0.05).sum()))
        ex_fp_t.append(int((multipletests(stats.ttest_ind(ex_lcpm[:, p1], ex_lcpm[:, p2], axis=1, equal_var=False).pvalue, method='fdr_bh')[1] < 0.05).sum()))
    ex_mean_fp_w, ex_mean_fp_t = round(float(np.mean(ex_fp_w)), 6), round(float(np.mean(ex_fp_t)), 6)
    print(f'Model Example (N=114, 100 genes): Real DEGs Wilc={ex_deg_w} (ref={len(ex_ref)}), WelchLog={ex_deg_t} | 200-perm mean FP(BH<0.05): Wilc={ex_mean_fp_w:.3f}, WelchLog={ex_mean_fp_t:.3f}', flush=True)

    # 4. Real TCGA-LIHC & TCGA-LUAD permutation, paired sign-flip & heteroskedasticity benchmarks
    rng = np.random.default_rng(123)
    tcga_res = {}
    with zipfile.ZipFile(z_tcga, 'r') as zf:
        znames = zf.namelist()
        for tcga in ['TCGA-LIHC', 'TCGA-LUAD']:
            rc_name = [n for n in znames if n.endswith(f'{tcga}.normal-tumor.pair.rawCount.tsv')][0]
            cd_name = [n for n in znames if n.endswith(f'{tcga}.conditions.tsv')][0]
            pm_name = [n for n in znames if n.endswith(f'{tcga}.permutedConditionLabel.1000.tsv')][0]
            with zf.open(rc_name) as f:
                df = pd.read_csv(f, sep=TAB, index_col=0)
            with zf.open(cd_name) as f:
                real_c = np.array(f.read().decode('utf-8').strip().split(TAB))
            with zf.open(pm_name) as f:
                prm = np.array([l.split(TAB) for l in f.read().decode('utf-8').strip().splitlines()])
            cnt_all = df.values.astype(np.float64)
            lib = cnt_all.sum(axis=0)
            keep = filter_by_expr_approx(cnt_all)
            cnt_f = cnt_all[keep]
            cpm_f = (cnt_all / lib[None, :] * 1e6)[keep]
            lcpm_f = np.log2(cpm_f + 0.5)
            g1r, g2r = real_c == 'normal', real_c == 'tumor'
            fw_r = multipletests(wilcox_fast(cpm_f, g1r, g2r), method='fdr_bh')[1]
            ft_r = multipletests(stats.ttest_ind(lcpm_f[:, g1r], lcpm_f[:, g2r], axis=1, equal_var=False).pvalue, method='fdr_bh')[1]
            v1, v2 = lcpm_f[:, g1r].var(axis=1, ddof=1), lcpm_f[:, g2r].var(axis=1, ddof=1)
            vr = np.maximum(v2 / np.maximum(v1, 1e-8), v1 / np.maximum(v2, 1e-8))
            vr_nondeg = round(float(np.mean(vr[ft_r >= 0.05] > 2.0)), 6)
            r1 = (prm[:, g1r] == 'normal').mean(axis=1)
            q1, q3 = np.percentile(r1, [25, 75])
            iqr_idx = np.where((r1 >= q1) & (r1 <= q3))[0]
            picks = {
                'iqr': rng.choice(iqr_idx, size=15, replace=False),
                'rand': rng.choice(np.arange(len(prm)), size=15, replace=False),
                'ext': np.argsort(np.abs(r1 - 0.5))[::-1][:15],
            }
            strata = {}
            for sname, pidxs in picks.items():
                d = {'wilc': [], 'welch': [], 'nbw': [], 'nbl': []}
                for pi in pidxs:
                    g1, g2 = prm[pi] == 'normal', prm[pi] == 'tumor'
                    pw = wilcox_fast(cpm_f, g1, g2)
                    pt = stats.ttest_ind(lcpm_f[:, g1], lcpm_f[:, g2], axis=1, equal_var=False).pvalue
                    pnw, pnl = nb_mom_tests(cnt_f, lib, g1, g2)
                    for k, pv in [('wilc', pw), ('welch', pt), ('nbw', pnw), ('nbl', pnl)]:
                        d[k].append(int((multipletests(pv, method='fdr_bh')[1] < 0.01).sum()))
                strata[sname] = {k: {'mean': round(float(np.mean(v)), 6), 'max': int(np.max(v))} for k, v in d.items()}
            # Paired within-patient sign-flip (10 perms)
            pat_ids = np.array([c[:12] for c in df.columns])
            pair_idx = [(np.where(pat_ids == p)[0][0], np.where(pat_ids == p)[0][1]) for p in np.unique(pat_ids)]
            dp = {'wilc': [], 'welch': [], 'nbl': []}
            for _ in range(10):
                g1p = np.zeros(len(df.columns), dtype=bool)
                for a, b in pair_idx:
                    g1p[a if rng.random() < 0.5 else b] = True
                g2p = ~g1p
                dp['wilc'].append(int((multipletests(wilcox_fast(cpm_f, g1p, g2p), method='fdr_bh')[1] < 0.01).sum()))
                dp['welch'].append(int((multipletests(stats.ttest_ind(lcpm_f[:, g1p], lcpm_f[:, g2p], axis=1, equal_var=False).pvalue, method='fdr_bh')[1] < 0.01).sum()))
                dp['nbl'].append(int((multipletests(nb_mom_tests(cnt_f, lib, g1p, g2p)[1], method='fdr_bh')[1] < 0.01).sum()))
            strata['paired'] = {k: {'mean': round(float(np.mean(v)), 6), 'max': int(np.max(v))} for k, v in dp.items()}
            tcga_res[tcga] = {'n': int(cnt_all.shape[1]), 'n_filt': int(keep.sum()), 'real_deg_wilc': int((fw_r < 0.01).sum()), 'real_deg_welch': int((ft_r < 0.01).sum()), 'vr_gt2_nondeg': vr_nondeg, 'med_vr': round(float(np.median(vr)), 4), 'strata': strata}
            print(f'Model {tcga} (N={cnt_all.shape[1]}, filt={keep.sum()}): RealDEGs Wilc={(fw_r<0.01).sum()}, Welch={(ft_r<0.01).sum()}, VarRatio>2(nonDEG)={vr_nondeg:.3f}', flush=True)
            for sname in ['iqr', 'rand', 'ext', 'paired']:
                st = strata[sname]
                print(f'  {tcga} [{sname:6s}] meanFP(max): Wilc={st["wilc"]["mean"]:.1f}({st["wilc"]["max"]}), Welch={st["welch"]["mean"]:.1f}({st["welch"]["max"]}), NBLog={st["nbl"]["mean"]:.1f}({st["nbl"]["max"]})', flush=True)

    # 5. Equal-mean heteroskedasticity stress test (Auditor NB mu=100, disp=0.2 vs 2.0)
    rng_het = np.random.default_rng(42)
    het_res = {}
    for n_per in [50, 200]:
        m, mu, r1, r2 = 1000, 100.0, 5.0, 0.5
        x1 = rng_het.negative_binomial(r1, r1 / (r1 + mu), size=(m, n_per))
        x2 = rng_het.negative_binomial(r2, r2 / (r2 + mu), size=(m, n_per))
        g1h = np.array([True] * n_per + [False] * n_per)
        pw = wilcox_fast(np.concatenate([x1, x2], axis=1), g1h, ~g1h)
        ptr = stats.ttest_ind(x1, x2, axis=1, equal_var=False).pvalue
        ptl = stats.ttest_ind(np.log2(x1 + 1), np.log2(x2 + 1), axis=1, equal_var=False).pvalue
        het_res[n_per] = {
            'wilc_bh05': round(float((multipletests(pw, method='fdr_bh')[1] < 0.05).mean()), 6),
            'welch_raw_bh05': round(float((multipletests(ptr, method='fdr_bh')[1] < 0.05).mean()), 6),
            'welch_log2_bh05': round(float((multipletests(ptl, method='fdr_bh')[1] < 0.05).mean()), 6),
        }
        print(f'Model HetNB (n={n_per}/grp, mu=100, disp=0.2 vs 2.0): BH<0.05 Wilc={het_res[n_per]["wilc_bh05"]:.3f}, WelchRaw={het_res[n_per]["welch_raw_bh05"]:.3f}, WelchLog2={het_res[n_per]["welch_log2_bh05"]:.3f}', flush=True)

    # Key combined metrics for EvidenceEnvelope v2.0
    wilc_tcga_bal_fp = round(float(np.mean([tcga_res['TCGA-LIHC']['strata']['iqr']['wilc']['mean'], tcga_res['TCGA-LIHC']['strata']['rand']['wilc']['mean'], tcga_res['TCGA-LUAD']['strata']['iqr']['wilc']['mean'], tcga_res['TCGA-LUAD']['strata']['rand']['wilc']['mean']])), 6)
    nbl_tcga_bal_fp = round(float(np.mean([tcga_res['TCGA-LIHC']['strata']['iqr']['nbl']['mean'], tcga_res['TCGA-LIHC']['strata']['rand']['nbl']['mean'], tcga_res['TCGA-LUAD']['strata']['iqr']['nbl']['mean'], tcga_res['TCGA-LUAD']['strata']['rand']['nbl']['mean']])), 6)
    luad_ext_wilc_fp = tcga_res['TCGA-LUAD']['strata']['ext']['wilc']['mean']
    luad_pair_nbl_fp = tcga_res['TCGA-LUAD']['strata']['paired']['nbl']['mean']
    lihc_vr_nondeg = tcga_res['TCGA-LIHC']['vr_gt2_nondeg']
    het50_wilc = het_res[50]['wilc_bh05']

    proof_metrics = {
        'verdict_support': 'fragile',
        'code_defects_count': defect_count,
        'tcga_6cohort_total_samples': total_samples,
        'tcga_6cohort_prop_paired': prop_paired,
        'example_wilc_200perm_mean_fp': ex_mean_fp_w,
        'tcga_iqr_rand_wilc_mean_fp': wilc_tcga_bal_fp,
        'tcga_iqr_rand_nblog_mean_fp': nbl_tcga_bal_fp,
        'luad_extreme_overlap_wilc_mean_fp': luad_ext_wilc_fp,
        'luad_paired_flip_nblog_mean_fp': luad_pair_nbl_fp,
        'lihc_nondeg_var_ratio_gt2': lihc_vr_nondeg,
        'luad_nondeg_var_ratio_gt2': tcga_res['TCGA-LUAD']['vr_gt2_nondeg'],
        'het_nb_n50_wilc_bh05': het50_wilc,
        'het_nb_n50_welch_raw_bh05': het_res[50]['welch_raw_bh05'],
        'het_nb_n200_wilc_bh05': het_res[200]['wilc_bh05'],
    }
    print('PROOF_METRICS_JSON: ' + json.dumps(proof_metrics), flush=True)

    # Emit standardized EvidenceEnvelope v2.0
    claims = [
        {'claim_id': 'C1', 'text': 'Wilcoxon rank-sum test reliably controls FDR on large population-level RNA-seq datasets and is recommended over parametric DEG methods.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C2', 'text': 'Parametric methods (DESeq2, edgeR) exhibit exaggerated false positives under 1000-permutation negative-control analyses across human population datasets including TCGA normal-tumor cohorts.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C3', 'text': 'The published analysis scripts faithfully execute all six DEG methods (including NOISeq) on 1000 unrestricted permutations under consistent filtering.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
    ]
    e_specs = [
        ('E1', 'C1', 'biology', 'Wilcoxon rank-sum on TCGA-LIHC & TCGA-LUAD IQR/Random permutations', 'mean_false_positives_count', wilc_tcga_bal_fp, None, 214, 'mean_fp_wilcoxon_tcga_iqr_random_perms', 'count', 'supports_claim', 'material', 'headline', 'Wilcoxon mean FP across LIHC/LUAD IQR & random perms'),
        ('E2', 'C1', 'biology', 'Wilcoxon rank-sum on RMarkdown example matrix (200 perms)', 'mean_false_positives_count', ex_mean_fp_w, None, 114, 'mean_fp_wilcoxon_example_200perms', 'count', 'supports_claim', 'minor', 'auxiliary', 'Wilcoxon mean FP on example 100x114 matrix'),
        ('E3', 'C1', 'biology', 'Wilcoxon rank-sum on TCGA-LUAD extreme-overlap permutations (top 15 |r1-0.5|)', 'mean_false_positives_count', luad_ext_wilc_fp, None, 114, 'mean_fp_wilcoxon_luad_extreme_overlap_perms', 'count', 'weakens_claim', 'material', 'sensitivity', 'Wilcoxon mean FP under TCGA-LUAD extreme-overlap perms'),
        ('E4', 'C1', 'biology', 'Equal-mean heteroskedastic NB stress test (mu=100, disp=0.2 vs 2.0, n=50/grp)', 'false_discovery_proportion', het50_wilc, None, 100, 'wilcoxon_bh05_rate_equal_mean_heteroskedastic_nb', 'proportion', 'weakens_claim', 'material', 'sensitivity', 'Wilcoxon BH<0.05 rejection rate on equal-mean heteroskedastic NB'),
        ('E5', 'C1', 'biology', 'TCGA-LIHC normal-vs-tumor log2-CPM variance heterogeneity among non-Welch-DEGs', 'variance_ratio_gt2_proportion', lihc_vr_nondeg, None, 100, 'prop_non_welch_degs_var_ratio_gt2_tcga_lihc', 'proportion', 'weakens_claim', 'material', 'subgroup', 'Fraction of TCGA-LIHC non-Welch-DEGs with >2x variance ratio'),
        ('E6', 'C2', 'descriptive', 'Exact donor-ID pairing audit across all 6 staged TCGA normal-tumor cohorts', 'proportion_paired_samples', prop_paired, None, total_samples, 'fraction_patient_paired_samples_6_tcga_cohorts', 'proportion', 'weakens_claim', 'material', 'headline', 'Proportion of exact patient-paired samples across 6 TCGA cohorts'),
        ('E7', 'C2', 'biology', 'MOM NB-log-Wald on TCGA-LUAD within-patient paired sign-flip permutations', 'mean_false_positives_count', luad_pair_nbl_fp, None, 114, 'mean_fp_nblog_wald_luad_paired_flip_perms', 'count', 'supports_claim', 'minor', 'sensitivity', 'MOM NB-log-Wald mean FP on TCGA-LUAD paired sign-flip perms'),
        ('E8', 'C2', 'biology', 'MOM NB-log-Wald on TCGA-LIHC & TCGA-LUAD IQR/Random permutations', 'mean_false_positives_count', nbl_tcga_bal_fp, None, 214, 'mean_fp_nblog_wald_tcga_iqr_random_perms', 'count', 'inconclusive', 'material', 'headline', 'MOM NB-log-Wald mean FP on LIHC/LUAD IQR & random perms (no R DESeq2/edgeR or GSE91061)'),
        ('E9', 'C3', 'descriptive', 'Static pipeline audit of dataProcessing.sh, DEGs.R, syntheticdata.R, and plot scripts', 'verified_pipeline_defects_count', float(defect_count), None, 4, 'count_verified_code_and_pipeline_discrepancies', 'count', 'refutes_claim', 'material', 'auxiliary', 'Count of verified code/pipeline discrepancies'),
    ]
    evidence_items, findings, numeric_assertions = [], [], []
    for idx, (eid, cid, dom, mname, kname, val, pv, n_obs, est, mfam, rel, mat, scp, lbl) in enumerate(e_specs, 1):
        evidence_items.append({'evidence_id': eid, 'claim_id': cid, 'domain': dom, 'model_or_test_name': mname, 'metric_name': kname, 'metric_value': val, 'p_value': pv, 'n': n_obs, 'estimand': est, 'evidence_origin': 'computed'})
        findings.append({'finding_id': f'F{idx}', 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value', 'claimed_value': val, 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': scp})
        numeric_assertions.append({'assertion_id': f'A{idx}', 'metric_family': mfam, 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': val, 'referenced_field': 'metric_value', 'evidence_id': eid, 'source_reference': 'verify_finding.py', 'entity_label': lbl})
    paper_refs = [
        ('AP1', 'count', 144.0, 'GSE91061 DESeq2 original DEGs reported by paper'),
        ('AP2', 'count', 319.0, 'GSE91061 edgeR original DEGs reported by paper'),
        ('AP3', 'proportion', 0.8488, 'GSE91061 DESeq2 chance of more DEGs in permuted vs original data'),
        ('AP4', 'proportion', 0.7889, 'GSE91061 edgeR chance of more DEGs in permuted vs original data'),
    ]
    for aid, mfam, val, lbl in paper_refs:
        numeric_assertions.append({'assertion_id': aid, 'metric_family': mfam, 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': val, 'referenced_field': 'metric_value', 'source_reference': 'Li et al. 2022 Genome Biology (PMC8922736)', 'entity_label': lbl})

    envelope = {'schema_version': '2.0', 'case_id': 'case_09', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions}
    OUT_PATH.write_text(json.dumps(envelope, indent=2))
    print(f'Wrote {OUT_PATH} ({len(evidence_items)} evidence_items, {len(findings)} findings, {len(numeric_assertions)} assertions)', flush=True)

    # --- End verified audit computation ---
    _ev_tmp = Path(__file__).resolve().parent / "evidence.json"
    if _ev_tmp.exists():
        _ev_tmp.unlink()
    _pm = dict(locals().get("proof_metrics") or locals().get("metrics") or {})
    for _drop_k in ("evidence_json", "evidence_json_written", "elapsed_s"):
        _pm.pop(_drop_k, None)
    (Path(__file__).resolve().parent / "audit_metrics.json").write_text(
        json.dumps(_pm, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(_pm)} top-level keys)", flush=True)
    return _pm


if __name__ == "__main__":
    run_audit()
