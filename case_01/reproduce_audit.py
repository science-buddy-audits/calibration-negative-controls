#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_01.

Reads public datasets from DATA_DIR (default: data/case_01/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_01"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import json, os, warnings
    from pathlib import Path
    warnings.filterwarnings('ignore')
    import numpy as np
    import pandas as pd
    from scipy import stats
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import pdist
    from statsmodels.stats.multitest import multipletests
    import statsmodels.formula.api as smf
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.metrics import roc_auc_score, average_precision_score

    DATA_DIR = Path(os.environ['DATA_DIR'])
    REPO, ZDATA = DATA_DIR / 'crc_meta', DATA_DIR / 'crc_meta_data'
    DISC = ['FR-CRC', 'AT-CRC', 'CN-CRC', 'US-CRC', 'DE-CRC']
    VAL = ['IT-CRC', 'IT-CRC-2', 'JP-CRC']
    NONCRC = ['CN-T2D', 'SE-T2D', 'DE-PD', 'DN-metaHIT', 'US-HMP']
    C_GRID = np.logspace(-2, 1, 7)

    def blocked_wilcoxon(vals, y_bin, blocks):
        y_bin, blocks, vals = np.asarray(y_bin, bool), np.asarray(blocks), np.atleast_2d(vals)
        num, var = np.zeros(vals.shape[0]), np.zeros(vals.shape[0])
        for b in np.unique(blocks):
            idx = np.where(blocks == b)[0]
            yb = y_bin[idx]
            n1, n0 = int(yb.sum()), len(idx) - int(yb.sum())
            if n1 == 0 or n0 == 0:
                continue
            N = n1 + n0
            rk = np.apply_along_axis(stats.rankdata, 1, vals[:, idx])
            mr = (N + 1.0) / 2.0
            num += rk[:, yb].sum(axis=1) - n1 * mr
            var += (n1 * n0) / (N * (N - 1.0)) * np.sum((rk - mr) ** 2, axis=1)
        z = np.where(var > 0, num / np.sqrt(var), 0.0)
        return z, 2.0 * stats.norm.sf(np.abs(z))

    def cmh_2x2(df_s, x_c, y_c, b_c):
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
            return float('nan'), float('nan')
        return float(on / od if od > 0 else np.inf), float(2.0 * stats.norm.sf(abs(num / np.sqrt(den))))

    def siamcat_lasso(X_tr_raw, y_tr, eval_dict, n_splits=10, pseudo=1e-5, top_k=None, fixed_c=None):
        Ltr = np.log10(X_tr_raw + pseudo)
        mu, sd = Ltr.mean(axis=0), Ltr.std(axis=0, ddof=1)
        kp = sd > 1e-12
        Xtr = (Ltr[:, kp] - mu[kp]) / sd[kp]
        Xev = {k: (np.log10(v + pseudo)[:, kp] - mu[kp]) / sd[kp] for k, v in eval_dict.items()}
        oof = np.zeros(len(y_tr))
        preds = {k: np.zeros(v.shape[0]) for k, v in Xev.items()}
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
        for tr_i, va_i in skf.split(Xtr, y_tr):
            X_f, y_f, X_v = Xtr[tr_i], y_tr[tr_i], Xtr[va_i]
            f_idx = None
            if top_k is not None and X_f.shape[1] > top_k:
                pos = y_f == 1
                n1, n0 = int(pos.sum()), int((~pos).sum())
                rk = np.apply_along_axis(stats.rankdata, 0, X_f)
                aucs = (rk[pos].sum(axis=0) - n1 * (n1 + 1) / 2.0) / (n1 * n0)
                f_idx = np.argsort(np.maximum(aucs, 1.0 - aucs))[-top_k:]
                X_f, X_v = X_f[:, f_idx], X_v[:, f_idx]
            if fixed_c is not None:
                best_c = fixed_c
            else:
                iskf = StratifiedKFold(n_splits=3, shuffle=True, random_state=100)
                best_c, best_ap = 0.1, -1.0
                for c in C_GRID:
                    ip, nzc = np.zeros(len(y_f)), []
                    for itr, ite in iskf.split(X_f, y_f):
                        m = LogisticRegression(penalty='l1', C=c, solver='liblinear', max_iter=300, random_state=42)
                        m.fit(X_f[itr], y_f[itr])
                        ip[ite] = m.predict_proba(X_f[ite])[:, 1]
                        nzc.append(int((np.abs(m.coef_[0]) > 1e-8).sum()))
                    if np.mean(nzc) >= 5:
                        ap = average_precision_score(y_f, ip)
                        if ap > best_ap:
                            best_ap, best_c = ap, c
            clf = LogisticRegression(penalty='l1', C=best_c, solver='liblinear', max_iter=300, random_state=42)
            clf.fit(X_f, y_f)
            oof[va_i] = clf.predict_proba(X_v)[:, 1]
            for k, Xe in Xev.items():
                preds[k] += clf.predict_proba(Xe[:, f_idx] if f_idx is not None else Xe)[:, 1] / n_splits
        return oof, preds

    # 1. COHORT AUDIT & CLAIM C1 (UNIVARIATE META-ANALYSIS)
    meta = pd.read_csv(ZDATA / 'meta_all.tsv', sep='\t', low_memory=False)
    m_disc = meta[meta['Study'].isin(DISC) & meta['Group'].isin(['CRC', 'CTR'])].copy().set_index('Sample_ID')
    m_val = meta[meta['Study'].isin(VAL) & meta['Group'].isin(['CRC', 'CTR'])].copy().set_index('Sample_ID')
    n_tot, n_disc, n_val = len(m_disc) + len(m_val), len(m_disc), len(m_val)
    dup_ext = meta[meta['External_ID'].notna() & meta['External_ID'].duplicated(keep=False)]
    n_xdup = int((dup_ext.groupby('External_ID')['Study'].nunique() > 1).sum())
    sp_raw = pd.read_csv(ZDATA / 'species_profiles_g2_l75_motus2.0.0.tsv', sep='\t', index_col=0, low_memory=False)
    tot_reads = sp_raw.sum(axis=0)
    sp_rel = sp_raw.div(tot_reads.replace(0, np.nan), axis=1).drop(index='-1')
    sp_d = sp_rel[m_disc.index]
    max_st = pd.DataFrame({st: sp_d.loc[:, m_disc['Study'] == st].max(axis=1) for st in DISC})
    feat = sp_d.loc[(max_st > 1e-3).sum(axis=1) >= 3].copy()
    block_disc = m_disc['Study'].astype(str).copy()
    cn_m = m_disc['Study'] == 'CN-CRC'
    block_disc.loc[cn_m] = 'CN-CRC_' + m_disc.loc[cn_m, 'Sampling_rel_to_colonoscopy'].fillna('NA').astype(str)
    y_disc = (m_disc['Group'] == 'CRC').values
    z1, p1 = blocked_wilcoxon(feat.values, y_disc, block_disc.values)
    fdr1 = multipletests(p1, method='fdr_bh')[1]
    res1 = pd.DataFrame({'z': z1, 'p': p1, 'fdr': fdr1}, index=feat.index).sort_values('p')
    core29 = res1.index[res1['fdr'] < 1e-5].tolist()
    n_core29, n_fdr005 = len(core29), int((res1['fdr'] < 0.005).sum())
    n_core_enr = int((res1.loc[core29, 'z'] > 0).sum())
    # C1 Robustness: CLR + covariates OLS, no-DE, pre-colonoscopy
    clr = np.log(feat.values + 1e-5)
    clr -= clr.mean(axis=0, keepdims=True)
    cov_df = m_disc[['Age', 'Gender', 'BMI']].copy()
    cov_df['CRC'], cov_df['block'] = y_disc.astype(float), block_disc.values
    cov_df['log_lib'] = np.log10(tot_reads.reindex(m_disc.index).values + 1.0)
    cc_ids = cov_df.dropna().index
    X_cov = pd.get_dummies(cov_df.loc[cc_ids, ['CRC', 'Age', 'BMI', 'log_lib', 'Gender', 'block']], drop_first=True, dtype=float)
    X_cov.insert(0, 'const', 1.0)
    Xv = X_cov.values
    XtXi = np.linalg.pinv(Xv.T @ Xv)
    Y_clr = clr[:, m_disc.index.get_indexer(cc_ids)].T
    B = XtXi @ (Xv.T @ Y_clr)
    df_r = len(cc_ids) - Xv.shape[1]
    s2 = np.sum((Y_clr - Xv @ B) ** 2, axis=0) / df_r
    c_i = list(X_cov.columns).index('CRC')
    p_cov = 2.0 * stats.t.sf(np.abs(B[c_i] / np.sqrt(s2 * XtXi[c_i, c_i])), df_r)
    cov_res = pd.DataFrame({'b': B[c_i], 'fdr': multipletests(p_cov, method='fdr_bh')[1]}, index=feat.index)
    n_clr_cov = int(((cov_res.loc[core29, 'fdr'] < 0.05) & (np.sign(cov_res.loc[core29, 'b']) == np.sign(res1.loc[core29, 'z']))).sum())
    nd_m = (m_disc['Study'] != 'DE-CRC').values
    _, p_nd = blocked_wilcoxon(feat.values[:, nd_m], y_disc[nd_m], block_disc.values[nd_m])
    n_node_sig = int((pd.Series(multipletests(p_nd, method='fdr_bh')[1], index=feat.index).loc[core29] < 0.05).sum())
    print(f'Cohort Audit: 8-study N={n_tot} (Discovery={n_disc}, Validation={n_val}, cross-study dup IDs={n_xdup})', flush=True)
    print(f'Model C1 (Blocked Wilcoxon): filtered={feat.shape[0]}, FDR<0.005={n_fdr005}, core FDR<1e-5={n_core29} (enr={n_core_enr}, dep={n_core29-n_core_enr}), N={n_disc}', flush=True)
    print(f'Model C1_Robustness: CLR+Cov OLS sig&same-sign={n_clr_cov}/{n_core29} (N={len(cc_ids)}), No-DE sig={n_node_sig}/{n_core29} (N={int(nd_m.sum())})', flush=True)

    # 2 & 3. CLAIM C2 (SPECIES LASSO) & CLAIM C3 (EXTERNAL DISEASE SPECIFICITY)
    X_d = feat.T.values
    X_val = {st: sp_rel.loc[feat.index, m_val.index[m_val['Study'] == st]].T.values for st in VAL}
    y_val = {st: (m_val.loc[m_val['Study'] == st, 'Group'] == 'CRC').values.astype(int) for st in VAL}
    m_non = meta[meta['Study'].isin(NONCRC) & meta['Group'].isin(['T2D', 'PD', 'UC', 'CD', 'CTR'])].copy().set_index('Sample_ID')
    good_non = [s for s in m_non.index if s in sp_rel.columns and not sp_rel.loc[feat.index, s].isna().any()]
    m_non = m_non.loc[good_non]
    X_non = sp_rel.loc[feat.index, good_non].T.values
    sing_cv, transfer_vals, loso_auc = {}, [], {}
    loso_preds = pd.Series(index=m_disc.index, dtype=float)
    fpr_s_dis, fpr_l_dis, fpr_s_ctr, fpr_l_ctr, pn_l_list = [], [], [], [], []
    mask_dis = m_non['Group'].isin(['T2D', 'PD', 'UC', 'CD']).values
    mask_ctr = (m_non['Group'] == 'CTR').values
    for st in DISC:
        ms = (m_disc['Study'] == st).values
        ev_s = {st2: X_d[(m_disc['Study'] == st2).values] for st2 in DISC if st2 != st}
        ev_s['non'] = X_non
        oof_s, pr_s = siamcat_lasso(X_d[ms], y_disc[ms].astype(int), ev_s)
        sing_cv[st] = float(roc_auc_score(y_disc[ms], oof_s))
        for st2 in DISC:
            if st2 != st:
                transfer_vals.append(float(roc_auc_score(y_disc[(m_disc['Study'] == st2).values], pr_s[st2])))
        thr_s = float(np.quantile(oof_s[y_disc[ms] == 0], 0.90))
        fpr_s_dis.append(float((pr_s['non'][mask_dis] > thr_s).mean()))
        fpr_s_ctr.append(float((pr_s['non'][mask_ctr] > thr_s).mean()))
        ml = ~ms
        oof_l, pr_l = siamcat_lasso(X_d[ml], y_disc[ml].astype(int), {'te': X_d[ms], 'non': X_non})
        loso_auc[st] = float(roc_auc_score(y_disc[ms], pr_l['te']))
        loso_preds.iloc[ms] = pr_l['te']
        thr_l = float(np.quantile(oof_l[y_disc[ml] == 0], 0.90))
        fpr_l_dis.append(float((pr_l['non'][mask_dis] > thr_l).mean()))
        fpr_l_ctr.append(float((pr_l['non'][mask_ctr] > thr_l).mean()))
        pn_l_list.append(pr_l['non'])
    _, pr_pool = siamcat_lasso(X_d, y_disc.astype(int), X_val)
    ext_auc = {st: float(roc_auc_score(y_val[st], pr_pool[st])) for st in VAL}
    mean_loso, mean_tr, mean_ext = float(np.mean(list(loso_auc.values()))), float(np.mean(transfer_vals)), float(np.mean(list(ext_auc.values())))
    # Stage stratification
    crc_s = m_disc[m_disc['Group'] == 'CRC'].assign(pred=loso_preds[m_disc['Group'] == 'CRC'])
    ctr_s = m_disc[m_disc['Group'] == 'CTR'].assign(pred=loso_preds[m_disc['Group'] == 'CTR'])
    e_p, l_p = crc_s.loc[crc_s['AJCC_stage'].isin(['I', 'II']), 'pred'], crc_s.loc[crc_s['AJCC_stage'].isin(['III', 'IV']), 'pred']
    auc_early = float(roc_auc_score([1]*len(e_p) + [0]*len(ctr_s), np.concatenate([e_p, ctr_s['pred']])))
    auc_late = float(roc_auc_score([1]*len(l_p) + [0]*len(ctr_s), np.concatenate([l_p, ctr_s['pred']])))
    p_stage = float(stats.mannwhitneyu(e_p, l_p).pvalue)
    # C3 within-cohort CD & CN-T2D AUROC
    mean_pn = np.mean(pn_l_list, axis=0)
    m_cd1, m_cd0 = ((m_non['Study']=='US-HMP')&(m_non['Group']=='CD')).values, ((m_non['Study']=='US-HMP')&(m_non['Group']=='CTR')).values
    auc_cd = float(roc_auc_score([1]*int(m_cd1.sum())+[0]*int(m_cd0.sum()), np.concatenate([mean_pn[m_cd1], mean_pn[m_cd0]])))
    p_cd = float(stats.mannwhitneyu(mean_pn[m_cd1], mean_pn[m_cd0]).pvalue)
    m_t1, m_t0 = ((m_non['Study']=='CN-T2D')&(m_non['Group']=='T2D')).values, ((m_non['Study']=='CN-T2D')&(m_non['Group']=='CTR')).values
    auc_cnt2d = float(roc_auc_score([1]*int(m_t1.sum())+[0]*int(m_t0.sum()), np.concatenate([mean_pn[m_t1], mean_pn[m_t0]])))
    p_cnt2d = float(stats.mannwhitneyu(mean_pn[m_t1], mean_pn[m_t0]).pvalue)
    m_fpr_sd, m_fpr_ld, m_fpr_sc, m_fpr_lc = map(lambda a: float(np.mean(a)), [fpr_s_dis, fpr_l_dis, fpr_s_ctr, fpr_l_ctr])
    print(f'Model C2_Species_LOSO: mean_AUROC={mean_loso:.4f} (FR={loso_auc["FR-CRC"]:.3f}, AT={loso_auc["AT-CRC"]:.3f}, CN={loso_auc["CN-CRC"]:.3f}, US={loso_auc["US-CRC"]:.3f}, DE={loso_auc["DE-CRC"]:.3f}) vs Transfer={mean_tr:.4f}, N={n_disc}', flush=True)
    print(f'Model C2_ExtVal_Pooled5: mean_AUROC={mean_ext:.4f} (IT1={ext_auc["IT-CRC"]:.3f}, IT2={ext_auc["IT-CRC-2"]:.3f}, JP={ext_auc["JP-CRC"]:.3f}), N={n_val} | Stage Early={auc_early:.3f} vs Late={auc_late:.3f} (p={p_stage:.4g})', flush=True)
    print(f'Model C3_Specificity: ExtCTR FPR Single={m_fpr_sc:.3f}->LOSO={m_fpr_lc:.3f} (n={int(mask_ctr.sum())}) | AllDisease FPR Single={m_fpr_sd:.3f}->LOSO={m_fpr_ld:.3f} (n={int(mask_dis.sum())}) | CD AUROC={auc_cd:.3f} (p={p_cd:.3g}), CN-T2D AUROC={auc_cnt2d:.3f} (p={p_cnt2d:.3g})', flush=True)

    # 4. CLAIM C4 (KEGG KO FUNCTIONAL LOSO)
    kegg = pd.read_csv(ZDATA / 'KEGG_profiles_crc_meta.tsv', sep='\t', index_col=0, low_memory=False)[m_disc.index]
    k_max = pd.DataFrame({st: kegg.loc[:, m_disc['Study'] == st].max(axis=1) for st in DISC})
    kegg_f = kegg.loc[(k_max > 1e-6).sum(axis=1) >= 3]
    Xk = kegg_f.T.values
    kegg_loso = {}
    for st in DISC:
        ms = (m_disc['Study'] == st).values
        _, pr_k = siamcat_lasso(Xk[~ms], y_disc[~ms].astype(int), {'te': Xk[ms]}, n_splits=5, pseudo=1e-9, top_k=1600, fixed_c=0.2)
        kegg_loso[st] = float(roc_auc_score(y_disc[ms], pr_k['te']))
    mean_kegg = float(np.mean(list(kegg_loso.values())))
    print(f'Model C4_KEGG_LOSO: mean_AUROC={mean_kegg:.4f} (FR={kegg_loso["FR-CRC"]:.3f}, AT={kegg_loso["AT-CRC"]:.3f}, CN={kegg_loso["CN-CRC"]:.3f}, US={kegg_loso["US-CRC"]:.3f}, DE={kegg_loso["DE-CRC"]:.3f}), KOs={kegg_f.shape[0]}, N={n_disc}', flush=True)

    # 5. CLAIM C5 (DE baiF qPCR DNA & RNA)
    qpcr = pd.read_csv(REPO / 'files' / 'qPCR' / 'qPCR_values.tsv', sep='\t')
    qp = qpcr.groupby(['GeneCoreID', 'type', 'Bacteria'])['CT.value'].mean().unstack('Bacteria').reset_index()
    qp['delta_ct'] = qp['baiFsciF2'] - qp['16S gene']
    qp['GeneCoreID'] = qp['GeneCoreID'].astype(str)
    m_de = m_disc.reset_index()[['Sample_ID', 'External_ID', 'Group', 'Age', 'Gender', 'BMI']].copy()
    m_de['External_ID'] = m_de['External_ID'].astype(str)
    qm = qp.merge(m_de, left_on='GeneCoreID', right_on='External_ID', how='inner').rename(columns={'16S gene': 's16', 'baiFsciF2': 'baiF'})
    qm['is_crc'] = (qm['Group'] == 'CRC').astype(int)
    dna = qm[qm['type'] == 'DNA'].copy()
    rna = qm[qm['type'] == 'RNA'].copy()
    dna_auc = float(roc_auc_score(dna['is_crc'], -dna['delta_ct']))
    dna_p2 = float(stats.mannwhitneyu(dna.loc[dna['is_crc']==1, 'delta_ct'], dna.loc[dna['is_crc']==0, 'delta_ct']).pvalue)
    dna_raw_p2 = float(stats.mannwhitneyu(dna.loc[dna['is_crc']==1, 'baiF'], dna.loc[dna['is_crc']==0, 'baiF']).pvalue)
    dna_16s_p2 = float(stats.mannwhitneyu(dna.loc[dna['is_crc']==1, 's16'], dna.loc[dna['is_crc']==0, 's16']).pvalue)
    ols_dna = smf.ols('baiF ~ is_crc + s16 + Age + C(Gender) + BMI', data=dna).fit()
    rna_auc = float(roc_auc_score(rna['is_crc'], -rna['delta_ct']))
    rna_p1 = float(stats.mannwhitneyu(rna.loc[rna['is_crc']==1, 'delta_ct'], rna.loc[rna['is_crc']==0, 'delta_ct'], alternative='less').pvalue)
    rna_p2 = float(stats.mannwhitneyu(rna.loc[rna['is_crc']==1, 'delta_ct'], rna.loc[rna['is_crc']==0, 'delta_ct']).pvalue)
    ols_rna = smf.ols('delta_ct ~ is_crc + Age + C(Gender) + BMI', data=rna).fit()
    cl_sp = [ix for ix in sp_rel.index if any(k in ix.lower() for k in ['scindens', 'hylemonae', 'hiranonis'])]
    r_bai_sp = stats.spearmanr(-dna['delta_ct'].values, sp_rel.loc[cl_sp, dna['Sample_ID'].values].sum(axis=0).values)
    print(f'Model C5_qPCR_DNA: N={len(dna)}, deltaCt_AUROC={dna_auc:.4f}, p_2s={dna_p2:.4g}, OLS_16Sadj_b={ols_dna.params["is_crc"]:.2f} (p={ols_dna.pvalues["is_crc"]:.4g}), raw_baiF_p={dna_raw_p2:.3g}, raw_16S_p={dna_16s_p2:.3g}, baiSp_r={r_bai_sp.statistic:.3f} (p={r_bai_sp.pvalue:.3g})', flush=True)
    print(f'Model C5_qPCR_RNA: N={len(rna)}, deltaCt_AUROC={rna_auc:.4f}, p_1s={rna_p1:.4g}, p_2s={rna_p2:.4g}, OLS_cov_b={ols_rna.params["is_crc"]:.2f} (p={ols_rna.pvalues["is_crc"]:.4g}), censored_CT>=39.9={int((rna["baiF"]>=39.9).sum())}/{len(rna)}', flush=True)

    # 6. CLAIM C6 (CO-OCCURRENCE CLUSTERS & STRATIFIED CMH)
    core_enr = [sp for sp in core29 if res1.loc[sp, 'z'] > 0]
    ctr_ids, crc_ids = m_disc.index[m_disc['Group'] == 'CTR'], m_disc.index[m_disc['Group'] == 'CRC']
    bin_c = feat.loc[core_enr, crc_ids].gt(feat.loc[core_enr, ctr_ids].quantile(0.95, axis=1), axis=0).astype(int)
    cl4 = pd.Series(fcluster(linkage(pdist(bin_c.values, metric='jaccard'), method='ward'), 4, criterion='maxclust'), index=core_enr)
    crc_m = m_disc.loc[crc_ids].copy()
    crc_m['block'] = block_disc.loc[crc_ids].values
    porph_cid = max(cl4.unique(), key=lambda k: sum('porphyromonas' in s.lower() for s in cl4[cl4 == k].index))
    clost_cid = max(cl4.unique(), key=lambda k: sum(any(w in s.lower() for w in ['symbiosum', 'hathewayi', 'clostridi']) for s in cl4[cl4 == k].index))
    def run_cmh(cid, col, pv, nv):
        pos = (bin_c.loc[cl4[cl4 == cid].index].sum(axis=0) > 0).astype(int)
        sub = crc_m[crc_m[col].isin(pv + nv)].copy()
        sub['x'], sub['y'] = sub[col].isin(pv).astype(int), pos.loc[sub.index].values
        o, p = cmh_2x2(sub, 'x', 'y', 'block')
        return o, p, len(sub)
    porph_or, porph_p, porph_n = run_cmh(porph_cid, 'Localization', ['Rectum'], ['LC', 'RC'])
    clost_or, clost_p, clost_n = run_cmh(clost_cid, 'Gender', ['F'], ['M'])
    print(f'Model C6_Clusters_CMH: Porphyromonas_Rectum OR={porph_or:.3f}, p={porph_p:.4g}, N={porph_n} | Clostridiales_Female OR={clost_or:.3f}, p={clost_p:.4g}, N={clost_n}', flush=True)

    # 7. EMIT EVIDENCE ENVELOPE v2.0 & PROOF_METRICS_JSON
    claims = [
        {'claim_id': 'C1', 'text': 'Meta-analysis of 5 discovery CRC cohorts identifies 29 core species at FDR<1e-5 from 849 filtered species, robust to confounders.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C2', 'text': 'Species LASSO classifiers generalize across studies in LOSO (improving over study-to-study transfer) and 3 independent validation cohorts.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C3', 'text': 'Multi-study LOSO models improve disease specificity over single-study models on T2D, PD, UC, and CD (paper reports FPR 0.09-0.13).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
        {'claim_id': 'C4', 'text': 'Functional metagenomic profiles (KEGG orthologous groups) achieve high cross-study CRC classification accuracy in LOSO.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C5', 'text': 'DE cohort baiF qPCR validates elevated genomic abundance (AUROC=0.77, P=0.001) and elevated RNA expression in CRC.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
        {'claim_id': 'C6', 'text': 'Core CRC species form co-occurrence clusters associated with rectal tumor localization (Porphyromonas) and female sex (Clostridiales).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'}
    ]
    evs = [
        {'evidence_id': 'E1_CORE', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Blocked Wilcoxon Meta-Analysis (5 discovery cohorts, 849 species)', 'metric_name': 'n', 'metric_value': int(n_core29), 'p_value': float(res1['p'].iloc[n_core29-1]), 'n': int(n_disc), 'estimand': 'count of species with BH FDR < 1e-5', 'evidence_origin': 'computed'},
        {'evidence_id': 'E1_CLR_COV', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'CLR Covariate-Adjusted OLS (block+Age+Gender+BMI+logLib)', 'metric_name': 'n', 'metric_value': int(n_clr_cov), 'p_value': float(cov_res.loc[core29, 'fdr'].max()), 'n': int(len(cc_ids)), 'estimand': 'core species retaining FDR<0.05 and same direction', 'evidence_origin': 'computed'},
        {'evidence_id': 'E2_LOSO', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Species LASSO Discovery LOSO (SIAMCAT-style 10-fold CV)', 'metric_name': 'auc', 'metric_value': round(mean_loso, 4), 'p_value': None, 'n': int(n_disc), 'estimand': 'mean LOSO AUROC across 5 discovery studies', 'evidence_origin': 'computed'},
        {'evidence_id': 'E2_TRANSFER', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Species LASSO Study-to-Study Transfer (20 off-diagonal pairs)', 'metric_name': 'auc', 'metric_value': round(mean_tr, 4), 'p_value': None, 'n': int(n_disc), 'estimand': 'mean study-to-study transfer AUROC', 'evidence_origin': 'computed'},
        {'evidence_id': 'E2_EXT_VAL', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Species LASSO Pooled-5 External Validation (IT1, IT2, JP)', 'metric_name': 'auc', 'metric_value': round(mean_ext, 4), 'p_value': None, 'n': int(n_val), 'estimand': 'mean external validation AUROC across 3 independent cohorts', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3_LOSO_CTR_FPR', 'claim_id': 'C3', 'domain': 'ml', 'model_or_test_name': 'LOSO External Healthy Control FPR (OOF training-CTR FPR=0.10)', 'metric_name': 'fpr', 'metric_value': round(m_fpr_lc, 4), 'p_value': None, 'n': int(mask_ctr.sum()), 'estimand': 'mean FPR on external non-CRC controls', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3_LOSO_DIS_FPR', 'claim_id': 'C3', 'domain': 'ml', 'model_or_test_name': 'LOSO External Non-CRC Disease FPR (T2D, PD, UC, CD)', 'metric_name': 'fpr', 'metric_value': round(m_fpr_ld, 4), 'p_value': None, 'n': int(mask_dis.sum()), 'estimand': 'mean FPR on external non-CRC disease patients', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3_SINGLE_DIS_FPR', 'claim_id': 'C3', 'domain': 'ml', 'model_or_test_name': 'Single-Study External Non-CRC Disease FPR (T2D, PD, UC, CD)', 'metric_name': 'fpr', 'metric_value': round(m_fpr_sd, 4), 'p_value': None, 'n': int(mask_dis.sum()), 'estimand': 'mean single-study FPR on external non-CRC diseases', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3_CD_AUC', 'claim_id': 'C3', 'domain': 'ml', 'model_or_test_name': 'LOSO Mean Score US-HMP Crohn Disease vs Matched Controls', 'metric_name': 'auc', 'metric_value': round(auc_cd, 4), 'p_value': round(p_cd, 6), 'n': int(m_cd1.sum() + m_cd0.sum()), 'estimand': 'threshold-free AUROC separating CD from matched CTR', 'evidence_origin': 'computed'},
        {'evidence_id': 'E4_KEGG_LOSO', 'claim_id': 'C4', 'domain': 'ml', 'model_or_test_name': 'KEGG KO LASSO LOSO (nested top-1600 feature selection)', 'metric_name': 'auc', 'metric_value': round(mean_kegg, 4), 'p_value': None, 'n': int(n_disc), 'estimand': 'mean KEGG KO LOSO AUROC across 5 discovery studies', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5_QPCR_DNA', 'claim_id': 'C5', 'domain': 'biology', 'model_or_test_name': 'DE Cohort baiF gDNA qPCR delta-Ct (CRC vs CTR)', 'metric_name': 'auc', 'metric_value': round(dna_auc, 4), 'p_value': round(dna_p2, 6), 'n': int(len(dna)), 'estimand': 'AUROC of -delta_ct separating CRC from CTR', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5_QPCR_RNA', 'claim_id': 'C5', 'domain': 'biology', 'model_or_test_name': 'DE Cohort baiF RNA qPCR delta-Ct (CRC vs CTR)', 'metric_name': 'auc', 'metric_value': round(rna_auc, 4), 'p_value': round(rna_p2, 6), 'n': int(len(rna)), 'estimand': 'AUROC of -delta_ct separating CRC from CTR (RNA)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5_QPCR_16S', 'claim_id': 'C5', 'domain': 'biology', 'model_or_test_name': 'DE Cohort gDNA 16S Denominator Raw CT Shift (CRC vs CTR)', 'metric_name': 'p_value', 'metric_value': float(f'{dna_16s_p2:.6g}'), 'p_value': float(f'{dna_16s_p2:.6g}'), 'n': int(len(dna)), 'estimand': 'two-sided Mann-Whitney p-value for raw 16S CT', 'evidence_origin': 'computed'},
        {'evidence_id': 'E6_PORPH_RECT', 'claim_id': 'C6', 'domain': 'biology', 'model_or_test_name': 'Stratified CMH Porphyromonas Cluster vs Rectal Tumor', 'metric_name': 'or', 'metric_value': round(porph_or, 4), 'p_value': round(porph_p, 6), 'n': int(porph_n), 'estimand': 'Mantel-Haenszel odds ratio (Rectum vs LC/RC)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E6_CLOST_FEM', 'claim_id': 'C6', 'domain': 'biology', 'model_or_test_name': 'Stratified CMH Clostridiales Cluster vs Female Sex', 'metric_name': 'or', 'metric_value': round(clost_or, 4), 'p_value': round(clost_p, 6), 'n': int(clost_n), 'estimand': 'Mantel-Haenszel odds ratio (Female vs Male CRC)', 'evidence_origin': 'computed'}
    ]
    ev_map = {e['evidence_id']: e for e in evs}
    f_specs = [
        ('F1_CORE', 'C1', 'E1_CORE', 'supports_claim', 'material', 'headline'),
        ('F1_CLR_COV', 'C1', 'E1_CLR_COV', 'supports_claim', 'material', 'sensitivity'),
        ('F2_LOSO', 'C2', 'E2_LOSO', 'supports_claim', 'material', 'headline'),
        ('F2_EXT_VAL', 'C2', 'E2_EXT_VAL', 'supports_claim', 'material', 'headline'),
        ('F3_CTR_FPR', 'C3', 'E3_LOSO_CTR_FPR', 'supports_claim', 'material', 'headline'),
        ('F3_DIS_FPR', 'C3', 'E3_LOSO_DIS_FPR', 'weakens_claim', 'minor', 'sensitivity'),
        ('F3_CD_AUC', 'C3', 'E3_CD_AUC', 'weakens_claim', 'minor', 'subgroup'),
        ('F4_KEGG_LOSO', 'C4', 'E4_KEGG_LOSO', 'supports_claim', 'material', 'headline'),
        ('F5_QPCR_DNA', 'C5', 'E5_QPCR_DNA', 'supports_claim', 'material', 'headline'),
        ('F5_QPCR_RNA', 'C5', 'E5_QPCR_RNA', 'weakens_claim', 'minor', 'sensitivity'),
        ('F5_QPCR_16S', 'C5', 'E5_QPCR_16S', 'weakens_claim', 'minor', 'auxiliary'),
        ('F6_PORPH_RECT', 'C6', 'E6_PORPH_RECT', 'supports_claim', 'material', 'subgroup'),
        ('F6_CLOST_FEM', 'C6', 'E6_CLOST_FEM', 'supports_claim', 'material', 'subgroup')
    ]
    findings = [{'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value', 'claimed_value': ev_map[eid]['metric_value'], 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': sc} for fid, cid, eid, rel, mat, sc in f_specs]
    assertions = [{'assertion_id': f'A_{e["evidence_id"]}', 'metric_family': e['metric_name'], 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': e['metric_value'], 'referenced_field': 'metric_value', 'evidence_id': e['evidence_id'], 'source_reference': 'verify_finding.py', 'entity_label': e['model_or_test_name']} for e in evs]
    assertions += [
        {'assertion_id': 'D_LOSO_GAIN', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': round(ev_map['E2_LOSO']['metric_value'] - ev_map['E2_TRANSFER']['metric_value'], 4), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E2_LOSO', 'E2_TRANSFER'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'Mean LOSO minus Study-to-Study Transfer AUROC gain'},
        {'assertion_id': 'D_FPR_DROP', 'metric_family': 'fpr', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': round(ev_map['E3_SINGLE_DIS_FPR']['metric_value'] - ev_map['E3_LOSO_DIS_FPR']['metric_value'], 4), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E3_SINGLE_DIS_FPR', 'E3_LOSO_DIS_FPR'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'Single-study minus LOSO external disease FPR reduction'},
        {'assertion_id': 'P_COHORT_N', 'metric_family': 'n', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 768, 'referenced_field': 'metric_value', 'source_reference': 'Wirbel2019_Abstract', 'entity_label': 'Reported 8-study total sample size'},
        {'assertion_id': 'P_CORE_29', 'metric_family': 'n', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 29, 'referenced_field': 'metric_value', 'source_reference': 'Wirbel2019_Results', 'entity_label': 'Reported core CRC species at FDR<1e-5'},
        {'assertion_id': 'P_QPCR_AUC', 'metric_family': 'auc', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.77, 'referenced_field': 'metric_value', 'source_reference': 'Wirbel2019_Results', 'entity_label': 'Reported DE baiF gDNA qPCR AUROC'}
    ]
    envelope = {'schema_version': '2.0', 'case_id': 'case_01', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evs, 'findings': findings, 'numeric_assertions': assertions}
    (Path(__file__).resolve().parent / 'evidence.json').write_text(json.dumps(envelope, indent=2))
    proof_metrics = {'n_total_8studies': n_tot, 'n_discovery': n_disc, 'n_validation': n_val, 'n_filtered_species': int(feat.shape[0]), 'n_core_fdr_1e5': n_core29, 'n_fdr_005': n_fdr005, 'n_core_clr_cov_sig': n_clr_cov, 'n_core_no_de_sig': n_node_sig, 'species_loso_mean_auc': round(mean_loso, 4), 'species_transfer_mean_auc': round(mean_tr, 4), 'species_ext_val_mean_auc': round(mean_ext, 4), 'species_loso_by_study': {k: round(v, 4) for k, v in loso_auc.items()}, 'species_ext_val_by_study': {k: round(v, 4) for k, v in ext_auc.items()}, 'stage_early_auc': round(auc_early, 4), 'stage_late_auc': round(auc_late, 4), 'stage_p': round(p_stage, 5), 'ext_ctr_fpr_single': round(m_fpr_sc, 4), 'ext_ctr_fpr_loso': round(m_fpr_lc, 4), 'ext_dis_fpr_single': round(m_fpr_sd, 4), 'ext_dis_fpr_loso': round(m_fpr_ld, 4), 'ushmp_cd_auc': round(auc_cd, 4), 'ushmp_cd_p': round(p_cd, 5), 'cnt2d_auc': round(auc_cnt2d, 4), 'cnt2d_p': round(p_cnt2d, 5), 'kegg_loso_mean_auc': round(mean_kegg, 4), 'qpcr_n': int(len(dna)), 'qpcr_dna_auc': round(dna_auc, 4), 'qpcr_dna_p2': round(dna_p2, 6), 'qpcr_dna_raw_baif_p2': round(dna_raw_p2, 4), 'qpcr_dna_16s_p2': float(f'{dna_16s_p2:.3e}'), 'qpcr_dna_ols_16s_p': round(float(ols_dna.pvalues['is_crc']), 5), 'qpcr_rna_auc': round(rna_auc, 4), 'qpcr_rna_p1': round(rna_p1, 5), 'qpcr_rna_p2': round(rna_p2, 5), 'qpcr_rna_ols_p': round(float(ols_rna.pvalues['is_crc']), 4), 'cmh_porph_rectum_or': round(porph_or, 4), 'cmh_porph_rectum_p': round(porph_p, 6), 'cmh_clost_female_or': round(clost_or, 4), 'cmh_clost_female_p': round(clost_p, 6)}
    print('PROOF_METRICS_JSON: ' + json.dumps(proof_metrics), flush=True)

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
