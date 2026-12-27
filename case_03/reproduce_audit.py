#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_03.

Reads public datasets from DATA_DIR (default: data/case_03/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_03"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import os, json, re, time, warnings
    from pathlib import Path
    import numpy as np
    import pandas as pd
    from scipy import stats, optimize
    import statsmodels.formula.api as smf
    from statsmodels.stats.multitest import multipletests

    warnings.filterwarnings('ignore')
    t0 = time.time()
    data_dir = Path(os.environ['DATA_DIR'])

    # --- 1. SUPPLEMENTARY SPARSEDOSSA LONGITUDINAL BENCHMARKS (s008, s009, s010) ---
    def parse_sim(fn):
        toks = [t.strip() for t in json.loads((data_dir / 'supplements' / fn).read_text())[0]['documents'][0]['passages'][1]['text'].split('\u2028')]
        while toks and toks[-1] == '':
            toks.pop()
        hdr = next(i for i in range(5, 80) if toks[i] in ('LM','LM.LOG','LM.TSS.LOG','LM.CLR','CPLM','DESeq2','edgeR','ZIB','ANCOM','limma','metagenomeSeq','negbin','ZINB') or (toks[i].startswith(('LM','CPLM','DESeq','edgeR','ZIB','ANCOM','limma','metagenome','negbin','Wilcoxon','Spearman','TSS')) and not toks[i].startswith('sd.')))
        cols = toks[:hdr]
        n = (len(toks) - hdr) // hdr
        df = pd.DataFrame([toks[hdr + i * hdr:hdr + (i + 1) * hdr] for i in range(n)], columns=cols)
        for c in ['nSubjects','nPerSubject','nMicrobes','nMetadata','spikeMetadata','effectSize','FDR','FPR','Sensitivity','AUC','time']:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors='coerce')
        return df

    print('=== 1. SPARSEDOSSA LONGITUDINAL SIMULATION BENCHMARKS ===', flush=True)
    sim_stats = {}
    for tag, fn in [('s008_univ1','8_pcbi.1009442.s008.xlsx.bioc.json'), ('s009_univ2','9_pcbi.1009442.s009.xlsx.bioc.json'), ('s010_multiv','10_pcbi.1009442.s010.xlsx.bioc.json')]:
        df = parse_sim(fn)
        lmt = df[df['methodName'] == 'LM.TSS.LOG']
        zib = df[df['methodName'] == 'ZIB']
        cpl = df[df['methodName'] == 'CPLM']
        lml = df[df['methodName'] == 'LM.LOG']
        lmc = df[df['methodName'] == 'LM.CLR']
        p_gt05 = float(stats.ttest_1samp(lmt['FDR'].dropna(), 0.05, alternative='greater').pvalue)
        p_vs_zib = float(stats.ttest_ind(zib['FDR'].dropna(), lmt['FDR'].dropna(), equal_var=False).pvalue)
        n200_e10 = float(lmt[(lmt['nSubjects'] == 200) & (lmt['effectSize'] == 10)]['FDR'].mean())
        sim_stats[tag] = {
            'lmt_n': int(len(lmt)), 'lmt_fdr_mean': float(lmt['FDR'].mean()), 'lmt_fdr_med': float(lmt['FDR'].median()),
            'lmt_fdr_max': float(lmt['FDR'].max()), 'lmt_pct_gt05': float((lmt['FDR'] > 0.05).mean()),
            'lmt_pct_gt10': float((lmt['FDR'] > 0.10).mean()), 'lmt_sens': float(lmt['Sensitivity'].mean()),
            'lmt_fdr_n200_e10': n200_e10, 'lmt_p_gt05': p_gt05,
            'zib_n': int(len(zib)), 'zib_fdr_mean': float(zib['FDR'].mean()), 'p_zib_vs_lmt': p_vs_zib,
            'cplm_fdr_mean': float(cpl['FDR'].mean()), 'lmlog_fdr_mean': float(lml['FDR'].mean()),
            'lmclr_fdr_mean': float(lmc['FDR'].mean()), 'lmlog_sens': float(lml['Sensitivity'].mean())
        }
        s = sim_stats[tag]
        print(f"Sim {tag}: LM.TSS.LOG FDR_mean={s['lmt_fdr_mean']:.4f} (med={s['lmt_fdr_med']:.4f}, max={s['lmt_fdr_max']:.4f}, >0.05={s['lmt_pct_gt05']:.2f}, n200/e10={n200_e10:.4f}, p_gt05={p_gt05:.3e}, N={s['lmt_n']}) | ZIB={s['zib_fdr_mean']:.4f} (N={s['zib_n']}) | CPLM={s['cplm_fdr_mean']:.4f} | LM.LOG={s['lmlog_fdr_mean']:.4f} | LM.CLR={s['lmclr_fdr_mean']:.4f}", flush=True)

    # --- 2. HMP2 DATA, R CODE AUDIT & LMM HELPERS ---
    print('\n=== 2. HMP2 REPRODUCTION, R VALIDATION & MULTIVERSE ===', flush=True)
    meta = pd.read_csv(data_dir / 'Maaslin2/inst/extdata/HMP2_metadata.tsv', sep='\t', index_col=0)
    tax = pd.read_csv(data_dir / 'Maaslin2/inst/extdata/HMP2_taxonomy.tsv', sep='\t', index_col=0).loc[meta.index].copy()
    fit_code = (data_dir / 'Maaslin2/R/fit.R').read_text()
    pooled_bh_line = next((f'L{i}: {ln.strip()}' for i, ln in enumerate(fit_code.splitlines(), 1) if 'p.adjust(paras$pval' in ln), 'not_found')
    print(f'R fit.R pooled BH audit: {pooled_bh_line}', flush=True)

    def r_make_names(s): return re.sub(r'[^A-Za-z0-9_.]', '.', s)

    def preprocess(df_feat, norm='TSS', transform='LOG', min_prev=0.1, pc='halfmin'):
        keep = (df_feat > 0).sum(axis=0) > (len(df_feat) * min_prev)
        X = df_feat.loc[:, keep].copy()
        if norm == 'TSS':
            X = X.div(X.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
        elif norm == 'CLR':
            L = X.apply(lambda c: np.log(np.where(c > 0, c, c[c > 0].min() / 2.0)) if (c > 0).any() else np.zeros_like(c))
            X = L.sub(L.mean(axis=1), axis=0)
        if transform == 'AST':
            X = np.arcsin(np.sqrt(np.clip(X, 0, 1)))
        elif transform == 'LOG':
            if pc == 'halfmin':
                X = X.apply(lambda c: np.log2(np.where(c == 0, c[c > 0].min() / 2.0, c)) if (c > 0).any() else c, axis=0)
            else:
                X = np.log2(X + float(pc))
        return X

    def fit_lmm(X, meta_df, fixed_fml, re_mode='site_subject', standardize=True):
        m = meta_df.copy()
        if standardize:
            for c in ['age', 'dysbiosis', 'collection']:
                if c in m.columns and c in fixed_fml:
                    m[c] = (m[c] - m[c].mean()) / m[c].std(ddof=1)
        used = [c for c in m.columns if re.search(rf'\b{re.escape(c)}\b', fixed_fml)]
        re_cols = ['site', 'subject'] if re_mode == 'site_subject' else (['subject'] if re_mode == 'subject' else [])
        base_m = m[list(dict.fromkeys(used + re_cols))].dropna().copy()
        rows = []
        for feat in X.columns:
            d = base_m.copy()
            d['y'] = X.loc[d.index, feat].values
            try:
                if re_mode == 'site_subject':
                    md = smf.mixedlm(f'y ~ {fixed_fml}', d, groups=d['site'], vc_formula={'subject': '0 + C(subject)'})
                    try: mdf = md.fit(reml=True, method='lbfgs')
                    except Exception: mdf = md.fit(reml=True, method='powell')
                elif re_mode == 'subject':
                    md = smf.mixedlm(f'y ~ {fixed_fml}', d, groups=d['subject'])
                    try: mdf = md.fit(reml=True, method='lbfgs')
                    except Exception: mdf = md.fit(reml=True, method='powell')
                else:
                    mdf = smf.ols(f'y ~ {fixed_fml}', d).fit()
                fe = mdf.fe_params if hasattr(mdf, 'fe_params') else mdf.params
                for p in fe.index:
                    if p != 'Intercept':
                        rows.append({'feature': feat, 'feature_r': r_make_names(feat), 'param': p, 'coef': float(fe[p]), 'pval': float(mdf.pvalues[p]), 'N': int(len(d))})
            except Exception:
                pass
        res = pd.DataFrame(rows)
        ok = res['pval'].notna()
        res['qval'] = np.nan
        res.loc[ok, 'qval'] = multipletests(res.loc[ok, 'pval'], method='fdr_bh')[1]
        return res

    def map_p(p):
        if '[T.CD]' in p and 'diagnosis' in p: return ('diagnosis', 'CD')
        if '[T.UC]' in p and 'diagnosis' in p: return ('diagnosis', 'UC')
        for k in ['dysbiosisnonIBD', 'dysbiosisUC', 'dysbiosisCD', 'antibiotics']:
            if k in p: return (k, 'Yes')
        return (p, p)

    # R testthat validation (Run1 TSS+AST)
    X_ast = preprocess(tax, norm='TSS', transform='AST')
    fml_nest = "C(diagnosis, Treatment(reference='nonIBD')) + dysbiosisnonIBD + dysbiosisUC + dysbiosisCD + antibiotics + age"
    res_r1 = fit_lmm(X_ast, meta, fml_nest, re_mode='site_subject', standardize=False)
    res_r1[['metadata', 'value']] = pd.DataFrame(res_r1['param'].map(map_p).tolist(), index=res_r1.index)
    exp1 = pd.read_csv(data_dir / 'Maaslin2/tests/testthat/expected_results_run1.tsv', sep='\t')
    mrg1 = exp1.merge(res_r1, left_on=['feature','metadata','value'], right_on=['feature_r','metadata','value'], suffixes=('_R','_Py'))
    r1_corr, r1_p = stats.pearsonr(mrg1['coef_R'], mrg1['coef_Py'])
    bov_r1_cd = float(exp1.loc[(exp1['feature'] == 'Bacteroides.ovatus') & (exp1['metadata'] == 'dysbiosisCD'), 'coef'].iloc[0])
    bov_r1_uc = float(exp1.loc[(exp1['feature'] == 'Bacteroides.ovatus') & (exp1['metadata'] == 'dysbiosisUC'), 'coef'].iloc[0])
    print(f'Model Run1_TSS_AST vs R expected_results_run1: coef_r={r1_corr:.6f}, p={r1_p:.3e}, N_matched={len(mrg1)}, R_Bovatus_CD={bov_r1_cd:.4f}, R_Bovatus_UC={bov_r1_uc:.4f}', flush=True)

    # Raw B. ovatus summary
    bov_df = pd.DataFrame({'diag': meta['diagnosis'], 'dysb': meta['dysbiosis_binary'], 'raw': tax['Bacteroides ovatus'].values})
    bov_raw = bov_df.groupby(['diag', 'dysb']).agg(n=('raw','size'), prev=('raw', lambda x: (x > 0).mean()), med=('raw','median'), mean=('raw','mean'))
    print(f"B. ovatus raw: CD/No prev={bov_raw.loc[('CD','No'),'prev']:.2f} med={bov_raw.loc[('CD','No'),'med']:.4f} -> CD/Yes prev={bov_raw.loc[('CD','Yes'),'prev']:.2f} med={bov_raw.loc[('CD','Yes'),'med']:.4f} (mean={bov_raw.loc[('CD','Yes'),'mean']:.4f}); UC/No prev={bov_raw.loc[('UC','No'),'prev']:.2f} med={bov_raw.loc[('UC','No'),'med']:.4f} -> UC/Yes prev={bov_raw.loc[('UC','Yes'),'prev']:.2f} med={bov_raw.loc[('UC','Yes'),'med']:.4f}", flush=True)

    # Multiverse models
    X_def = preprocess(tax, norm='TSS', transform='LOG', pc='halfmin')
    X_gpc = preprocess(tax, norm='TSS', transform='LOG', pc=1e-5)
    X_clr = preprocess(tax, norm='CLR', transform='NONE')
    models = {
        'M1_def_nested_siteSubj': fit_lmm(X_def, meta, fml_nest, 'site_subject', True),
        'M4_NO_dysb_siteSubj': fit_lmm(X_def, meta, "C(diagnosis, Treatment(reference='nonIBD')) + antibiotics + age", 'site_subject', True),
        'M6_siteFE_coll': fit_lmm(X_def, meta, fml_nest + ' + C(site) + collection', 'subject', True),
        'M8_globalPC': fit_lmm(X_gpc, meta, fml_nest, 'site_subject', True),
        'M11_CLR': fit_lmm(X_clr, meta, fml_nest, 'site_subject', True),
    }
    meta_s = meta.dropna(subset=['age']).copy()
    X_subj = X_def.loc[meta_s.index].groupby(meta_s['subject']).mean()
    m_subj = meta_s.groupby('subject').agg(diagnosis=('diagnosis','first'), site=('site','first'), age=('age','first'), antibiotics=('antibiotics', lambda s: (s == 'Yes').mean()))
    models['SubjMean_OLS_N124'] = fit_lmm(X_subj, m_subj, "C(diagnosis, Treatment(reference='nonIBD')) + antibiotics + age + C(site)", 'ols', True)

    def hit_set(r, pat='diagnosis|dysbiosis', qthr=0.25):
        sub = r[r['param'].str.contains(pat) & (r['qval'] <= qthr)]
        return set(zip(sub['feature'], sub['param']))

    m1 = models['M1_def_nested_siteSubj']
    m1_hits = hit_set(m1)
    multiv = {}
    for name, r in models.items():
        ibd_m = r['param'].str.contains('diagnosis|dysbiosis')
        diag_m = r['param'].str.contains('diagnosis')
        n_diag_unp = int((multipletests(r.loc[diag_m, 'pval'].dropna(), method='fdr_bh')[1] <= 0.25).sum())
        hs = hit_set(r)
        jac = float(len(m1_hits & hs) / max(1, len(m1_hits | hs))) if name not in ('M4_NO_dysb_siteSubj','SubjMean_OLS_N124') else None
        multiv[name] = {'all_q25': int((r['qval'] <= 0.25).sum()), 'ibd_q25': int((r.loc[ibd_m, 'qval'] <= 0.25).sum()), 'diag_pool_q25': int((r.loc[diag_m, 'qval'] <= 0.25).sum()), 'diag_unp_q25': n_diag_unp, 'jaccard_vs_M1': jac, 'N': int(r['N'].iloc[0])}
        mv = multiv[name]
        j_str = f"{mv['jaccard_vs_M1']:.3f}" if mv['jaccard_vs_M1'] is not None else 'NA'
        print(f"Model {name:24s}: all(q<=.25)={mv['all_q25']:3d}, ibd+dys(q<=.25)={mv['ibd_q25']:3d}, diag_pool={mv['diag_pool_q25']:2d}, diag_unpool={mv['diag_unp_q25']:2d}, Jaccard_vs_M1={j_str}, N={mv['N']}", flush=True)

    def get_row(r, feat, param): return r[(r['feature'] == feat) & (r['param'] == param)].iloc[0]
    fp_cd = get_row(m1, 'Faecalibacterium prausnitzii', 'dysbiosisCD[T.Yes]')
    ec_cd = get_row(m1, 'Escherichia coli', 'dysbiosisCD[T.Yes]')
    bo_cd = get_row(m1, 'Bacteroides ovatus', 'dysbiosisCD[T.Yes]')
    bo_uc = get_row(m1, 'Bacteroides ovatus', 'dysbiosisUC[T.Yes]')
    bo_clr_cd = get_row(models['M11_CLR'], 'Bacteroides ovatus', 'dysbiosisCD[T.Yes]')
    bo_clr_uc = get_row(models['M11_CLR'], 'Bacteroides ovatus', 'dysbiosisUC[T.Yes]')
    print(f"Headline M1: F.prausnitzii dysbCD beta={fp_cd['coef']:.4f} (p={fp_cd['pval']:.2e}, q={fp_cd['qval']:.2e}); E.coli dysbCD beta={ec_cd['coef']:.4f} (p={ec_cd['pval']:.2e}, q={ec_cd['qval']:.2e})", flush=True)
    print(f"Headline B.ovatus M1: dysbCD beta={bo_cd['coef']:.4f} (p={bo_cd['pval']:.2e}, q={bo_cd['qval']:.2e}), dysbUC beta={bo_uc['coef']:.4f} (p={bo_uc['pval']:.2e}, q={bo_uc['qval']:.2e}) | M11_CLR: CD={bo_clr_cd['coef']:.4f}, UC={bo_clr_uc['coef']:.4f}", flush=True)

    # --- 3. VECTORIZED EXACT-REML RI-LMM: ICC & PERMUTATION NEGATIVE CONTROLS ---
    print('\n=== 3. EXACT-REML RI-LMM ICC & PERMUTATION NEGATIVE CONTROLS ===', flush=True)
    m_p = meta[['diagnosis','dysbiosis_binary','antibiotics','age','subject']].dropna().copy()
    m_p['age_z'] = (m_p['age'] - m_p['age'].mean()) / m_p['age'].std(ddof=1)
    X_real = np.column_stack([np.ones(len(m_p)), (m_p['diagnosis'] == 'CD').astype(float), (m_p['diagnosis'] == 'UC').astype(float), (m_p['dysbiosis_binary'] == 'Yes').astype(float), (m_p['antibiotics'] == 'Yes').astype(float), m_p['age_z'].values])
    X_p = X_def.loc[m_p.index]
    g_codes, g_unq = pd.factorize(m_p['subject'])
    g_idx = [np.where(g_codes == k)[0] for k in range(len(g_unq))]
    m_arr = np.array([len(ix) for ix in g_idx], dtype=float)

    def precomp_X(Xmat):
        sX = np.array([Xmat[ix].sum(axis=0) for ix in g_idx])
        return Xmat.T @ Xmat, sX, np.einsum('ij,ik->ijk', sX, sX)

    def fast_ri_lmm(Xmat, y, preX):
        XtX_sum, sX, sXsX = preX
        n_obs, p = Xmat.shape
        Xty_sum, yty_sum = Xmat.T @ y, float(np.dot(y, y))
        sy = np.array([y[ix].sum() for ix in g_idx])
        sy2 = sy * sy
        def neg_reml(log_lam):
            lam = np.exp(log_lam)
            c = lam / (1.0 + m_arr * lam)
            XtViX = XtX_sum - np.tensordot(c, sXsX, axes=([0], [0]))
            XtViy = Xty_sum - (c * sy) @ sX
            ytViy = yty_sum - float(np.dot(c, sy2))
            beta = np.linalg.solve(XtViX, XtViy)
            quad = max(ytViy - float(np.dot(beta, XtViy)), 1e-18)
            _, ld = np.linalg.slogdet(XtViX)
            return 0.5 * (float(np.sum(np.log1p(m_arr * lam))) + ld + (n_obs - p) * np.log(quad))
        lam = float(np.exp(optimize.minimize_scalar(neg_reml, bounds=(-8.0, 8.0), method='bounded').x))
        c = lam / (1.0 + m_arr * lam)
        XtViX = XtX_sum - np.tensordot(c, sXsX, axes=([0], [0]))
        XtViy = Xty_sum - (c * sy) @ sX
        ytViy = yty_sum - float(np.dot(c, sy2))
        beta = np.linalg.solve(XtViX, XtViy)
        sig2_e = max(ytViy - float(np.dot(beta, XtViy)), 1e-18) / (n_obs - p)
        se = np.sqrt(np.diag(sig2_e * np.linalg.inv(XtViX)))
        return 2.0 * stats.t.sf(np.abs(beta / se), df=n_obs - p), lam / (1.0 + lam)

    pre_real = precomp_X(X_real)
    iccs = np.array([fast_ri_lmm(X_real, X_p[sp].values, pre_real)[1] for sp in X_p.columns])
    med_icc, deff = float(np.median(iccs)), float(1.0 + (m_arr.mean() - 1.0) * np.median(iccs))
    print(f'RI-LMM ICC across {len(iccs)} species: med={med_icc:.3f} (min={iccs.min():.3f}, max={iccs.max():.3f}), mean_visits={m_arr.mean():.2f}, DEFF={deff:.2f}', flush=True)

    rng = np.random.default_rng(123)
    prevs = (tax.loc[m_p.index, X_p.columns] > 0).mean(axis=0).sort_values()
    sel_sp = prevs.iloc[np.linspace(0, len(prevs) - 1, 15, dtype=int)].index.tolist()
    sub_df = pd.DataFrame({'s': g_codes, 'cd': X_real[:, 1], 'uc': X_real[:, 2], 'age': X_real[:, 5]}).groupby('s').first().values
    perm_res = {}
    for scheme in ['unrestricted_row', 'subject_block', 'within_subject']:
        pd_l, py_l, pd_o = [], [], []
        for _ in range(20):
            Xp = X_real.copy()
            if scheme == 'unrestricted_row':
                Xp[:, 1:] = Xp[rng.permutation(len(m_p)), 1:]
            elif scheme == 'subject_block':
                ps = rng.permutation(len(g_unq))
                Xp[:, 1], Xp[:, 2], Xp[:, 5] = sub_df[ps[g_codes], 0], sub_df[ps[g_codes], 1], sub_df[ps[g_codes], 2]
            else:
                for ix in g_idx:
                    pi = rng.permutation(len(ix))
                    Xp[ix, 3], Xp[ix, 4] = Xp[ix[pi], 3], Xp[ix[pi], 4]
            preX = precomp_X(Xp)
            XtXi = np.linalg.inv(Xp.T @ Xp)
            for sp in sel_sp:
                y = X_p[sp].values
                pv, _ = fast_ri_lmm(Xp, y, preX)
                pd_l.extend([pv[1], pv[2]]); py_l.append(pv[3])
                bo = XtXi @ (Xp.T @ y); ro = y - Xp @ bo
                seo = np.sqrt(np.diag((float(np.dot(ro, ro)) / (len(m_p) - 6)) * XtXi))
                pd_o.extend([2.0 * stats.t.sf(abs(bo[1] / seo[1]), len(m_p) - 6), 2.0 * stats.t.sf(abs(bo[2] / seo[2]), len(m_p) - 6)])
        perm_res[scheme] = {'lmm_diag_fpr': float(np.mean(np.array(pd_l) < 0.05)), 'lmm_dysb_fpr': float(np.mean(np.array(py_l) < 0.05)), 'ols_diag_fpr': float(np.mean(np.array(pd_o) < 0.05)), 'n_diag_tests': len(pd_l)}
        pr = perm_res[scheme]
        print(f"Perm {scheme:18s}: RI-LMM diag(p<.05)={pr['lmm_diag_fpr']:.4f}, dysb(p<.05)={pr['lmm_dysb_fpr']:.4f} | Naive-OLS diag(p<.05)={pr['ols_diag_fpr']:.4f} (N_tests={pr['n_diag_tests']})", flush=True)

    # --- 4. EMIT PROOF_METRICS_JSON & EVIDENCE ENVELOPE v2.0 ---
    r6 = lambda x: float(round(float(x), 6))
    ev_items = [
        {'evidence_id':'E1_s010_lmtss_fdr','claim_id':'C1','domain':'biology','model_or_test_name':'SparseDOSSA multivariable longitudinal benchmark (s010, nMeta=5): LM.TSS.LOG','metric_name':'fdr','metric_value':r6(sim_stats['s010_multiv']['lmt_fdr_mean']),'p_value':float(sim_stats['s010_multiv']['lmt_p_gt05']),'n':sim_stats['s010_multiv']['lmt_n'],'estimand':'Mean FDR of LM.TSS.LOG across multivariable longitudinal simulation grid (target 0.05)','evidence_origin':'computed'},
        {'evidence_id':'E2_s010_lmtss_n200_e10','claim_id':'C1','domain':'biology','model_or_test_name':'SparseDOSSA multivariable longitudinal benchmark (s010): LM.TSS.LOG at nSubjects=200, effectSize=10','metric_name':'fdr','metric_value':r6(sim_stats['s010_multiv']['lmt_fdr_n200_e10']),'p_value':None,'n':3,'estimand':'Mean FDR of LM.TSS.LOG at nSubjects=200, effectSize=10 in s010','evidence_origin':'computed'},
        {'evidence_id':'E3_s008_lmtss_fdr','claim_id':'C1','domain':'biology','model_or_test_name':'SparseDOSSA univariate longitudinal benchmark (s008, nMeta=1): LM.TSS.LOG','metric_name':'fdr','metric_value':r6(sim_stats['s008_univ1']['lmt_fdr_mean']),'p_value':float(sim_stats['s008_univ1']['lmt_p_gt05']),'n':sim_stats['s008_univ1']['lmt_n'],'estimand':'Mean FDR of LM.TSS.LOG across univariate longitudinal simulation grid (s008)','evidence_origin':'computed'},
        {'evidence_id':'E4_s010_zib_fdr','claim_id':'C1','domain':'biology','model_or_test_name':'SparseDOSSA multivariable longitudinal benchmark (s010): ZIB comparator vs LM.TSS.LOG','metric_name':'fdr','metric_value':r6(sim_stats['s010_multiv']['zib_fdr_mean']),'p_value':float(sim_stats['s010_multiv']['p_zib_vs_lmt']),'n':sim_stats['s010_multiv']['zib_n'],'estimand':'Mean FDR of ZIB comparator in multivariable longitudinal grid (s010)','evidence_origin':'computed'},
        {'evidence_id':'E5_hmp2_fprau_dysbCD','claim_id':'C2','domain':'biology','model_or_test_name':'HMP2 LMM M1 (TSS+LOG, site+subject RE): F. prausnitzii ~ dysbiosisCD','metric_name':'beta','metric_value':r6(fp_cd['coef']),'p_value':float(fp_cd['pval']),'n':int(fp_cd['N']),'estimand':'Log2 relative abundance shift of F. prausnitzii in CD dysbiosis','evidence_origin':'computed'},
        {'evidence_id':'E6_hmp2_ecoli_dysbCD','claim_id':'C2','domain':'biology','model_or_test_name':'HMP2 LMM M1 (TSS+LOG, site+subject RE): E. coli ~ dysbiosisCD','metric_name':'beta','metric_value':r6(ec_cd['coef']),'p_value':float(ec_cd['pval']),'n':int(ec_cd['N']),'estimand':'Log2 relative abundance shift of E. coli in CD dysbiosis','evidence_origin':'computed'},
        {'evidence_id':'E7_hmp2_bovatus_dysbCD','claim_id':'C2','domain':'biology','model_or_test_name':'HMP2 LMM M1 (TSS+LOG, site+subject RE): B. ovatus ~ dysbiosisCD','metric_name':'beta','metric_value':r6(bo_cd['coef']),'p_value':float(bo_cd['pval']),'n':int(bo_cd['N']),'estimand':'Log2 relative abundance shift of B. ovatus in CD dysbiosis (paper claimed increase)','evidence_origin':'computed'},
        {'evidence_id':'E8_hmp2_bovatus_dysbUC','claim_id':'C2','domain':'biology','model_or_test_name':'HMP2 LMM M1 (TSS+LOG, site+subject RE): B. ovatus ~ dysbiosisUC','metric_name':'beta','metric_value':r6(bo_uc['coef']),'p_value':float(bo_uc['pval']),'n':int(bo_uc['N']),'estimand':'Log2 relative abundance shift of B. ovatus in UC dysbiosis (paper claimed increase)','evidence_origin':'computed'},
        {'evidence_id':'E9_r_validation_corr','claim_id':'C2','domain':'biology','model_or_test_name':'Python MixedLM vs R Maaslin2 expected_results_run1.tsv (TSS+AST) coefficient correlation','metric_name':'r','metric_value':r6(r1_corr),'p_value':float(r1_p),'n':int(len(mrg1)),'estimand':'Pearson r between Python and R fixed-effect coefficients across 207 expected significant rows','evidence_origin':'computed'},
        {'evidence_id':'E10_perm_subjblock_lmm','claim_id':'C3','domain':'biology','model_or_test_name':'HMP2 subject-block permutation negative control: RI-LMM diagnosis Type I error (p<0.05)','metric_name':'fpr','metric_value':r6(perm_res['subject_block']['lmm_diag_fpr']),'p_value':None,'n':int(perm_res['subject_block']['n_diag_tests']),'estimand':'Empirical Type I error rate of RI-LMM for time-invariant diagnosis under subject-block permutation','evidence_origin':'computed'},
        {'evidence_id':'E11_perm_subjblock_ols','claim_id':'C3','domain':'biology','model_or_test_name':'HMP2 subject-block permutation negative control: Naive OLS diagnosis Type I error (p<0.05)','metric_name':'fpr','metric_value':r6(perm_res['subject_block']['ols_diag_fpr']),'p_value':None,'n':int(perm_res['subject_block']['n_diag_tests']),'estimand':'Empirical Type I error rate of Naive OLS under subject-block permutation vs 0.043 under S13 unrestricted row permutation','evidence_origin':'computed'},
        {'evidence_id':'E12_multiv_sitefe_jacc','claim_id':'C3','domain':'biology','model_or_test_name':'HMP2 specification sensitivity: M6 (site FE + collection) vs M1 IBD+dysbiosis Jaccard overlap','metric_name':'jaccard','metric_value':r6(multiv['M6_siteFE_coll']['jaccard_vs_M1']),'p_value':None,'n':int(multiv['M6_siteFE_coll']['N']),'estimand':'Jaccard overlap of IBD+dysbiosis discoveries (q<=0.25) upon adding site fixed effects and collection time','evidence_origin':'computed'},
        {'evidence_id':'E13_multiv_clr_jacc','claim_id':'C3','domain':'biology','model_or_test_name':'HMP2 transformation sensitivity: M11 (CLR) vs M1 (TSS+LOG) IBD+dysbiosis Jaccard overlap','metric_name':'jaccard','metric_value':r6(multiv['M11_CLR']['jaccard_vs_M1']),'p_value':None,'n':int(multiv['M11_CLR']['N']),'estimand':'Jaccard overlap of IBD+dysbiosis discoveries (q<=0.25) under CLR vs TSS+LOG','evidence_origin':'computed'},
    ]
    f_spec = [
        ('F1','C1','E1_s010_lmtss_fdr','refutes_claim','material','headline'),('F2','C1','E2_s010_lmtss_n200_e10','refutes_claim','material','subgroup'),
        ('F3','C1','E3_s008_lmtss_fdr','weakens_claim','material','sensitivity'),('F4','C1','E4_s010_zib_fdr','supports_claim','material','headline'),
        ('F5','C2','E5_hmp2_fprau_dysbCD','supports_claim','material','headline'),('F6','C2','E6_hmp2_ecoli_dysbCD','supports_claim','material','headline'),
        ('F7','C2','E7_hmp2_bovatus_dysbCD','refutes_claim','material','headline'),('F8','C2','E8_hmp2_bovatus_dysbUC','refutes_claim','material','headline'),
        ('F9','C2','E9_r_validation_corr','supports_claim','minor','auxiliary'),('F10','C3','E10_perm_subjblock_lmm','supports_claim','material','sensitivity'),
        ('F11','C3','E11_perm_subjblock_ols','weakens_claim','material','sensitivity'),('F12','C3','E12_multiv_sitefe_jacc','weakens_claim','material','sensitivity'),
        ('F13','C3','E13_multiv_clr_jacc','weakens_claim','material','sensitivity'),
    ]
    ev_map = {e['evidence_id']: e for e in ev_items}
    findings = [{'finding_id':fid,'claim_id':cid,'evidence_ids':[eid],'referenced_field':'metric_value','claimed_value':ev_map[eid]['metric_value'],'claimed_operator':'=','relationship':rel,'materiality':mat,'scope':sc} for fid,cid,eid,rel,mat,sc in f_spec]
    assertions = [{'assertion_id':f'A_{i+1}','metric_family':e['metric_name'],'quantity_role':'executed_empirical_result','origin':'computed','value':e['metric_value'],'referenced_field':'metric_value','evidence_id':e['evidence_id'],'source_reference':'verify_finding.py','entity_label':e['model_or_test_name']} for i, e in enumerate(ev_items)] + [
        {'assertion_id':'A_rep_fdr_target','metric_family':'fdr','quantity_role':'paper_reported_result','origin':'reported','value':0.05,'referenced_field':'metric_value','source_reference':'Mallick et al. 2021 Results (Fig 4B)','entity_label':'Nominal target FDR claimed controlled without inflation in multivariable longitudinal simulations'},
        {'assertion_id':'A_rep_hmp2_hits','metric_family':'n','quantity_role':'paper_reported_result','origin':'reported','value':222.0,'referenced_field':'metric_value','source_reference':'Mallick et al. 2021 Results (S9 Data)','entity_label':'Reported HMP2 significant species associations (q<=0.25)'},
        {'assertion_id':'A_der_zib_lmt_ratio','metric_family':'ratio','quantity_role':'derived_calculation','origin':'derived','value':r6(ev_map['E4_s010_zib_fdr']['metric_value'] / ev_map['E1_s010_lmtss_fdr']['metric_value']),'referenced_field':'metric_value','source_evidence_ids':['E4_s010_zib_fdr','E1_s010_lmtss_fdr'],'derivation_formula':'ratio','source_reference':'verify_finding.py','entity_label':'Ratio of ZIB mean FDR to LM.TSS.LOG mean FDR in s010 multivariable longitudinal grid'},
    ]
    envelope = {
        'schema_version': '2.0', 'case_id': 'case_03', 'execution_status': 'ok',
        'claims': [
            {'claim_id':'C1','text':'MaAsLin 2 default linear model (LM.TSS.LOG) controls FDR at 0.05 without inflation in multivariable longitudinal simulations (Fig 4B) and with only slight inflation in univariate longitudinal simulations (Fig 4A), outperforming ZIB and CPLM.','evidence_origin':'reported','claim_importance':'primary'},
            {'claim_id':'C2','text':'In HMP2 IBDMDB, MaAsLin 2 reproduces canonical IBD dysbiosis shifts (F. prausnitzii depletion, E. coli enrichment) and identifies a significant increase in Bacteroides ovatus in both UC and CD dysbiotic patients.','evidence_origin':'reported','claim_importance':'primary'},
            {'claim_id':'C3','text':'MaAsLin 2 linear mixed model maintains Type I error control in HMP2 real-data permutation negative controls (S13 Fig) and yields robust HMP2 association sets across modeling choices.','evidence_origin':'reported','claim_importance':'secondary'},
        ],
        'evidence_items': ev_items, 'findings': findings, 'numeric_assertions': assertions,
    }
    out_path = Path(__file__).resolve().parent / 'evidence.json'
    out_path.write_text(json.dumps(envelope, indent=2))
    proof_metrics = {'elapsed_s': round(time.time() - t0, 2), 'sim_stats': sim_stats, 'r1_coef_r': r6(r1_corr), 'bov_r1_cd': r6(bov_r1_cd), 'bov_r1_uc': r6(bov_r1_uc), 'multiverse': multiv, 'med_icc': r6(med_icc), 'deff': r6(deff), 'perm_res': perm_res, 'evidence_json': str(out_path)}
    print('PROOF_METRICS_JSON: ' + json.dumps(proof_metrics, allow_nan=False), flush=True)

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
