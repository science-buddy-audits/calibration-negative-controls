#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_06.

Reads public datasets from DATA_DIR (default: data/case_06/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_06"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import html, json, os, re, warnings
    from pathlib import Path
    import numpy as np
    import pandas as pd
    import statsmodels.api as sm
    from scipy.spatial.distance import cdist, pdist, squareform
    from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, pearsonr, t as tdist
    from statsmodels.stats.multitest import multipletests
    warnings.filterwarnings('ignore')

    DATA_DIR = os.environ['DATA_DIR']
    AGP = os.path.join(DATA_DIR, 'AGP_confounders')
    SUP = os.path.join(DATA_DIR, 'supplements')
    OUT_JSON = Path(__file__).resolve().parent / 'evidence.json'

    def parse_bioc(fn, idx=1):
        with open(os.path.join(SUP, fn), encoding='utf-8') as f:
            txt = html.unescape(json.load(f)[0]['documents'][0]['passages'][idx]['text'])
        return [[c.strip() for c in r.split('\u2028')] for r in txt.split('\u2029') if r.strip()]

    def permanova_1way(D2, y, n_perm=499, rng=None):
        N = len(y); n1 = int(y.sum()); n0 = N - n1; ss_t = D2.sum() / (2.0 * N)
        def calc_F(Y):
            Z = 1.0 - Y
            ss_w = np.sum(Y * (D2 @ Y), axis=0) / (2.0 * n1) + np.sum(Z * (D2 @ Z), axis=0) / (2.0 * n0)
            return (ss_t - ss_w) / (ss_w / (N - 2.0))
        f_obs = float(calc_F(y[:, None])[0])
        if n_perm <= 0:
            return f_obs, None
        Y_p = np.column_stack([rng.permutation(y) for _ in range(n_perm)])
        return f_obs, float((1.0 + np.sum(calc_F(Y_p) >= f_obs)) / (n_perm + 1.0))

    def marg_perm(D2, y, Z, n_perm=199, rng=None):
        N = len(y); A = -0.5 * D2; rm = A.mean(1, keepdims=True); G = A - rm - rm.T + A.mean()
        Q0, _ = np.linalg.qr(np.column_stack([np.ones(N), Z]))
        r = y - Q0 @ (Q0.T @ y); ss_res = float(np.trace(G) - np.sum(Q0 * (G @ Q0)))
        ss_y = float(r @ (G @ r)) / float(r @ r); dfr = N - Q0.shape[1] - 1
        f_obs = ss_y / ((ss_res - ss_y) / dfr)
        R_p = np.column_stack([rng.permutation(r) for _ in range(n_perm)])
        R_p -= Q0 @ (Q0.T @ R_p)
        ss_p = np.sum(R_p * (G @ R_p), axis=0) / np.sum(R_p * R_p, axis=0)
        f_p = ss_p / ((ss_res - ss_p) / dfr)
        return float(f_obs), float((1.0 + np.sum(f_p >= f_obs)) / (n_perm + 1.0))

    def match_perms(df_sc, ca, ct, cols, n_perms, rng, cap=300, top_k=5, maha=False):
        ca = np.asarray(ca); ct = np.asarray(ct)
        Xc = df_sc.loc[ca, cols].values.astype(float); Xt = df_sc.loc[ct, cols].values.astype(float)
        if maha and Xc.shape[1] > 1:
            VI = np.linalg.inv(np.cov(np.vstack([Xc, Xt]), rowvar=False) + 1e-6 * np.eye(Xc.shape[1]))
            D_r = cdist(Xc, Xt, metric='mahalanobis', VI=VI)
        else:
            D_r = cdist(Xc, Xt, metric='euclidean')
        k_take = min(len(ca), cap); out = []
        for _ in range(n_perms):
            pt = rng.permutation(len(ct)); sc_i = rng.choice(len(ca), size=k_take, replace=False)
            used = np.zeros(len(ct), dtype=bool); D_s = D_r[sc_i][:, pt]; sel_t = []
            for r in range(k_take):
                av = np.where(~used)[0]; ra = D_s[r, av]
                if len(av) <= top_k:
                    pk = av[rng.integers(0, len(av))]
                else:
                    cp = np.argpartition(ra, top_k)[:top_k]
                    pk = av[cp[rng.integers(0, top_k)]]
                used[pk] = True; sel_t.append(ct[pt[pk]])
            out.append((ca[sc_i].tolist(), sel_t))
        return out

    def cat_p(xa, xt):
        tbl = pd.crosstab(np.r_[np.ones(len(xa)), np.zeros(len(xt))], np.r_[np.asarray(xa), np.asarray(xt)])
        return fisher_exact(tbl)[1] if tbl.shape == (2, 2) else chi2_contingency(tbl)[1]

    meta = pd.read_csv(os.path.join(AGP, 'metadat.csv'), low_memory=False).set_index('sample_name')
    otu = pd.read_csv(os.path.join(AGP, 'merged2_s50_otus_mc01p.csv'), index_col=0)[meta.index]
    meta['err_num'] = [int(re.sub(r'\D', '', x)) for x in meta.index]
    meta['country'] = np.where(meta['country_USA'] == 1, 'USA', np.where(meta['country_United.Kingdom'] == 1, 'UK', np.where(meta['country_Canada'] == 1, 'Canada', 'Other')))
    country_ok = meta['country'].isin(['USA', 'UK', 'Canada'])
    P = otu[meta.index].T.values.astype(float)
    P = P / np.maximum(P.sum(axis=1, keepdims=True), 1.0)
    with np.errstate(divide='ignore', invalid='ignore'):
        meta['shannon'] = -np.nansum(np.where(P > 0, P * np.log(P), 0.0), axis=1)

    match_all = ['sex', 'age_years', 'bmi', 'alcohol_frequency', 'vegetable_frequency', 'milk_cheese_frequency',
                 'meat_eggs_frequency', 'bowel_movement_quality', 'whole_grain_frequency', 'salted_snacks_frequency', 'sugary_sweets_frequency']
    loc_vars = ['longitude', 'latitude']
    base_mask = (meta['age_years'] >= 20) & (meta['age_years'] <= 80) & (meta['bmi'] >= 12.5) & (meta['bmi'] <= 40) & (meta['antibiotic_history'] < 2) & (meta['ibd'] == 0) & (meta['diabetes'] == 0) & country_ok
    core = meta[base_mask].dropna(subset=match_all + loc_vars).copy()
    elig_m = (meta['age_years'] <= 80) & (meta['bmi'] >= 12.5) & (meta['antibiotic_history'] < 2) & country_ok
    u_ids = meta[elig_m].dropna(subset=match_all + loc_vars).index.tolist()
    im = {s: i for i, s in enumerate(u_ids)}
    X_u = otu[u_ids].T.values.astype(float)
    rc_vec = pdist(X_u, metric='canberra')
    nz = (X_u > 0).astype(float); s_nz = nz.sum(1)
    u_mat = s_nz[:, None] + s_nz[None, :] - nz @ nz.T
    D_veg = squareform(rc_vec / np.maximum(u_mat[np.triu_indices(len(X_u), k=1)], 1.0)).astype(np.float32)
    del rc_vec, nz, u_mat
    X_clr = np.log(X_u + 0.5); X_clr -= X_clr.mean(1, keepdims=True)
    D_ait = squareform(pdist(X_clr, metric='euclidean')).astype(np.float32)
    del X_clr

    st4b = parse_bioc('5_NIHMS1633027-supplement-1633027_SuppTable4.xlsx.bioc.json', 2)
    pub = pd.DataFrame([r[:6] for r in st4b[1:] if len(r) >= 6], columns=['disease', 'pub_n', 'pub_Fu', 'pub_Fm', 'pub_Pu', 'pub_Pm'])
    for c in ['pub_n', 'pub_Fu', 'pub_Fm', 'pub_Pu', 'pub_Pm']:
        pub[c] = pd.to_numeric(pub[c], errors='coerce')

    disease_defs = [('Acid Reflux', 'acid_reflux', 'std'), ('ADD/ADHD', 'add_adhd', 'std'), ('ASD', 'asd', 'asd'),
                    ('Autoimmune Disease', 'autoimmune', 'std'), ('Cancer', 'cancer', 'std'), ('Cardiovascular Disease', 'cardiovascular_disease', 'std'),
                    ('Depression', 'mental_illness_type_depression', 'std'), ('Diabetes Type II', 'diabetes', 't2d'), ('Fungal Overgrowth', 'fungal_overgrowth', 'std'),
                    ('IBD', 'ibd', 'ibd'), ('IBS', 'ibs', 'std'), ('Kidney Disease', 'kidney_disease', 'std'), ('Liver Disease', 'liver_disease', 'std'),
                    ('Lung Disease', 'lung_disease', 'std'), ('Migraine', 'migraine', 'std'), ('SIBO', 'sibo', 'std'),
                    ('Skin Condition', 'skin_condition', 'std'), ('Thyroid Disorder', 'thyroid', 'std')]

    def med_fp(DM, cs, n_perm, rng):
        res = [permanova_1way((DM[np.ix_([im[s] for s in a + b], [im[s] for s in a + b])].astype(float)) ** 2, np.r_[np.ones(len(a)), np.zeros(len(b))], n_perm, rng) for a, b in cs]
        return float(np.median([x[0] for x in res])), (float(np.median([x[1] for x in res])) if n_perm > 0 else None)

    rng = np.random.default_rng(123)
    rows = []; saved = {}
    for dname, col, mode in disease_defs:
        if mode == 't2d':
            sub = meta[(meta['age_years'] >= 20) & (meta['age_years'] <= 80) & (meta['bmi'] >= 12.5) & (meta['antibiotic_history'] < 2) & (meta['ibd'] == 0) & country_ok].dropna(subset=match_all + loc_vars)
            ca = sub[(sub['diabetes'] == 1) & (sub['diabetes_type'] == 'Type II diabetes')].index.tolist(); ct = sub[sub['diabetes'] == 0].index.tolist()
        elif mode == 'ibd':
            sub = meta[(meta['age_years'] >= 20) & (meta['age_years'] <= 80) & (meta['bmi'] >= 12.5) & (meta['bmi'] <= 40) & (meta['antibiotic_history'] < 2) & (meta['diabetes'] == 0) & country_ok].dropna(subset=match_all + loc_vars)
            ca = sub[sub['ibd'] == 1].index.tolist(); ct = sub[sub['ibd'] == 0].index.tolist()
        elif mode == 'asd':
            sub = meta[(meta['age_years'] <= 80) & (meta['bmi'] >= 12.5) & (meta['bmi'] <= 40) & (meta['antibiotic_history'] < 2) & (meta['ibd'] == 0) & (meta['diabetes'] == 0) & country_ok].dropna(subset=match_all + loc_vars)
            ca = sub[sub['asd'] == 1].index.tolist(); ct = sub[sub['asd'] == 0].index.tolist()
        else:
            sub = core; ca = sub[sub[col] == 1].index.tolist(); ct = sub[sub[col] == 0].index.tolist()
        sc = sub[match_all + loc_vars].apply(lambda x: (x - x.mean()) / x.std(ddof=1))
        unms = match_perms(sc, ca, ct, loc_vars, 25, rng)
        mps = [np.median([mannwhitneyu(sub.loc[a, v], sub.loc[b, v]).pvalue if v in ('age_years', 'bmi') else cat_p(sub.loc[a, v], sub.loc[b, v]) for a, b in unms]) for v in match_all]
        mis = [(v, q) for v, q in zip(match_all, multipletests(mps, method='fdr_bh')[1]) if q < 0.05]
        sw = sc.copy()
        if mis:
            k = len(mis) + 2
            for v, q in mis:
                sw[v] = sw[v] * ((-np.log(max(q, 1e-300)) / np.log(20.0)) ** (1.0 / k))
            mvars = loc_vars + [v for v, _ in mis]
        else:
            mvars = loc_vars
        mats = match_perms(sw, ca, ct, mvars, 25, rng)
        unifs = match_perms(sc, ca, ct, loc_vars + match_all, 25, rng)
        mahas = match_perms(sc, ca, ct, mvars, 25, rng, maha=True)
        saved[dname] = (sub, sc, sw, ca, ct, unms, mats, [v for v, _ in mis])
        fu, pu = med_fp(D_veg, unms, 499, rng); fm, pm = med_fp(D_veg, mats, 499, rng)
        funif, _ = med_fp(D_veg, unifs, 0, rng); fmaha, _ = med_fp(D_veg, mahas, 0, rng)
        rows.append(dict(disease=dname, n=2 * min(len(ca), 300), Fu=fu, Fm=fm, Pu=pu, Pm=pm, Funif=funif, Fmaha=fmaha))

    df18 = pd.DataFrame(rows).merge(pub, on='disease', how='left')
    r_fu, p_rfu = pearsonr(df18['pub_Fu'], df18['Fu'])
    r_fm, p_rfm = pearsonr(df18['pub_Fm'], df18['Fm'])
    n_red_q = int((df18['Fm'] < df18['Fu']).sum())
    n_red_u = int((df18['Funif'] < df18['Fu']).sum())
    n_red_m = int((df18['Fmaha'] < df18['Fu']).sum())
    t2d_r = df18[df18['disease'] == 'Diabetes Type II'].iloc[0]
    ibd_r = df18[df18['disease'] == 'IBD'].iloc[0]

    X_ol = core[match_all + ['err_num']].copy()
    X_ol['is_uk'] = (core['country'] == 'UK').astype(float); X_ol['is_ca'] = (core['country'] == 'Canada').astype(float)
    ol = sm.OLS(core['shannon'], sm.add_constant(X_ol)).fit()
    usa = core[core['country'] == 'USA']
    u1k = rng.choice(usa.index.values, 1000, replace=False)
    f_err_usa, p_err_usa = permanova_1way((D_veg[np.ix_([im[s] for s in u1k], [im[s] for s in u1k])].astype(float)) ** 2, (usa.loc[u1k, 'err_num'] > usa['err_num'].median()).astype(float).values, 299, rng)
    g0 = rng.choice(usa[usa['alcohol_frequency'] == 0].index.values, 200, replace=False)
    g4 = rng.choice(usa[usa['alcohol_frequency'] == 4].index.values, 200, replace=False)
    f_alc_usa, p_alc_usa = permanova_1way((D_veg[np.ix_([im[s] for s in np.r_[g4, g0]], [im[s] for s in np.r_[g4, g0]])].astype(float)) ** 2, np.r_[np.ones(200), np.zeros(200)], 499, rng)

    loo_res = {}
    for dn, tv in [('Diabetes Type II', 'alcohol_frequency'), ('Migraine', 'bowel_movement_quality'), ('ASD', 'bowel_movement_quality')]:
        sub, sc, sw, ca, ct, uc, mc, mn = saved[dn]
        m_u = mn if tv in mn else mn + [tv]
        fu_l, _ = med_fp(D_veg, uc, 0, rng); fm_l, _ = med_fp(D_veg, mc, 0, rng)
        fl_l, _ = med_fp(D_veg, match_perms(sw, ca, ct, loc_vars + [v for v in m_u if v != tv], 25, rng), 0, rng)
        fs_l, _ = med_fp(D_veg, match_perms(sc, ca, ct, loc_vars + [tv], 25, rng), 0, rng)
        loo_res[dn] = (float(np.clip((fl_l - fm_l) / max(fu_l - fm_l, 1e-9), 0, 1)), float(np.clip(1.0 - (fs_l - fm_l) / max(fu_l - fm_l, 1e-9), 0, 1)))
    asd_u20 = meta[(meta['age_years'] < 20) & (meta['bmi'] >= 12.5) & (meta['bmi'] <= 40) & (meta['antibiotic_history'] < 2) & (meta['ibd'] == 0) & (meta['diabetes'] == 0) & country_ok].dropna(subset=match_all + loc_vars)
    p_asd_bmq_u20 = float(chi2_contingency(pd.crosstab(asd_u20['asd'], asd_u20['bowel_movement_quality']))[1])

    st5 = parse_bioc('6_NIHMS1633027-supplement-1633027_SuppTable5.xlsx.bioc.json', 1)
    df5 = pd.DataFrame([r[:len(st5[1])] for r in st5[2:] if len(r) >= len(st5[1])], columns=[f'c{i}' for i in range(len(st5[1]))])
    for i in range(2, len(st5[1])):
        df5[f'c{i}'] = pd.to_numeric(df5[f'c{i}'], errors='coerce')
    st5_counts = [int((multipletests(df5[c].dropna(), method='fdr_bh')[1] < 0.05).sum()) for c in ['c2', 'c5', 'c8']]
    sub_t2, _, _, _, _, unm_t2, mat_t2, _ = saved['Diabetes Type II']
    lmm_q05 = []
    for (ca0, ct0), cols_x in [(unm_t2[0], ['diab', 'country']), (unm_t2[0], ['diab', 'age_years', 'bmi', 'alcohol_frequency', 'country']), (mat_t2[0], ['diab', 'country'])]:
        sids = ca0 + ct0; dm = sub_t2.loc[sids, ['age_years', 'bmi', 'alcohol_frequency', 'country']].copy(); dm['diab'] = [1] * len(ca0) + [0] * len(ct0)
        Y = np.arcsin(np.sqrt(otu[sids].T.values / 10000.0))
        X = np.column_stack([np.ones(len(dm)), pd.get_dummies(dm[cols_x], drop_first=True, dtype=float).values])
        Xi = np.linalg.pinv(X.T @ X); B = Xi @ (X.T @ Y); res = Y - X @ B; dfr = len(dm) - X.shape[1]
        se = np.sqrt(np.maximum(np.sum(res ** 2, axis=0) / dfr * Xi[1, 1], 1e-18))
        lmm_q05.append(int((multipletests(2.0 * tdist.sf(np.abs(B[1, :] / se), dfr), method='fdr_bh')[1] < 0.05).sum()))

    c_idx = np.array([im[s] for s in core.index])
    D2_c = (D_ait[np.ix_(c_idx, c_idx)].astype(float)) ** 2
    cov_c = core[match_all + loc_vars + ['err_num']].copy()
    cov_c['is_uk'] = (core['country'] == 'UK').astype(float); cov_c['is_ca'] = (core['country'] == 'Canada').astype(float)
    Z_c = (cov_c.values - cov_c.values.mean(0)) / np.maximum(cov_c.values.std(0), 1e-8)
    marg_res = {}
    for dn, col in [('Depression', 'mental_illness_type_depression'), ('Lung Disease', 'lung_disease'), ('Migraine', 'migraine'), ('Thyroid Disorder', 'thyroid'), ('SIBO', 'sibo'), ('Skin Condition', 'skin_condition')]:
        ok = core[col].isin([0, 1]).values; y = core.loc[ok, col].astype(float).values; D2s = D2_c[np.ix_(ok, ok)]
        fu_m, _ = permanova_1way(D2s, y, 0, rng); fa_m, pa_m = marg_perm(D2s, y, Z_c[ok], 199, rng)
        marg_res[dn] = (fu_m, fa_m, pa_m, float(fa_m / fu_m), int(len(y)))

    print(f'Model A (18-Disease Q-Weighted Matching): reduced={n_red_q}/18 ({n_red_q/18:.4f}), r_Fu={r_fu:.4f} (p={p_rfu:.2e}), r_Fm={r_fm:.4f} (p={p_rfm:.2e}), N_core={len(core)}', flush=True)
    print(f'Model B (Matching Robustness): Uniform_reduced={n_red_u}/18 ({n_red_u/18:.4f}), Mahalanobis_reduced={n_red_m}/18 ({n_red_m/18:.4f})', flush=True)
    print(f'Model C (T2D & IBD Canberra): T2D Fu={t2d_r.Fu:.3f} (p={t2d_r.Pu:.3f}) -> Fm={t2d_r.Fm:.3f} (p={t2d_r.Pm:.3f}, N={int(t2d_r.n)}); IBD Fm={ibd_r.Fm:.3f} (p={ibd_r.Pm:.3f}, N={int(ibd_r.n)})', flush=True)
    print(f'Model D (Alcohol & Batch OLS/PERMANOVA): Shannon_beta={ol.params["alcohol_frequency"]:+.4f} (p={ol.pvalues["alcohol_frequency"]:.2e}, N={len(core)}); USA_alc4_vs_0 F={f_alc_usa:.3f} (p={p_alc_usa:.3f}, N=400); USA_err_num F={f_err_usa:.3f} (p={p_err_usa:.3f}, N=1000)', flush=True)
    print(f'Model E (LOO/SV Confounding): T2D-Alc LOO={loo_res["Diabetes Type II"][0]:.3f}, SV={loo_res["Diabetes Type II"][1]:.3f}; Migraine-BMQ LOO={loo_res["Migraine"][0]:.3f}, SV={loo_res["Migraine"][1]:.3f}; ASD-BMQ LOO={loo_res["ASD"][0]:.3f}, SV={loo_res["ASD"][1]:.3f} (ASD<20 BMQ p={p_asd_bmq_u20:.2e})', flush=True)
    print(f'Model F (T2D LMM & SuppTable5): SuppTable5_BH_Q05={st5_counts} (N_asv={len(df5)}); Independent_Draw_Q05={lmm_q05} (N={int(t2d_r.n)})', flush=True)
    print(f'Model G (Full-Core Aitchison Marginal PERMANOVA): Depression ratio={marg_res["Depression"][3]:.3f} (p={marg_res["Depression"][2]:.3f}, N={marg_res["Depression"][4]}); Lung ratio={marg_res["Lung Disease"][3]:.3f} (p={marg_res["Lung Disease"][2]:.3f}); Thyroid ratio={marg_res["Thyroid Disorder"][3]:.3f} (p={marg_res["Thyroid Disorder"][2]:.3f})', flush=True)

    metrics = dict(n_core=len(core), n_red_q=n_red_q, frac_red_q=round(n_red_q / 18.0, 6), n_red_u=n_red_u, frac_red_u=round(n_red_u / 18.0, 6),
                   n_red_m=n_red_m, r_fu=round(float(r_fu), 6), r_fm=round(float(r_fm), 6), t2d_fu=round(float(t2d_r.Fu), 6), t2d_fm=round(float(t2d_r.Fm), 6),
                   t2d_pm=round(float(t2d_r.Pm), 6), ibd_fm=round(float(ibd_r.Fm), 6), ibd_pm=round(float(ibd_r.Pm), 6),
                   alc_shannon_beta=round(float(ol.params['alcohol_frequency']), 6), alc_shannon_p=float(ol.pvalues['alcohol_frequency']),
                   usa_alc4_f=round(f_alc_usa, 6), usa_alc4_p=round(p_alc_usa, 6), usa_err_f=round(f_err_usa, 6), usa_err_p=round(p_err_usa, 6),
                   t2d_alc_sv=round(loo_res['Diabetes Type II'][1], 6), mig_bmq_loo=round(loo_res['Migraine'][0], 6), asd_bmq_loo=round(loo_res['ASD'][0], 6),
                   st5_q05_counts=st5_counts, ind_lmm_q05_counts=lmm_q05, dep_marg_ratio=round(marg_res['Depression'][3], 6), thy_marg_ratio=round(marg_res['Thyroid Disorder'][3], 6))
    print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)

    claims = [
        dict(claim_id='C1', text='Confounder matching reduces apparent gut microbiota beta-diversity differences across most human diseases compared to location-only matching.', evidence_origin='reported', claim_importance='primary'),
        dict(claim_id='C2', text='Type 2 diabetes shows a major reduction in microbiota difference after confounder matching while IBD retains a strong microbiota difference.', evidence_origin='reported', claim_importance='primary'),
        dict(claim_id='C3', text='Alcohol consumption frequency and bowel movement quality independently associate with gut microbiota composition and confound disease comparisons.', evidence_origin='reported', claim_importance='primary'),
        dict(claim_id='C4', text='Statistical adjustment in T2D linear mixed models leaves 2 spurious Q<0.05 ASVs whereas confounder matching leaves 0.', evidence_origin='reported', claim_importance='secondary'),
        dict(claim_id='C5', text='BMQ is a top non-redundant confounder in ASD and confounder matching eliminates significance for depression, lung, thyroid, migraine, and SIBO.', evidence_origin='reported', claim_importance='secondary'),
    ]
    evs = [
        dict(evidence_id='E1', claim_id='C1', domain='biology', model_or_test_name='18-disease Q-weighted vegan Canberra PERMANOVA', metric_name='proportion', metric_value=metrics['frac_red_q'], p_value=None, n=18, estimand='fraction of diseases with Fm < Fu', evidence_origin='computed'),
        dict(evidence_id='E2', claim_id='C1', domain='biology', model_or_test_name='Reproduced vs Published SuppTable 4B matched F correlation', metric_name='r', metric_value=metrics['r_fm'], p_value=float(p_rfm), n=18, estimand='Pearson r(pub_Fm, rep_Fm)', evidence_origin='computed'),
        dict(evidence_id='E3', claim_id='C1', domain='biology', model_or_test_name='18-disease uniform-weight vegan Canberra PERMANOVA', metric_name='proportion', metric_value=metrics['frac_red_u'], p_value=None, n=18, estimand='fraction of diseases with Funif < Fu', evidence_origin='computed'),
        dict(evidence_id='E4', claim_id='C2', domain='biology', model_or_test_name='T2D unmatched vegan Canberra PERMANOVA', metric_name='f_stat', metric_value=metrics['t2d_fu'], p_value=round(float(t2d_r.Pu), 6), n=int(t2d_r.n), estimand='median unmatched PERMANOVA F', evidence_origin='computed'),
        dict(evidence_id='E5', claim_id='C2', domain='biology', model_or_test_name='T2D confounder-matched vegan Canberra PERMANOVA', metric_name='f_stat', metric_value=metrics['t2d_fm'], p_value=metrics['t2d_pm'], n=int(t2d_r.n), estimand='median matched PERMANOVA F', evidence_origin='computed'),
        dict(evidence_id='E6', claim_id='C2', domain='biology', model_or_test_name='IBD confounder-matched vegan Canberra PERMANOVA', metric_name='f_stat', metric_value=metrics['ibd_fm'], p_value=metrics['ibd_pm'], n=int(ibd_r.n), estimand='median matched PERMANOVA F', evidence_origin='computed'),
        dict(evidence_id='E7', claim_id='C3', domain='biology', model_or_test_name='Core OLS Shannon diversity on alcohol_frequency adj covariates+country+err_num', metric_name='beta', metric_value=metrics['alc_shannon_beta'], p_value=metrics['alc_shannon_p'], n=len(core), estimand='OLS slope of alcohol_frequency on Shannon', evidence_origin='computed'),
        dict(evidence_id='E8', claim_id='C3', domain='biology', model_or_test_name='USA-only daily vs never alcohol vegan Canberra PERMANOVA', metric_name='f_stat', metric_value=metrics['usa_alc4_f'], p_value=metrics['usa_alc4_p'], n=400, estimand='PERMANOVA F for alc=4 vs alc=0', evidence_origin='computed'),
        dict(evidence_id='E9', claim_id='C3', domain='biology', model_or_test_name='T2D alcohol single-variable confounding score', metric_name='score', metric_value=metrics['t2d_alc_sv'], p_value=None, n=int(t2d_r.n), estimand='single-variable confounding importance', evidence_origin='computed'),
        dict(evidence_id='E10', claim_id='C3', domain='biology', model_or_test_name='Migraine BMQ leave-one-out confounding score', metric_name='score', metric_value=metrics['mig_bmq_loo'], p_value=None, n=600, estimand='LOO confounding importance', evidence_origin='computed'),
        dict(evidence_id='E11', claim_id='C4', domain='biology', model_or_test_name='SuppTable 5 exact recomputed BH FDR Q<0.05 count (adjusted)', metric_name='count', metric_value=st5_counts[1], p_value=None, n=len(df5), estimand='ASVs with adjusted LMM Q<0.05', evidence_origin='computed'),
        dict(evidence_id='E12', claim_id='C4', domain='biology', model_or_test_name='Independent closest-pair T2D unadjusted LMM Q<0.05 count', metric_name='count', metric_value=lmm_q05[0], p_value=None, n=int(t2d_r.n), estimand='ASVs with unadjusted LMM Q<0.05 in new draw', evidence_origin='computed'),
        dict(evidence_id='E13', claim_id='C5', domain='biology', model_or_test_name='ASD BMQ leave-one-out confounding score', metric_name='score', metric_value=metrics['asd_bmq_loo'], p_value=None, n=int(df18[df18['disease'] == 'ASD']['n'].iloc[0]), estimand='LOO confounding importance', evidence_origin='computed'),
        dict(evidence_id='E14', claim_id='C5', domain='biology', model_or_test_name='Full-core Depression Aitchison CLR marginal PERMANOVA F-ratio', metric_name='ratio', metric_value=metrics['dep_marg_ratio'], p_value=round(marg_res['Depression'][2], 6), n=marg_res['Depression'][4], estimand='Fa / Fu ratio in full-core cohort', evidence_origin='computed'),
        dict(evidence_id='E15', claim_id='C5', domain='biology', model_or_test_name='Full-core Thyroid Aitchison CLR marginal PERMANOVA F-ratio', metric_name='ratio', metric_value=metrics['thy_marg_ratio'], p_value=round(marg_res['Thyroid Disorder'][2], 6), n=marg_res['Thyroid Disorder'][4], estimand='Fa / Fu ratio in full-core cohort', evidence_origin='computed'),
    ]
    f_meta = [('E1', 'supports_claim', 'material', 'headline'), ('E2', 'supports_claim', 'material', 'headline'), ('E3', 'supports_claim', 'material', 'sensitivity'),
              ('E4', 'supports_claim', 'material', 'headline'), ('E5', 'supports_claim', 'material', 'headline'), ('E6', 'supports_claim', 'material', 'headline'),
              ('E7', 'supports_claim', 'material', 'headline'), ('E8', 'supports_claim', 'material', 'headline'), ('E9', 'supports_claim', 'material', 'headline'),
              ('E10', 'supports_claim', 'material', 'headline'), ('E11', 'supports_claim', 'minor', 'auxiliary'), ('E12', 'weakens_claim', 'minor', 'sensitivity'),
              ('E13', 'weakens_claim', 'minor', 'subgroup'), ('E14', 'weakens_claim', 'minor', 'sensitivity'), ('E15', 'supports_claim', 'minor', 'sensitivity')]
    ev_map = {e['evidence_id']: e for e in evs}
    findings = [dict(finding_id=f'F{i+1}', claim_id=ev_map[eid]['claim_id'], evidence_ids=[eid], referenced_field='metric_value',
                     claimed_value=ev_map[eid]['metric_value'], claimed_operator='=', relationship=rel, materiality=mat, scope=sc)
                for i, (eid, rel, mat, sc) in enumerate(f_meta)]
    assertions = [dict(assertion_id=f'A_{e["evidence_id"]}', metric_family=e['metric_name'], quantity_role='executed_empirical_result',
                       origin='computed', value=e['metric_value'], referenced_field='metric_value', evidence_id=e['evidence_id'],
                       source_reference='verify_finding.py', entity_label=e['model_or_test_name']) for e in evs]
    assertions += [
        dict(assertion_id='A_REP_13_19', metric_family='proportion', quantity_role='paper_reported_result', origin='reported', value=round(13.0 / 19.0, 6), referenced_field='metric_value', source_reference='Main text Figure 2B', entity_label='Paper reported fraction of diseases reduced (13/19)'),
        dict(assertion_id='A_REP_T2D_FM', metric_family='f_stat', quantity_role='paper_reported_result', origin='reported', value=1.27256, referenced_field='metric_value', source_reference='SuppTable 4B', entity_label='Paper reported T2D matched PERMANOVA F'),
        dict(assertion_id='A_DER_T2D_RATIO', metric_family='ratio', quantity_role='derived_calculation', origin='derived', value=round(metrics['t2d_fm'] / metrics['t2d_fu'], 6), referenced_field='metric_value', source_evidence_ids=['E5', 'E4'], derivation_formula='ratio', source_reference='verify_finding.py', entity_label='T2D matched-to-unmatched PERMANOVA F ratio'),
    ]
    OUT_JSON.write_text(json.dumps(dict(schema_version='2.0', case_id='case_06', execution_status='ok', claims=claims, evidence_items=evs, findings=findings, numeric_assertions=assertions), indent=2))
    print(f'Wrote {OUT_JSON} successfully.', flush=True)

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
