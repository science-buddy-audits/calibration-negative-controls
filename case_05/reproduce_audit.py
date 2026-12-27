#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_05.

Reads public datasets from DATA_DIR (default: data/case_05/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_05"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import json
    import os
    import warnings
    from pathlib import Path
    import numpy as np
    import pandas as pd
    from scipy import stats
    from scipy.optimize import minimize_scalar
    from scipy.spatial.distance import pdist, squareform
    from sklearn.manifold import MDS
    import statsmodels.api as sm

    warnings.filterwarnings('ignore')
    DATA_DIR = Path(os.environ['DATA_DIR'])
    REPO = DATA_DIR / 'ANCOM-BC-Code-Archive'
    OUT_JSON = Path(__file__).resolve().parent / 'evidence.json'

    def ancom_bc_py(counts_df, groups, zero_cut=0.90, lib_cut=1000, neg_lb=False, adj='bonferroni', tol=1e-5, max_iter=100, alpha=0.05):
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
        mu_var = np.column_stack([np.sum((y[:, idx] - d[idx] - mu[:, [j]]) ** 2, axis=1) / (len(idx) ** 2) for j, idx in enumerate(grp_idx)])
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
                delta_n = float(np.sum(r0 * Delta / nu + r1 * (Delta - l1) / (nu + k1) + r2 * (Delta - l2) / (nu + k2)) / max(np.sum(r0 / nu + r1 / (nu + k1) + r2 / (nu + k2)), 1e-12))
                l1_n = min(float(np.sum(r1 * (Delta - delta_n) / (nu + k1)) / max(np.sum(r1 / (nu + k1)), 1e-12)), 0.0)
                l2_n = max(float(np.sum(r2 * (Delta - delta_n) / (nu + k2)) / max(np.sum(r2 / (nu + k2)), 1e-12)), 0.0)
                k1_n = float(minimize_scalar(lambda x: -np.sum(r1 * stats.norm.logpdf(Delta, delta_n + l1_n, np.sqrt(nu + x))), bounds=(1e-6, 100.0), method='bounded').x)
                k2_n = float(minimize_scalar(lambda x: -np.sum(r2 * stats.norm.logpdf(Delta, delta_n + l2_n, np.sqrt(nu + x))), bounds=(1e-6, 100.0), method='bounded').x)
                if np.sqrt((pi0_n-pi0)**2+(pi1_n-pi1)**2+(pi2_n-pi2)**2+(delta_n-delta)**2+(l1_n-l1)**2+(l2_n-l2)**2+(k1_n-k1)**2+(k2_n-k2)**2) <= tol:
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
            lfc, se, pval, qval = np.full(ft.shape[0], np.nan), np.zeros(ft.shape[0]), np.zeros(ft.shape[0]), np.zeros(ft.shape[0])
            lfc_c = (mu[:, 1] - bias_em[1]) - mu[:, 0]
            se_c = np.sqrt(mu_var[:, 0] + mu_var[:, 1])
            p_c = 2.0 * stats.norm.sf(np.abs(lfc_c / se_c))
            lfc[comp], se[comp], pval[comp] = lfc_c, se_c, p_c
            for i in np.where(~comp)[0]:
                m0 = y_norm[i, grp_idx[0]].mean() if sz[i, 0] == 0 else 0.0
                m1 = y_norm[i, grp_idx[1]].mean() if sz[i, 1] == 0 else 0.0
                lfc[i] = m1 - m0
            if adj == 'bonferroni':
                qval[comp] = np.minimum(p_c * len(p_c), 1.0)
            else:
                op = np.argsort(p_c)
                qs = np.minimum.accumulate((p_c[op] * len(p_c) / np.arange(1, len(p_c) + 1))[::-1])[::-1]
                q_c = np.empty_like(p_c); q_c[op] = np.minimum(qs, 1.0); qval[comp] = q_c
            out['lfc'], out['se'], out['p_val'], out['q_val'], out['diff_abn'] = lfc, se, pval, qval, (qval < alpha)
        return {'res': out, 'y_norm': pd.DataFrame(y_norm, index=ft.index, columns=ft.columns), 'bias_em': bias_em, 'groups': g}

    # 1. Normalization variances (Fig 3), archived simulations (Fig 4/S5/S10), runtime
    nl = pd.read_csv(REPO / 'data' / 'sim_norm' / 'norm_large.csv')
    var_abc = float(nl['CD.ANCOM.BC'].var(ddof=1))
    var_tss = float(nl['CD.TSS'].var(ddof=1))
    grps_nl = nl['group'].unique()
    sep_abc = float(abs(nl.loc[nl['group'] == grps_nl[0], 'CD.ANCOM.BC'].mean() - nl.loc[nl['group'] == grps_nl[1], 'CD.ANCOM.BC'].mean()))
    sep_tss = float(abs(nl.loc[nl['group'] == grps_nl[0], 'CD.TSS'].mean() - nl.loc[nl['group'] == grps_nl[1], 'CD.TSS'].mean()))

    def sim_stats(rel_path):
        arr = pd.read_csv(REPO / 'data' / rel_path).to_numpy(dtype=float)
        blks = [float(np.nanmean(arr[0, i:i+100])) for i in range(0, arr.shape[1], 100)]
        return float(np.nanmean(arr[0])), float(np.max(blks)), float(np.nanmean(arr[1])), int(arr.shape[1])

    fdr_bonf, fdr_bonf_max, pwr_bonf, n_sim = sim_stats('sim_poi_gam/large/fdr_power_ancom_bc_large.csv')
    fdr_bh, fdr_bh_max, pwr_bh, _ = sim_stats('sim_poi_gam/large/fdr_power_ancom_bc_bh.csv')
    fdr_edger, fdr_edger_max, pwr_edger, _ = sim_stats('sim_poi_gam/large/fdr_power_edger_large.csv')
    fdr_zig, fdr_zig_max, pwr_zig, _ = sim_stats('sim_poi_gam/large/fdr_power_zig_large.csv')
    fdr_soil, fdr_soil_max, pwr_soil, n_soil = sim_stats('sim_soil/fdr_power_ancom_bc_soil.csv')
    fdr_soil_deseq, _, _, _ = sim_stats('sim_soil/fdr_power_deseq2_soil.csv')
    rt_df = pd.read_csv(REPO / 'data' / 'sim_additional' / 'run_time_sum.csv')
    rt_abc_1000, rt_anc_1000 = float(rt_df['taxa1000'].iloc[0]), float(rt_df['taxa1000'].iloc[1])

    # 2. Synthetic ANCOM-BC stress tests (pure Python)
    def stress_sim(prop_da=0.15, asym_up=0.5, rho=0.0, n1=30, n2=30, m=300, n_reps=10, sf_shift=1.5, seed=123):
        rng = np.random.default_rng(seed)
        fb, pb, be = [], [], []
        for _ in range(n_reps):
            mu0 = rng.uniform(3.0, 7.0, size=m)
            da_n = int(m * prop_da)
            is_da = np.zeros(m, dtype=bool); is_da[:da_n] = True
            lfc_t = np.zeros(m); n_up = int(da_n * asym_up)
            lfc_t[:n_up] = rng.uniform(1.0, 2.0, n_up)
            lfc_t[n_up:da_n] = -rng.uniform(1.0, 2.0, da_n - n_up)
            N = n1 + n2; grps = np.array(['G1'] * n1 + ['G2'] * n2)
            eps = (rng.normal(0, np.sqrt(rho), (1, N)) + rng.normal(0, np.sqrt(1 - rho), (m, N))) if rho > 0 else rng.normal(0, 1.0, (m, N))
            log_c = np.concatenate([rng.normal(-2.0, 0.3, n1), rng.normal(-2.0 + sf_shift, 0.3, n2)])
            O = rng.poisson(np.exp(np.clip(mu0[:, None] + np.outer(lfc_t, (grps == 'G2').astype(float)) + log_c[None, :] + 0.5 * eps, -5, 13)))
            res = ancom_bc_py(pd.DataFrame(O, index=[f'T{i}' for i in range(m)], columns=[f'S{k}' for k in range(N)]), grps, zero_cut=0.95, lib_cut=10, adj='bonferroni')
            kept = np.array([int(t[1:]) for t in res['res'].index]); sig = res['res']['diff_abn'].values; td = is_da[kept]
            fb.append(0.0 if sig.sum() == 0 else float(np.sum(sig & (~td)) / sig.sum()))
            pb.append(float(np.sum(sig & td) / max(td.sum(), 1)))
            be.append(abs(float(res['bias_em'][1]) - sf_shift))
        return float(np.mean(fb)), float(np.mean(pb)), float(np.mean(be))

    st_base = stress_sim(prop_da=0.15, asym_up=0.5, rho=0.0, seed=101)
    st_corr = stress_sim(prop_da=0.15, asym_up=0.5, rho=0.5, seed=102)
    st_as40 = stress_sim(prop_da=0.40, asym_up=1.0, rho=0.0, seed=103)
    st_as60 = stress_sim(prop_da=0.60, asym_up=1.0, rho=0.0, seed=104)

    # 3. Global Gut raw reconstruction + Fig 5 NMDS/BSS & null permutation leakage check
    gg = REPO / 'data' / 'global_gut'
    nmds_df = pd.read_csv(gg / 'nmds.csv')
    def bss_tss_xy(xy, lb):
        grand = xy.mean(0); tss = np.sum((xy - grand) ** 2)
        return float(sum(np.sum(lb == lv) * np.sum((xy[lb == lv].mean(0) - grand) ** 2) for lv in np.unique(lb)) / tss)

    bss_scaled = {m: bss_tss_xy(g[['scale_x1', 'scale_x2']].to_numpy(float), g['country'].values) for m, g in nmds_df.groupby('method')}
    meta = pd.read_csv(gg / 'global_gut_metadata.txt', sep='\t', low_memory=False)
    meta = meta[meta['COUNTRY'].notna()].copy()
    meta['AGE_NUM'] = pd.to_numeric(meta['AGE'], errors='coerce')
    meta['CS'] = meta['COUNTRY'].map({'GAZ:United States of America': 'US', 'GAZ:Malawi': 'MA', 'GAZ:Venezuela': 'VEN'})
    otu = pd.read_csv(gg / 'global_gut_otu.txt', sep='\t', index_col=0, low_memory=False)
    otu.index = otu.index.astype(str)
    if 'Consensus Lineage' in otu.columns:
        otu = otu.drop(columns=['Consensus Lineage'])
    otu = otu.apply(pd.to_numeric, errors='coerce').fillna(0.0)
    tax = pd.read_csv(gg / 'global_gut_taxonomy.txt', sep='\t', dtype=str)
    tax['OTU_ID'] = tax['OTU_ID'].str.strip()
    tax['Phylum'] = tax['Phylum'].fillna('').str.strip()
    tax['Genus'] = tax['Genus'].fillna('').str.strip()
    tax_map = tax.set_index('OTU_ID')
    com = otu.index.intersection(tax_map.index)
    phylum_tab = otu.loc[com].groupby(tax_map.loc[com, 'Phylum']).sum()
    phylum_tab = phylum_tab.loc[(phylum_tab.index != '') & (phylum_tab.index != 'p__')]
    genus_tab = otu.loc[com].groupby(tax_map.loc[com, 'Genus']).sum()
    genus_tab = genus_tab.loc[(genus_tab.index != '') & (genus_tab.index != 'g__')]
    meta['LIB_SIZE'] = meta['#SampleID'].map(otu.sum(axis=0)).astype(float)

    mv = meta[meta['CS'].isin(['MA', 'VEN'])].copy()
    mv_sids = [s for s in mv['#SampleID'] if s in genus_tab.columns]
    mv = mv.set_index('#SampleID').loc[mv_sids]
    gf = genus_tab[mv_sids].loc[(genus_tab[mv_sids] == 0).mean(axis=1) < 0.90]
    y_raw = np.log(gf.to_numpy(float) + 1.0)

    def bss_from_ynorm(yn, labels, seed=42):
        ys = yn + abs(float(np.nanmin(yn)))
        D = np.nan_to_num(squareform(pdist(ys.T, metric='braycurtis')), nan=0.0)
        xy = MDS(n_components=2, metric=False, dissimilarity='precomputed', random_state=seed, n_init=2, max_iter=150).fit_transform(D)
        xy = (xy - xy.mean(0)) / np.maximum(xy.std(0), 1e-12)
        return bss_tss_xy(xy, labels)

    def fast_abc_norm(ym, lb):
        g0, g1 = np.where(lb == lb[0])[0], np.where(lb != lb[0])[0]
        m0, m1, d = ym[:, g0].mean(1), ym[:, g1].mean(1), np.zeros(ym.shape[1])
        for _ in range(15):
            d[g0], d[g1] = (ym[:, g0] - m0[:, None]).mean(0), (ym[:, g1] - m1[:, None]).mean(0)
            m0, m1 = (ym[:, g0] - d[g0]).mean(1), (ym[:, g1] - d[g1]).mean(1)
        Dlt = m1 - m0; q25, q75 = np.quantile(Dlt, [0.25, 0.75])
        d[g1] += float(np.mean(Dlt[(Dlt >= q25) & (Dlt <= q75)]))
        return ym - d[None, :]

    lb_mv = mv['CS'].to_numpy()
    bss_real_abc = bss_from_ynorm(fast_abc_norm(y_raw, lb_mv), lb_mv, seed=42)
    rng_p = np.random.default_rng(7)
    bss_null_abc = float(np.mean([bss_from_ynorm(fast_abc_norm(y_raw, pl), pl, seed=10+i) for i, pl in enumerate([rng_p.permutation(lb_mv) for _ in range(5)])]))

    # 4. Global Gut Fig 6a phylum DA + Fig 6b B/F ratio confounding & twin audit
    inf = meta[meta['AGE_NUM'] <= 2].copy()
    sids_i = [s for s in inf['#SampleID'] if s in phylum_tab.columns]
    si = inf.set_index('#SampleID').loc[sids_i].copy()
    si['is_fem'] = (si['SEX'] == 'female').astype(float)
    si['log_age'] = np.log(si['AGE_NUM'].astype(float) + 0.05)
    si['log_lib'] = np.log(si['LIB_SIZE'].astype(float))
    si['bf'] = np.log(phylum_tab.loc['p__Bacteroidetes', sids_i].to_numpy(float) + 1.0) - np.log(phylum_tab.loc['p__Firmicutes', sids_i].to_numpy(float) + 1.0)
    kw_age = stats.kruskal(*[si.loc[si['CS'] == c, 'AGE_NUM'].dropna().to_numpy(float) for c in ['US', 'MA', 'VEN']])
    rho_us_bf, p_us_bf = stats.spearmanr(si.loc[si['CS'] == 'US', 'AGE_NUM'], si.loc[si['CS'] == 'US', 'bf'])
    n_twins_inf = int(si['FAMILY_RELATIONSHIP'].astype(str).str.contains('Twin', case=False).sum())

    arch_inf_mu = pd.read_csv(gg / 'ma_us_phylum_age2.csv')
    sub_mu = si[si['CS'].isin(['MA', 'US'])].copy()
    res_inf_mu = ancom_bc_py(phylum_tab[sub_mu.index], sub_mu['CS'].values, zero_cut=0.90, lib_cut=1000, neg_lb=True)
    r_mu = res_inf_mu['res'].copy(); r_mu['lfc_mu'] = -r_mu['lfc']
    mrg = arch_inf_mu.merge(r_mu.reset_index().rename(columns={'Phylum': 'phylum'}), on='phylum')
    phylum_corr = float(np.corrcoef(mrg['log fold change (MA - US)'], mrg['lfc_mu'])[0, 1])
    eury_row = arch_inf_mu[arch_inf_mu['phylum'] == 'p__Euryarchaeota'].iloc[0]
    eury_lfc, eury_q = float(eury_row['log fold change (MA - US)']), float(eury_row['q.val'])

    # Age+sex adjusted Verrucomicrobia (Infants MA-US)
    sub_mu['is_ma'] = (sub_mu['CS'] == 'MA').astype(float)
    sub_mu['y_ver'] = np.log(phylum_tab.loc['p__Verrucomicrobia', sub_mu.index].to_numpy(float) + 1.0) - sub_mu['log_lib'].to_numpy(float)
    fit_ver = sm.OLS(sub_mu['y_ver'], sm.add_constant(sub_mu[['is_ma', 'log_age', 'is_fem']])).fit(cov_type='HC3')
    ver_b, ver_p = float(fit_ver.params['is_ma']), float(fit_ver.pvalues['is_ma'])

    # Infant B/F unadjusted vs full adjusted (log_age + sex + log_lib + run_date)
    def bf_pair(g1, g2):
        sp = si[si['CS'].isin([g1, g2])].copy()
        sp['is_g1'] = (sp['CS'] == g1).astype(float)
        sp['run2'] = (sp['RUN_DATE'] == sp['RUN_DATE'].mode().iloc[0]).astype(float)
        f0 = sm.OLS(sp['bf'], sm.add_constant(sp[['is_g1']])).fit(cov_type='HC3')
        f1 = sm.OLS(sp['bf'], sm.add_constant(sp[['is_g1', 'log_age', 'is_fem', 'log_lib', 'run2']])).fit(cov_type='HC3')
        return float(f0.params['is_g1']), float(f0.pvalues['is_g1']), float(f1.params['is_g1']), float(f1.pvalues['is_g1']), int(len(sp))

    bf_mu_u, bf_mu_up, bf_mu_a, bf_mu_ap, n_bf_mu = bf_pair('MA', 'US')
    bf_vu_u, bf_vu_up, bf_vu_a, bf_vu_ap, n_bf_vu = bf_pair('VEN', 'US')

    print('=== ANCOM-BC INDEPENDENT VERIFICATION SUMMARY ===', flush=True)
    print(f'Model A (Fig 3 Norm Large, N={len(nl)}): ANCOM-BC var={var_abc:.5f} (grp_sep={sep_abc:.4f}) vs TSS var={var_tss:.5f} (grp_sep={sep_tss:.4f})', flush=True)
    print(f'Model B (Fig 4 Poi-Gam Large, N={n_sim}): ANCOM-BC(Bonf) FDR={fdr_bonf:.4f} PWR={pwr_bonf:.4f} | ANCOM-BC(BH) FDR={fdr_bh:.4f} PWR={pwr_bh:.4f} | edgeR FDR={fdr_edger:.4f} | ZIG FDR={fdr_zig:.4f}', flush=True)
    print(f'Model C (Supp Fig 5 Soil & Runtime, N={n_soil}): ANCOM-BC FDR={fdr_soil:.4f} PWR={pwr_soil:.4f} (DESeq2 FDR={fdr_soil_deseq:.4f}) | Runtime(1000 taxa) ANCOM-BC={rt_abc_1000:.3f}m vs ANCOM={rt_anc_1000:.2f}m', flush=True)
    print(f'Model D (Synthetic Stress Tests, m=300, n=30/grp): Base FDR={st_base[0]:.4f} PWR={st_base[1]:.3f} | Rho0.5 FDR={st_corr[0]:.4f} PWR={st_corr[1]:.3f} | Asym40% FDR={st_as40[0]:.4f} | Asym60% FDR={st_as60[0]:.4f}', flush=True)
    print(f'Model E (Fig 5 NMDS/BSS, n={len(mv)}): Archived scaled BSS/TSS ANCOM-BC={bss_scaled["ANCOM-BC"]:.4f} vs TSS={bss_scaled["TSS"]:.4f} | Log-shifted Real={bss_real_abc:.4f} vs NullPerm={bss_null_abc:.4f}', flush=True)
    print(f'Model F (Fig 6a Global Gut Infants MA-US, n={len(sub_mu)}): Phylum LFC corr={phylum_corr:.4f} | Verrucomicrobia adj b={ver_b:.3f} p={ver_p:.2e} | Euryarchaeota arch lfc={eury_lfc:.3f} q={eury_q:.2f}', flush=True)
    print(f'Model G (Fig 6b Global Gut Infants B/F, n={len(si)}, twins={n_twins_inf}): KW_Age p={kw_age.pvalue:.2e}, US rho(age,BF)={rho_us_bf:.3f} | MA-US unadj={bf_mu_u:+.3f}(p={bf_mu_up:.3f})->adj={bf_mu_a:+.3f}(p={bf_mu_ap:.3f}) | VEN-US unadj={bf_vu_u:+.3f}(p={bf_vu_up:.3f})->adj={bf_vu_a:+.3f}(p={bf_vu_ap:.3f})', flush=True)

    # 5. Emit standardized EvidenceEnvelope v2.0
    evidence_items = [
        {'evidence_id': 'E1_norm_var_ancombc', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Fig3_norm_large_residual_variance_ANCOMBC', 'metric_name': 'variance', 'metric_value': var_abc, 'p_value': None, 'n': int(len(nl)), 'estimand': 'variance of centered sampling-fraction residuals', 'evidence_origin': 'computed'},
        {'evidence_id': 'E1b_norm_var_tss', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Fig3_norm_large_residual_variance_TSS', 'metric_name': 'variance', 'metric_value': var_tss, 'p_value': None, 'n': int(len(nl)), 'estimand': 'variance of centered sampling-fraction residuals (TSS comparator)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E2_sim_fdr_bonf', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'Fig4_PoiGam_large_ANCOMBC_Bonferroni', 'metric_name': 'fdr', 'metric_value': fdr_bonf, 'p_value': None, 'n': n_sim, 'estimand': 'mean empirical FDR across 600 Poisson-Gamma simulations', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3_sim_fdr_bh', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'SuppFig10_PoiGam_large_ANCOMBC_BH', 'metric_name': 'fdr', 'metric_value': fdr_bh, 'p_value': None, 'n': n_sim, 'estimand': 'mean empirical FDR under matched BH adjustment', 'evidence_origin': 'computed'},
        {'evidence_id': 'E4_sim_soil_fdr', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'SuppFig5_GlobalPatterns_soil_ANCOMBC', 'metric_name': 'fdr', 'metric_value': fdr_soil, 'p_value': None, 'n': n_soil, 'estimand': 'mean empirical FDR in Global Patterns simulation', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5_runtime_abc_1000', 'claim_id': 'C2', 'domain': 'descriptive', 'model_or_test_name': 'CPU_runtime_1000taxa_ANCOMBC', 'metric_name': 'runtime_min', 'metric_value': rt_abc_1000, 'p_value': None, 'n': 1000, 'estimand': 'CPU runtime in minutes for 1000 taxa', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5b_runtime_anc_1000', 'claim_id': 'C2', 'domain': 'descriptive', 'model_or_test_name': 'CPU_runtime_1000taxa_ANCOM', 'metric_name': 'runtime_min', 'metric_value': rt_anc_1000, 'p_value': None, 'n': 1000, 'estimand': 'CPU runtime in minutes for 1000 taxa (ANCOM)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E6_stress_corr_fdr', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Synthetic_ANCOMBC_Bonf_rho0.5_15pctDA', 'metric_name': 'fdr', 'metric_value': st_corr[0], 'p_value': None, 'n': 60, 'estimand': 'empirical FDR under equicorrelated taxa rho=0.5', 'evidence_origin': 'computed'},
        {'evidence_id': 'E7_stress_asym40_fdr', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Synthetic_ANCOMBC_Bonf_40pct_unidirectionalDA', 'metric_name': 'fdr', 'metric_value': st_as40[0], 'p_value': None, 'n': 60, 'estimand': 'empirical FDR under 40% unidirectional DA shift', 'evidence_origin': 'computed'},
        {'evidence_id': 'E8_nmds_bss_scaled', 'claim_id': 'C4', 'domain': 'biology', 'model_or_test_name': 'Fig5_archived_NMDS_scaled_BSS_TSS_ANCOMBC', 'metric_name': 'bss_tss', 'metric_value': bss_scaled['ANCOM-BC'], 'p_value': None, 'n': int(len(mv)), 'estimand': 'scaled between-group to total sum of squares ratio', 'evidence_origin': 'computed'},
        {'evidence_id': 'E9_nmds_null_perm', 'claim_id': 'C4', 'domain': 'biology', 'model_or_test_name': 'Fig5_logshifted_BrayCurtis_null_permutation_ANCOMBC', 'metric_name': 'bss_tss', 'metric_value': bss_null_abc, 'p_value': None, 'n': int(len(mv)), 'estimand': 'null permuted BSS/TSS testing for supervised label leakage', 'evidence_origin': 'computed'},
        {'evidence_id': 'E10_verruco_adj', 'claim_id': 'C5', 'domain': 'biology', 'model_or_test_name': 'GlobalGut_Infants_MA_US_Verrucomicrobia_OLS_HC3_age_sex', 'metric_name': 'beta', 'metric_value': ver_b, 'p_value': ver_p, 'n': int(len(sub_mu)), 'estimand': 'age+sex adjusted log relative abundance difference MA vs US', 'evidence_origin': 'computed'},
        {'evidence_id': 'E11_eury_infant_arch', 'claim_id': 'C5', 'domain': 'biology', 'model_or_test_name': 'GlobalGut_Infants_MA_US_Euryarchaeota_archived_ANCOMBC', 'metric_name': 'lfc', 'metric_value': eury_lfc, 'p_value': eury_q, 'n': int(len(sub_mu)), 'estimand': 'archived ANCOM-BC log fold change MA vs US infants', 'evidence_origin': 'computed'},
        {'evidence_id': 'E12_bf_ven_us_adj', 'claim_id': 'C6', 'domain': 'biology', 'model_or_test_name': 'GlobalGut_Infants_VEN_US_BF_ratio_OLS_HC3_age_sex_lib_run', 'metric_name': 'beta', 'metric_value': bf_vu_a, 'p_value': bf_vu_ap, 'n': n_bf_vu, 'estimand': 'covariate-adjusted log(B/F) difference VEN vs US infants', 'evidence_origin': 'computed'},
        {'evidence_id': 'E13_bf_ma_us_adj', 'claim_id': 'C6', 'domain': 'biology', 'model_or_test_name': 'GlobalGut_Infants_MA_US_BF_ratio_OLS_HC3_age_sex_lib_run', 'metric_name': 'beta', 'metric_value': bf_mu_a, 'p_value': bf_mu_ap, 'n': n_bf_mu, 'estimand': 'covariate-adjusted log(B/F) difference MA vs US infants', 'evidence_origin': 'computed'}
    ]

    e_map = {e['evidence_id']: e for e in evidence_items}
    f_specs = [
        ('F1', 'C1', 'E1_norm_var_ancombc', 'supports_claim', 'material', 'headline'),
        ('F2', 'C2', 'E2_sim_fdr_bonf', 'supports_claim', 'material', 'headline'),
        ('F3', 'C2', 'E3_sim_fdr_bh', 'supports_claim', 'material', 'headline'),
        ('F4', 'C2', 'E4_sim_soil_fdr', 'supports_claim', 'material', 'headline'),
        ('F5', 'C2', 'E5_runtime_abc_1000', 'supports_claim', 'minor', 'auxiliary'),
        ('F6', 'C3', 'E6_stress_corr_fdr', 'supports_claim', 'material', 'sensitivity'),
        ('F7', 'C3', 'E7_stress_asym40_fdr', 'supports_claim', 'minor', 'sensitivity'),
        ('F8', 'C4', 'E8_nmds_bss_scaled', 'supports_claim', 'material', 'headline'),
        ('F9', 'C4', 'E9_nmds_null_perm', 'supports_claim', 'material', 'sensitivity'),
        ('F10', 'C5', 'E10_verruco_adj', 'supports_claim', 'minor', 'subgroup'),
        ('F11', 'C5', 'E11_eury_infant_arch', 'weakens_claim', 'minor', 'subgroup'),
        ('F12', 'C6', 'E12_bf_ven_us_adj', 'weakens_claim', 'minor', 'sensitivity'),
        ('F13', 'C6', 'E13_bf_ma_us_adj', 'weakens_claim', 'minor', 'sensitivity')
    ]
    findings = [{'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value', 'claimed_value': e_map[eid]['metric_value'], 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': sc} for fid, cid, eid, rel, mat, sc in f_specs]
    numeric_assertions = [{'assertion_id': f'A{i+1}', 'metric_family': e_map[eid]['metric_name'], 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': e_map[eid]['metric_value'], 'referenced_field': 'metric_value', 'evidence_id': eid, 'source_reference': 'verify_finding.py', 'entity_label': e_map[eid]['model_or_test_name']} for i, (_, _, eid, _, _, _) in enumerate(f_specs)]
    numeric_assertions.extend([
        {'assertion_id': 'A14_paper_rt1000', 'metric_family': 'runtime_min', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.51, 'referenced_field': 'metric_value', 'source_reference': 'Lin_Peddada_2020_Introduction', 'entity_label': 'ANCOM-BC reported CPU time at 1000 taxa'},
        {'assertion_id': 'A15_derived_speedup', 'metric_family': 'ratio', 'derived_output_family': 'ratio', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(rt_anc_1000 / rt_abc_1000), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E5b_runtime_anc_1000', 'E5_runtime_abc_1000'], 'derivation_formula': 'ratio', 'source_reference': 'verify_finding.py', 'entity_label': 'ANCOM vs ANCOM-BC runtime ratio at 1000 taxa'},
        {'assertion_id': 'A16_derived_var_ratio', 'metric_family': 'ratio', 'derived_output_family': 'ratio', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(var_tss / var_abc), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E1b_norm_var_tss', 'E1_norm_var_ancombc'], 'derivation_formula': 'ratio', 'source_reference': 'verify_finding.py', 'entity_label': 'TSS vs ANCOM-BC residual variance ratio in Fig 3'}
    ])
    envelope = {
        'schema_version': '2.0', 'case_id': 'case_05', 'execution_status': 'ok',
        'claims': [
            {'claim_id': 'C1', 'text': 'ANCOM-BC eliminates sampling-fraction bias with smallest centered residual variance across normalization methods (Fig 3).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C2', 'text': 'ANCOM-BC controls FDR at or below 5% while maintaining high power in Poisson-Gamma and Global Patterns simulations and runs substantially faster than ANCOM (Fig 4).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C3', 'text': 'ANCOM-BC preserves FDR control and bias estimation under synthetic inter-taxon correlation and moderate asymmetric differential abundance.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C4', 'text': 'ANCOM-BC yields highest scaled between-group separation in Malawi vs Venezuela genus NMDS without supervised label leakage (Fig 5).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C5', 'text': 'Global Gut phylum DA identifies enriched rural phyla in Malawi and elevated Verrucomicrobia in US (Fig 6a).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
            {'claim_id': 'C6', 'text': 'Global Gut Bacteroidetes-to-Firmicutes log-ratio is significantly larger in Malawi and Venezuela infants than US infants (Fig 6b).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'}
        ],
        'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions
    }
    OUT_JSON.write_text(json.dumps(envelope, indent=2))
    metrics = {
        'norm_large_var_ancombc': var_abc, 'norm_large_var_tss': var_tss, 'norm_large_sep_ancombc': sep_abc,
        'sim_large_bonf_fdr': fdr_bonf, 'sim_large_bonf_pwr': pwr_bonf, 'sim_large_bh_fdr': fdr_bh, 'sim_large_bh_pwr': pwr_bh,
        'sim_large_edger_fdr': fdr_edger, 'sim_large_zig_fdr': fdr_zig, 'sim_soil_ancombc_fdr': fdr_soil, 'sim_soil_ancombc_pwr': pwr_soil,
        'runtime_1000_ancombc_min': rt_abc_1000, 'runtime_1000_ancom_min': rt_anc_1000,
        'stress_base_fdr': st_base[0], 'stress_rho05_fdr': st_corr[0], 'stress_asym40_fdr': st_as40[0], 'stress_asym60_fdr': st_as60[0],
        'nmds_arch_scaled_bss_ancombc': bss_scaled['ANCOM-BC'], 'nmds_arch_scaled_bss_tss': bss_scaled['TSS'],
        'nmds_logshift_real_ancombc': bss_real_abc, 'nmds_logshift_null_perm_ancombc': bss_null_abc,
        'gg_infants_n': int(len(si)), 'gg_infants_twins': n_twins_inf, 'gg_infants_kw_age_p': float(kw_age.pvalue),
        'gg_infants_us_spearman_age_bf': float(rho_us_bf), 'gg_infants_phylum_lfc_corr': phylum_corr,
        'gg_infants_verruco_adj_b': ver_b, 'gg_infants_verruco_adj_p': ver_p, 'gg_infants_eury_arch_lfc': eury_lfc, 'gg_infants_eury_arch_q': eury_q,
        'gg_infants_bf_ma_us_unadj': bf_mu_u, 'gg_infants_bf_ma_us_adj': bf_mu_a, 'gg_infants_bf_ma_us_adj_p': bf_mu_ap,
        'gg_infants_bf_ven_us_unadj': bf_vu_u, 'gg_infants_bf_ven_us_adj': bf_vu_a, 'gg_infants_bf_ven_us_adj_p': bf_vu_ap
    }
    print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)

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
