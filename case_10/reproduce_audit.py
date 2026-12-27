#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_10.

Reads public datasets from DATA_DIR (default: data/case_10/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "DATA_DIR",
    str(Path(__file__).resolve().parent.parent / "data" / "case_10"),
)

def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    if data_dir is not None:
        os.environ['DATA_DIR'] = str(Path(data_dir))
    # --- Begin verified audit computation ---
    import os, re, json, warnings
    from pathlib import Path
    import numpy as np
    import pandas as pd
    from scipy import stats
    from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
    from sklearn.preprocessing import OneHotEncoder, StandardScaler
    from sklearn.linear_model import Ridge, LogisticRegression
    from sklearn.model_selection import StratifiedGroupKFold, GroupKFold
    from sklearn.ensemble import RandomForestClassifier

    warnings.filterwarnings('ignore')
    DATA_DIR = Path(os.environ['DATA_DIR'])
    OUT_DIR = Path(__file__).resolve().parent

    def parse_genus(c):
        m = re.search(r'g__([^\.]+)$', c)
        return m.group(1) if m else c

    def parse_kingdom(c):
        m = re.search(r'^k__([^\.]+)', c)
        return m.group(1) if m else 'Unknown'

    def r2_multi(X, Y):
        Y2 = Y[:, None] if Y.ndim == 1 else Y
        P = Ridge(alpha=1e-6, fit_intercept=True).fit(X, Y2).predict(X).reshape(Y2.shape)
        ssr = ((Y2 - P) ** 2).sum(axis=0)
        sst = ((Y2 - Y2.mean(axis=0)) ** 2).sum(axis=0)
        return float(1.0 - ssr.sum() / sst.sum()), float(np.median(1.0 - ssr / sst))

    def eval_lr_cv(X, y_str, grp, mode='pat3'):
        rows = []
        for c in sorted(pd.Series(y_str).value_counts()[lambda s: s >= 20].index):
            yb = (y_str == c).astype(int)
            if mode == 'pat3':
                splits = list(StratifiedGroupKFold(n_splits=3).split(X, yb, grp))
            else:
                splits = [(tr, te) for tr, te in GroupKFold(n_splits=min(5, len(np.unique(grp)))).split(X, yb, grp) if yb[te].sum() >= 5 and yb[tr].sum() >= 5]
                if not splits:
                    continue
            yt_l, yp_l = [], []
            for tr, te in splits:
                sc = StandardScaler().fit(X[tr])
                clf = LogisticRegression(C=1.0, class_weight='balanced', max_iter=200).fit(sc.transform(X[tr]), yb[tr])
                yt_l.append(yb[te])
                yp_l.append(clf.predict_proba(sc.transform(X[te]))[:, 1])
            yt, yp = np.concatenate(yt_l), np.concatenate(yp_l)
            fpr, tpr, _ = roc_curve(yt, yp)
            j = int(np.argmax(tpr - fpr))
            rows.append({'cancer': c, 'auc': float(roc_auc_score(yt, yp)), 'ap': float(average_precision_score(yt, yp)), 'sens': float(tpr[j]), 'spec': float(1.0 - fpr[j])})
        df = pd.DataFrame(rows)
        pval = float(stats.wilcoxon(df['auc'].to_numpy() - 0.5, alternative='greater').pvalue) if len(df) >= 5 else float('nan')
        return df, pval

    print('=== CASE 10 VERIFICATION: GIHAWI ET AL. (2023) MBIO ===', flush=True)
    meta = pd.read_csv(DATA_DIR / 'poore_tcga' / 'Metadata-TCGA-Kraken-17625-Samples.csv', index_col=0)
    raw = pd.read_csv(DATA_DIR / 'poore_tcga' / 'Kraken-TCGA-Raw-Data-17625-Samples.csv', index_col=0)
    n_zero = int((raw.to_numpy() == 0).sum())
    n_nz = int(raw.size - n_zero)
    db_genera = set((DATA_DIR / 'Cancer_Microbiome_Reanalyzed' / 'Suppl_data_file_2_kdb20200816_allgenera.txt').read_text().split())
    g_to_k = {parse_genus(c): parse_kingdom(c) for c in raw.columns}
    raw_g = raw.copy()
    raw_g.columns = [parse_genus(c) for c in raw.columns]
    if raw_g.columns.duplicated().any():
        raw_g = raw_g.T.groupby(level=0).sum().T
    db_overlap = sum(1 for g in raw_g.columns if g in db_genera)
    print(f'Raw Matrix: shape={raw.shape}, zeros={n_zero} ({n_zero/raw.size*100:.2f}%), nonzeros={n_nz}, DB_overlap={db_overlap}/{raw_g.shape[1]} ({db_overlap/raw_g.shape[1]*100:.1f}%)', flush=True)

    # 1. TABLE 2 EXACT REPRODUCTION, DATABASE-PRESENCE SENSITIVITY & KINGDOM STRATIFICATION
    re_dfs, t2 = {}, {}
    for name, fn, drop_rna in [('BLCA', 'TableS8_BLCA.all.xlsx', False), ('HNSC', 'TableS9_HNSC_all.xlsx', False), ('BRCA', 'TableS10_BRCA_WGS.xlsx', True)]:
        d = pd.read_excel(DATA_DIR / 'Cancer_Microbiome_Reanalyzed' / fn, index_col=0)
        d.index = [str(x).strip().replace('*', '') for x in d.index]
        d.columns = [re.sub(r'^g_', '', str(c).strip()) for c in d.columns]
        if d.columns.duplicated().any():
            d = d.T.groupby(level=0).sum().T
        if drop_rna:
            d = d.loc[[i for i in d.index if meta.loc[i, 'experimental_strategy'] == 'WGS']]
        if 'Homo' in d.columns:
            d = d.drop(columns=['Homo'])
        re_dfs[name] = d
        inter = [g for g in d.columns if g in raw_g.columns]
        P = raw_g.loc[d.index, inter].to_numpy(dtype=np.float64)
        G = d[inter].to_numpy(dtype=np.float64)
        m10, m100 = (P >= 10), (P >= 100)
        n10, n100 = int(m10.sum()), int(m100.sum())
        ge10_10 = int((P[m10] >= 10 * G[m10]).sum())
        w50_10 = int(((P[m10] >= 0.5 * G[m10]) & (P[m10] <= 1.5 * G[m10])).sum())
        ge10_100 = int((P[m100] >= 10 * G[m100]).sum())
        w50_100 = int(((P[m100] >= 0.5 * G[m100]) & (P[m100] <= 1.5 * G[m100])).sum())
        wp = float(stats.wilcoxon(P.sum(axis=1), G.sum(axis=1), alternative='greater').pvalue)
        k_arr = np.array([g_to_k.get(g, 'Unknown') for g in inter])
        k_stats = {}
        for kd in ['Bacteria', 'Viruses', 'Archaea']:
            km = (k_arr == kd)
            if km.any():
                pk, gk = P[:, km], G[:, km]
                mk = pk >= 10
                if mk.any():
                    k_stats[kd] = {'n_pairs': int(mk.sum()), 'ge10x': float((pk[mk] >= 10 * gk[mk]).mean())}
        t2[name] = {'n_samples': len(d), 'n_inter': len(inter), 'n10': n10, 'ge10_10': ge10_10, 'rate10': ge10_10 / n10, 'w50_10': w50_10, 'w50_rate10': w50_10 / n10, 'n100': n100, 'ge10_100': ge10_100, 'rate100': ge10_100 / n100, 'w50_100': w50_100, 'wilcoxon_p': wp, 'by_kingdom': k_stats}
        print(f'Table2_{name}: N={len(d)}, inter={len(inter)}, >=10 pairs={n10}, >=10x={ge10_10} ({ge10_10/n10*100:.2f}%), within50={w50_10} ({w50_10/n10*100:.2f}%), >=100 >=10x={ge10_100}/{n100} ({ge10_100/n100*100:.2f}%), p={wp:.2e}', flush=True)
        print(f'  {name} by kingdom (>=10 reads): ' + ', '.join(f'{k}: {v["ge10x"]*100:.1f}% (n={v["n_pairs"]})' for k, v in k_stats.items()), flush=True)

    # Shared-in-DB sensitivity for BLCA (all Poore genera confirmed in KrakenUniq DB)
    blca_db_cols = [g for g in raw_g.columns if g in db_genera]
    P_bdb = raw_g.loc[re_dfs['BLCA'].index, blca_db_cols].to_numpy(dtype=np.float64)
    G_bdb = re_dfs['BLCA'].reindex(columns=blca_db_cols, fill_value=0).to_numpy(dtype=np.float64)
    m_bdb = P_bdb >= 10
    blca_db_n = int(m_bdb.sum())
    blca_db_rate = float((P_bdb[m_bdb] >= 10 * G_bdb[m_bdb]).mean())
    blca_db_p = float(stats.wilcoxon(P_bdb.sum(axis=1), G_bdb.sum(axis=1), alternative='greater').pvalue)
    s2707_strep_p, s2707_wad_p = int(raw_g.loc['s2707', 'Streptococcus']), int(raw_g.loc['s2707', 'Waddlia'])
    s2707_strep_g = int(re_dfs['BLCA'].loc['s2707', 'Streptococcus']) if 'Streptococcus' in re_dfs['BLCA'].columns else 0
    s2707_wad_g = int(re_dfs['BLCA'].loc['s2707', 'Waddlia']) if 'Waddlia' in re_dfs['BLCA'].columns else 0
    print(f'Table2_BLCA_SharedInDB1353: pairs>=10={blca_db_n}, >=10x={blca_db_rate*100:.2f}%, p={blca_db_p:.2e} | s2707 Strep {s2707_strep_p}->{s2707_strep_g}, Waddlia {s2707_wad_p}->{s2707_wad_g}', flush=True)

    # 2. LOAD REQUIRED COLUMNS FROM VOOM-SNM FULL MATRIX
    voom_path = DATA_DIR / 'poore_tcga' / 'Kraken-TCGA-Voom-SNM-Full-Data.csv'
    with open(voom_path) as f:
        vh = [c.strip().strip('"') for c in f.readline().strip().split(',')]
    v_idx = {c: i for i, c in enumerate(vh) if i > 0}
    nz_samp = (raw > 0).sum(axis=0)
    zero24_cols = [c for c in raw.columns[nz_samp < 50] if c in v_idx]
    zero34_cols = [c for c in raw.columns[nz_samp < 150] if c in v_idx]
    target_cols = [c for c in vh[1:] if parse_genus(c) in {'Thiorhodospira', 'Nitrospira'}]
    load_cols = sorted(set(zero34_cols + target_cols))
    voom_sub = pd.read_csv(voom_path, usecols=[0] + [v_idx[c] for c in load_cols], index_col=0)

    # 3. SINGLE-GENUS CHECKS (CLAIM C3 CAVEATS: NITROSPIRA/LUSC, THIORHODOSPIRA/KICH WGS, HEPANDENSOVIRUS/MULIKEVIRUS)
    pt = (meta['sample_type'] == 'Primary Tumor')
    nit_col = [c for c in target_cols if 'Nitrospira' in c][0]
    y_lusc = (meta.loc[pt, 'investigation'] == 'TCGA-LUSC').astype(int).to_numpy()
    nit_raw = raw.loc[pt, nit_col].to_numpy(dtype=np.float64)
    nit_lib = raw.loc[pt].sum(axis=1).to_numpy(dtype=np.float64)
    nit_cpm = np.log2((nit_raw + 0.5) / (nit_lib + 1.0) * 1e6)
    nit_voom = voom_sub.loc[pt, nit_col].to_numpy(dtype=np.float64)
    nit_raw_auc = float(roc_auc_score(y_lusc, nit_raw))
    nit_cpm_auc = float(roc_auc_score(y_lusc, nit_cpm))
    nit_voom_auc = float(roc_auc_score(y_lusc, nit_voom))
    nit_raw_p = float(stats.mannwhitneyu(nit_raw[y_lusc == 1], nit_raw[y_lusc == 0], alternative='greater').pvalue)
    nit_voom_p = float(stats.mannwhitneyu(nit_voom[y_lusc == 1], nit_voom[y_lusc == 0], alternative='greater').pvalue)
    print(f'Nitrospira_LUSC_PT: N_LUSC={int(y_lusc.sum())}/{len(y_lusc)}, Raw med={np.median(nit_raw[y_lusc==1]):.1f} vs {np.median(nit_raw[y_lusc==0]):.1f}, Raw_AUROC={nit_raw_auc:.4f} (p={nit_raw_p:.2e}), Log2CPM_AUROC={nit_cpm_auc:.4f}, VoomSNM_AUROC={nit_voom_auc:.4f} (p={nit_voom_p:.2e})', flush=True)

    thio_col = [c for c in target_cols if 'Thiorhodospira' in c][0]
    km = (meta['investigation'] == 'TCGA-KICH') & (meta['experimental_strategy'] == 'WGS') & meta['sample_type'].isin(['Primary Tumor', 'Solid Tissue Normal'])
    k_raw = raw.loc[km, thio_col].to_numpy()
    k_zero = (k_raw == 0)
    k_y = (meta.loc[km, 'sample_type'].to_numpy() == 'Primary Tumor').astype(int)[k_zero]
    k_lib = raw.loc[km].sum(axis=1).to_numpy(dtype=np.float64)[k_zero]
    k_voom0 = np.log2(0.5 / (k_lib + 1.0) * 1e6)
    k_voom = voom_sub.loc[km, thio_col].to_numpy(dtype=np.float64)[k_zero]
    k_v0_auc = float(max(roc_auc_score(k_y, k_voom0), 1.0 - roc_auc_score(k_y, k_voom0)))
    k_vt_auc = float(max(roc_auc_score(k_y, k_voom), 1.0 - roc_auc_score(k_y, k_voom)))
    k_v0_p = float(stats.mannwhitneyu(k_voom0[k_y == 1], k_voom0[k_y == 0], alternative='two-sided').pvalue)
    hep_zeros = int((raw[[c for c in raw.columns if 'Hepandensovirus' in c][0]] == 0).sum())
    mul_hnsc_nz = int((raw.loc[meta['investigation'] == 'TCGA-HNSC', [c for c in raw.columns if 'Mulikevirus' in c][0]] > 0).sum())
    print(f'Thiorhodospira_KICH_WGS_AllZero: N={len(k_y)} (PT={int(k_y.sum())}, STN={int((k_y==0).sum())}), PreSNM_voom0_AUROC={k_v0_auc:.4f} (p={k_v0_p:.2e}), VoomSNM_AUROC={k_vt_auc:.4f} | Hep_zeros={hep_zeros}/17625, Mul_HNSC_nz={mul_hnsc_nz}/906', flush=True)

    # 4. ALL-ZERO VOOM-SNM MATRIX DECOMPOSITION & MULTIVERSE CLASSIFIERS (CLAIM C2 & C4)
    z24_pt = (raw[zero24_cols].sum(axis=1) == 0) & pt
    idx_pt = raw.index[z24_pt]
    V24 = voom_sub.loc[idx_pt, zero24_cols].to_numpy(dtype=np.float64)
    U, s, _ = np.linalg.svd(V24 - V24.mean(axis=0), full_matrices=False)
    PC = U * s[None, :]
    ve = (s ** 2) / (s ** 2).sum()
    m_pt = meta.loc[idx_pt]
    lib_pt = raw.loc[idx_pt].sum(axis=1).to_numpy(dtype=np.float64)
    voom0_pt = np.log2(0.5 / (lib_pt + 1.0) * 1e6)[:, None]
    enc = OneHotEncoder(sparse_output=False, handle_unknown='ignore')
    X_bf = enc.fit_transform(m_pt[['data_submitting_center_label', 'experimental_strategy', 'platform', 'reference_genome', 'portion_is_ffpe', 'tissue_source_site_label']].fillna('NA').astype(str))
    X_dis = enc.fit_transform(m_pt[['investigation']].fillna('NA'))
    r2_pc1_v0, _ = r2_multi(voom0_pt, PC[:, :1])
    r2_pc2_bf, _ = r2_multi(X_bf, PC[:, 1:])
    r2_pc2_dis, _ = r2_multi(X_dis, PC[:, 1:])

    sb = ((m_pt['data_submitting_center_label'] == 'University of North Carolina') & (m_pt['experimental_strategy'] == 'RNA-Seq') & (m_pt['platform'] == 'Illumina HiSeq')).to_numpy()
    U_sb, s_sb, _ = np.linalg.svd(V24[sb] - V24[sb].mean(axis=0), full_matrices=False)
    PC_sb = U_sb * s_sb[None, :]
    X_tss_sb = enc.fit_transform(m_pt.loc[sb, ['tissue_source_site_label']].fillna('NA').astype(str))
    X_ffpe_sb = enc.fit_transform(m_pt.loc[sb, ['portion_is_ffpe']].fillna('NA').astype(str))
    r2_sb_tss, r2_sb_tss_med = r2_multi(X_tss_sb, PC_sb[:, 1:])
    r2_sb_vtf, _ = r2_multi(np.hstack([voom0_pt[sb], X_tss_sb, X_ffpe_sb]), PC_sb[:, 1:])
    print(f'V24_SVD: N={len(idx_pt)}, PC1_var={ve[0]:.6f}, PC2to24_var={ve[1:].sum():.6f} | PC1_R2(voom0)={r2_pc1_v0:.4f}, PC2to24_R2(6_batch)={r2_pc2_bf:.4f}, PC2to24_R2(disease)={r2_pc2_dis:.4f}', flush=True)
    print(f'V24_SingleBatch_UNC_RNASeq: N={int(sb.sum())}, PC2to24_R2(TSS)={r2_sb_tss:.4f} (med_col={r2_sb_tss_med:.4f}), PC2to24_R2(voom0+TSS+FFPE)={r2_sb_vtf:.4f}', flush=True)

    y_pt = m_pt['investigation'].to_numpy()
    g_pt = m_pt['case_uuid'].to_numpy()
    g_ctr = m_pt['data_submitting_center_label'].fillna('NA').to_numpy()
    z34_pt = (raw[zero34_cols].sum(axis=1) == 0) & pt
    idx34 = raw.index[z34_pt]
    V34 = voom_sub.loc[idx34, zero34_cols].to_numpy(dtype=np.float64)

    cv_res = {}
    for lbl, Xm, ym, gm, md in [
        ('M1_V24_AllZero_Pat3CV', V24, y_pt, g_pt, 'pat3'),
        ('M2_V34_AllZero_Pat3CV', V34, meta.loc[idx34, 'investigation'].to_numpy(), meta.loc[idx34, 'case_uuid'].to_numpy(), 'pat3'),
        ('M3_V24_PC2to24_Pat3CV', PC[:, 1:], y_pt, g_pt, 'pat3'),
        ('M4_Voom0_1D_Pat3CV', voom0_pt, y_pt, g_pt, 'pat3'),
        ('M5_SB_V24_Pat3CV', V24[sb], y_pt[sb], g_pt[sb], 'pat3'),
        ('M6_SB_PC2to24_Pat3CV', PC_sb[:, 1:], y_pt[sb], g_pt[sb], 'pat3'),
        ('M7_SB_PC1only_Pat3CV', PC_sb[:, :1], y_pt[sb], g_pt[sb], 'pat3'),
        ('M8_LCO_V24_CtrCV', V24, y_pt, g_ctr, 'ctr'),
        ('M9_LCO_PC2to24_CtrCV', PC[:, 1:], y_pt, g_ctr, 'ctr'),
    ]:
        df_c, pv = eval_lr_cv(Xm, ym, gm, md)
        cv_res[lbl] = {'K': len(df_c), 'N': len(Xm), 'med_auc': float(df_c['auc'].median()), 'med_ap': float(df_c['ap'].median()), 'med_sens': float(df_c['sens'].median()), 'med_spec': float(df_c['spec'].median()), 'p': pv}
        print(f'{lbl:24s}: K={len(df_c):2d}, N={len(Xm):5d}, med_AUROC={df_c["auc"].median():.4f}, med_AUPRC={df_c["ap"].median():.4f}, Youden_Sens={df_c["sens"].median():.3f}, Spec={df_c["spec"].median():.3f}, p={pv:.2e}', flush=True)

    # 5. GIHAWI RE-ANALYZED WGS COUNTS AUXILIARY CHECK (HNSC PT vs STN & SHARED HARVARD 3-CANCER)
    d_hn = re_dfs['HNSC']
    st_hn = meta.loc[d_hn.index, 'sample_type']
    m_hn = st_hn.isin(['Primary Tumor', 'Solid Tissue Normal']).to_numpy()
    y_hn = (st_hn[m_hn] == 'Primary Tumor').astype(int).to_numpy()
    g_hn = meta.loc[d_hn.index[m_hn], 'case_uuid'].to_numpy()
    inter_hn = [g for g in d_hn.columns if g in raw_g.columns]
    for tag, X_hn in [('Rean_HNSC_PT_vs_STN', np.log1p(d_hn.loc[m_hn].to_numpy(dtype=np.float64))), ('PooreRaw_HNSC_PT_vs_STN', np.log1p(raw_g.loc[d_hn.index[m_hn], inter_hn].to_numpy(dtype=np.float64)))]:
        yt_l, yp_l = [], []
        for tr, te in StratifiedGroupKFold(n_splits=3).split(X_hn, y_hn, g_hn):
            rf = RandomForestClassifier(n_estimators=100, max_depth=6, class_weight='balanced', random_state=42, n_jobs=1).fit(X_hn[tr], y_hn[tr])
            yt_l.append(y_hn[te]); yp_l.append(rf.predict_proba(X_hn[te])[:, 1])
        yt_h, yp_h = np.concatenate(yt_l), np.concatenate(yp_l)
        auc_h = float(roc_auc_score(yt_h, yp_h))
        p_h = float(stats.mannwhitneyu(yp_h[yt_h == 1], yp_h[yt_h == 0], alternative='greater').pvalue)
        cv_res[tag] = {'N': len(yt_h), 'auc': auc_h, 'p': p_h}
        print(f'{tag:24s}: N={len(yt_h)}, RF_Pat3CV_AUROC={auc_h:.4f}, p={p_h:.2e}', flush=True)

    # Shared Harvard + HG19_Broad_variant 3-cancer PT relative abundance
    pt_l = []
    for nm, d in re_dfs.items():
        pm = meta.loc[d.index, ['sample_type', 'data_submitting_center_label', 'reference_genome', 'case_uuid']].copy()
        pm['cancer'] = nm
        pm['re_tot'] = d.sum(axis=1)
        pt_l.append(pm[pm['sample_type'] == 'Primary Tumor'])
    sh = pd.concat(pt_l)
    sh = sh[(sh['data_submitting_center_label'] == 'Harvard Medical School') & (sh['reference_genome'] == 'HG19_Broad_variant')]
    all_g = sorted(set(re_dfs['BLCA'].columns) | set(re_dfs['HNSC'].columns) | set(re_dfs['BRCA'].columns))
    X_sh = np.vstack([re_dfs[sh.loc[i, 'cancer']].loc[i].reindex(all_g, fill_value=0).to_numpy(dtype=np.float64) for i in sh.index])
    X_sh_rel = np.log1p(X_sh / np.maximum(X_sh.sum(axis=1, keepdims=True), 1.0) * 1e4)
    harvard_aucs = {}
    for nm in ['BLCA', 'HNSC', 'BRCA']:
        yb = (sh['cancer'].to_numpy() == nm).astype(int)
        yt_l, yp_l = [], []
        for tr, te in StratifiedGroupKFold(n_splits=3).split(X_sh_rel, yb, sh['case_uuid'].to_numpy()):
            rf = RandomForestClassifier(n_estimators=100, max_depth=6, class_weight='balanced', random_state=42, n_jobs=1).fit(X_sh_rel[tr], yb[tr])
            yt_l.append(yb[te]); yp_l.append(rf.predict_proba(X_sh_rel[te])[:, 1])
        harvard_aucs[nm] = float(roc_auc_score(np.concatenate(yt_l), np.concatenate(yp_l)))
    harvard_med_tot = {k: float(v) for k, v in sh.groupby('cancer')['re_tot'].median().items()}
    print(f'Shared_Harvard_HG19_3Cancer_RelAbund (N={len(sh)}): RF_AUROCs={harvard_aucs}, med_total_reads={harvard_med_tot}', flush=True)

    # 6. EMIT STANDARDIZED EVIDENCE ENVELOPE v2.0 (results/evidence.json)
    def r6(x): return round(float(x), 6)
    claims = [
        {'claim_id': 'C1', 'text': 'Poore et al. raw Kraken microbial read counts are inflated by >=10-fold for >92% of non-zero sample/genus pairs (>=10 reads) across BLCA, HNSC, and BRCA WGS samples relative to two-pass CHM13-filtered complete-genome KrakenUniq re-analysis (Table 2).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C2', 'text': 'Voom-SNM normalization injects strong pan-cancer discriminating signals into a strictly all-zero raw count submatrix, yielding high cross-validated cancer classification accuracy even under patient-grouped and single-batch splits.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
        {'claim_id': 'C3', 'text': 'Single-genus prose examples: Nitrospira in LUSC shows no right-shift in raw counts, and Thiorhodospira in KICH WGS is artificially separated by Voom-SNM normalization.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
        {'claim_id': 'C4', 'text': 'Mechanism of all-zero Voom-SNM tagging (batch/TSS propagation into residual PC2..PC24) and tumor-vs-normal classification collapse in Gihawi et al. re-analyzed HNSC WGS counts.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
    ]
    evidence_items = [
        {'evidence_id': 'E1', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Table 2 BLCA WGS (>=10 reads, 760 shared genera)', 'metric_name': 'proportion', 'metric_value': r6(t2['BLCA']['rate10']), 'p_value': t2['BLCA']['wilcoxon_p'], 'n': t2['BLCA']['n10'], 'estimand': 'Proportion of BLCA sample/genus pairs (>=10 Poore reads) inflated >=10x vs Gihawi re-analysis', 'evidence_origin': 'computed'},
        {'evidence_id': 'E2', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Table 2 HNSC WGS (>=10 reads, 1070 shared genera)', 'metric_name': 'proportion', 'metric_value': r6(t2['HNSC']['rate10']), 'p_value': t2['HNSC']['wilcoxon_p'], 'n': t2['HNSC']['n10'], 'estimand': 'Proportion of HNSC sample/genus pairs (>=10 Poore reads) inflated >=10x vs Gihawi re-analysis', 'evidence_origin': 'computed'},
        {'evidence_id': 'E3', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Table 2 BRCA WGS (>=10 reads, 848 shared genera)', 'metric_name': 'proportion', 'metric_value': r6(t2['BRCA']['rate10']), 'p_value': t2['BRCA']['wilcoxon_p'], 'n': t2['BRCA']['n10'], 'estimand': 'Proportion of BRCA WGS sample/genus pairs (>=10 Poore reads) inflated >=10x vs Gihawi re-analysis', 'evidence_origin': 'computed'},
        {'evidence_id': 'E4', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'Table 2 BLCA WGS Sensitivity (all 1353 Poore genera verified in KrakenUniq DB)', 'metric_name': 'proportion', 'metric_value': r6(blca_db_rate), 'p_value': blca_db_p, 'n': blca_db_n, 'estimand': 'Proportion of BLCA DB-verified pairs (>=10 reads) inflated >=10x', 'evidence_origin': 'computed'},
        {'evidence_id': 'E5', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'All-Zero V24 Voom-SNM LogisticRegression PatGroup3CV (32 cancers)', 'metric_name': 'auc', 'metric_value': r6(cv_res['M1_V24_AllZero_Pat3CV']['med_auc']), 'p_value': cv_res['M1_V24_AllZero_Pat3CV']['p'], 'n': cv_res['M1_V24_AllZero_Pat3CV']['N'], 'estimand': 'Median 1-vs-all AUROC across 32 cancers from strictly all-zero raw matrix (24 genera)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E6', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'All-Zero V24 PC2..PC24 Residual Subspace LogisticRegression PatGroup3CV (32 cancers)', 'metric_name': 'auc', 'metric_value': r6(cv_res['M3_V24_PC2to24_Pat3CV']['med_auc']), 'p_value': cv_res['M3_V24_PC2to24_Pat3CV']['p'], 'n': cv_res['M3_V24_PC2to24_Pat3CV']['N'], 'estimand': 'Median 1-vs-all AUROC across 32 cancers using residual PC2..PC24 (0.05% variance)', 'evidence_origin': 'computed'},
        {'evidence_id': 'E7', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'SingleBatch UNC RNA-Seq HiSeq All-Zero V24 PC2..PC24 PatGroup3CV (28 cancers)', 'metric_name': 'auc', 'metric_value': r6(cv_res['M6_SB_PC2to24_Pat3CV']['med_auc']), 'p_value': cv_res['M6_SB_PC2to24_Pat3CV']['p'], 'n': cv_res['M6_SB_PC2to24_Pat3CV']['N'], 'estimand': 'Median 1-vs-all AUROC within homogeneous single technical batch', 'evidence_origin': 'computed'},
        {'evidence_id': 'E8', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'LeaveCenterOut All-Zero V24 PC2..PC24 LogisticRegression (24 cancers)', 'metric_name': 'auc', 'metric_value': r6(cv_res['M9_LCO_PC2to24_CtrCV']['med_auc']), 'p_value': cv_res['M9_LCO_PC2to24_CtrCV']['p'], 'n': cv_res['M9_LCO_PC2to24_CtrCV']['N'], 'estimand': 'Median 1-vs-all AUROC under leave-submitting-center-out CV', 'evidence_origin': 'computed'},
        {'evidence_id': 'E9', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Nitrospira LUSC Primary Tumor vs Other PT Raw Counts AUROC', 'metric_name': 'auc', 'metric_value': r6(nit_raw_auc), 'p_value': nit_raw_p, 'n': int(len(y_lusc)), 'estimand': 'Univariate AUROC of raw Poore Nitrospira counts separating LUSC PT from other PT', 'evidence_origin': 'computed'},
        {'evidence_id': 'E10', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Nitrospira LUSC Primary Tumor vs Other PT Voom-SNM AUROC', 'metric_name': 'auc', 'metric_value': r6(nit_voom_auc), 'p_value': nit_voom_p, 'n': int(len(y_lusc)), 'estimand': 'Univariate AUROC of Voom-SNM Nitrospira values separating LUSC PT from other PT', 'evidence_origin': 'computed'},
        {'evidence_id': 'E11', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Thiorhodospira KICH WGS All-Zero Pre-SNM voom0 Library-Size AUROC', 'metric_name': 'auc', 'metric_value': r6(k_v0_auc), 'p_value': k_v0_p, 'n': int(len(k_y)), 'estimand': 'Directional AUROC of pre-SNM voom0 (log2 library-size offset) separating KICH WGS PT vs STN on raw==0 samples', 'evidence_origin': 'computed'},
        {'evidence_id': 'E12', 'claim_id': 'C4', 'domain': 'ml', 'model_or_test_name': 'All-Zero V24 PC2..PC24 Ridge R2 from 6 Technical Batch Covariates', 'metric_name': 'r2', 'metric_value': r6(r2_pc2_bf), 'p_value': None, 'n': len(idx_pt), 'estimand': 'Global R2 of technical batch covariates explaining residual PC2..PC24 in V24', 'evidence_origin': 'computed'},
        {'evidence_id': 'E13', 'claim_id': 'C4', 'domain': 'ml', 'model_or_test_name': 'SingleBatch UNC RNA-Seq HiSeq V24 PC2..PC24 Ridge R2 from tissue_source_site_label', 'metric_name': 'r2', 'metric_value': r6(r2_sb_tss), 'p_value': None, 'n': int(sb.sum()), 'estimand': 'Global R2 of tissue_source_site_label explaining PC2..PC24 within homogeneous UNC RNA-Seq HiSeq batch', 'evidence_origin': 'computed'},
        {'evidence_id': 'E14', 'claim_id': 'C4', 'domain': 'ml', 'model_or_test_name': 'Gihawi Re-analyzed HNSC WGS PT vs STN RandomForest PatGroup3CV', 'metric_name': 'auc', 'metric_value': r6(cv_res['Rean_HNSC_PT_vs_STN']['auc']), 'p_value': cv_res['Rean_HNSC_PT_vs_STN']['p'], 'n': cv_res['Rean_HNSC_PT_vs_STN']['N'], 'estimand': 'Patient-grouped 3-fold CV RF AUROC distinguishing HNSC PT vs STN using two-pass re-analyzed counts', 'evidence_origin': 'computed'},
    ]
    findings_spec = [
        ('F1', 'C1', 'E1', 'supports_claim', 'material', 'headline'),
        ('F2', 'C1', 'E2', 'supports_claim', 'material', 'headline'),
        ('F3', 'C1', 'E3', 'supports_claim', 'material', 'headline'),
        ('F4', 'C1', 'E4', 'supports_claim', 'material', 'sensitivity'),
        ('F5', 'C2', 'E5', 'supports_claim', 'material', 'headline'),
        ('F6', 'C2', 'E6', 'supports_claim', 'material', 'headline'),
        ('F7', 'C2', 'E7', 'supports_claim', 'material', 'sensitivity'),
        ('F8', 'C2', 'E8', 'supports_claim', 'minor', 'sensitivity'),
        ('F9', 'C3', 'E9', 'refutes_claim', 'minor', 'subgroup'),
        ('F10', 'C3', 'E11', 'weakens_claim', 'minor', 'subgroup'),
        ('F11', 'C4', 'E12', 'supports_claim', 'material', 'auxiliary'),
        ('F12', 'C4', 'E13', 'supports_claim', 'minor', 'auxiliary'),
        ('F13', 'C4', 'E14', 'supports_claim', 'minor', 'auxiliary'),
    ]
    ev_map = {e['evidence_id']: e for e in evidence_items}
    findings = [{'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value', 'claimed_value': ev_map[eid]['metric_value'], 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': sc} for fid, cid, eid, rel, mat, sc in findings_spec]
    numeric_assertions = [
        {'assertion_id': f'A{i+1}', 'metric_family': e['metric_name'], 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': e['metric_value'], 'referenced_field': 'metric_value', 'evidence_id': e['evidence_id'], 'source_reference': 'verify_finding.py', 'entity_label': e['model_or_test_name']}
        for i, e in enumerate(evidence_items)
    ] + [
        {'assertion_id': 'A15', 'metric_family': 'proportion', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.985, 'referenced_field': 'metric_value', 'source_reference': 'Gihawi et al. (2023) mBio Table 2 BLCA >=10 reads', 'entity_label': 'Paper Table 2 BLCA >=10x inflation proportion'},
        {'assertion_id': 'A16', 'metric_family': 'proportion', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.929, 'referenced_field': 'metric_value', 'source_reference': 'Gihawi et al. (2023) mBio Table 2 HNSC >=10 reads', 'entity_label': 'Paper Table 2 HNSC >=10x inflation proportion'},
        {'assertion_id': 'A17', 'metric_family': 'proportion', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.979, 'referenced_field': 'metric_value', 'source_reference': 'Gihawi et al. (2023) mBio Table 2 BRCA >=10 reads', 'entity_label': 'Paper Table 2 BRCA >=10x inflation proportion'},
        {'assertion_id': 'A18', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': r6(nit_raw_auc - nit_voom_auc), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E9', 'E10'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'Nitrospira LUSC AUROC difference (Raw minus Voom-SNM)'},
    ]
    envelope = {'schema_version': '2.0', 'case_id': 'case_10', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions}
    (OUT_DIR / 'evidence.json').write_text(json.dumps(envelope, indent=2))
    proof_metrics = {
        'table2': {k: {m: v[m] for m in ['n_samples', 'n_inter', 'n10', 'ge10_10', 'rate10', 'w50_10', 'n100', 'ge10_100', 'rate100', 'wilcoxon_p', 'by_kingdom']} for k, v in t2.items()},
        'blca_db1353_rate10': blca_db_rate,
        's2707': {'strep_poore': s2707_strep_p, 'strep_gihawi': s2707_strep_g, 'waddlia_poore': s2707_wad_p, 'waddlia_gihawi': s2707_wad_g},
        'nitrospira_lusc': {'raw_auc': nit_raw_auc, 'cpm_auc': nit_cpm_auc, 'voom_auc': nit_voom_auc, 'raw_p': nit_raw_p},
        'kich_wgs_thiorhodospira_zero': {'n': int(len(k_y)), 'voom0_auc': k_v0_auc, 'voom_thio_auc': k_vt_auc, 'p': k_v0_p},
        'v24_svd_r2': {'pc1_var': float(ve[0]), 'pc1_r2_voom0': r2_pc1_v0, 'pc2to24_r2_6batch': r2_pc2_bf, 'pc2to24_r2_disease': r2_pc2_dis, 'sb_pc2to24_r2_tss': r2_sb_tss, 'sb_pc2to24_r2_vtf': r2_sb_vtf},
        'classifiers': cv_res,
        'harvard_hg19_3cancer': {'aucs': harvard_aucs, 'med_total_reads': harvard_med_tot},
    }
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
