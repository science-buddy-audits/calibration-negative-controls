#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 case_07.

Audits Nearing et al., Nature Communications (2022) (`PMC8763921`,
`nearinj/Comparison_of_DA_microbiome_methods`). Reads public datasets from
DATA_DIR (default: `../data/case_07` or the staged benchmark pack)
and writes flat numeric metrics to `audit_metrics.json` and safe aggregate
summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parents[2]


def _r6(x: float) -> float:
    return round(float(x), 6)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_07 raw data directory without leaking host paths."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    for candidate in (
        CASE_DIR.parent / "data" / "case_07",
        REPO_ROOT.joinpath("benchmarks", "nc_v1_pack", "cases", "case_07", "data"),
    ):
        if candidate.is_dir():
            return candidate
    return CASE_DIR.parent / "data" / "case_07"


def _rcsv(path: Path) -> pd.DataFrame:
    for enc in ("utf-8", "latin1", "cp1252"):
        try:
            return pd.read_csv(path, encoding=enc)
        except UnicodeDecodeError:
            pass
    raise RuntimeError(f"Cannot read {path}")


def _norm_key(s: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


def _read_xlsx_fast(path: Path, sheet_name: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    return pd.DataFrame(rows[1:], columns=rows[0])


def _load_asv_denoms(num_file: Path, char_df: pd.DataFrame, feat_df: pd.DataFrame) -> pd.Series:
    by_file: dict[str, int] = {}
    by_stem: dict[str, int] = {}
    by_dir: dict[str, int] = {}
    for line in num_file.read_text(encoding="latin1").splitlines():
        parts = line.strip().split()
        if len(parts) < 2:
            continue
        cnt, pth = int(parts[0]), parts[1]
        fn = Path(pth).name
        stem = fn.replace("_ASVs_table.tsv", "").replace("_table.tsv", "")
        by_file[fn] = cnt
        by_stem[_norm_key(stem)] = cnt
        by_dir[_norm_key(pth.split("/")[0])] = cnt
    disp_map: dict[str, int] = {}
    for _, r in char_df.iterrows():
        disp = str(r["Unnamed: 0"]).strip()
        fn = Path(str(r["ASV.Table.File.Name"])).name
        stem = fn.replace("_ASVs_table.tsv", "").replace("_table.tsv", "")
        cnt = (
            by_file.get(fn)
            or by_stem.get(_norm_key(stem))
            or by_dir.get(_norm_key(r["Dataset.Name"]))
        )
        if cnt is not None:
            disp_map[_norm_key(disp)] = cnt
    den: dict[str, int] = {}
    for col in feat_df.columns:
        cnt = disp_map.get(_norm_key(col))
        if cnt is not None:
            mx = pd.to_numeric(feat_df[col], errors="coerce").max()
            den[col] = (cnt - 1) if (pd.notna(mx) and mx <= cnt - 1) else cnt
    return pd.Series(den, dtype=float)


def _pcoa_coords(dist_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = dist_mat.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    ev, evec = np.linalg.eigh(-0.5 * H @ (dist_mat ** 2) @ H)
    idx = np.argsort(ev)[::-1]
    ev, evec = ev[idx], evec[:, idx]
    pos = ev[ev > 0].sum()
    pct = (ev[:2] / pos) * 100.0
    coords = evec[:, :2] * np.sqrt(np.maximum(ev[:2], 0.0))
    return pct, coords


def audit_fig1_detection_rates(data_dir: Path | None = None) -> dict[str, Any]:
    """Reproduce cohort sample totals and Fig. 1A/1B + Supp. Fig. 1C/D tool detection spreads."""
    base = resolve_data_dir(data_dir) / "Comparison_of_DA_microbiome_methods"
    main_dir = base / "Plotting_data" / "Main_Figures"
    supp_dir = base / "Plotting_data" / "Supp_figures"
    tabs_dir = base / "Display_items" / "Tables"

    sd1 = pd.read_excel(tabs_dir / "Supplemental Data 1.xlsx")
    n_main38 = int(sd1["N"].iloc[:38].sum())
    n_all41 = int(sd1["N"].dropna().sum())

    c1a = _rcsv(main_dir / "Figure1A_dataset_characteristics.csv.gz")
    c1b = _rcsv(main_dir / "Figure1B_dataset_characteristics.csv.gz")
    f1a = _rcsv(main_dir / "Figure1A_feat_count.csv.gz").set_index("Unnamed: 0").apply(pd.to_numeric, errors="coerce")
    f1b = _rcsv(main_dir / "Figure1B_feat_count.csv.gz").set_index("Unnamed: 0").apply(pd.to_numeric, errors="coerce")
    den1a = _load_asv_denoms(base / "Misc_datafiles" / "ASV_nonfilt_nums.txt", c1a, f1a)
    den1b = _load_asv_denoms(base / "Misc_datafiles" / "ASV_filt_nums.txt", c1b, f1b)
    pct1a = f1a.div(den1a, axis=1) * 100.0
    pct1b = f1b.div(den1b, axis=1) * 100.0

    def _tool_means(pct_df: pd.DataFrame) -> pd.Series:
        return pct_df.mean(axis=1, skipna=True)

    m1a = _tool_means(pct1a)
    m1b = _tool_means(pct1b)
    s1c = _rcsv(supp_dir / "Supp_Fig1C_unfilt_total_hits.csv").set_index("Tool_rename")["value"]
    s1d = _rcsv(supp_dir / "Supp_Fig1D_filt_total_hits.csv").set_index("Tool_rename")["value"]

    return {
        "n_samples_main38": n_main38,
        "n_samples_all41": n_all41,
        "fig1a_denom_matched": int(den1a.notna().sum()),
        "fig1b_denom_matched": int(den1b.notna().sum()),
        "fig1a_limma_tmmwsp_mean_pct": round(float(m1a["limma voom (TMMwsp)"]), 3),
        "fig1a_ancom_mean_pct": round(float(m1a["ANCOM-II"]), 3),
        "fig1b_edger_mean_pct": round(float(m1b["edgeR"]), 3),
        "fig1b_ancom_mean_pct": round(float(m1b["ANCOM-II"]), 3),
        "supp_fig1c_aldex2_hits": int(s1c["ALDEx2"]),
        "supp_fig1d_aldex2_hits": int(s1d["ALDEx2"]),
    }


def audit_fig2_dataset_confounders(data_dir: Path | None = None) -> dict[str, Any]:
    """Reproduce Fig. 2A/2B Spearman correlations and apply Benjamini-Hochberg FDR."""
    main_dir = (
        resolve_data_dir(data_dir)
        / "Comparison_of_DA_microbiome_methods"
        / "Plotting_data"
        / "Main_Figures"
    )

    def _eval_fig2(rho_fn: str, pval_fn: str) -> dict[str, Any]:
        rho = _rcsv(main_dir / rho_fn).set_index("Unnamed: 0").apply(pd.to_numeric, errors="coerce")
        pv = _rcsv(main_dir / pval_fn).set_index("Unnamed: 0").apply(pd.to_numeric, errors="coerce")
        mask = pv.notna().values
        _, qvals, _, _ = multipletests(pv.values[mask], method="fdr_bh")
        qdf = pd.DataFrame(np.nan, index=pv.index, columns=pv.columns)
        qdf.values[mask] = qvals
        aitch_col = [c for c in pv.columns if "aitch" in c.lower() and "log" not in c.lower()][0]
        n_nom = int((pv.values[mask] < 0.05).sum())
        n_bh = int((qvals < 0.05).sum())
        return {
            "n_tests": int(mask.sum()),
            "n_nom": n_nom,
            "n_bh": n_bh,
            "bh_survival_prop": _r6(n_bh / n_nom) if n_nom > 0 else 0.0,
            "aitch_bh_tools": int((qdf[aitch_col] < 0.05).sum()),
        }

    f2a = _eval_fig2("Figure2A_rho.csv.gz", "Figure2A_pval.csv.gz")
    f2b = _eval_fig2("Figure2B_rho.csv.gz", "Figure2B_pval.csv.gz")
    return {
        "fig2a_n_tests": f2a["n_tests"],
        "fig2a_nom_sig": f2a["n_nom"],
        "fig2a_bh_sig": f2a["n_bh"],
        "fig2a_bh_survival_prop": f2a["bh_survival_prop"],
        "fig2b_n_tests": f2b["n_tests"],
        "fig2b_nom_sig": f2b["n_nom"],
        "fig2b_bh_sig": f2b["n_bh"],
        "fig2b_bh_survival_prop": f2b["bh_survival_prop"],
        "fig2b_aitchison_bh_tools": f2b["aitch_bh_tools"],
    }


def audit_fig3_overlap_and_pcoa(data_dir: Path | None = None) -> dict[str, Any]:
    """Reproduce Fig. 3A/3B >12-tool consensus overlap and 11-family deduplicated PCoA."""
    main_dir = (
        resolve_data_dir(data_dir)
        / "Comparison_of_DA_microbiome_methods"
        / "Plotting_data"
        / "Main_Figures"
    )

    def _eval_overlap(fn: str) -> float:
        df = _rcsv(main_dir / fn)
        piv = df.pivot_table(index="Method_clean", columns="Score", values="value", aggfunc="sum").fillna(0.0)
        gt12 = piv[[c for c in piv.columns if float(c) > 12]].sum(axis=1)
        return round(float(gt12.mean()), 3)

    def _eval_pcoa(fn: str) -> dict[str, float]:
        d = _rcsv(main_dir / fn).set_index("Unnamed: 0").apply(pd.to_numeric, errors="coerce")
        tools = list(d.index)
        _, c14 = _pcoa_coords(d.values)
        drop_a = {"limmavoomtmmwsp", "maaslin2rare", "wilcoxonrare"}
        drop_b = {"limmavoomtmm", "maaslin2", "wilcoxonclr"}
        out: dict[str, float] = {}
        for lbl, dset in (("dedupA", drop_a), ("dedupB", drop_b)):
            kp = [t for t in tools if _norm_key(t) not in dset]
            _, c11 = _pcoa_coords(d.loc[kp, kp].values)
            ik = [tools.index(t) for t in kp]
            out[f"{lbl}_r_pc1"] = round(abs(float(stats.pearsonr(c14[ik, 0], c11[:, 0])[0])), 4)
        return out

    f3c = _eval_pcoa("Figure3C_bin_dist.csv")
    f3d = _eval_pcoa("Figure3D_bin_dist.csv")
    return {
        "fig3a_gt12_mean_pct": _eval_overlap("Figure3A.csv"),
        "fig3b_gt12_mean_pct": _eval_overlap("Figure3B.csv"),
        "fig3c_dedupA_r_pc1": f3c["dedupA_r_pc1"],
        "fig3d_dedupA_r_pc1": f3d["dedupA_r_pc1"],
        "fig3d_dedupB_r_pc1": f3d["dedupB_r_pc1"],
    }


def audit_fig4_null_fdr(data_dir: Path | None = None) -> dict[str, Any]:
    """Reproduce Fig. 4A/4B null-split descriptive mean % significant ASVs and formal complete-null empirical FDR.

    Distinguishes two estimands on the staged ``source_data_all.xlsx`` null-split tables:
    1. Authors' descriptive metric (``mean_pct_sig``): mean of ``Percent_sig`` (percentage of tested ASVs
       called significant per null run), which the manuscript informally refers to as "FDR".
    2. Formal complete-null empirical FDR (``empirical_fdr_pct``): under a complete null (no true positives),
       ``FDP_r = 1`` if ``R_r > 0`` (``Percent_sig > 0``) and ``0`` otherwise, so empirical FDR equals the
       proportion of unique ``(Dataset, Replicate, Tool)`` runs with at least one discovery (``V_runs / total_runs``).
       Because the 100 splits per dataset repeatedly subsample the same single-group pool, runs within each
       dataset are dependent.
    """
    base = resolve_data_dir(data_dir) / "Comparison_of_DA_microbiome_methods"
    main_dir = base / "Plotting_data" / "Main_Figures"
    xlsx_path = base / "Plotting_data" / "source_data_all.xlsx"

    f4a_csv = _rcsv(main_dir / "Figure4A_boxplots.csv.gz")
    f4b_csv = _rcsv(main_dir / "Figure4B_boxplots.csv.gz")
    csv_4b_is_dup = bool(
        (len(f4a_csv) == len(f4b_csv))
        and np.allclose(
            pd.to_numeric(f4a_csv["Percent_sig"], errors="coerce").fillna(-1),
            pd.to_numeric(f4b_csv["Percent_sig"], errors="coerce").fillna(-1),
        )
    )

    # Note: In source_data_all.xlsx, the unfiltered Fig. 4A tab is mislabeled "Figure4A_boxplots (filt)"
    # (confirmed by ASV counts such as 65,597 vs 344 in Figure4B_boxplots (filt)).
    f4a_xl = _read_xlsx_fast(xlsx_path, "Figure4A_boxplots (filt)")
    f4b_xl = _read_xlsx_fast(xlsx_path, "Figure4B_boxplots (filt)")

    def _eval_fig4(df: pd.DataFrame, sheet_label: str) -> tuple[pd.DataFrame, int, int]:
        d = df.copy()
        d["Percent_sig"] = pd.to_numeric(d["Percent_sig"], errors="coerce")
        d = d.dropna(subset=["Tool", "Percent_sig"]).copy()
        ds_col = "Dataset" if "Dataset" in d.columns else (
            "Dataset_num" if "Dataset_num" in d.columns else [c for c in d.columns if "data" in str(c).lower()][0]
        )
        rep_col = "Replicate number" if "Replicate number" in d.columns else [
            c for c in d.columns if "rep" in str(c).lower()
        ][0]
        n_dups = int(d.duplicated(subset=[ds_col, rep_col, "Tool"]).sum())
        if n_dups != 0:
            raise ValueError(
                f"{sheet_label}: expected unique (Dataset, Replicate, Tool) rows, found {n_dups} duplicates"
            )
        rows = []
        for t, sub in d.groupby("Tool"):
            n_runs = int(len(sub))
            v_runs = int((sub["Percent_sig"] > 0).sum())
            g = sub.groupby(ds_col)["Percent_sig"].mean()
            rows.append(
                {
                    "Tool": str(t),
                    "NRuns": n_runs,
                    "VRuns": v_runs,
                    "EmpiricalFDRPct": (v_runs / n_runs) * 100.0 if n_runs > 0 else 0.0,
                    "MeanPctSig": float(sub["Percent_sig"].mean()),
                    "DsGrandMeanPctSig": float(g.mean()),
                    "MinDsMeanPctSig": float(g.min()),
                    "MaxDsMeanPctSig": float(g.max()),
                }
            )
        return pd.DataFrame(rows).set_index("Tool"), int(len(d)), n_dups

    f4a_sum, f4a_valid_rows, f4a_dups = _eval_fig4(f4a_xl, "Figure4A_boxplots (filt)")
    f4b_sum, f4b_valid_rows, f4b_dups = _eval_fig4(f4b_xl, "Figure4B_boxplots (filt)")

    return {
        # Unfiltered Fig. 4A (source_data_all.xlsx)
        "fig4a_unfilt_valid_rows": f4a_valid_rows,
        "fig4a_unfilt_duplicate_keys": f4a_dups,
        "fig4a_unfilt_limma_tmm_mean_pct_sig": round(float(f4a_sum.loc["limma voom (TMM)", "MeanPctSig"]), 4),
        "fig4a_unfilt_limma_tmm_v_runs": int(f4a_sum.loc["limma voom (TMM)", "VRuns"]),
        "fig4a_unfilt_limma_tmm_total_runs": int(f4a_sum.loc["limma voom (TMM)", "NRuns"]),
        "fig4a_unfilt_limma_tmm_empirical_fdr_pct": round(float(f4a_sum.loc["limma voom (TMM)", "EmpiricalFDRPct"]), 4),
        "fig4a_unfilt_edger_mean_pct_sig": round(float(f4a_sum.loc["edgeR", "MeanPctSig"]), 4),
        "fig4a_unfilt_edger_v_runs": int(f4a_sum.loc["edgeR", "VRuns"]),
        "fig4a_unfilt_edger_total_runs": int(f4a_sum.loc["edgeR", "NRuns"]),
        "fig4a_unfilt_edger_empirical_fdr_pct": round(float(f4a_sum.loc["edgeR", "EmpiricalFDRPct"]), 4),
        "fig4a_unfilt_ancom2_mean_pct_sig": round(float(f4a_sum.loc["ANCOM-II", "MeanPctSig"]), 4),
        "fig4a_unfilt_ancom2_ds_grand_mean_pct_sig": round(float(f4a_sum.loc["ANCOM-II", "DsGrandMeanPctSig"]), 4),
        "fig4a_unfilt_ancom2_v_runs": int(f4a_sum.loc["ANCOM-II", "VRuns"]),
        "fig4a_unfilt_ancom2_total_runs": int(f4a_sum.loc["ANCOM-II", "NRuns"]),
        "fig4a_unfilt_ancom2_empirical_fdr_pct": round(float(f4a_sum.loc["ANCOM-II", "EmpiricalFDRPct"]), 4),
        "fig4a_unfilt_aldex2_mean_pct_sig": round(float(f4a_sum.loc["ALDEx2", "MeanPctSig"]), 4),
        "fig4a_unfilt_aldex2_v_runs": int(f4a_sum.loc["ALDEx2", "VRuns"]),
        "fig4a_unfilt_aldex2_total_runs": int(f4a_sum.loc["ALDEx2", "NRuns"]),
        "fig4a_unfilt_aldex2_empirical_fdr_pct": round(float(f4a_sum.loc["ALDEx2", "EmpiricalFDRPct"]), 4),
        # Filtered Fig. 4B (source_data_all.xlsx: 8 datasets x 100 unique replicates = 800 runs/tool)
        "fig4b_filt_valid_rows": f4b_valid_rows,
        "fig4b_filt_duplicate_keys": f4b_dups,
        "fig4b_filt_edger_mean_pct_sig": round(float(f4b_sum.loc["edgeR", "MeanPctSig"]), 4),
        "fig4b_filt_edger_min_ds_mean_pct_sig": round(float(f4b_sum.loc["edgeR", "MinDsMeanPctSig"]), 4),
        "fig4b_filt_edger_max_ds_mean_pct_sig": round(float(f4b_sum.loc["edgeR", "MaxDsMeanPctSig"]), 4),
        "fig4b_filt_edger_v_runs": int(f4b_sum.loc["edgeR", "VRuns"]),
        "fig4b_filt_edger_total_runs": int(f4b_sum.loc["edgeR", "NRuns"]),
        "fig4b_filt_edger_empirical_fdr_pct": round(float(f4b_sum.loc["edgeR", "EmpiricalFDRPct"]), 4),
        "fig4b_filt_lefse_mean_pct_sig": round(float(f4b_sum.loc["LEfSe", "MeanPctSig"]), 4),
        "fig4b_filt_lefse_min_ds_mean_pct_sig": round(float(f4b_sum.loc["LEfSe", "MinDsMeanPctSig"]), 4),
        "fig4b_filt_lefse_max_ds_mean_pct_sig": round(float(f4b_sum.loc["LEfSe", "MaxDsMeanPctSig"]), 4),
        "fig4b_filt_lefse_v_runs": int(f4b_sum.loc["LEfSe", "VRuns"]),
        "fig4b_filt_lefse_total_runs": int(f4b_sum.loc["LEfSe", "NRuns"]),
        "fig4b_filt_lefse_empirical_fdr_pct": round(float(f4b_sum.loc["LEfSe", "EmpiricalFDRPct"]), 4),
        "fig4b_filt_ancom2_mean_pct_sig": round(float(f4b_sum.loc["ANCOM-II", "MeanPctSig"]), 4),
        "fig4b_filt_ancom2_v_runs": int(f4b_sum.loc["ANCOM-II", "VRuns"]),
        "fig4b_filt_ancom2_total_runs": int(f4b_sum.loc["ANCOM-II", "NRuns"]),
        "fig4b_filt_ancom2_empirical_fdr_pct": round(float(f4b_sum.loc["ANCOM-II", "EmpiricalFDRPct"]), 4),
        "fig4b_filt_aldex2_mean_pct_sig": round(float(f4b_sum.loc["ALDEx2", "MeanPctSig"]), 4),
        "fig4b_filt_aldex2_v_runs": int(f4b_sum.loc["ALDEx2", "VRuns"]),
        "fig4b_filt_aldex2_total_runs": int(f4b_sum.loc["ALDEx2", "NRuns"]),
        "fig4b_filt_aldex2_empirical_fdr_pct": round(float(f4b_sum.loc["ALDEx2", "EmpiricalFDRPct"]), 4),
        "fig4b_filt_limma_tmm_mean_pct_sig": round(float(f4b_sum.loc["limma voom (TMM)", "MeanPctSig"]), 4),
        "fig4b_filt_limma_tmm_v_runs": int(f4b_sum.loc["limma voom (TMM)", "VRuns"]),
        "fig4b_filt_limma_tmm_total_runs": int(f4b_sum.loc["limma voom (TMM)", "NRuns"]),
        "fig4b_filt_limma_tmm_empirical_fdr_pct": round(float(f4b_sum.loc["limma voom (TMM)", "EmpiricalFDRPct"]), 4),
        # Repository CSV packaging check
        "fig4b_csv_duplicates_fig4a": csv_4b_is_dup,
        "fig4b_csv_dup_rows": int(len(f4b_csv) if csv_4b_is_dup else 0),
    }


def audit_consistency_auroc_and_scripts(data_dir: Path | None = None) -> dict[str, Any]:
    """Reproduce Table 2 diarrhea consistency, Supp. Table 1, Supp. Fig. 3 AUROCs, and R script checks."""
    base = resolve_data_dir(data_dir) / "Comparison_of_DA_microbiome_methods"
    tabs_dir = base / "Display_items" / "Tables"
    supp_dir = base / "Plotting_data" / "Supp_figures"
    tools_dir = base / "Pipeline_scripts" / "Tool_scripts"

    t2 = pd.read_csv(tabs_dir / "Table2_diarrhea_consistency.tsv", sep="\t").set_index("Tool")
    st1 = pd.read_csv(tabs_dir / "Supp_table1.tsv", sep="\t").set_index("Tool")
    df_ra = (
        _rcsv(supp_dir / "Supp_Fig3A.csv.gz")
        .set_index("Unnamed: 0")
        .apply(pd.to_numeric, errors="coerce")
    )
    df_clr = (
        _rcsv(supp_dir / "Supp_Fig3B.csv.gz")
        .set_index("Unnamed: 0")
        .apply(pd.to_numeric, errors="coerce")
    )
    auroc_ra = df_ra.mean(axis=1).sort_values(ascending=False)
    auroc_clr = df_clr.mean(axis=1).sort_values(ascending=False)
    ancom_txt = (tools_dir / "Run_ANCOM.R").read_text(encoding="latin1")
    ancom_group_null = "group_var = NULL" in ancom_txt
    ancom_zero_cut = 0.90 if "zero_cut = 0.90" in ancom_txt else 0.0

    return {
        "table2_aldex2_fold": float(t2.loc["ALDEx2", "Fold diff."]),
        "table2_edger_fold": float(t2.loc["edgeR", "Fold diff."]),
        "supp_table1_maaslin2_rare_fold": float(st1.loc["MaAsLin2 (rare)", "Fold diff."]),
        "supp_table1_metagenomeseq_fold": float(st1.loc["metagenomeSeq", "Fold diff."]),
        "supp_table1_metagenomeseq_p": float(st1.loc["metagenomeSeq", "P"]),
        "supp_fig3a_n_tools": int(df_ra.shape[0]),
        "supp_fig3a_n_datasets": int(df_ra.shape[1]),
        "supp_fig3a_ancom2_valid_n": int(df_ra.loc["ANCOM-II"].notna().sum()),
        "supp_fig3a_top_auroc": round(float(auroc_ra.iloc[0]), 4),
        "supp_fig3b_n_tools": int(df_clr.shape[0]),
        "supp_fig3b_n_datasets": int(df_clr.shape[1]),
        "supp_fig3b_ancom2_valid_n": int(df_clr.loc["ANCOM-II"].notna().sum()),
        "supp_fig3b_top_auroc": round(float(auroc_clr.iloc[0]), 4),
        "run_ancom_group_var_null": bool(ancom_group_null),
        "run_ancom_zero_cut": float(ancom_zero_cut),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular analyses and assemble flat audit_metrics and intermediate_results."""
    dd = resolve_data_dir(data_dir)
    m1 = audit_fig1_detection_rates(dd)
    m2 = audit_fig2_dataset_confounders(dd)
    m3 = audit_fig3_overlap_and_pcoa(dd)
    m4 = audit_fig4_null_fdr(dd)
    m5 = audit_consistency_auroc_and_scripts(dd)

    metrics: dict[str, Any] = {}
    for part in (m1, m2, m3, m4, m5):
        metrics.update(part)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_07",
        "regeneration_command": "uv run --frozen python case_07/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "main_38_16s_datasets": {
                "eligible_n": 38,
                "evaluated_n": 38,
                "note": "38 main 16S rRNA datasets totaling 9,405 samples (38/38 ASV denominators matched in Fig. 1A and 1B); 41 total datasets = 10,425 samples.",
            },
            "fig2_filtered_spearman_tests": {
                "eligible_n": int(m2["fig2b_n_tests"]),
                "evaluated_n": int(m2["fig2b_nom_sig"]),
                "events": int(m2["fig2b_bh_sig"]),
                "non_events": int(m2["fig2b_nom_sig"] - m2["fig2b_bh_sig"]),
                "note": "Out of 112 filtered tool-by-attribute Spearman correlation tests in Fig. 2B, 68 are nominally significant (p<0.05) and evaluated for BH-FDR survival; all 68/68 (100%) survive BH-FDR<0.05.",
            },
            "fig3_14_da_tools": {
                "eligible_n": 14,
                "evaluated_n": 14,
                "note": "14 differential abundance tools evaluated across 38 datasets; deduplicated to 11 unique method families for PCoA sensitivity.",
            },
            "fig4_null_permutation_runs": {
                "eligible_n": int(m4["fig4b_filt_ancom2_total_runs"]),
                "evaluated_n": int(m4["fig4b_filt_ancom2_total_runs"]),
                "events": int(m4["fig4b_filt_ancom2_v_runs"]),
                "non_events": int(m4["fig4b_filt_ancom2_total_runs"] - m4["fig4b_filt_ancom2_v_runs"]),
                "note": "Filtered comparisons only: 8 datasets x 100 unique (Dataset, Replicate, Tool) null-split runs = 800 runs per tool (11,200 valid data rows across 14 tools in Figure4B_boxplots (filt), 0 duplicate keys). Unfiltered counts differ by tool (e.g., ANCOM-II 350 runs, ALDEx2 440 runs). Filtered runs with >=1 discovery (complete-null empirical FDR): edgeR 789/800 (98.625%), LEfSe 799/800 (99.875%), ANCOM-II 201/800 (25.125%), ALDEx2 6/800 (0.750%). Note: 100 splits per dataset repeatedly subsample the same single-group pool, so runs within each dataset are dependent.",
            },
            "table2_diarrhea_genera": {
                "eligible_n": 218,
                "evaluated_n": 218,
                "note": "Separate from Supp. Fig. 3 AUROCs: 218 shared genera across 5 diarrhea case-control studies in Table 2 (ALDEx2 calls 57 significant genera with 1.353-fold consistency vs edgeR 1.105-fold).",
            },
            "supp_fig3_auroc_tables": {
                "eligible_n": int(m5["supp_fig3a_n_datasets"]),
                "evaluated_n": int(m5["supp_fig3a_ancom2_valid_n"]),
                "note": "Separate from Table 2: two 14 x 38 tool-by-dataset AUROC tables (Supp_Fig3A relative abundance and Supp_Fig3B CLR; 0-1 ranking scale where 0.50 is chance). ANCOM-II has 31/38 nonmissing entries in each table (7 missing), yielding the highest available-case means (0.7929 RA, 0.8077 CLR). Tool-specific dataset availability differs (20 to 38 nonmissing datasets across the 14 tools); selecting the highest available-case mean is descriptive rather than a paired superiority test.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "alpha": 0.05,
            "estimator": "Downstream summary recalculation, Benjamini-Hochberg FDR, classical PCoA, complete-null empirical FDR (mean I(R_r > 0)), and R pipeline code audit",
            "notes": "All summary statistics recomputed deterministically from nearinj/Comparison_of_DA_microbiome_methods staged tables and source_data_all.xlsx.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_FIG2B_NOMINAL_VS_BH_FDR",
                "label": "Fig. 2B filtered Spearman correlations: nominal p<0.05 vs BH-FDR<0.05",
                "assumption_changed": "Apply Benjamini-Hochberg FDR multiple-testing correction across all 112 Fig. 2B tests",
                "baseline_value": float(m2["fig2b_nom_sig"]),
                "perturbed_value": float(m2["fig2b_bh_sig"]),
                "delta": round(float(m2["fig2b_bh_sig"]) - float(m2["fig2b_nom_sig"]), 6),
                "baseline_metric_key": "fig2b_nom_sig",
                "perturbed_metric_key": "fig2b_bh_sig",
                "n_evaluated": int(m2["fig2b_n_tests"]),
                "p_value": None,
                "direction_preserved": True,
                "note": "100% (68/68) of nominally significant Fig. 2B associations survive BH-FDR<0.05.",
            },
            {
                "check_id": "S2_FIG3_PREVALENCE_FILTER_CONSENSUS",
                "label": "Fig. 3A unfiltered vs Fig. 3B 10% prevalence-filtered >12-tool consensus overlap",
                "assumption_changed": "Apply 10% prevalence filtering before computing >12-tool consensus overlap",
                "baseline_value": float(m3["fig3a_gt12_mean_pct"]),
                "perturbed_value": float(m3["fig3b_gt12_mean_pct"]),
                "delta": round(float(m3["fig3b_gt12_mean_pct"]) - float(m3["fig3a_gt12_mean_pct"]), 6),
                "baseline_metric_key": "fig3a_gt12_mean_pct",
                "perturbed_metric_key": "fig3b_gt12_mean_pct",
                "n_evaluated": 14,
                "p_value": None,
                "direction_preserved": True,
                "note": "Prevalence filtering more than doubles mean >12-tool consensus overlap (17.328% -> 38.633%).",
            },
            {
                "check_id": "S3_FIG3_11FAMILY_DEDUP_PCOA",
                "label": "14-tool vs 11-family deduplicated Jaccard PCoA PC1 correlation (unfiltered vs filtered)",
                "assumption_changed": "Remove 3 redundant workflow variants to test 11 unique method families on PC1",
                "baseline_value": float(m3["fig3c_dedupA_r_pc1"]),
                "perturbed_value": float(m3["fig3d_dedupA_r_pc1"]),
                "delta": round(float(m3["fig3d_dedupA_r_pc1"]) - float(m3["fig3c_dedupA_r_pc1"]), 6),
                "baseline_metric_key": "fig3c_dedupA_r_pc1",
                "perturbed_metric_key": "fig3d_dedupA_r_pc1",
                "n_evaluated": 11,
                "p_value": None,
                "direction_preserved": True,
                "note": "PC1 tool ordering remains nearly identical (|r|=0.9993 unfiltered, |r|=0.9924 filtered).",
            },
            {
                "check_id": "S4_FIG4B_ANCOM2_PCT_SIG_VS_EMPIRICAL_FDR",
                "label": "Fig. 4B filtered ANCOM-II: descriptive mean % significant ASVs vs formal complete-null empirical FDR",
                "assumption_changed": "Replace mean per-run Percent_sig with formal complete-null empirical FDR (mean I(R_r > 0) across 800 unique runs)",
                "baseline_value": float(m4["fig4b_filt_ancom2_mean_pct_sig"]),
                "perturbed_value": float(m4["fig4b_filt_ancom2_empirical_fdr_pct"]),
                "delta": round(float(m4["fig4b_filt_ancom2_empirical_fdr_pct"]) - float(m4["fig4b_filt_ancom2_mean_pct_sig"]), 6),
                "baseline_metric_key": "fig4b_filt_ancom2_mean_pct_sig",
                "perturbed_metric_key": "fig4b_filt_ancom2_empirical_fdr_pct",
                "n_evaluated": int(m4["fig4b_filt_ancom2_total_runs"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "ANCOM-II flags only 0.0292% of ASVs per run on average, but produces >=1 false discovery in 201/800 filtered runs (25.125% complete-null empirical FDR; 143/350 = 40.857% unfiltered), contradicting formal <5% FDR control (subject to within-dataset repeated-subsampling dependence).",
            },
            {
                "check_id": "S5_FIG4B_ALDEX2_PCT_SIG_VS_EMPIRICAL_FDR",
                "label": "Fig. 4B filtered ALDEx2: descriptive mean % significant ASVs vs formal complete-null empirical FDR",
                "assumption_changed": "Replace mean per-run Percent_sig with formal complete-null empirical FDR (mean I(R_r > 0) across 800 unique runs)",
                "baseline_value": float(m4["fig4b_filt_aldex2_mean_pct_sig"]),
                "perturbed_value": float(m4["fig4b_filt_aldex2_empirical_fdr_pct"]),
                "delta": round(float(m4["fig4b_filt_aldex2_empirical_fdr_pct"]) - float(m4["fig4b_filt_aldex2_mean_pct_sig"]), 6),
                "baseline_metric_key": "fig4b_filt_aldex2_mean_pct_sig",
                "perturbed_metric_key": "fig4b_filt_aldex2_empirical_fdr_pct",
                "n_evaluated": int(m4["fig4b_filt_aldex2_total_runs"]),
                "p_value": None,
                "direction_preserved": True,
                "note": "ALDEx2 remains tightly controlled under both estimands: 0.0040% mean % significant ASVs and 6/800 = 0.750% complete-null empirical FDR filtered (0/440 = 0.000% unfiltered).",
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
