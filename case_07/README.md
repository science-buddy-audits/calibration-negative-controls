# Microbiome differential abundance methods produce different results across 38 datasets

**Independent Audit Brief · `CASE_07`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Nearing et al., Nature Communications (2022) · Negative Control
- **Published:** Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)
- **Full Text:** [PMC8763921](https://pmc.ncbi.nlm.nih.gov/articles/PMC8763921/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_07
uv run python case_07/reproduce_audit.py
uv run python case_07/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Tool Discrepancy (38 Sets)** | `40.5% vs. 0.83%` | Unfiltered mean ASVs sig.: limma TMMwsp vs. ANCOM-II (N=9,405 samples) |
| **Filtered Consensus & BH** | `17.3% → 38.6%` | >12-tool overlap doubles after filtering; 68/68 Fig 2B hits pass BH-FDR |
| **Null Empirical FDR (C4: Fragile)** | `ANCOM-II 25.1% vs. ALDEx2 0.75%` | Filtered 800 runs/tool: edgeR 98.6% (789/800), ANCOM-II 25.1% (201/800), ALDEx2 0.75% (6/800) |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Nearing et al.* (*Nature Communications*, 2022, `PMC8763921`), a landmark benchmark comparing 14 differential abundance (DA) methods across 38 16S rRNA datasets (9,405 samples). Note on audit scope: this verification certifies downstream summary/statistical reproduction and `Pipeline_scripts/` code audit directly from the authors' staged 38-dataset `Plotting_data` and `source_data_all.xlsx` outputs.
>
> - **Layer 1 (Plain English):** Confirms the study's central thesis across 4/5 primary claim families—massive inter-tool divergence, dataset-attribute confounding, doubling of consensus overlap after filtering, and ALDEx2 diarrhea consistency—while qualifying `C4` (Fig. 4) as **Fragile** because the paper equates per-run `% significant ASVs` with formal FDR.
> - **Layer 2 (Methodological Walkthrough):** Complete 5-claim verification table contrasting reproduced descriptive `Percent_sig` means against formal complete-null empirical FDR (`mean(I(R_r > 0))` across 800 unique filtered runs/tool), BH-FDR adjustments, and 11-family PCoA deduplication.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_07/reproduce_audit.py` (`audit_metrics.json`) on `nearinj/Comparison_of_DA_microbiome_methods`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Nearing et al. (2022) tested 14 widely used microbiome differential-abundance tools across 38 public 16S datasets (9,405 samples; 10,425 across all 41 datasets) to show how strongly biological conclusions depend on which statistical method a study picks. Auditing the authors' staged 38-dataset `Plotting_data`, `source_data_all.xlsx`, and `Pipeline_scripts/` R code confirms the study's central headline conclusion (4/5 primary claim families hold; see Figure 1), while identifying an important statistical estimand nuance in Figure 4 (`C4` adjudicated **Fragile**). *(Scope note: this `HOLDS` verdict certifies downstream summary/statistical reproduction and R pipeline code verification from the authors' staged benchmark outputs, not re-execution of all 14 R/Bioconductor DA packages from raw sequencing reads.)*

Four core conclusions emerge from the independent audit:

1. **Different tools flag wildly different fractions of the same datasets (C1 — Holds):** Across all 38 unfiltered datasets, `limma voom (TMMwsp)` flags an average of **40.5%** of ASVs as significant whereas `ANCOM-II` flags just **0.83%**—a nearly 49-fold gap. After prevalence filtering, `edgeR` still averages **32.5%** versus **3.83%** for `ANCOM-II`.
2. **Dataset attributes drive tool outputs even after multiple-testing correction (C2 — Holds):** Although Figure 2 displays uncorrected `p < 0.05` Spearman correlations, applying Benjamini-Hochberg FDR correction preserves **50 of 68** unfiltered and **68/68 (100%)** filtered associations.
3. **Prevalence filtering doubles consensus overlap and diarrhea consistency holds (C3 & C5 — Hold):** Agreement across >12 tools rises from **17.3%** unfiltered to **38.6%** filtered, and 11-family PCoA deduplication preserves PC1 (`|r_PC1| = 0.9924–0.9993`). Across five diarrhea studies (218 shared genera), `ALDEx2` leads cross-study consistency at **1.353**-fold versus **1.105**-fold for `edgeR`.
4. **Figure 4 conflates mean `% significant ASVs` with formal complete-null empirical FDR (C4 — Fragile):** The authors' plotted descriptive metric (`Percent_sig`) reproduces exactly from `source_data_all.xlsx` (filtered `edgeR` mean **10.35%**, dataset means **0.69%–27.9%**; `LEfSe` **4.33%**; `ANCOM-II` **0.0292%**; `ALDEx2` **0.0040%**; unfiltered `limma TMM` **8.19%**). However, under a complete null (zero true positives), any run with at least one false hit has `FDP_r = 1`, so the formal complete-null empirical FDR is the fraction of runs with ≥1 discovery (`V_runs / total_runs`). Across 800 unique filtered runs per tool (8 datasets × 100 repeated sub-samplings; runs within a dataset are dependent), complete-null empirical FDR is **98.625%** (`789/800`) for `edgeR` and **99.875%** (`799/800`) for `LEfSe`, **25.125%** (`201/800`) for `ANCOM-II` (and **40.857%**, `143/350` unfiltered), and **0.750%** (`6/800`) for `ALDEx2` (**0.000%**, `0/440` unfiltered). Thus `ALDEx2` genuinely controls formal complete-null empirical FDR below 5%, whereas `ANCOM-II` does **not** achieve near-zero or <5% formal FDR despite flagging a tiny fraction of ASVs per run. Separately, in the GitHub repository, `Figure4B_boxplots.csv.gz` accidentally duplicates `Figure4A_boxplots.csv.gz` (19,880 rows), while `source_data_all.xlsx` contains the distinct 11,200 valid data rows (22,400 total rows including alternating ASV-count annotations).

### Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets

![Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets](./figures/fig1_layer1_plain_english.png)

*Across 38 16S datasets (9,405 samples), limma voom (TMMwsp) flags 40.5% of ASVs on average unfiltered (edgeR 32.5% filtered), whereas conservative ANCOM-II flags just 0.83% unfiltered and 3.83% filtered.*

> [!NOTE]
> **Why the Study-Level Verdict Is 'Holds' (With C4 Qualified as Fragile)**
>
> The overall study-level verdict remains **Holds** because the manuscript's central thesis—that 14 microbiome DA tools produce drastically different results across 38 datasets, that dataset properties confound hit rates, that prevalence filtering doubles consensus overlap, and that `edgeR`/`LEfSe`/`limma` inflate null false positives while `ALDEx2` stays controlled and leads cross-study consistency—reproduces cleanly across `C1`, `C2`, `C3`, and `C5` (4/5 primary claim families). `C4` is adjudicated **Fragile** because the authors' conclusion that `ANCOM-II` controls formal FDR rests on mean `% significant ASVs` (`0.0292%`) rather than formal complete-null empirical FDR (`25.125%`, `201/800` filtered runs; `40.857%` unfiltered).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_07/reproduce_audit.py` (`audit_metrics.json`) from the authors' staged `Plotting_data`, `source_data_all.xlsx`, and `Pipeline_scripts/` R scripts (downstream summary/statistical reproduction + code audit; see Figure 2).

| Claim Family | Scope & Denominator | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **C1 · Fig. 1A/1B Tool Spread** | 38 datasets (N=9,405 samples; 38/38 matched) | Unfilt: limma **40.47%** vs. ANCOM-II **0.83%**; Filt: edgeR **32.53%** vs. **3.83%** | ALDEx2 uniquely increases hits after filtering (7,429 → 10,323) | Holds |
| **C2 · Fig. 2A/2B Confounders** | 126 unfilt / 112 filt pairs (68 nominal) | BH-FDR < 0.05: **50 of 68** unfilt, **68/68 (100%)** filt nominal hits | Paper reported uncorrected p<0.05 only (`paper_reported_value = null`) | Holds |
| **C3 · Fig. 3 Overlap & PCoA** | 14 tools across 38 datasets | >12-tool overlap: **17.33% → 38.63%** after filtering | 11-family dedup PCoA `\|r_PC1\|` = **0.9993** (unfilt) / **0.9924** (filt) | Holds |
| **C4 · Fig. 4A/4B Null Splits** | 8 datasets × 100 reps = **800** filtered runs/tool (11,200 valid rows; 0 duplicate keys) | Mean % sig. reproduces (edgeR **10.35%**, ANCOM-II **0.0292%**, ALDEx2 **0.0040%**), but complete-null empirical FDR is edgeR **98.625%** (789/800), ANCOM-II **25.125%** (201/800), ALDEx2 **0.750%** (6/800) | ANCOM-II jumps from 0.0292% to 25.125% (unfilt 40.857%, 143/350); repeated-subsampling dependence noted | Fragile |
| **C5 · Table 2 & Supp. Fig. 3** | Diarrhea (218 shared genera) & AUROC | ALDEx2 fold **1.353** (p<0.001) vs. edgeR **1.105**; ANCOM-II top AUROC **0.7929 / 0.808** | All 14 tools p < 0.05 on Diarrhea consistency | Holds |

### Figure 2 · Consensus Overlap, BH-FDR Survival & Fig. 4B Mean % Sig. vs Complete-Null Empirical FDR

![Figure 2 · Consensus Overlap, BH-FDR Survival & Fig. 4B Mean % Sig. vs Complete-Null Empirical FDR](./figures/fig2_layer2_overlap_and_null_fdr.png)

*Left: Prevalence filtering more than doubles >12-tool overlap (17.3% → 38.6%), and 100% of filtered Fig 2B nominal correlations survive BH-FDR. Right: On 800 filtered null runs/tool (8 datasets × 100 replicates), ANCOM-II averages 0.029% ASVs significant but has 25.1% complete-null empirical FDR (201/800 runs with ≥1 hit), whereas ALDEx2 stays controlled at 0.75% (6/800) and edgeR/LEfSe reach 98.6%/99.9%.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_07/reproduce_audit.py` (`audit_metrics.json`) using `nearinj/Comparison_of_DA_microbiome_methods` in `data/case_07/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_07/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort & Denominators:** 38 main datasets (`n_samples_main38` = 9,405; `n_samples_all41` = 10,425); 38/38 denominators matched in both Fig 1A and Fig 1B.
- **Fig. 1–3:** Unfiltered mean % significant: limma TMMwsp 40.469%, ANCOM-II 0.825%; Filtered: edgeR 32.528%, ANCOM-II 3.829%. Fig 2 Spearman BH-FDR < 0.05: 50/68 nominal unfiltered, 68/68 nominal filtered. >12-tool overlap: 17.328% unfiltered → 38.633% filtered; 11-family deduplicated PCoA `|r_PC1|` = 0.9993 (unfiltered) and 0.9924 (filtered).
- **Fig. 4 Null-Split Estimand Separation (`source_data_all.xlsx`):** Validated 0 duplicate `(Dataset, Replicate number, Tool)` keys across 11,200 valid filtered rows (`Figure4B_boxplots (filt)`, 22,400 total Excel rows with alternating ASV-count annotations; 800 unique runs/tool across 8 datasets × 100 replicates) and 9,940 valid unfiltered rows (`Figure4A_boxplots (filt)`, 19,880 total rows; 800 runs for most tools, 440 for ALDEx2, 350 for ANCOM-II/corncob). Filtered `mean_pct_sig` vs formal complete-null empirical FDR (`mean(I(R_r > 0)) = V_runs / total_runs`, subject to within-dataset repeated-subsampling dependence): `edgeR` 10.3495% (dataset means 0.6926%–27.8649%) vs 98.625% (789/800); `LEfSe` 4.3269% (3.4077%–5.0919%) vs 99.875% (799/800); `ANCOM-II` 0.0292% vs 25.125% (201/800); `ALDEx2` 0.0040% vs 0.750% (6/800); `limma voom (TMM)` 1.5186% vs 38.875% (311/800). Unfiltered: `limma voom (TMM)` 8.1849% vs 46.625% (373/800); `edgeR` 2.1954% vs 99.500% (796/800); `ANCOM-II` 0.0054% (dataset grand mean 0.0061%) vs 40.8571% (143/350); `ALDEx2` 0.0000% vs 0.000% (0/440).
- **Table 2, Supp. Fig. 3 & Code Audit:** Diarrhea consistency fold: ALDEx2 1.353, edgeR 1.105; Supp. Fig. 3 top AUROC: ANCOM-II 0.7929 (RA) and 0.8077 (0.808, CLR). Auxiliary repo checks: `fig4b_csv_duplicates_fig4a = True` (19,880 duplicated CSV rows), `run_ancom_group_var_null = True`, `run_ancom_zero_cut = 0.90`.
