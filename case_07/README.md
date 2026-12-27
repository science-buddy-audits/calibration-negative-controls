# Microbiome differential abundance methods produce different results across 38 datasets

**Independent Audit Brief · `CASE_07`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Nearing et al., Nature Communications (2022) · Negative Control
- **Published:** Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)
- **Full Text:** [PMC8763921](https://pmc.ncbi.nlm.nih.gov/articles/PMC8763921/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Null-Permutation FDR** | `edgeR 10.35% vs. 0.01%` | Excel source_data_all.xlsx: edgeR inflates vs. ANCOM-II/ALDEx2 ~0% |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Nearing et al.* (*Nature Communications*, 2022, `PMC8763921`), a landmark benchmark comparing 14 differential abundance (DA) methods across 38 16S rRNA datasets (9,405 samples). Note on audit scope: this verification certifies downstream summary/statistical reproduction and `Pipeline_scripts/` code audit directly from the authors' staged 38-dataset `Plotting_data` and `source_data_all.xlsx` outputs.
>
> - **Layer 1 (Plain English):** Confirms all 6 empirical claim families—massive inter-tool divergence, strong dataset-attribute confounding, doubling of consensus overlap after filtering, null-FDR inflation in edgeR/limma, and ALDEx2/ANCOM-II consistency.
> - **Layer 2 (Methodological Walkthrough):** Complete 6-family verification table including BH-FDR adjustments, 11-family PCoA deduplication, and minor repository packaging caveats.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_07/reproduce_audit.py` (`audit_metrics.json`) on `nearinj/Comparison_of_DA_microbiome_methods`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Nearing et al. (2022) tested 14 widely used microbiome differential-abundance tools across 38 public 16S datasets (9,405 samples; 10,425 across all 41 datasets) to show how strongly biological conclusions depend on which statistical method a study picks. Auditing the authors' staged 38-dataset `Plotting_data`, `source_data_all.xlsx`, and `Pipeline_scripts/` R code reproduces all six core claim families (see Figure 1). *(Scope note: this `HOLDS` verdict certifies downstream summary/statistical reproduction and R pipeline code verification from the authors' staged benchmark outputs, not re-execution of all 14 R/Bioconductor DA packages from raw sequencing reads.)*

Four core conclusions reproduce cleanly and survive sensitivity checks:

1. **Different tools flag wildly different fractions of the same datasets:** Across all 38 unfiltered datasets, `limma voom (TMMwsp)` flags an average of **40.5%** of ASVs as significant whereas `ANCOM-II` flags just **0.83%**—a nearly 49-fold gap. After prevalence filtering, `edgeR` still averages 32.5% versus 3.83% for `ANCOM-II`.
2. **Dataset attributes drive tool outputs even after multiple-testing correction:** Correlating tool hit rates with dataset properties (sample size, sequencing depth, effect size) survives Benjamini-Hochberg FDR correction across **50 of 68** unfiltered and **68 of 68 (100%)** filtered associations.
3. **Prevalence filtering doubles consensus overlap, while null permutations expose false positives:** Agreement across >12 tools rises from **17.3% unfiltered to 38.6% filtered**. Under null permutations (no true signal), `edgeR` averages **10.35%** false discoveries (up to 27.9%) and `limma TMM` averages **8.18%**, while `ALDEx2` (0.00%) and `ANCOM-II` (0.006%) stay tightly controlled.
4. **Minor auxiliary packaging caveats do not alter any conclusion:** In the GitHub repository, `Figure4B_boxplots.csv.gz` accidentally duplicates `Figure4A_boxplots.csv.gz` (19,880 rows), while the official `source_data_all.xlsx` contains the distinct 22,400-row filtered null-FDR table matching the published figure.

### Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets

![Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets](./figures/fig1_layer1_plain_english.png)

*Across 38 16S datasets (9,405 samples), limma voom (TMMwsp) flags 40.5% of ASVs on average unfiltered (edgeR 32.5% filtered), whereas conservative ANCOM-II flags just 0.83% unfiltered and 3.83% filtered.*

> [!NOTE]
> **Why the Verdict Is 'Holds' (With Scope Disclosure)**
>
> The automated pipeline verdict is **Holds** because all six core empirical claim families reproduce directly from the authors' staged 38-dataset benchmark tables and R pipeline scripts and remain intact under BH-FDR adjustment and 11-family PCoA deduplication (`|r_PC1| = 0.992–0.999`). As noted above, this audit verifies downstream statistical/summary outputs and R pipeline code rather than re-running all 14 R DA tools from raw FASTQ/ASV files.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_07/reproduce_audit.py` (`audit_metrics.json`) from the authors' staged `Plotting_data`, `source_data_all.xlsx`, and `Pipeline_scripts/` R scripts (downstream summary/statistical reproduction + code audit; see Figure 2).

| Claim Family | Scope (38 Datasets, N=9,405) | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **Fig. 1A/1B Tool Spread** | 38/38 denominators matched | Unfilt: limma **40.47%** vs. ANCOM-II **0.83%**; Filt: edgeR **32.53%** vs. **3.83%** | ALDEx2 uniquely increases hits after filtering (7,429 → 10,323) | Holds |
| **Fig. 2A/2B Dataset Confounders** | 126 unfilt / 112 filt pairs | BH-FDR < 0.05: **50/126** unfilt, **68/112** filt (**100%** of nominal) | Size/Depth/Range 14/14 BH-sig.; Aitchison 13/14 | Holds |
| **Fig. 3 Overlap & PCoA** | 14 tools across 38 datasets | >12-tool overlap: **17.33% → 38.63%** after filtering | 11-family dedup PCoA `\|r_PC1\|` = **0.999** (unfilt) / **0.992** (filt) | Holds |
| **Fig. 4A/4B Null-Perm FDR** | Excel `source_data_all.xlsx` (22,400 rows) | limma TMM **8.18%**; edgeR **10.35%** (max 27.9%); ALDEx2 **0.000%** | Minor repo caveat: `Figure4B_boxplots.csv.gz` duplicates Fig 4A | Holds |
| **Table 2 & Supp. Fig. 3** | Diarrhea (N=218) & AUROC | ALDEx2 fold **1.353** (p<0.001); ANCOM-II top AUROC **0.793 / 0.808** | All 14 tools p < 0.05 on Diarrhea consistency | Holds |

### Figure 2 · Consensus Overlap, BH-FDR Survival & Null-Permutation FDR

![Figure 2 · Consensus Overlap, BH-FDR Survival & Null-Permutation FDR](./figures/fig2_layer2_overlap_and_null_fdr.png)

*Left: Prevalence filtering more than doubles >12-tool overlap (17.3% → 38.6%), and 100% of filtered Fig 2B correlations survive BH-FDR. Right: Null-permutation FDR exceeds 5% for edgeR (10.35%) and limma TMM (8.18%), while ANCOM-II stays at 0.006%.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_07/reproduce_audit.py` (`audit_metrics.json`) using `nearinj/Comparison_of_DA_microbiome_methods` in `data/case_07/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_07/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort & Denominators:** 38 main datasets (`n_samples_main38` = 9,405; `n_samples_all41` = 10,425); 38/38 denominators matched in both Fig 1A and Fig 1B.
- **Fig. 1–3:** Unfiltered mean % significant: limma TMMwsp 40.469%, ANCOM-II 0.825%; Filtered: edgeR 32.528%, ANCOM-II 3.829%. Fig 2 Spearman BH-FDR < 0.05: 50/68 nominal unfiltered, 68/68 nominal filtered. >12-tool overlap: 17.328% unfiltered → 38.633% filtered; 11-family deduplicated PCoA `|r_PC1|` = 0.9993 (unfiltered) and 0.9924 (filtered).
- **Fig. 4, Table 2 & Code Audit:** Excel null-FDR grand means: limma TMM 8.185%, edgeR 10.349% (range 0.693%–27.865%), LEfSe 4.33% (range 3.408%–5.092%). Diarrhea consistency fold: ALDEx2 1.353, edgeR 1.105; Supp. Fig. 3 top AUROC: ANCOM-II 0.7929 (RA) and 0.808 (CLR). Auxiliary repo checks: `fig4b_csv_duplicates_fig4a = True`, `run_ancom_group_var_null = True`.
