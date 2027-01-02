# Microbiome differential abundance methods produce different results across 38 datasets

**Independent Audit Brief · `CASE_07`** — **Verdict: Headline Conclusion Holds**

*The core finding that 14 microbiome tools yield starkly different results holds across 38 datasets, with one statistical nuance in how Figure 4 counts false alarms when samples are randomly split into fake groups.*

- **Paper:** Nearing et al., Nature Communications (2022) · Negative Control
- **DOI:** [10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)
- **Full Text:** [PMC8763921](https://pmc.ncbi.nlm.nih.gov/articles/PMC8763921/)
- **Audit Date:** 2027-01-01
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
| **Tool spread (38 sets)** | `40.5% vs. 0.8%` | Different software tools flagged anywhere from less than 1% to over 40% of microbes on the exact same data. |
| **Agreement after filter** | `17% up to 39%` | Removing rare microbes more than doubled the share of findings agreed upon by nearly all tools. |
| **False-alarm nuance** | `25% vs. 0.8%` | In random fake-group splits (null data), one conservative tool still triggered a false hit in 25% of runs, versus 0.8% for the strictest. |

> [!TIP]
> **What did we find?**
>
> The paper's central message held up cleanly across 38 microbiome datasets totaling 9,405 samples: choosing a different statistical tool can drastically change which microbes get flagged, and filtering out rare microbes more than doubles cross-tool agreement. We also identified one important statistical nuance in Figure 4: when samples are split into random groups with no designed difference, the paper measured the average share of microbes flagged per run rather than the strict share of runs triggering any false alarm (empirical false-discovery rate).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When microbiome researchers compare two groups of stool or environmental samples, they choose among more than a dozen statistical tools with different assumptions. Nearing and colleagues ran **14 widely used tools** on the exact same **38 public microbiome datasets** to test whether tools agree on which bacteria differ, or whether conclusions depend heavily on tool choice.

### What was measured and how

We audited the authors' published summary spreadsheets, plotting tables, and computer scripts (downstream benchmark outputs; we did not re-run all 14 packages from raw DNA sequences):

- **38 main microbiome datasets** totaling **9,405 samples** (41 datasets / 10,425 samples with three extra datasets), tested across **14 tools** before and after **10% prevalence filtering**.
- **800 filtered random-split null runs per tool** (8 datasets split 100 times into random groups with no designed difference; unfiltered run counts are smaller for some tools, e.g., **350** for ANCOM-II and **440** for ALDEx2), plus **5 diarrhea studies** (**218 shared bacterial groups**) for cross-study consistency and separate 38-dataset ranking checks.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Differential abundance tool** | A statistical program that tests which bacteria are significantly more or less abundant in one group of samples compared with another. |
| **Prevalence filtering** | Dropping ultra-rare bacteria that show up in fewer than 10% of samples before running tests, which reduces noise and makes different tools agree more often. |
| **Consensus overlap** | The percentage of flagged bacteria that almost all tools (more than 12 out of 14) agree on. |
| **Null split (fake-group) test** | Taking samples from a single group and randomly dividing them in half so there is no real difference. Any bacterium flagged as different is a false alarm. |
| **Average % flagged vs. % of runs with a false alarm** | When there are no real differences, flagging even 1 out of 1,000 bacteria makes the average share tiny (0.1%)—yet from a strict false-discovery perspective, 100% of that run's discoveries were false alarms. |

### What our audit found

1. **Different tools gave dramatically different answers on the same data.** Across 38 unfiltered datasets, the most permissive tool flagged **40.5%** of bacteria on average versus **0.8%** for the most conservative (**49-fold** gap; **32.5%** vs. **3.8%** after filtering).
2. **Dataset traits strongly influenced tool behavior.** Even after stricter multiple-testing corrections not shown in the paper, **68 of 68** filtered links (and 50 of 68 unfiltered) between dataset traits and hit rates survived.
3. **Filtering rare bacteria more than doubled agreement, and conservative tools were more consistent.** Consensus across >12 tools jumped from **17.3%** to **38.6%** after filtering. Across five diarrhea studies, **ALDEx2** led cross-study consistency (**1.35-fold** above chance vs. **1.11-fold** for a permissive tool).
4. **Important nuance on shuffled null false alarms.** The authors' average-%-flagged numbers reproduced accurately, but under a true null, strict false-discovery rate is the share of runs with *at least one* false hit. Across 800 filtered null runs, **edgeR** (**98.6%**) and **LEfSe** (**99.9%**) failed almost every run, **ALDEx2** stayed controlled (**0.75%**, 6/800), and **ANCOM-II**—near-zero by average-% (0.03%)—triggered a false alarm in **25.1%** of runs (201/800).

> [!NOTE]
> **What should I take away?**
>
> This study's main warning is well supported and reproducible: microbiome conclusions depend heavily on which statistical tool is chosen, filtering rare microbes improves agreement, and conservative methods like ALDEx2 keep false alarms low.
>
> Our overall verdict is **Holds**, with a transparent qualification that one conservative tool (ANCOM-II) still triggered at least one false hit in a quarter of null runs when measured by strict false-discovery rules.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Nearing et al.* (*Nature Communications*, 2022, PMC8763921), a landmark benchmark comparing 14 differential abundance (DA) methods across 38 16S rRNA datasets (N = 9,405 samples; 10,425 across all 41 datasets). The study was audited directly from the authors' staged benchmark outputs (plotting data, source Excel workbook, display tables, and analysis pipeline). *Scope disclosure:* this verdict certifies downstream summary/statistical reproduction and pipeline code verification from the authors' staged benchmark outputs, not re-execution of all 14 R/Bioconductor DA packages from raw sequencing reads.

### 1. Clinical and scientific question
Microbiome case–control studies routinely claim disease-associated taxa using a single differential abundance package. Nearing et al. tested whether 14 widely used DA tools agree across 38 real datasets, how dataset properties confound tool hit rates, whether 10% prevalence filtering improves consensus, and which tools control false positives under single-group null splits and replicate consistently across five independent diarrhea cohorts.

### 2. What held up (4 of 5 primary claim families)
- **49-fold inter-tool divergence (C1 — Holds):** Across all 38 datasets (38/38 ASV denominators matched), unfiltered mean % significant ASVs spans **40.47%** for limma voom (TMMwsp) down to **0.83%** for ANCOM-II (nearly 49×). After 10% prevalence filtering, edgeR averages **32.53%** versus **3.83%** for ANCOM-II, while ALDEx2 uniquely increases total hits (7,429 → 10,323; see Figure 1).
- **Dataset-attribute confounding survives BH-FDR (C2 — Holds):** Although Figure 2 reports uncorrected p < 0.05 Spearman correlations, applying Benjamini–Hochberg FDR correction separately to **126** unfiltered tests and **112** filtered tests preserves **50/68 (73.5%)** unfiltered and **68/68 (100%)** filtered nominal associations (including 13 tools correlated with Aitchison effect size).
- **Prevalence filtering doubles consensus and PCoA is deduplication-invariant (C3 — Holds):** Mean >12-tool consensus overlap more than doubles from **17.33%** unfiltered to **38.63%** filtered. Deduplicating the 14 workflows down to 11 unique method families leaves PC1 tool ordering virtually unchanged (|r_PC1| = 0.9993 unfiltered; 0.9924–0.9981 filtered).
- **Cross-study diarrhea consistency and separate Supp. Fig. 3 AUROCs (C5 — Holds):** Two distinct analyses are summarized here. First, in **Table 2** across **5 diarrhea cohorts (218 shared genera)**, ALDEx2 leads cross-study consistency at **1.353-fold** (p < 0.001) versus **1.105-fold** for edgeR. Second, in **Supplementary Figure 3A/B** (two separate **14 × 38** tool-by-dataset tables scored on a 0–1 ranking scale where 0.50 is chance and values below 0.50 are worse than chance), ANCOM-II has **31/38** nonmissing datasets in each table (7 missing) and achieves the highest available-case mean AUROC (**0.7929** relative abundance; **0.8077** CLR); because tool-specific availability differs across the 38 datasets (20–38/38), selecting the highest available-case mean is descriptive rather than a paired superiority test.

### 3. Qualified nuance on Figure 4 null splits (C4 — Fragile)
- **Estimand conflation (percent significant vs. formal complete-null empirical FDR):** The authors' plotted descriptive metric—mean % significant ASVs per null split—reproduces accurately from the source workbook (filtered edgeR **10.35%**, LEfSe **4.33%**, ANCOM-II **0.0292%**, ALDEx2 **0.0040%**). However, under a complete null (zero true positives), any run with ≥1 discovery has false discovery proportion equal to 1, so formal complete-null empirical FDR equals the proportion of runs with ≥1 false hit. Across 800 unique filtered runs per tool (8 datasets × 100 dependent sub-samplings; 0 duplicate keys), complete-null empirical FDR is **98.625%** (789/800) for edgeR, **99.875%** (799/800) for LEfSe, **38.875%** (311/800) for limma voom (TMM), **25.125%** (201/800) for ANCOM-II (and **40.857%**, 143/350 unfiltered), and **0.750%** (6/800) for ALDEx2 (**0.000%**, 0/440 unfiltered; see Figure 2).
- **Consequence:** ALDEx2 genuinely controls formal complete-null empirical FDR below 5%, whereas ANCOM-II does **not** achieve <5% formal FDR despite flagging a tiny fraction of ASVs per run. Separately, in the GitHub repository, the filtered Figure 4B CSV accidentally duplicates the unfiltered Figure 4A CSV (19,880 rows), whereas the source Excel workbook preserves the distinct 11,200 valid filtered rows.

### 4. Clinical and editorial implications
For researchers and editors, the study's practical guidance holds strongly: single-method microbiome DA claims (especially from edgeR or LEfSe) are highly fragile, 10% prevalence filtering substantially improves cross-tool consensus, and ALDEx2 provides both the tightest formal null FDR control and strongest cross-study consistency.

### 5. What additional evidence would extend the evaluation
Re-executing all 14 R/Bioconductor DA packages end-to-end from raw 16S count tables and fixing the duplicated Figure 4B data file in the public archive would complete full upstream provenance.

### Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets

![Figure 1 · Plain-English Summary: 14 DA Tools Diverge by Up to 49× Across 38 Datasets](./figures/fig1_layer1_plain_english.png)

*Across 38 16S datasets (9,405 samples), limma voom (TMMwsp) flags 40.5% of ASVs on average unfiltered (edgeR 32.5% filtered), whereas conservative ANCOM-II flags just 0.83% unfiltered and 3.83% filtered.*

> [!NOTE]
> **Why the Study-Level Verdict Is 'Holds' (With C4 Qualified as Fragile)**
>
> We assign **Holds** at the study level because the manuscript's central thesis—49-fold inter-tool divergence across 38 datasets, confounder sensitivity surviving BH-FDR, doubled consensus after filtering, and superior ALDEx2 consistency and null control—replicates cleanly across 4 of 5 primary claim families (C1, C2, C3, C5). C4 is transparently qualified as **Fragile** because ANCOM-II has 25.1% formal complete-null empirical FDR (201/800 filtered runs) despite a 0.029% mean % significant ASVs.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_07/reproduce_audit.py` (`audit_metrics.json`) directly from the authors' staged `Plotting_data`, `source_data_all.xlsx`, `Display_items`, and `Pipeline_scripts/` R scripts (see Figure 2).

### Table 2.1 · Summary of Five Primary Claim Families and Sensitivity Checks

| Claim Family | Scope & Denominator | Reconstructed Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **C1 · Fig. 1A/1B Tool Spread** | 38 datasets (N = 9,405 samples; 38/38 matched) | Unfilt: `limma` **40.47%** vs. `ANCOM-II` **0.83%**; Filt: `edgeR` **32.53%** vs. **3.83%** | `ALDEx2` uniquely increases hits after filtering (7,429 → 10,323) | Holds |
| **C2 · Fig. 2A/2B Confounders** | 126 unfilt / 112 filt Spearman pairs (68 nominal) | BH-FDR < 0.05: **50/68 (73.5%)** unfilt; **68/68 (100%)** filt | 13 tools pass BH-FDR on Aitchison effect size | Holds |
| **C3 · Fig. 3 Overlap & PCoA** | 14 tools across 38 datasets | >12-tool overlap: **17.33% → 38.63%** after filtering | 11-family dedup PCoA \|r_PC1\| = **0.9993** (unfilt) / **0.9924** (filt) | Holds |
| **C4 · Fig. 4A/4B Null Splits** | 8 datasets × 100 reps = **800** filtered runs per tool | Mean % sig reproduces (`ANCOM-II` **0.0292%**, `ALDEx2` **0.0040%**); formal FDR: `edgeR` **98.6%**, `ANCOM-II` **25.1%**, `ALDEx2` **0.75%** | Unfilt formal FDR: `ANCOM-II` **40.9%** (143/350), `ALDEx2` **0.0%** (0/440) | Fragile |
| **C5 · Table 2 & Supp. Fig. 3** | Table 2: 5 diarrhea studies (218 genera); Supp. Fig. 3A/B: two 14 × 38 tables (`ANCOM-II` 31/38 valid each) | Table 2: `ALDEx2` **1.353** vs. `edgeR` **1.105**; Supp. Fig. 3A/B highest avail.-case mean AUROC: `ANCOM-II` **0.7929 / 0.8077** (0–1 scale) | Tool availability varies (20–38/38; not a paired superiority test); `Run_ANCOM.R` `group_var = NULL`, `zero_cut = 0.90` | Holds |

### 1. Detection Rate Spread, Dataset Confounders, and Consensus Overlap (C1–C3)
- **Question answered:** Do the headline 49-fold inter-tool spread, dataset-characteristic correlations, and prevalence-filtering consensus gains survive exact denominator matching, BH-FDR multiplicity control, and deduplication of correlated tool variants?
- **C1 (Tool spread):** Matching all 38/38 dataset ASV denominators from `ASV_nonfilt_nums.txt` and `ASV_filt_nums.txt` reproduces `limma voom (TMMwsp)` mean **40.469%** vs. `ANCOM-II` **0.825%** unfiltered, and `edgeR` **32.528%** vs. `ANCOM-II` **3.829%** filtered, while `ALDEx2` uniquely gains hits after filtering (7,429 → 10,323).
- **C2 (Confounders under BH-FDR):** The paper reported nominal p < 0.05 Spearman correlations in Figure 2. Applying BH-FDR across all 126 unfiltered and 112 filtered pairs retains **50 of 68 (73.5%)** unfiltered and **68 of 68 (100%)** filtered associations, confirming that dataset properties (especially Aitchison effect size, significant across 13 tools) genuinely drive tool outputs.
- **C3 (Consensus & PCoA deduplication):** 10% prevalence filtering raises mean >12-tool overlap from **17.328%** to **38.633%**. Because 14 workflows include three closely related variants (`limma voom TMM/TMMwsp`, `MaAsLin2/rare`, `Wilcoxon CLR/rare`), we deduplicated to 11 unique method families under two alternative drop sets (`dedupA` and `dedupB`); classical PCoA PC1 coordinates remained nearly identical (|r_PC1| = 0.9993 unfiltered; 0.9924 and 0.9981 filtered).

### 2. Separating Descriptive % Significant ASVs from Formal Complete-Null Empirical FDR (C4)
- **Functional explanation before notation:** Under a complete null (no true differential taxa), every rejected feature is a false positive. Consequently, the false discovery proportion (FDP) of a single run is either 0 (if zero features are called significant) or 1 (if *even one* feature is called significant). Averaging FDP across runs yields the **formal complete-null empirical FDR**—which equals the fraction of runs with at least one false hit (`V_runs / total_runs`). By contrast, the manuscript plots the average *percentage of tested ASVs called significant per run* (`Percent_sig`) and informally calls it FDR.
- **Audit findings on `source_data_all.xlsx`:** First, we discovered that the repository's `Figure4B_boxplots.csv.gz` accidentally duplicates `Figure4A_boxplots.csv.gz` (19,880 identical rows), whereas `source_data_all.xlsx` contains the distinct 11,200 valid filtered rows (800 unique `(Dataset, Replicate, Tool)` runs per tool, 0 duplicate keys) and 9,940 valid unfiltered rows. Second, contrasting both estimands on the filtered 800-run benchmark separates tools cleanly:
  - `edgeR`: mean % sig **10.35%** (dataset means 0.69%–27.86%) vs. formal empirical FDR **98.625%** (789/800).
  - `LEfSe`: mean % sig **4.33%** vs. formal empirical FDR **99.875%** (799/800).
  - `limma voom (TMM)`: mean % sig **1.52%** vs. formal empirical FDR **38.875%** (311/800).
  - `ANCOM-II`: mean % sig **0.0292%** vs. formal empirical FDR **25.125%** (201/800; unfiltered **40.857%**, 143/350).
  - `ALDEx2`: mean % sig **0.0040%** vs. formal empirical FDR **0.750%** (6/800; unfiltered **0.000%**, 0/440).
- **Qualification:** Because the 100 splits per dataset repeatedly subsample the same single-group pool, runs within a dataset are dependent; nevertheless, the estimand gap clearly shows that `ALDEx2` controls formal complete-null FDR below 5% whereas `ANCOM-II` does not.

### 3. Diarrhea Consistency (Table 2), Separate Supp. Fig. 3A/B AUROCs, and R Script Audit (C5)
- **Table 2 diarrhea consistency (5 studies, 218 shared genera):** `Table2_diarrhea_consistency.tsv` reproduces `ALDEx2` leading cross-study consistency at **1.353-fold** versus **1.105-fold** for `edgeR`.
- **Supplementary Figure 3A/B AUROCs (two separate 14 × 38 tables):** `Supp_Fig3A.csv.gz` (relative abundance) and `Supp_Fig3B.csv.gz` (CLR) each store 14 tools across 38 datasets on a 0–1 ranking scale (0.50 = chance; values below 0.50 are worse than chance; 1.00 = perfect separation). Tool-specific dataset availability differs (20–38 nonmissing datasets per tool); `ANCOM-II` has **31/38** nonmissing entries in each table (7 missing) and achieves the highest available-case mean AUROC (**0.7929** relative abundance, **0.8077** CLR). Selecting the highest available-case mean across differing nonmissing subsets is descriptive and does not represent a paired superiority test.
- **R script check:** Direct inspection of `Run_ANCOM.R` confirms `group_var = NULL` and `zero_cut = 0.90`.

### Figure 2 · Consensus Overlap, BH-FDR Survival & Fig. 4B Mean % Sig. vs Complete-Null Empirical FDR

![Figure 2 · Consensus Overlap, BH-FDR Survival & Fig. 4B Mean % Sig. vs Complete-Null Empirical FDR](./figures/fig2_layer2_overlap_and_null_fdr.png)

*Left: Prevalence filtering more than doubles >12-tool overlap (17.3% → 38.6%), and 100% of filtered Fig 2B nominal correlations survive BH-FDR. Right: On 800 filtered null runs per tool (8 datasets × 100 replicates), ANCOM-II averages 0.029% ASVs significant but has 25.1% complete-null empirical FDR (201/800 runs with ≥1 hit), whereas ALDEx2 stays controlled at 0.75% (6/800) and edgeR/LEfSe reach 98.6%/99.9%.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_07/reproduce_audit.py` against `data/case_07/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (86 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Nearing et al., *Nature Communications* (2022), DOI `10.1038/s41467-022-28034-z`, PMCID `PMC8763921`.
- **Deposited repository:** `nearinj/Comparison_of_DA_microbiome_methods` (`Plotting_data/Main_Figures/*`, `Plotting_data/Supp_figures/*`, `Plotting_data/source_data_all.xlsx`, `Display_items/Tables/*`, `Misc_datafiles/ASV_*_nums.txt`, and `Pipeline_scripts/Tool_scripts/Run_ANCOM.R`).
- **Scope boundary:** Downstream summary/statistical reproduction and R pipeline code verification; raw 16S ASV tables were not re-run through all 14 R/Bioconductor packages.

### 2. Packaging & Estimand Notes
- **Repository CSV bug (`fig4b_csv_duplicates_fig4a = true`):** `Figure4B_boxplots.csv.gz` duplicates `Figure4A_boxplots.csv.gz` (19,880 rows). All Fig. 4 audit metrics read directly from `source_data_all.xlsx` (where the unfiltered Fig. 4A tab is mislabeled `Figure4A_boxplots (filt)` but verified by ASV counts to be unfiltered).
- **Key uniqueness:** Validated 0 duplicate `(Dataset, Replicate number, Tool)` keys across 9,940 valid unfiltered rows and 11,200 valid filtered rows.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_07
uv run --frozen python case_07/reproduce_audit.py
uv run --frozen python case_07/make_figures.py
```

### Table 3.1 · Cohort & Benchmark Accounting

| Benchmark / Dataset | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| Main 38 16S datasets | `Supplemental Data 1.xlsx`, `Figure1A/B` | 38 datasets, 9,405 samples (41 sets = 10,425) | C1 tool detection spread (38/38 matched) |
| Fig. 2 Spearman matrices | `Figure2A/B_rho.csv.gz`, `pval.csv.gz` | 126 unfilt / 112 filt pairs (68 nominal each) | C2 BH-FDR multiplicity audit |
| Fig. 3 overlap & PCoA | `Figure3A–D` | 14 tools → 11 unique method families | C3 filtering consensus & deduplicated PCoA |
| Fig. 4 null-split runs | `source_data_all.xlsx` | 800 unique filtered runs per tool (11,200 valid rows) | C4 descriptive `% sig` vs. formal complete-null FDR |
| Diarrhea consistency | `Table2_diarrhea_consistency.tsv` | 5 studies, 218 shared genera | C5 cross-study consistency (`ALDEx2` vs. `edgeR`) |
| Supp. Fig. 3A/B AUROCs | `Supp_Fig3A.csv.gz`, `Supp_Fig3B.csv.gz` | Two 14 × 38 tables; `ANCOM-II` 31/38 nonmissing each (tools 20–38/38) | C5 separate available-case mean AUROC (0–1 scale; descriptive) |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| Fig. 1A unfiltered spread (`limma` vs. `ANCOM-II`) | `fig1a_limma_tmmwsp_mean_pct` / `fig1a_ancom_mean_pct` | 40.469% / 0.825% | 38/38 datasets matched; filtered `edgeR` 32.528% vs. `ANCOM-II` 3.829% |
| Fig. 2 BH-FDR survival (unfilt / filt) | `fig2a_bh_sig` / `fig2b_bh_sig` | 50 of 68 / 68 of 68 | `fig2a_bh_survival_prop` = 0.7353; `fig2b_bh_survival_prop` = 1.0000 |
| Fig. 3 >12-tool overlap & dedup PCoA | `fig3a_gt12_mean_pct` → `fig3b_gt12_mean_pct` | 17.328% → 38.633% | 11-family \|r_PC1\|: `fig3c_dedupA_r_pc1` = 0.9993, `fig3d_dedupA_r_pc1` = 0.9924 |
| Fig. 4B filtered `ANCOM-II` (% sig vs. formal FDR) | `fig4b_filt_ancom2_mean_pct_sig` / `fig4b_filt_ancom2_empirical_fdr_pct` | 0.0292% / 25.125% | 201/800 runs with ≥1 hit (unfilt 40.857%, 143/350) |
| Fig. 4B filtered `ALDEx2` (% sig vs. formal FDR) | `fig4b_filt_aldex2_mean_pct_sig` / `fig4b_filt_aldex2_empirical_fdr_pct` | 0.0040% / 0.750% | 6/800 runs with ≥1 hit (unfilt 0.000%, 0/440) |
| Fig. 4B filtered `edgeR` / `LEfSe` formal FDR | `fig4b_filt_edger_empirical_fdr_pct` / `fig4b_filt_lefse_empirical_fdr_pct` | 98.625% / 99.875% | 789/800 (`edgeR`, mean % sig 10.35%) & 799/800 (`LEfSe`, mean 4.33%) |
| Table 2 diarrhea consistency (5 studies, 218 genera) | `table2_aldex2_fold` / `table2_edger_fold` | 1.353 / 1.105 | Observed/expected cross-study genus consistency ratio |
| Supp. Fig. 3A/B AUROCs (two 14 × 38 tables) | `supp_fig3a_top_auroc` (`supp_fig3a_ancom2_valid_n` / `supp_fig3a_n_datasets`) & `supp_fig3b_top_auroc` (`supp_fig3b_ancom2_valid_n` / `supp_fig3b_n_datasets`) | 0.7929 (31/38) & 0.8077 (31/38) | Separate from Table 2; `supp_fig3a_n_tools` = 14, `supp_fig3b_n_tools` = 14; highest avail.-case mean (`ANCOM-II`, 0–1 scale; not a paired test) |
