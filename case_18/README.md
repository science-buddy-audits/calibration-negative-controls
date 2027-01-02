# The case for using mapped exonic non-duplicate reads when reporting RNA-sequencing depth: examples from pediatric cancer datasets

**Independent Audit Brief · `CASE_18`** — **Verdict: Headline Conclusion Holds**

*The primary findings reproduce cleanly across 2,179 cancer RNA-sequencing datasets: typically 50.2% of reads are short RNA fragments, excluding repeat copies, that map to recorded gene regions retained in processed RNA (MEND reads).*

- **Paper:** Beale et al., GigaScience (2021) · Negative Control (Wave 2)
- **DOI:** [10.1093/gigascience/giab011](https://doi.org/10.1093/gigascience/giab011)
- **Full Text:** [PMC7955155](https://pmc.ncbi.nlm.nih.gov/articles/PMC7955155/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_18_audit_brief.pdf](./case_18_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_18
uv run python case_18/reproduce_audit.py
uv run python case_18/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **MEND read share** | `50.2% median` | Across 2,179 tumor datasets in 48 cohorts, typically 50.2% of reads are short RNA fragments, excluding repeat copies, that map to recorded gene regions retained in processed RNA. |
| **Standard depth check** | `16.3% low-MEND` | Among 2,078 datasets meeting >30M mapped reads, 339 (16.3%) had <25% MEND; 339 of 355 low-MEND datasets passed. |
| **Sensitivity checks** | `50.2% to 58.9%` | The median MEND share held after removing duplicate count rows, excluding Cohort 4, or weighting all 48 cohorts equally. |

> [!TIP]
> **What did we find?**
>
> The primary empirical findings in this 48-cohort sequencing quality survey reproduced cleanly across 2,179 public cancer datasets. In a typical dataset, roughly half of all sequencing reads do not map to the genome, are repeat copies, or fall outside recorded gene regions retained in processed RNA—leaving 50.2% as short RNA fragments, excluding repeat copies, that map to recorded gene regions retained in processed RNA (MEND reads). Standard mapped-read guidelines (>30M mapped reads) still pass 339 of 2,078 qualifying datasets with under 25% MEND reads. Secondary caveats about timing populations, wording, and gene-detection proxies do not change this core conclusion.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When cancer researchers study gene activity in a tumor, they sequence millions of short RNA fragments—called **reads**—from each sample. Guidelines usually judge depth by counting *total* or *mapped* reads (e.g., at least 30 million mapped reads). The authors argued those counts can mislead because many reads fall outside annotated exons, and proposed reporting **mapped exonic nonduplicate (MEND) reads**—unique mapped reads landing inside annotated exons (which include both protein-coding and non-coding exons; exonic status does not by itself establish protein coding or unique information content).

### What was measured and how

The researchers surveyed **2,179 public cancer sequencing datasets** across **48 tumor cohorts** (mostly pediatric/young-adult), splitting total reads into four disjoint buckets: **Unmapped** (did not align), **Duplicate** (redundant mapped copies), **Non-exonic** (mapped nonduplicate reads outside exons), and **MEND** (unique mapped exonic reads). They also compared MEND vs. full gene-expression runtimes (**382** expression times, **297** paired; in the 51–71M read band, **218** expression and **191** paired).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Sequencing read** | One short snippet of genetic sequence measured from a tumor sample. A typical dataset in this survey had about 61 million total reads. |
| **Mapped exonic nonduplicate (MEND) read** | A read that aligns to the human genome, falls inside an annotated exon region, and is not a duplicate copy. Exonic status measures genomic location, not whether a transcript is protein-coding. |
| **Sequential vs. total percentages** | The four non-overlapping read counts add up to 100% of total reads. However, the study's step-by-step loss percentages use smaller bases at each stage, so those four percentages do not add to 100%. |
| **Dataset-weighted vs. cohort-weighted** | Counting every sample equally gives larger cohorts more say; weighting each of the 48 cohorts equally checks whether a few very large studies skewed the average. |
| **Standard 30-million guideline** | A widely used public sequencing benchmark recommending at least 30 million mapped reads per sample. |

### What our audit found

1. **Typically, half of all sequencing reads are mapped exonic nonduplicate (MEND) reads.** The four disjoint read counts summed exactly to total reads in every dataset. Using step-by-step denominators, medians were **3.4%** unmapped (of total), **26.9%** duplicates (of mapped), and **24.8%** non-exonic (of mapped nonduplicate), leaving a median MEND share of **50.2%** of total reads (middle half **30.4%–61.3%**).
2. **The main finding survived every sensitivity test.** Removing 9 exact count-vector ties left the median at **50.2%**, dropping outlier Cohort 4 shifted it to **52.1%**, and equal cohort weighting gave **58.9%**. Across 36 cohorts with ≥10 libraries, the median within-cohort IQR was still **13.9 percentage points**.
3. **Standard depth guidelines pass most low-MEND libraries.** Among **2,078 qualifying datasets** (>30M mapped), **339 (16.3%)** had <25% MEND (**237/1,951 = 12.1%** excluding Cohort 4); conversely, **339/355 (95.5%)** of all <25%-MEND libraries passed that cutoff. In the 51–71M read band, marginal medians were **143 min** for MEND (191 libraries) vs. **289 min** for expression (218 libraries); on the **191 paired libraries**, medians were **143 vs. 282 min** (ratio **0.52**; **0.50** across all **297** pairs).
4. **Two minor caveats did not alter the conclusion.** One sentence mislabeled a 261/2,083 absolute-count filter (12.5%, reported as 13%) as <50% MEND (under >30M mapped, 1,042/2,078 = 50.1% had <50% MEND). Also, across 2,081 normal-QC libraries, non-exonic read counts still correlated with detected-gene count (≥1 count), so non-exonic reads should not be dismissed as zero-signal.

> [!NOTE]
> **What should I take away?**
>
> This study's central conclusion holds cleanly: across more than 2,100 public cancer sequencing datasets, roughly half of total reads are mapped exonic nonduplicate (MEND) reads, and standard mapped-read benchmarks pass 95.5% of low-MEND libraries.
>
> Our verdict is **Holds**—the primary numbers and sensitivity checks reproduced directly from the public data.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Beale et al.* (*GigaScience*, 2021; PMC7955155), a 48-cohort quality-control survey of 2,179 bulk RNA-sequencing datasets (primarily pediatric and young-adult tumors) advocating Mapped Exonic Non-Duplicate (MEND) read counts over total or mapped read depth. *Scope disclosure:* the complete 2,179-dataset survey table and runtime benchmarks are publicly deposited in the authors' GitHub repository, enabling exact offline verification.

### 1. Clinical and scientific question
Clinical genomics pipelines and public consortia (such as ENCODE) routinely specify RNA-seq quality thresholds in total or mapped reads (e.g., >30M mapped reads). Beale et al. asked what share of total sequencing depth consists of mapped exonic nonduplicate (MEND) reads across real-world tumor cohorts, and whether standard mapped-read cutoffs reliably flag low-MEND libraries. Note that MEND measures genomic annotation and deduplication status—exonic location does not by itself establish protein-coding status or biological information content.

### 2. What held up
- **Headline read composition reproduces to machine precision:** Disjoint absolute read counts (unmapped + duplicate + non-exonic + MEND) sum exactly to total reads, while the study's sequential loss fractions follow the multiplicative identity (max error 2.22 × 10⁻¹⁶). Because the sequential percentages use shrinking denominators—medians of **3.41%** unmapped of total reads, **26.89%** duplicate of mapped reads, and **24.77%** non-exonic of mapped nonduplicate (MND) reads—they do not add to 100%, leaving a dataset-weighted median MEND share of **50.22%** of total reads (IQR **30.44%–61.27%**; cohort-clustered bootstrap 95% CI 37.16%–57.98%; see Figure 1).
- **Wide compositional heterogeneity survives all sensitivity checks:** Removing 9 exact count-vector ties leaves the median MEND fraction at **50.21%**; excluding outlier-heavy Cohort 4 (which contains 72 libraries with >98% duplicates) yields **52.06%**; weighting all 48 cohorts equally yields **58.91%** (IQR 40.95%–63.23%). Across the 36 cohorts with at least 10 libraries, the median within-cohort MEND IQR is **13.89 percentage points**.
- **ENCODE >30M mapped guideline audit and runtime overhead hold (with distinct timing denominators):** Among **2,078 qualifying libraries** (>30M mapped reads), **339 (16.31%)** have <25% MEND (**237/1,951 = 12.15%** excluding Cohort 4); conversely, **339/355 (95.49%)** of all <25%-MEND libraries pass the >30M mapped cutoff. For runtime in the 51–71M total-read band, marginal medians are **143.3 min** for MEND (n = 191) versus **289.4 min** for full expression (n = 218); on the **191 within-band matched libraries**, medians are **143.3 vs. 282.2 min** (paired median ratio **0.520**), and across all **297 paired libraries** at any depth (out of 382 expression timings) the paired median ratio is **0.502**.
- **Depth–duplicate association attenuates within cohorts:** The pooled depth–duplicate Spearman correlation (**rho = 0.516**) weakens within cohorts (median **0.220**). In cohort-clustered OLS of duplicate fraction on log-scaled total sequencing depth, the read-length-adjusted slope is **+0.413** versus a cohort-adjusted slope of **+0.163** (p = 0.010), indicating that between-cohort differences explain a large share of the pooled trend without isolating a specific protocol cause.

### 3. Minor qualifications (do not alter the Holds verdict)
- **Localized ENCODE prose mislabeling:** One concluding sentence describes **261/2,083 (12.53%, reported as 13% [261])** datasets meeting >31M total reads and ≤15.5M MEND reads as having under 50% MEND reads, whereas under >30M mapped reads (n = 2,078), the fraction with under 50% MEND is **1,042/2,078 (50.14%)**. This minor numerator/denominator wording slip does not weaken—and in fact understates—the paper's practical argument.
- **Non-exonic gene-detection proxy qualification:** In normal-QC libraries (n = 2,081, 35 eligible cohorts with n ≥ 10), the count of detected Gencode v23 genes (≥1 count) correlates more strongly within cohorts with non-exonic read count (median rho **+0.785**) than with MEND read count (**+0.536**, higher in **28/35** cohorts), and the partial correlation using non-exonic **fraction** (controlling for cohort fixed effects and log10 MEND) is **+0.530** (approximate unadjusted-df residual Pearson p = 3.74 × 10⁻¹⁵¹). This shows non-exonic reads track detected-gene counts in this observational survey without proving a specific intronic or pre-mRNA mechanism.
- **Minor staged age-category metadata shift:** Staged pediatric/young-adult labels count 2,088 ped/AYA, 67 adult, and 24 unknown vs. 2,018 / 66 / 95 in manuscript prose.

### 4. Clinical and editorial implications
For clinical bioinformatics labs, sequencing cores, and consortium guidelines, reporting MEND read depth alongside total/mapped reads is empirically well-justified: mapped-read cutoffs alone pass 95.5% of low-MEND libraries and leave roughly one in six qualifying libraries below 25% MEND.

### 5. What evidence would further extend this work
Future benchmarks could pair MEND depth with downstream differential-expression and fusion-detection sensitivity curves across strand-specific ribo-depletion versus poly(A) protocols.

### Figure 1 · Plain-English Summary: Median Mapped Exonic Nonduplicate (MEND) Read Share

![Figure 1 · Plain-English Summary: Median Mapped Exonic Nonduplicate (MEND) Read Share](./figures/fig1_layer1_plain_english.png)

*Across 2,179 bulk RNA-seq datasets from 48 cohorts, the median mapped exonic nonduplicate (MEND) read fraction is 50.22% (IQR 30.44%–61.27%), remaining stable under count-vector deduplication (50.21%), Cohort 4 exclusion (52.06%), and cohort-equal weighting (58.91%).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the primary empirical conclusions—the 50.22% median MEND fraction, wide within- and between-cohort compositional spread, 16.31% low-MEND rate among ENCODE-qualifying libraries (95.49% of low-MEND libraries passing), cohort-attenuated depth–duplicate relationship, and ~50%–52% paired runtime ratio—reproduce cleanly from the unmodified 2,179-dataset survey matrix.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_18/reproduce_audit.py` (`audit_metrics.json`) on `survey_data.2020-12-24_13.49.16.txt` (N = 2,179 datasets across 48 cohorts; see Figure 2).

### Table 2.1 · Summary of Compositional Accounting, Sensitivity, ENCODE, and Proxy Checks

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Qualification | Status |
| --- | --- | --- | --- | --- |
| **Headline MEND Composition** | N = 2,179 datasets, 48 cohorts | Median **50.224698%** (IQR **30.435429%–61.269912%**) | Cluster 95% CI 37.16%–57.98%; sequential denominators (max err 2.22e-16) | Holds |
| **Weighting & Dedup Sensitivity** | Dedup (2,170), No-C4 (2,052), k = 48 | Count-vector dedup **50.21%**; Excl. C4 **52.06%** | Cohort-weighted (k = 48) **58.91%**; median within-cohort IQR **13.89 pp** (36 cohorts) | Holds |
| **Depth vs. Duplicate Fraction** | Pooled vs. within-cohort (k = 45) | Pooled Spearman **rho = 0.5161** (p = 1.28e-148) | Within-cohort med **0.2199**; read-length OLS **+0.413** vs cohort-FE **+0.163** | Holds |
| **ENCODE >30M Mapped Audit** | Mapped > 30M (n = 2,078); <25% MEND (n = 355) | **16.31%** (339/2,078) of qualifiers <25% MEND; **95.49%** (339/355) of low-MEND pass | Excl. Cohort 4: **12.15%** (237/1,951); C4 has 72 >98%-dup libraries | Holds |
| **ENCODE Prose Mislabeling** | Total > 31M (n = 2,083) vs. Mapped > 30M (n = 2,078) | Total > 31M & MEND <= 15.5M: **261/2,083 (12.53%)** (ms: 13% [261]) | Mapped > 30M & MEND < 50%: **1,042/2,078 (50.14%)** | Minor Caveat |
| **Runtime & Gene-Detection Proxy** | Runtime (51–71M: 218 expr / 191 MEND; 297 all-depth pairs); Normal QC (n = 2,081) | 51–71M marginal **289.38** vs **143.28 min**; matched 191: **282.15** vs **143.28** (ratio **0.520**); all-depth ratio **0.502** | Detected-gene count (≥1): NonEx count med rho **+0.785** > MEND **+0.536** (28/35 cohorts); fraction partial r **+0.530** | Qualified |

### 1. Compositional Identity and Weighting/Outlier Sensitivity
- **Question answered:** Does sequential read accounting hold exactly, and is the ~50% MEND median sensitive to cohort size imbalance, exact count-vector ties, or outlier Cohort 4?
- **Results:** Disjoint absolute counts (`Unmap_reads + Dup_reads + NonExonic_reads + MEND == Total_reads`) add exactly, while the sequential percentages—unmapped of total reads (median 3.41%, 77 libraries >25%), duplicate of mapped reads (26.89%, 426 libraries >50%), and non-exonic of mapped nonduplicate MND reads (24.77%, 330 libraries >50%)—use shrinking denominators and therefore do not sum to 100%; instead, `(1 - pct_unmap) * (1 - pct_dup) * (1 - pct_nonex) == pct_mend` holds to floating-point precision (max error = 2.22 × 10⁻¹⁶). The dataset-weighted median MEND share is 50.22% of total reads (1,000-draw cohort-clustered bootstrap 95% CI 37.16%–57.98%). Under sensitivity checks, removing 9 exact count-vector ties (n = 2,170) yields 50.21%, excluding Cohort 4 (n = 2,052; Cohort 4 contains 72 libraries with >98% duplicates and 78 with <100 detected genes) yields 52.06%, and equal cohort weighting (k = 48) yields 58.91%. Cohort fixed effects explain R² = 0.632 of MEND variance, yet within-cohort dispersion remains substantial: across k = 36 cohorts with n ≥ 10, the **median within-cohort MEND IQR is 13.89 percentage points** (median within-cohort range = 50.33 pp).

### 2. Depth–Duplicate Association and ENCODE Threshold Audit
- **Depth vs. duplicate fraction:** Globally, `Total_reads` correlates with duplicate fraction (Spearman rho = 0.5161, p = 1.28 × 10⁻¹⁴⁸; 0.4373 excluding Cohort 4). Within cohorts (k = 45), the median Spearman correlation attenuates to 0.2199, and the cohort-demeaned rank correlation is r = 0.1173 (approximate unadjusted-df residual Pearson p = 4.02 × 10⁻⁸, using ordinary Pearson degrees of freedom despite 48 fitted cohort means). In cohort-clustered OLS of `pct_dup` on `log10(Total_reads)`, the **read-length-adjusted slope is +0.4134** (`seq_length` controls, p = 1.47 × 10⁻¹²) whereas the **cohort-adjusted slope is +0.1633** (cohort fixed effects, p = 0.0100)—showing that between-cohort variation explains much of the pooled slope without identifying a specific protocol cause.
- **ENCODE >30M Mapped audit (both conditional directions):** Among 2,078 qualifying libraries with `Mapped` > 30M, **339/2,078 (16.31%)** have <25% MEND (**237/1,951 = 12.15%** excluding Cohort 4), and **1,042/2,078 (50.14%)** have <50% MEND. Conditioning instead on low-MEND libraries (<25% MEND, n = 355), **339/355 (95.49%)** pass the `Mapped` > 30M threshold. Separately, the authors' Rmd filter (`Total_reads` > 31M, n = 2,083, `MEND` ≤ 15.5M) yields 261/2,083 (12.53%, matching manuscript 13% [261], and 134 or 6.43% <10% MEND)—clarifying the localized prose mislabeling without weakening the paper's conclusion.

### 3. Runtime Populations and Non-Exonic Gene-Detection Proxy
- **Runtime (marginal vs. paired populations):** Across all sequencing depths, 382 libraries have non-missing expression runtimes and 297 have paired expression and MEND runtimes (all-depth paired median ratio = **0.5022**). Within the 51–71M total-read band, marginal medians use distinct denominators: **289.38 min** for expression (n = 218) versus **143.28 min** for MEND (n = 191). Restricting to the **191 within-band matched libraries** with both timings gives **282.15 min** (expression) vs. **143.28 min** (MEND), with within-band paired median ratio = **0.5201**.
- **Detected-gene count proxy qualification (n = 2,081 normal-QC libraries, k = 35 eligible cohorts with n ≥ 10):** Using `genes_with_at_least_1_count` (count of genes with ≥1 read count), within-cohort **count-based** Spearman correlations are higher for `NonExonic_reads` (median rho = **+0.7846**) than for `MEND` (**+0.5360**), exceeding MEND in **28/35** cohorts (exact binomial p = 5.08 × 10⁻⁴). In standardized cohort-FE OLS on `log10` read counts, `log_NonExonic_reads` carries beta = +2,552.96 genes/SD (HC3 p = 1.70 × 10⁻⁶⁷) versus +263.80 for `log_MEND` (p = 0.0737). Separately, the partial correlation of **non-exonic fraction** (`pct_nonex`) with detected-gene count after residualizing on cohort fixed effects and `log10(MEND)` is **r = +0.5301** (approximate unadjusted-df residual Pearson p = 3.74 × 10⁻¹⁵¹, using ordinary Pearson df despite fitted controls). These observational associations qualify that non-exonic reads track detected-gene counts without establishing a proven intronic mechanism.

### Figure 2 · Read-Type Composition & ENCODE Guideline Audit

![Figure 2 · Read-Type Composition & ENCODE Guideline Audit](./figures/fig2_layer2_composition_and_encode.png)

*Left: Dataset-weighted (N=2,179) vs cohort-weighted (k=48) medians using sequential denominators—unmapped (% of total), duplicate (% of mapped), non-exonic (% of mapped nonduplicate, MND), and MEND (% of total); disjoint counts add to total reads, whereas sequential percentages do not sum to 100%. Right: Among 2,078 libraries meeting Mapped >30M, 339/2,078 (16.31%) have <25% MEND (237/1,951 = 12.15% excluding Cohort 4; conversely, 339/355 = 95.49% of <25% MEND libraries pass Mapped >30M) and 1,042/2,078 (50.14%) have <50% MEND—distinct in both numerator and denominator from the 261/2,083 (12.53%) subset under Total_reads >31M and MEND <=15.5M (manuscript reports 13% [261]).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_18/reproduce_audit.py` (`audit_metrics.json`, 99 flat keys) against `survey_data.2020-12-24_13.49.16.txt` in `MEND_qc_survey/inputs/`.

### 1. Input Artifacts & Accounting Definitions
- **Manuscript:** Beale et al., *GigaScience* (2021), DOI 10.1093/gigascience/giab011, PMCID PMC7955155 (`UCSC-Treehouse/MEND_qc_survey`).
- **Source table:** `inputs/survey_data.2020-12-24_13.49.16.txt` (2,179 rows, 48 `cohort_code` values).
- **Disjoint counts vs. sequential fractions:** Absolute disjoint counts (`Unmap_reads`, `Dup_reads`, `NonExonic_reads`, `MEND`) sum identically to `Total_reads`. Sequential fractions use shrinking denominators—`pct_unmap = (Total_reads - Mapped) / Total_reads`, `pct_dup = (Mapped - MND) / Mapped`, `pct_nonex = (MND - MEND) / MND`, `pct_mend = MEND / Total_reads`—and therefore satisfy `(1 - pct_unmap) * (1 - pct_dup) * (1 - pct_nonex) == pct_mend` rather than summing to 1. Cohort-clustered bootstrap uses 1,000 cohort resamples with `np.random.default_rng(42)`.

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_18
uv run --frozen python case_18/reproduce_audit.py
uv run --frozen python case_18/make_figures.py
```

### Table 3.1 · Cohort Accounting & Compositional Sensitivity Metrics

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Survey size & total depth | `n_datasets` / `n_cohorts` / `total_reads_median_m` | 2,179 datasets / 48 cohorts / 61.169449M | IQR 48.819693M–102.116162M; `max_accounting_error` = 2.22e-16 |
| Dataset-weighted MEND median & IQR | `dataset_weighted_mend_median_pct`, `dataset_weighted_mend_iqr_low_pct`, `dataset_weighted_mend_iqr_high_pct` | 50.224698% (30.435429%–61.269912%) | Cluster bootstrap 95% CI 37.161283%–57.975073% (% of `Total_reads`) |
| Sequential loss medians (non-additive) | `dataset_weighted_unmap_median_pct`, `dataset_weighted_dup_median_pct`, `dataset_weighted_nonex_median_pct` | Unmap 3.413874% (% Total) / Dup 26.886522% (% Mapped) / NonEx 24.769147% (% MND) | Tail counts: >25% unmap = 77; >50% dup = 426; >50% nonex = 330 |
| Cohort-weighted & sensitivity medians | `cohort_weighted_mend_median_pct`, `count_vector_dedup_mend_median_pct`, `excl_cohort4_mend_median_pct`, `within_cohort_median_mend_iqr_pp` | 58.910576% / 50.210554% / 52.055755% / 13.891734 pp | Dedup n = 2,170 (9 ties); excl. C4 n = 2,052; median within-cohort IQR across `within_cohort_k_ge10` = 36 cohorts |
| Cohort fixed-effects R² | `cohort_fe_r2_mend`, `cohort_fe_r2_nonex`, `cohort_fe_r2_dup`, `cohort_fe_r2_unmap` | 0.632058 / 0.711792 / 0.596965 / 0.604453 | Cohort 4 (n = 127) has 72 libraries with >98% duplicates (max 39 genes) |

### Table 3.2 · Depth–Duplicate, ENCODE Audit, Runtime & Gene-Detection Proxy Metrics

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Depth vs. duplicate Spearman & OLS | `spearman_depth_dup_pooled`, `within_cohort_median_spearman_depth_dup`, `ols_dup_logtot_seqlen_beta`, `ols_dup_logtot_cohortfe_beta` | Pooled 0.516086 / Within-cohort 0.219867 / Read-length OLS +0.413365 / Cohort-FE OLS +0.163345 (p = 0.010036) | Excl. C4 Spearman 0.437275; OLS regresses `pct_dup` on `log10(Total_reads)`; FE rank partial r = 0.117273 (approx. unadjusted-df Pearson p = 4.02e-08) |
| ENCODE Mapped > 30M & reverse conditional | `encode_mapped_gt30m_lt25_mend_n`, `encode_mapped_gt30m_lt25_mend_pct`, `low_mend_lt25_n`, `low_mend_lt25_mapped_gt30m_pct`, `encode_mapped_gt30m_excl_c4_n`, `encode_mapped_gt30m_excl_c4_lt25_mend_n`, `encode_mapped_gt30m_excl_c4_lt25_mend_pct` | 339/2,078 (16.313763%) of qualifiers <25% MEND; 339/355 (95.492958%) of low-MEND pass; excl. C4: 237/1,951 (12.147617%) | <50% MEND among Mapped > 30M: 1,042/2,078 (50.144370%) |
| Rmd Total_reads > 31M (n = 2,083) | `rmd_total_gt31m_le155m_mend_n`, `rmd_total_gt31m_le155m_mend_pct`, `rmd_total_gt31m_lt10_mend_n`, `rmd_total_gt31m_lt10_mend_pct` | 261 (12.530005%) ≤15.5M / 134 (6.433029%) <10% | Matches manuscript 13% (261); resolves prose mislabeling |
| Runtime: 51–71M marginal vs. matched & all-depth | `runtime_51_71m_n_expr`, `runtime_51_71m_med_expr_min`, `runtime_51_71m_n_mend`, `runtime_51_71m_med_mend_min`, `runtime_51_71m_paired_n`, `runtime_51_71m_paired_med_expr_min`, `runtime_51_71m_paired_med_mend_min`, `runtime_51_71m_paired_ratio`, `runtime_paired_n`, `runtime_paired_ratio` | 51–71M marginal: 289.3763 min (n = 218) vs. 143.2796 min (n = 191); matched n = 191: 282.1540 vs. 143.2796 min (ratio 0.520093); all-depth paired n = 297 ratio 0.502230 | All-depth totals: `runtime_n_expr` = 382, `runtime_n_mend` = 297; legacy `runtime_51_71m_n` = 218 |
| Normal-QC detected-gene count proxy (n = 2,081) | `proxy_norm_qc_med_rho_nonex`, `proxy_norm_qc_med_rho_mend`, `proxy_norm_qc_partial_r_nonex`, `proxy_norm_qc_partial_p_nonex` | Count-based med rho: NonEx +0.784615 vs. MEND +0.535961 (28/35 cohorts, p = 5.08e-04); fraction partial r = +0.530116 (approx. unadjusted-df p = 3.74e-151) | Outcome: `genes_with_at_least_1_count` (≥1 count); `proxy_norm_qc_k_cohorts` = 35; staged age: 2,088/67/24 |
