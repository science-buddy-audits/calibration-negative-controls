# Exaggerated false positives by popular differential expression methods when analyzing human population samples

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

*The rank-based test produced zero discoveries in our matched-distribution runs and balanced shuffles, but unmodeled donor pairing, a script flag mismatch, and spread sensitivity weaken the broader comparison.*

- **Paper:** Li et al., Genome Biology (2022) · Negative Control
- **DOI:** [10.1186/s13059-022-02648-4](https://doi.org/10.1186/s13059-022-02648-4)
- **Full Text:** [PMC8922736](https://pmc.ncbi.nlm.nih.gov/articles/PMC8922736/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_09_audit_brief.pdf](./case_09_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_09
uv run python case_09/reproduce_audit.py
uv run python case_09/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Matched-null runs** | `0 of 20 families` | The rank-based test produced zero discoveries across 20 identical-distribution simulation families and balanced shuffles. |
| **Unmodeled pairing** | `401 of 401 pairs` | All 802 cancer and normal samples came from matched donor pairs but were analyzed as unrelated groups. |
| **Spread sensitivity** | `73% to 100% flagged` | When two groups had the same average but different spread, the rank test flagged most genes as different. |

> [!WARNING]
> **What did we find?**
>
> In our finite checks, the rank-based test recommended by this paper produced zero discoveries across 20 identical-distribution simulation families (1,000 genes each, 50/group) and averaged zero discoveries on balanced cancer shuffles. However, its broad case against standard gene-expression tools is fragile: all 401 staged cancer-versus-normal donor pairs (802 samples) were analyzed as unpaired, one real-data script called the wrong tool flag, two headline cohorts were unavailable locally, and the rank test flagged 73.1% (50/group) to 100.0% (200/group) of equal-average genes when group spread differed.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When biologists compare gene activity between large groups—such as tumor versus healthy tissue—they usually rely on specialized gene-count software. Li and colleagues argued that two popular tools produce far too many false alarms in large human studies and recommended a classic rank-based test instead. We audited their public code and staged cancer datasets to see what holds up and where hidden assumptions limit it.

### What was measured and how

We audited three public sources (note: an immunotherapy dataset and a healthy-tissue reference dataset were outside the staged files, and parametric count checks used an approximate Python count proxy rather than the original R packages):

- **Six staged cancer datasets & scripts:** **802 tissue samples** (401 tumor + 401 normal from the same **401 patients**), a 100-gene example dataset, and line-by-line review of the public analysis and plotting scripts.
- **Controlled simulations:** **20 independent matched-distribution families** of **1,000 genes** each at **50/group** (drawn from identical distributions) vs. a stress test (**1 family of 1,000 genes** per sample size) with the **exact same average** (100) but different spread.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Rank-based test** | A statistical test that lines up all measurements from lowest to highest and asks whether one group tends to rank higher than the other, rather than comparing their averages directly. |
| **Identical-distribution (exchangeable) null** | A baseline test where both groups are drawn from the exact same underlying distribution—so every feature of the distribution (not just the average and spread, which can match even when two distributions have different shapes) is identical and there is no real difference between groups. |
| **Paired donor samples** | When both a tumor sample and a normal tissue sample come from the same patient. Treating paired samples as unrelated strangers ignores patient-to-patient variation. |
| **Same average, different spread** | Two groups can have the exact same average value (say, 100) while one group clusters tightly around 100 and the other swings wildly between 0 and 500. A rank-based test can flag that shape difference even though the averages are identical. |
| **Script discrepancy vs. design choice** | Separating an unambiguous coding mismatch (passing the wrong tool option) from a deliberate, documented analysis choice or a sensitivity setting. |

### What our audit found

1. **Zero discoveries in our matched-distribution runs and balanced shuffles.** On 15 central and 15 random shuffles per liver and lung cancer cohort, the rank test averaged **0.0 discoveries**, and across **20 independent matched-distribution families of 1,000 genes at 50/group** it produced **0 discoveries** (0.0% of families)—empirical results on these finite runs rather than a universal guarantee of population false-discovery control.
2. **One confirmed script mismatch—distinct from three other caveats.** Code review found **1 confirmed mismatch** (passing the wrong method flag on real cancer data while passing the right flag on shuffled data), kept distinct from 1 documented design choice, 1 sensitivity setting left off, and 1 unresolved plotting-filename mismatch.
3. **All 401 patient pairs were analyzed as unrelated groups.** Across all six staged cohorts, **100% of samples (401 tumor + 401 normal from 401 donors; 802 total)** were paired yet analyzed unpaired. On **15 deliberately extreme-overlap lung shuffles**, **14 produced zero discoveries and 1 produced 144** (mean **9.6**, median **0**)—rejections driven by residual tumor–normal signal rather than verified false positives. Separately, **10 within-pair label flips** averaged **2.1 discoveries** under an approximate Python count proxy.
4. **Different spread with the same average triggered massive flagging.** In one stress family of 1,000 genes per sample size sharing the exact same average (100) but differing in spread, the rank test flagged **73.1%** vs. **1.5%** for an average-comparing test at **50/group**, and **100.0%** vs. **0.0%** at **200/group**, because rank tests detect shape differences even when averages match.

> [!NOTE]
> **What should I take away?**
>
> The rank-based test produced zero discoveries in our 20 matched-distribution simulation families and balanced shuffles, and the authors deserve credit for highlighting false-alarm risks in large human studies.
>
> However, unmodeled patient pairing across 401 donor pairs, a confirmed script mismatch, missing local headline datasets, and high sensitivity to unequal group spread make the paper's sweeping recommendation against standard gene-expression tools **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Li et al.* (*Genome Biology*, 2022, PMC8922736), which argued that DESeq2 and edgeR produce exaggerated false positives on large human population RNA-seq cohorts and recommended the non-parametric Wilcoxon rank-sum test instead. The study was audited directly against the authors' public analysis archive and permuted TCGA datasets. *Scope disclosure:* GSE91061 and GTEx matrices were outside the staged local inputs, and parametric Negative Binomial checks used an approximate Python method-of-moments count proxy (`NB-Log`) rather than re-executing R Bioconductor DESeq2/edgeR.

### 1. Clinical and scientific question
Large-sample bulk RNA-seq studies (such as TCGA tumor-versus-normal or population cohorts) routinely use parametric Negative Binomial generalized linear models (DESeq2, edgeR) to identify differentially expressed genes (DEGs). Li et al. claimed that these parametric tools suffer severe false-positive inflation on human population cohorts and recommended replacing them with the Wilcoxon rank-sum test whenever sample size exceeds roughly 8 per group.

### 2. What held up
- **Zero observed discoveries in finite matched-distribution and balanced-shuffle checks:** On staged TCGA-LIHC (N = 100) and TCGA-LUAD (N = 114), Wilcoxon averaged **0.0 discoveries** across the 15 central (IQR) and 15 random shuffles per cohort (BH < 0.01), and **0.060 discoveries** across 200 shuffles of the 100-gene example matrix (BH < 0.05). In our matched-distribution simulation (identical NB(μ = 100, size = 1.0) in both groups; **20 independent families of 1,000 genes at n = 50/group**), Wilcoxon produced **0 discoveries** (0.0% per-gene rejection and **0.0%** of families with any discovery; 0/20 families; see Figure 1). *Calibration note:* these finite-run observations and mean real-data discovery counts support calm null behavior in the tested regimes but do not by themselves establish universal population FDR control.

### 3. What weakens the broad comparative recommendation
- **Evidence-based author-script taxonomy (1 confirmed discrepancy + 3 distinct caveats):** Line-level inspection of the public analysis archive preserves a single confirmed discrepancy distinct from three caveats: (i) **1 confirmed implementation discrepancy**—`dataProcessing.sh` line **286** passes `-s=l` (`limma-voom`) instead of `-s=n` (`NOISeq`) for the TCGA real-data NOISeq call, whereas line **308** (TCGA permutations) uses `-s=n`; (ii) **1 documented methodological choice**—running DESeq2 without `filterByExpr`, consistent with manuscript Methods; (iii) **1 sensitivity concern**—running edgeR without `robust=TRUE` despite diagnosing outliers as the root cause; and (iv) **1 unresolved provenance inconsistency**—two plotting scripts reference differently named permutation result sets (see Figure 2).
- **100% unmodeled TCGA donor pairing and residual-signal shuffles:** Across all 6 staged TCGA cohorts (**802 samples** = 401 tumor + 401 matched normal), **401 of 401 donor pairs (100%)** are matched yet analyzed unpaired with unrestricted shuffles. Replaying the **15 deliberately extreme-overlap TCGA-LUAD shuffles** yielded **14 zeros and one result of 144 discoveries** (mean **9.6**, median **0**)—rejections under residual tumor–normal signal rather than verified false positives. Separately, **10 within-pair sign-flips** averaged **2.1 discoveries** under our approximate Python `NB-Log` count proxy (vs. 0.0 on balanced shuffles).
- **Estimand sensitivity under unequal dispersion (not exchangeable-null Type I error):** When two groups share an identical mean (100) but differ in dispersion (size 5.0 [dispersion 0.2] vs. size 0.5 [dispersion 2.0]), the exact tie-adjusted rank probability P(X > Y) + 0.5·P(X = Y) is **0.657953** (far from 0.5). In **1 simulated stress family of 1,000 genes per sample size**, Wilcoxon rejects **73.1%** vs. **1.5%** for Welch's raw t-test at **n = 50/group**, and **100.0%** vs. **0.0%** at **n = 200/group** (BH < 0.05; Figure 1). This reflects Wilcoxon's stochastic-equality estimand (noted by the authors in Discussion) rather than exchangeable-null Type I error. As exploratory context only, **75.5%** (TCGA-LIHC) and **58.1%** (TCGA-LUAD) of genes not rejected by Welch log2-CPM (BH ≥ 0.05) show >2× log2-CPM variance ratios.
- **Unstaged headline cohorts:** GSE91061 and GTEx were unavailable in the staged local bundle.

### 4. Clinical and editorial implications
For bioinformaticians and editors, Wilcoxon rank-sum showed zero discoveries in our identical-distribution runs, but it tests stochastic dominance rather than equality of means and cannot natively adjust for paired donors, batch covariates, or complex designs. Treating Wilcoxon as a drop-in replacement for DESeq2/edgeR without accounting for donor pairing or variance heterogeneity risks conflating dispersion shifts with mean expression changes.

### 5. What evidence would resolve the uncertainty
Staging GSE91061 and GTEx, correcting the TCGA real-data NOISeq dispatch flag (`dataProcessing.sh` line 286), clarifying figure file provenance, and re-benchmarking robust edgeR and paired-donor designs directly in R Bioconductor would resolve the remaining comparative uncertainties.

### Figure 1 · Matched-Null Discovery Check vs. Unequal-Dispersion Estimand Sensitivity

![Figure 1 · Matched-Null Discovery Check vs. Unequal-Dispersion Estimand Sensitivity](./figures/fig1_layer1_plain_english.png)

*In 20 independent identical-distribution NB families of 1,000 genes at n=50/group (rank probability 0.500), both Wilcoxon and Welch produced 0 discoveries (0/20 families; finite empirical check, not universal FDR proof). In the equal-mean unequal-dispersion stress test (1 family of 1,000 genes per sample size; disp 0.2 vs 2.0; exact tie-adjusted rank probability 0.657953), Wilcoxon rejects 73.1% vs. 1.5% for Welch at n=50/group and 100.0% vs. 0.0% for Welch at n=200/group (BH<0.05), reflecting stochastic-equality vs. mean-equality estimands.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because Wilcoxon produced 0 discoveries across our 20 matched-distribution simulation families (1,000 genes each, n = 50/group) and 0.0 mean discoveries on balanced TCGA shuffles, while the broad comparative indictment of parametric DEG tools is weakened by 1 confirmed NOISeq script discrepancy (`dataProcessing.sh` L286 vs. L308), 100% unmodeled donor pairing across 401 pairs (802 samples), unstaged GSE91061/GTEx cohorts, and Wilcoxon's 73.1%–100.0% rejection under equal-mean unequal-dispersion estimand sensitivity.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_09/reproduce_audit.py` (`audit_metrics.json`) on `xihuimeijing/DEGs_Analysis_FDR` and Zenodo record 6326786 (`permuted_datasets_TCGA.zip`; see Figures 1 and 2).

### Table 2.1 · Summary of Core Audit Checks, Script Taxonomy & Stress Tests

| Audit Check | Input / Scope | Observed Result | Control / Comparison | Status |
| --- | --- | --- | --- | --- |
| **Wilcoxon Balanced Shuffles** | `TCGA-LIHC` (N = 100), `LUAD` (N = 114) | 15 IQR & 15 random/cohort: **0.0** mean discoveries (BH < 0.01) | 100-gene example (200 shuffles, BH < 0.05): **0.060** mean | Holds |
| **Identical-Distribution NB Null** | 20 families × 1,000 genes (n = 50/grp) | **0** discoveries (**0.0%** per-gene, **0.0%** = 0/20 families) | Identical NB(μ=100, size=1.0), rank prob **0.500**; Welch **0.0%** | Holds |
| **Estimand-Sensitivity Stress Test** | 1 family × 1,000 genes/size; NB(μ=100, disp 0.2 vs 2.0) | n=50: Wilc **73.1%** vs Welch **1.5%**; n=200: **100.0%** vs **0.0%** | Exact tie-adjusted rank prob **0.657953** (≠ 0.5); BH < 0.05 | Fragile |
| **TCGA Donor Pairing & Shuffles** | 6 staged TCGA cohorts (**802** samples) | **401 / 401 (100%)** exact donor pairs analyzed unpaired | 15 ext-overlap `LUAD`: 14×0 & 1×144 (mean **9.6**, med 0); 10 paired flips `NB-Log` **2.1** | Fragile |
| **Author-Script Taxonomy (4 checks)** | `xihuimeijing/DEGs_Analysis_FDR` | **1 Confirmed** discrepancy (`dataProcessing.sh:286` `-s=l` vs `L308 -s=n`) | Distinct from 1 choice (`DESeq2`), 1 sensitivity (`edgeR`), 1 provenance (`1st-3rd`) | Fragile |
| **Exploratory TCGA Variance Ratios** | Welch-nonsig log2-CPM genes (BH ≥ 0.05) | `LIHC` **75.5%**, `LUAD` **58.1%** have log2-CPM var ratio > 2× | Exploratory heterogeneity context only; not proof of raw-count NB model | Context |

### 1. Matched-Distribution Null Runs vs. Equal-Mean Estimand Sensitivity
- **Question answered:** How many discoveries does Wilcoxon produce in finite identical-distribution simulations, and what happens when two groups have equal means (μ₁ = μ₂ = 100) but unequal Negative Binomial dispersion?
- **Functional explanation before notation:** A rank-sum test does not test whether two group averages are equal; it tests whether a random observation from Group 1 is equally likely to exceed a random observation from Group 2 (P(X > Y) + 0.5·P(X = Y) = 0.5). Under a skewed count distribution like the Negative Binomial, changing the dispersion while holding the mean fixed shifts the median and skews the ranks—so P(X > Y) + 0.5·P(X = Y) moves away from 0.5 even though the true mean difference is zero.
- **Results:** In our matched-distribution simulation (identical X, Y ~ NB(μ = 100, size = 1.0), exact rank probability 0.500) across **20 independent families of 1,000 genes at n = 50/group**, both Wilcoxon and Welch raw t-tests yielded **0 discoveries** (0.0% per-gene rejection and 0/20 families with any BH < 0.05 discovery)—an empirical observation on 20 finite families rather than a general proof of population FDR control. By contrast, in the equal-mean unequal-dispersion stress test (**1 family of 1,000 genes per sample size**; size = 5.0 [disp 0.2] vs. size = 0.5 [disp 2.0], exact tie-adjusted rank probability **0.657953**), Wilcoxon rejects **73.1%** vs. **1.5%** for Welch raw t-test at **n = 50/group**, and **100.0%** vs. **0.0%** at **n = 200/group** (BH < 0.05). This is a **non-null estimand sensitivity** (distinct from exchangeable-null Type I error). As exploratory real-data context, **75.5%** (`TCGA-LIHC`) and **58.1%** (`TCGA-LUAD`) of genes not rejected by Welch log2-CPM (BH ≥ 0.05) exhibit >2× log2-CPM variance ratios.

### 2. TCGA Donor Pairing and Shuffle Regimes
- **Question answered:** Are the six staged TCGA cohorts paired by donor, and how do balanced, extreme-overlap, and within-pair sign-flip shuffles behave?
- **Result:** Inspecting patient barcodes across all 6 staged TCGA cohorts (`TCGA-BRCA`, `KIRC`, `LIHC`, `LUAD`, `PRAD`, `THCA`) confirms **802 samples = 401 tumor + 401 matched normal from 401 / 401 (100%) exact donor pairs**, all analyzed unpaired. On `TCGA-LIHC` (N = 100) and `TCGA-LUAD` (N = 114), the 15 central (IQR) and 15 random shuffles per cohort averaged **0.0 discoveries** (BH < 0.01) for both Wilcoxon and our approximate Python `NB-Log` count proxy (distinct from R Bioconductor `DESeq2`/`edgeR`), and the 100-gene example averaged **0.060 discoveries** across 200 shuffles at BH < 0.05; mean real-data discovery counts do not by themselves prove population FDR control. Replaying the **15 deliberately extreme-overlap `TCGA-LUAD` shuffles** produced **14 zeros and one result of 144 discoveries** (mean **9.6**, median **0**)—rejections under residual tumor–normal signal, not verified false positives. Separately, **10 within-pair sign-flips** respecting donor pairing averaged **2.1 discoveries** for the approximate Python `NB-Log` count proxy.

### 3. Evidence-Based Author-Script Taxonomy
- **Question answered:** What exact code issues exist in `xihuimeijing/DEGs_Analysis_FDR`, keeping the single confirmed dispatch discrepancy distinct from the other three caveats?
- **Four distinct categories verified programmatically:**
  1. **Confirmed implementation discrepancy (1):** `dataProcessing.sh` line **286** passes `-s=l` (`limma-voom`) instead of `-s=n` (`NOISeq`) when generating TCGA real-data NOISeq results, whereas line **308** (TCGA permutations) correctly passes `-s=n`.
  2. **Documented methodological choice (1):** `mydeseq2` in `syntheticdata.R` omits `filterByExpr`, consistent with the manuscript Methods.
  3. **Sensitivity concern (1):** `DEGs.R` and `syntheticdata.R` call `edgeR::glmQLFit` without `robust=TRUE` despite attributing false positives to outliers.
  4. **Unresolved provenance inconsistency (1):** `figure1Plots.R` references `1st-3rd` files whereas `scripts_plot/Figure 1.R` and `Fig S6-17.R` reference `1000Perm` files.

### Figure 2 · TCGA Shuffle Discoveries & Evidence-Based Author-Script Taxonomy

![Figure 2 · TCGA Shuffle Discoveries & Evidence-Based Author-Script Taxonomy](./figures/fig2_layer2_perm_and_pairing.png)

*Left: Mean discoveries (not universal FDR proof): Wilcoxon averaged 0.00 across 15 central and 15 random shuffles per cohort (BH<0.01) and 0.060 across 200 example shuffles (BH<0.05); the 15 extreme-overlap TCGA-LUAD shuffles yielded 14 zeros and one 144 (mean 9.60, median 0; rejections under residual signal, not verified false positives); 10 within-pair sign-flips averaged 2.10 under the approximate Python NB-Log proxy. Right: 4 audited script checks separate 1 confirmed NOISeq -s=l discrepancy (dataProcessing.sh L286 vs. -s=n at L308) from 3 distinct caveats.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_09/reproduce_audit.py` against `data/case_09/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (31 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts, Provenance & Scope Boundaries
- **Manuscript:** Li et al., *Genome Biology* (2022), DOI `10.1186/s13059-022-02648-4`, PMCID `PMC8922736`.
- **Deposited code & data:** `xihuimeijing/DEGs_Analysis_FDR` (`dataProcessing.sh`, `scripts/DEGs.R`, `syntheticdata.R`, `figure1Plots.R`, `scripts_plot/*`, `RMarkdown_Wilcoxon/examples/*`) and Zenodo record 6326786 (`permuted_datasets_TCGA.zip`).
- **Explicit scope boundaries:** `GSE91061` and `GTEx` matrices were outside the staged local inputs; parametric Negative Binomial checks used an approximate Python method-of-moments count proxy (`NB-Log` via `_nb_mom_tests`), not R Bioconductor `DESeq2`/`edgeR`.

### 2. Model Specifications & Seeds
- **Matched-distribution null (`default_rng(109)`):** 20 independent families × 1,000 genes, n = 50/group, identical NB(μ = 100, size = 1.0) in both groups, BH < 0.05 (finite empirical check; 0/20 families with discoveries).
- **Estimand-sensitivity stress test (`default_rng(42)`):** 1 family × 1,000 genes per sample size at n = 50 and n = 200/group, NB(μ = 100, size = 5.0) vs. NB(μ = 100, size = 0.5), exact tie-adjusted rank probability 0.657953, BH < 0.05.
- **TCGA shuffle strata (`default_rng(123)`):** 15 central (IQR), 15 random, 15 extreme-overlap (LUAD: 14 zeros and one 144; mean 9.6, median 0), and 10 within-pair sign-flip shuffles (Python `NB-Log` proxy mean 2.1) at BH < 0.01; 100-gene example uses 200 shuffles (`default_rng(42)`, BH < 0.05, mean 0.060).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_09
uv run --frozen python case_09/reproduce_audit.py
uv run --frozen python case_09/make_figures.py
```

### Table 3.1 · Cohort & Simulation Accounting

| Dataset / Simulation | Source | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| 6 staged TCGA cohorts | `permuted_datasets_TCGA.zip` | 802 samples = 401 tumor + 401 normal (401 pairs) | Exact donor-pairing audit (100% paired) |
| `TCGA-LIHC` & `TCGA-LUAD` | `permuted_datasets_TCGA.zip` | 100 & 114 samples (15/10 shuffles per stratum) | Balanced, extreme-overlap & within-pair flip shuffles |
| RMarkdown example matrix | `examples.countMatrix.tsv` | 100 genes × 114 samples (200 shuffles) | Baseline Wilcoxon shuffle check (BH < 0.05) |
| Matched-distribution NB null | Synthetic (`default_rng(109)`) | 20 independent families × 1,000 genes (n = 50/grp) | Empirical discovery check (0/20 families) |
| Heteroskedastic NB stress test | Synthetic (`default_rng(42)`) | 1 family × 1,000 genes/size (n = 50, 200/grp) | Equal-mean unequal-dispersion estimand sensitivity |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| Author-script taxonomy counts | `confirmed_implementation_discrepancy_count` | 1 | `dataProcessing.sh` L286 `-s=l` vs L308 `-s=n`; distinct from 3 caveats |
| 6-cohort TCGA donor pairing | `tcga_6cohort_paired_donors` / `tcga_6cohort_prop_paired` | 401 / 1.0 | 802 total samples (`tcga_6cohort_total_samples`); 100% paired |
| Balanced TCGA shuffles (Wilc / `NB-Log`) | `tcga_iqr_rand_wilc_mean_fp` / `tcga_iqr_rand_nblog_mean_fp` | 0.0 / 0.0 | Mean discoveries (BH < 0.01); example 200-shuffle `example_wilc_200perm_mean_fp` = 0.060 |
| LUAD extreme-overlap & within-pair flips | `luad_extreme_overlap_wilc_mean_fp` / `luad_paired_flip_nblog_mean_fp` | 9.6 / 2.1 | 15 ext-overlap: 14×0 & 1×144 (med 0; residual signal); 10 paired flips (`NB-Log` proxy) |
| Matched-distribution NB null (Wilc / Welch) | `exch_nb_n50_wilc_family_fdr` / `exch_nb_n50_welch_raw_family_fdr` | 0.0 / 0.0 | 0 discoveries across 20 independent families × 1,000 genes (n = 50/grp) |
| Heteroskedastic NB (n = 50 Wilc / Welch) | `het_nb_n50_wilc_bh05` / `het_nb_n50_welch_raw_bh05` | 0.731 / 0.015 | 1 family × 1,000 genes; exact rank prob `het_nb_tie_adj_rank_prob` = 0.657953 |
| Heteroskedastic NB (n = 200 Wilc / Welch) | `het_nb_n200_wilc_bh05` / `het_nb_n200_welch_raw_bh05` | 1.0 / 0.0 | 1 family × 1,000 genes; Wilcoxon 100.0% vs Welch 0.0% |
| Exploratory log2-CPM variance ratios > 2× | `lihc_welch_nonsig_lcpm_var_ratio_gt2` / `luad_welch_nonsig_lcpm_var_ratio_gt2` | 0.755485 / 0.580528 | Exploratory context among Welch BH ≥ 0.05 genes only |
