# Geospatial immune variability illuminates differential evolution of lung adenocarcinoma

**Independent Audit Brief · `CASE_27`** — **Verdict: Fragile / Substantially Overstated**

*Published cell-counting accuracy and basic survival links replicate, but the headline claim that cold-zone counts beat average immune levels reverses after adjusting for patient factors.*

- **Paper:** AbdulJabbar et al., Nature Medicine (2020)
- **DOI:** [10.1038/s41591-020-0900-x](https://doi.org/10.1038/s41591-020-0900-x)
- **Full Text:** [PMC7610840](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610840/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_27_audit_brief.pdf](./case_27_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_27
uv run python case_27/reproduce_audit.py
uv run python case_27/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Cell-type accuracy** | `93.2% & 91.3%` | Automated cell classification matched the paper's published accuracy across both lung-cancer studies. |
| **Large-study check** | `Signal reversed` | In the 970-patient study, average immune level outperformed cold-zone count once clinical factors were included. |
| **Missing records** | `371 vs 779 days` | Patients missing smoking records relapsed much sooner than those with complete records, biasing complete-case models. |

> [!WARNING]
> **What did we find?**
>
> The paper's automated cell-counting accuracy and basic survival associations replicated directly on the publicly released patient tables across both lung-cancer studies (85 patients in the smaller discovery study and 970 patients in the larger validation study). However, when we accounted for standard patient factors such as cancer stage, age, sex, and treatment in the larger 970-patient study, the headline claim that counting immune-cold tumor zones predicts relapse better than average immune-cell level reversed. Combined with strong differences in relapse timing among patients with missing clinical records and an unreleased core data file that blocks independent verification of the remaining genomic and spatial claims, the overall evidence is fragile.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the survival models, joint comparisons, and missingness diagnostics.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact tables, discrepancies, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When surgeons remove a lung tumor, different parts of the same tumor can look very different under a microscope. Some spots are packed with immune cells trying to attack the cancer—often called **immune hot** areas—while other spots have very few immune cells, called **immune cold** areas. Counting every cell across multiple tissue slices by hand is not practical.

This study trained a computer vision system to automatically identify four cell types on routine pink-and-purple microscope slides: cancer cells, immune cells (lymphocytes), support tissue cells, and other cells. The authors asked whether patients whose tumors had more **immune cold** spots faced a higher risk of cancer returning after surgery, and whether counting those cold spots predicted relapse better than simply measuring a tumor's overall average immune-cell percentage.

### What was measured and how

The authors released summary patient tables and cell-validation confusion tables for two lung-cancer studies, along with their analysis script:

- **Discovery study (TRACERx):** 100 lung-cancer patients overall, of whom **85 patients** had multi-region tissue slides (39 experienced cancer relapse or death during follow-up) and **78 patients** had complete clinical records for the two main lung-cancer subtypes (34 events).
- **Validation study (LATTICe-A):** **970 lung-cancer patients** from a single UK surgical center with multiple tissue blocks per tumor (512 experienced relapse or death during follow-up). Of these 970 patients, **827** had recorded cancer stage, **758** had recorded smoking history, and **651** had both.
- **Cell-counting accuracy checks:** Pathologists manually labeled **5,951 individual cells** in the discovery study and **5,082 individual cells** in the validation study so the computer's labels could be graded against expert eyes.

However, the authors' published script relies on a private local data file that was never released publicly. As a result, our audit could directly test the cell-counting accuracy and patient-level survival claims from the published tables, but could not independently verify the paper's genetic-evolution, tumor-size, or tissue-geometry claims.

### Key concepts and numbers, explained

A few everyday ideas make the findings easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Immune cold vs. immune hot spot** | A tissue slice from a tumor is labeled immune cold if its percentage of immune cells sits well below the study average, and immune hot if it sits well above average. |
| **Balanced accuracy** | An average accuracy score that gives equal weight to rare and common cell types so a computer cannot get a high grade just by guessing the most common cell type. |
| **Relapse risk ratio** | Compares how quickly cancer returns over time for each extra cold spot (or each extra percentage point of immune cells). A value of 1.0 means no difference; values above 1.0 mean higher risk; values below 1.0 mean lower risk. |
| **Adjusting for patient factors** | Accounting for well-known risk factors like cancer stage, age, sex, and follow-up chemotherapy so we can see whether a new microscope score adds real information beyond what doctors already know. |
| **Head-to-head (joint) model** | Putting two competing measurements—cold-spot count and average immune-cell percentage—into the same statistical model at once to see which one actually drives the relapse prediction. |
| **Informative missingness** | When patients who are missing a medical record (like smoking history or cancer stage) have much worse outcomes than patients with complete records. Dropping them from an analysis can distort the remaining results. |

### What our audit found

We independently rebuilt the cell-accuracy checks and survival models from the publicly released tables and found a clear split between **what held up** and **what broke down**:

1. **Automated cell-counting accuracy replicated exactly.** Recomputing balanced accuracy from the published cell-count tables yielded **93.2%** in the discovery study (5,951 cells) and **91.3%** in the validation study (5,082 cells), matching the paper to the last reported decimal.
2. **Basic survival links replicated in both studies, and held up in the smaller 85-patient study.** Without adjusting for other patient factors, having more immune-cold spots was clearly linked to faster relapse in both the 85-patient discovery study and the 970-patient validation study. Inside the smaller discovery study (78 patients with complete clinical records), cold-spot count also stayed ahead of average immune percentage when clinical factors were included.
3. **In the much larger 970-patient validation study, the headline comparison reversed once clinical factors were included.** The paper's script compared immune features without adjusting for cancer stage, age, sex, or treatment. When we added those standard clinical factors on the 827 patients with recorded stage, average immune-cell percentage became the stronger predictor. When both measures were tested head-to-head in the same adjusted model, cold-spot count lost statistical support while average immune-cell percentage remained clearly linked to lower relapse risk—a reversal that repeated across multiple sensitivity checks.
4. **Patients with missing clinical records had dramatically shorter relapse-free survival.** In the 970-patient study, the 212 patients missing smoking history had a median time before relapse of only **370.5 days**, compared with **779 days** for the 758 patients with recorded smoking history. Patients missing cancer stage also relapsed sooner (**571 days** vs. **714 days**). When we kept all 970 patients in the joint model using missing-data indicators, neither cold-spot count nor average immune level stood out independently.
5. **Key data files were never released, and minor table arithmetic errors remain.** Because the authors' core workspace file is missing from the public archive, claims about tumor size, total tissue slices sampled, genetic evolution, and tissue geometry cannot be verified independently. We also confirmed small reporting and arithmetic errors in the supplementary tables, including a 3.58-million-cell addition mismatch in a summary cell-count table.

> [!WARNING]
> **What should I take away?**
>
> The computer vision tool accurately counts cells on lung-cancer slides, and low immune infiltration is genuinely linked to worse outcomes. However, the paper's headline claim that counting immune-cold spots outperforms average immune-cell percentage does not survive basic clinical adjustment in the larger 970-patient validation cohort, and missing patient records strongly track with faster relapse.
>
> Our verdict is **Fragile**. Before cold-spot counting is used clinically over simpler average immune scores, it needs to be re-tested on complete, fully released datasets that properly account for clinical stage, total regions sampled, and missing data.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently evaluates *AbdulJabbar et al.* (*Nature Medicine*, 2020, PMC7610840), which applies a deep-learning digital pathology pipeline to multi-region H&E slides from the prospective TRACERx 100 NSCLC cohort (N = 85 regional histology patients; 39 DFS events) and the retrospective LATTICe-A LUAD validation cohort (N = 970 patients; 512 RFS events). *Scope disclosure:* the authors' published R script loads an unreleased local R data workspace, preventing independent verification of models adjusting for total regions sampled, tumor size, and clonal neoantigen burden, as well as genomic distance, phylogenetic diversification, HLA LOH, cancer–stroma fractal dimension, and RNA-seq claims; this audit evaluates the complete publicly staged Supplementary Tables S2–S7 and published R code.

### 1. Clinical and scientific question
Spatial heterogeneity in tumor immune infiltration may allow immune-cold subclones to evade immune surveillance and drive post-surgical relapse. AbdulJabbar et al. quantified four cell classes across multi-region H&E slides and claimed that (1) the number of immune-cold tumor regions independently predicts shorter disease-free/relapse-free survival (DFS/RFS) in both TRACERx and LATTICe-A, and (2) immune-cold sample count correlates with relapse more significantly than any other deep-learning immune feature, including average lymphocyte percentage.

### 2. What held up
- **Exact single-cell classification validation:** Recomputing 4-class confusion matrices directly from Supplementary Tables S2 and S3 reproduces the paper's macro balanced accuracy in both TRACERx (0.9320 vs. reported 0.932; overall accuracy 0.9074, N = 5,951 cells) and LATTICe-A (0.9129 vs. reported 0.913; overall accuracy 0.8977, N = 5,082 cells).
- **Exact unadjusted survival replication in both cohorts:** Continuous immune-cold counts replicate directly in TRACERx (Model TX-1: HR = 1.39, 95% CI 1.13–1.71, p = 0.0020, N = 85) and LATTICe-A (Model LA-1: HR = 1.12, 95% CI 1.07–1.17, p = 4.83e-07, N = 970—matching the author R script's hardcoded p = 4.83e-07), as do unadjusted binary (`>1` cold region) thresholds (TX-2 HR = 2.68, p = 0.0025; LA-2 HR = 1.46, p = 2.18e-05).
- **TRACERx available-covariate persistence:** Within TRACERx LUAD+LUSC complete cases (N = 78; 34 DFS events) adjusted for available clinical covariates (age, sex, pack-years, adjuvant therapy, histology, pathological stage), `n_cold_regions` remains significant both alone (Model TX-4: HR = 1.40, p = 0.019) and jointly with mean regional lymphocyte percentage (Model TX-6: `n_cold` HR = 1.52, p = 0.029 vs. `mean_lym` HR = 1.02, p = 0.529) (see Figure 1A).

### 3. What weakens the headline claims
- **Reversal of predictor superiority in LATTICe-A under clinical adjustment:** Code inspection shows that the author R script compared LATTICe-A immune features using unadjusted Cox models and hardcoded summary statistics rather than covariate-adjusted joint models. Once available clinical covariates (age, sex, stage, adjuvant therapy) are included on the matched complete-stage LATTICe-A cohort (N = 827; 427 events), single-feature mean lymphocyte percentage (Model LA-5: HR = 0.964, p = 6.52e-06) achieves a smaller p-value than `n_cold_samples` (Model LA-4: HR = 1.113, p = 1.09e-05). Entered jointly (Spearman rho = -0.858, VIF = 2.24), `n_cold_samples` attenuates to non-significance (Model LA-6: HR = 1.047, p = 0.253; attenuation ratio 0.940 relative to LA-4) while mean lymphocyte percentage remains statistically significant (HR = 0.975, p = 0.0448) (see Figure 1B). The same reversal holds for binary `cold > 1` in N = 827 (LA-7: p = 0.229 vs. `mean_lym` p = 0.029) and complete-case N = 651 including pack-years (LA-8: p = 0.453 vs. `mean_lym` p = 0.034).
- **Informative covariate missingness in LATTICe-A:** Missingness in clinical covariates is strongly associated with RFS: patients missing smoking pack-years (N = 212; 119 events) have a median RFS of 370.5 days versus 779.0 days for observed patients (N = 758; 393 events; log-rank p = 0.00012), and patients missing pathological stage (N = 143; 85 events) have median RFS of 571.0 versus 714.0 days (N = 827; log-rank p = 0.019). Retaining all N = 970 patients via missingness indicators in the joint model (LA-9) leaves neither predictor significant at alpha = 0.05 (`n_cold` p = 0.144; `mean_lym` p = 0.107).
- **Unverifiable core workspace and minor reporting discrepancies:** Because the authors' local analysis workspace is absent from the public repository, adjustments for total regions sampled, tumor size, and clonal neoantigen burden cannot be independently verified. Additionally, Table S7 contains a 3,580,428-cell sum discrepancy in TRACERx multi-region H&E counts (sum 21,808,759 vs. reported 18,228,331) and a diagnostic median cell count (1,478,764) exceeding its reported upper range (329,544), while Methods lists 49 LUAD + 32 LUSC + 6 Other = 87 regional TRACERx patients versus 49 + 30 + 6 = 85 in Table S4.

### 4. Clinical and editorial implications
For pathology AI teams and journal editors, the key lesson is that unadjusted feature rankings cannot support claims of incremental prognostic superiority over simpler tumor-wide biomarkers. While deep-learning cell classification is accurate and low immune infiltration is genuinely prognostic, the larger 970-patient LATTICe-A validation cohort does not confirm that immune-cold sample count adds independent prognostic value beyond average lymphocyte percentage once clinical covariates are controlled.

### 5. What evidence would resolve uncertainty
Public release of the unreleased analysis workspace (or a de-identified patient/region table containing total regions sampled, tumor size, and clonal neoantigen burden), pre-specified multiple imputation for LATTICe-A missing stage and pack-years, and covariate-adjusted head-to-head discrimination/calibration comparisons (e.g., C-index, likelihood-ratio tests) between cold-region counts and mean lymphocyte percentage would resolve the remaining uncertainty.

### Figure 1 · TRACERx vs. LATTICe-A Survival Hazard Ratios Across Unadjusted, Adjusted, and Joint Models

![Figure 1 · TRACERx vs. LATTICe-A Survival Hazard Ratios Across Unadjusted, Adjusted, and Joint Models](./figures/fig1_survival_hr_reversal.png)

*Cox proportional hazards ratios (with 95% confidence intervals) for immune cold region/sample count (per cold region/sample) and mean lymphocyte percentage (per 1% increase). Panel A (TRACERx disease-free survival, Table S4; N = 85 regional patients [39 events] unadjusted, N = 78 LUAD+LUSC complete cases [34 events] adjusted): n_cold_regions remains statistically significant across unadjusted (TX-1), single-feature adjusted (TX-4), and joint adjusted (TX-6) models while mean lymphocyte percentage is non-significant. Panel B (LATTICe-A relapse-free survival, Table S5; N = 970 [512 events] unadjusted, N = 827 complete-stage [427 events] adjusted): while unadjusted (LA-1) and single-feature adjusted (LA-4) n_cold_samples are significant, single-feature adjusted mean lymphocyte percentage (LA-5) yields a smaller p-value, and in joint adjusted models (LA-6, LA-9) n_cold_samples attenuates to non-significance (red squares) whereas mean lymphocyte percentage remains significant in LA-6 (green diamond).*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We assign **Fragile** (`reproduced_fragile`) because single-cell accuracy and unadjusted survival links reproduce directly, yet in the primary 970-patient validation cohort the headline superiority of immune-cold count over mean lymphocyte percentage reverses under clinical covariate adjustment, missing clinical covariates are strongly prognostic, and an unreleased local analysis workspace blocks verification of key tumor-size, sampling-count, and genomic claims.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced deterministically offline by `reproduce_audit.py` (`audit_metrics.json`) directly from Supplementary Tables S2–S7 (`41591_2020_900_MOESM3_ESM.xlsx`) and the author R script (`tx100Lung_compath_final.R`) (see Figure 2).

### Table 2.1 · Summary of Core Replications, Covariate-Adjusted Proxy Models, and Diagnostics

| Claim / Check | Cohort & Denominator | Reproduced Original Result | Adjusted / Sensitivity Result | Audit Assessment |
| --- | --- | --- | --- | --- |
| **C3 · Single-Cell Classification** | TRACERx S2 (N = 5,951 cells); LATTICe-A S3 (N = 5,082 cells) | Macro balanced accuracy **0.9320** (S2) & **0.9129** (S3); overall accuracy 0.9074 & 0.8977 | Exact match to reported **0.932** and **0.913** across all 4 cell classes | Verified |
| **C1a · TRACERx DFS (`n_cold_regions`)** | All regional N = 85 (39 events); LUAD+LUSC MV N = 78 (34 events) | Unadj. TX-1 HR = **1.391** (p = 0.0020); binary `>1` TX-2 HR = **2.678** (p = 0.0025) | Avail.-cov. MV TX-4 HR = **1.402** (p = 0.019); joint TX-6 `n_cold` HR = **1.519** (p = 0.029) vs. `mean_lym` p = 0.529 | Holds in avail. covariates (unreleased `nTotalRegions`/`ClonalNeoUQ` untested) |
| **C1b · LATTICe-A RFS (`n_cold_samples`)** | All N = 970 (512 events); stage-complete N = 827 (427 events) | Unadj. LA-1 HR = **1.122** (p = 4.83e-07; PH p = 0.058); binary `>1` LA-2 HR = **1.459** (p = 2.18e-05) | Avail.-cov. single-feature LA-4 HR = **1.113** (p = 1.09e-05); single `mean_lym` LA-5 HR = **0.964** (p = 6.52e-06) | Single-feature holds; weaker than `mean_lym` once adjusted |
| **C2 · LATTICe-A Joint Feature Comparison** | N = 970 unadj.; N = 827 stage-complete; N = 651 CC; N = 970 MissInd | Unadj. joint LA-3: `n_cold` HR = **1.108** (p = 0.0032) vs. `mean_lym` p = 0.648 | MV joint LA-6 (N = 827): `n_cold` HR = **1.047** (p = 0.253) vs. `mean_lym` HR = **0.975** (p = 0.0448). Binary LA-7/LA-8: `cold>1` p = 0.229 / 0.453 vs. `mean_lym` p = 0.029 / 0.034. MissInd LA-9: both ns (p = 0.144 / 0.107) | Fragile (reverses under adjustment) |
| **Missingness & Reporting Audits** | LATTICe-A S5 (N = 970); TRACERx S4 & S7; author R script | Missing `pack_years` (N = 212) med RFS **370.5 d** vs. obs **779.0 d** (LR p = 1.22e-04); missing stage (N = 143) **571.0 d** vs. **714.0 d** (LR p = 0.019) | Table S7 multi-region sum off by **3,580,428** cells; diag median > range max; S4 regional sum 85 vs. Methods 87; `data_10.RData` unreleased | Informative missingness & audit discrepancies |

### 1. Single-Cell Validation (Tables S2 & S3): Same-Data Replication
**Question:** Do the published 4-class confusion matrices reproduce the manuscript's reported balanced accuracy scores without conflating overall accuracy and balanced accuracy?

**What we tested and found:** Parsing the 4×4 confusion matrices directly from Supplementary Tables S2 (TRACERx, N = 5,951 pathologist-annotated cells) and S3 (LATTICe-A, N = 5,082 annotated cells) with column-reference orientation verified against the paper's published class counts (1,997 stromal, 787 lymphocyte, 1,839 cancer, 459 other in S3) confirms exact agreement. Macro balanced accuracy (the unweighted mean of per-class `0.5 * (sensitivity + specificity)`) equals **0.9320** in TRACERx (vs. reported 0.932) and **0.9129** in LATTICe-A (vs. reported 0.913), whereas ordinary overall accuracy is slightly lower at **0.9074** and **0.8977**, respectively (see Figure 2A). This confirms that the paper's single-cell validation metrics are accurately computed and transparently reported.

### 2. TRACERx Survival Replication and Available-Covariate Sensitivity (Table S4)
**Question:** Does the association between immune-cold region count and disease-free survival in TRACERx replicate from Table S4, and does it persist after adjusting for the clinical covariates released in Table S4?

**What we tested and found:** On all N = 85 regional histology patients (39 DFS events), unadjusted Cox models reproduce strong associations for continuous `n_cold_regions` (Model TX-1: HR = 1.391, 95% CI 1.128–1.714, p = 0.00201) and binary `n_cold_regions > 1` (Model TX-2: HR = 2.678, 95% CI 1.414–5.069, p = 0.00249; Kaplan–Meier log-rank p = 0.00170). Restricting to the N = 78 LUAD+LUSC patients (34 events) with complete clinical covariates in Table S4 (`age`, `sex`, `pack_years_calculated`, `adjuvant.therapy`, `histology`, and `pathology_TNM_3a3b`), both continuous `n_cold_regions` (Model TX-4: HR = 1.402, p = 0.0193) and binary `>1` (Model TX-5: HR = 2.816, p = 0.00743) remain statistically significant. Entering `n_cold_regions` and `mean_regional_lymphocyte_per` jointly (Model TX-6) preserves `n_cold_regions` (HR = 1.519, p = 0.0292) while `mean_regional_lymphocyte_per` is null (HR = 1.015, p = 0.529). *Limitation:* because `data_10.RData` is unreleased, these are available-covariate proxy models that cannot adjust for `nTotalRegions`, tumor size, or `ClonalNeoUQ`.

### 3. LATTICe-A Survival Replication and Reversal Under Clinical Adjustment (Table S5)
**Question:** In the 11-fold larger LATTICe-A validation cohort (N = 970; 512 RFS events), does immune-cold sample count outperform average lymphocyte percentage once standard clinical covariates are controlled?

**What we tested and found:** Direct inspection of `tx100Lung_compath_final.R` shows that the authors' LATTICe-A immune-feature comparison relied on unadjusted Cox regressions and hardcoded summary p-values. Re-running those unadjusted models reproduces the script's numbers exactly: continuous `n_cold_samples` yields HR = 1.122 (95% CI 1.073–1.173, p = 4.831e-07 vs. script's hardcoded `4.83e-07`; rank-time proportional hazards test p = 0.0579), binary `cold > 1` yields HR = 1.459 (p = 2.184e-05; log-rank p = 1.957e-05), and an unadjusted joint model (Model LA-3) favors `n_cold_samples` (HR = 1.108, p = 0.00324) over `mean_lymphocyte_per` (HR = 0.995, p = 0.647).

However, `n_cold_samples` and `mean_lymphocyte_per` are strongly inversely correlated across the 970 tumors (Spearman rho = -0.8581, Pearson r = -0.7440, VIF = 2.240). Once we adjust for available clinical covariates (`age`, `sex`, `adjuvant.therapy`, and `pathology_TNM_3a3b`) on the identical N = 827 stage-complete cohort (427 events), the ranking reverses: single-feature `mean_lymphocyte_per` (Model LA-5: HR = 0.9640 per 1% increase, p = 6.518e-06) achieves a smaller p-value than single-feature `n_cold_samples` (Model LA-4: HR = 1.1134, p = 1.093e-05). When both predictors are entered jointly (Model LA-6), `n_cold_samples` attenuates to HR = 1.0465 (attenuation ratio 0.940 relative to LA-4) and loses statistical significance (p = 0.2534), whereas `mean_lymphocyte_per` remains significant (HR = 0.9748, p = 0.0448). The same reversal persists when replacing continuous `n_cold_samples` with binary `cold > 1` in both N = 827 (Model LA-7: `cold > 1` HR = 1.192, p = 0.229 vs. `mean_lym` HR = 0.974, p = 0.0291) and complete-case N = 651 including `pack_years` (Model LA-8: `cold > 1` HR = 1.134, p = 0.453 vs. `mean_lym` HR = 0.971, p = 0.0338). These results cannot establish whether `n_cold_samples` would recover if unreleased `nTotalRegions` and tumor size were added, but they directly falsify the claim that `n_cold_samples` robustly dominates `mean_lymphocyte_per` under standard clinical adjustment in LATTICe-A.

### 4. Informative Missingness and Arithmetic/Cohort Discrepancies
**Question:** Are missing clinical covariates in LATTICe-A missing at random with respect to survival, and are the supplementary tables internally consistent?

**What we tested and found:** Log-rank tests comparing observed versus missing clinical covariates in LATTICe-A (N = 970) reveal strongly informative missingness (see Figure 2B). Patients missing `pack_years` (N = 212; 119 events) have less than half the median RFS of patients with observed smoking history (370.5 vs. 779.0 days; log-rank p = 0.000122). Patients missing `pathology_TNM_3a3b` (N = 143; 85 events) likewise show significantly shorter RFS (571.0 vs. 714.0 days; log-rank p = 0.0191). Retaining all N = 970 patients in the joint model via missingness indicators (Model LA-9) yields non-significant adjusted terms for both `n_cold_samples` (HR = 1.053, p = 0.144) and `mean_lymphocyte_per` (HR = 0.982, p = 0.107). Finally, Table S7 reports a TRACERx multi-region H&E total of 18,228,331 cells even though its four constituent cell classes sum to 21,808,759 (difference = 3,580,428), and reports a TRACERx diagnostic median cell count (1,478,764) above its stated range maximum (329,544).

### Figure 2 · Single-Cell Classification Replication and LATTICe-A Informative Covariate Missingness

![Figure 2 · Single-Cell Classification Replication and LATTICe-A Informative Covariate Missingness](./figures/fig2_validation_and_missingness.png)

*Panel A: Recomputed overall accuracy and macro balanced accuracy (0 to 1 scale) from the published 4-class confusion matrices in TRACERx Table S2 (N = 5,951 annotated cells; solid blue) and LATTICe-A Table S3 (N = 5,082 annotated cells; hatched teal), confirming exact agreement with paper-reported balanced accuracy (0.932 and 0.913) while distinguishing overall accuracy (0.907 and 0.898). Panel B: Median relapse-free survival (days) in LATTICe-A (Table S5, N = 970; 512 events) comparing patients with observed (solid blue) versus missing (hatched red) smoking pack-years (N = 758 vs. 212; log-rank p = 1.2e-4) and pathological stage (N = 827 vs. 143; log-rank p = 0.019), demonstrating informative covariate missingness.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

Every metric in this dossier is deterministically generated offline by `reproduce_audit.py` and serialized to `audit_metrics.json`. Publicly staged inputs comprise Nature Medicine Supplementary Tables S1–S7 (`nature_source_data/41591_2020_900_MOESM3_ESM.xlsx`) and the published R script (`tx100_compath/tx100Lung_compath_final.R`). The local R workspace `data_10.RData` loaded by `tx100Lung_compath_final.R` is absent from the public repository, bounding this audit to patient-level survival, single-cell confusion matrices, and supplementary table accounting.

### Modeling & Statistical Specifications
- **Cox proportional hazards estimation:** All survival models are fitted via `lifelines.CoxPHFitter` with fallback penalizer ladder `(0.0, 0.01, 0.1)` (all models converged at `penalizer=0.0`). Proportional hazards diagnostics use `lifelines.statistics.proportional_hazard_test(..., time_transform='rank')`; Kaplan–Meier and missingness survival comparisons use two-sided `lifelines.statistics.logrank_test`.
- **Covariate encodings:** TRACERx MV models (TX-4 to TX-6) adjust for `age`, `male` (`sex == 'Male'`), `pack_years_calculated`, `adj` (`adjuvant.therapy == 'Yes'`), `lusc` (`hist3 == 'LUSC'`), and dummy-encoded `pathology_TNM_3a3b` (reference `IA`). LATTICe-A MV models adjust for `age`, `male`, `adj`, dummy-encoded `pathology_TNM_3a3b` (reference `IA`), plus `pack_years` in LA-8 and median-imputed `pk_imp` + missingness indicator `pk_na` + explicit `Missing` stage level in LA-9.
- **Collinearity & attenuation:** In LATTICe-A (N = 970), `n_cold_samples` and `mean_lymphocyte_per` exhibit Spearman rho = -0.8581, Pearson r = -0.7440, and variance inflation factor VIF = 2.240; the adjusted HR attenuation ratio for `n_cold_samples` from LA-4 to LA-6 is 1.046508 / 1.113410 = 0.9399.

### Reproducible Commands
```bash
DATA_DIR=data/case_27 python3 reproduce_audit.py
python3 make_figures.py
```

### Table 3.1 · Input Provenance, Cohort Accounting, and Reporting Discrepancies

| Artifact / Audit Check | Observed in Public Data | Manuscript / Code Reported | Audit Note |
| --- | --- | --- | --- |
| `tx100Lung_compath_final.R` workspace | `data_10.RData` absent (`rdata_missing = true`) | Loaded at top of R script (`r_loads_rdata = true`) | Blocks exact check of `nTotalRegions`, tumor size, `ClonalNeoUQ`, genomics, fractal dimension, and RNA-seq |
| Table S2 (TRACERx 4-class CM) | N = 5,951; overall acc = 0.9074; macro BA = 0.9320 | Balanced accuracy = 0.932 | Exact replication (Lymph 0.942, Cancer 0.933, Other 0.917, Stromal 0.936) |
| Table S3 (LATTICe-A 4-class CM) | N = 5,082; overall acc = 0.8977; macro BA = 0.9129 | Balanced accuracy = 0.913 | Exact replication (Lymph 0.891, Cancer 0.934, Other 0.878, Stromal 0.950) |
| Table S4 TRACERx regional histology | N = 85 (49 LUAD, 30 LUSC, 6 Other); 39 DFS events | Methods: 49 LUAD, 32 LUSC, 6 Other (sum = 87) | 2-patient LUSC count discrepancy; reported med DFS 915.0 d matches reg85 (all100 = 923.0 d) |
| Table S5 LATTICe-A clinical completeness | N = 970 (512 events); stage non-NA = 827; `pack_years` non-NA = 758; both = 651 | Methods: stage = 827; smoking history = 651 | 651 is complete-case overlap of stage and `pack_years` (not raw `pack_years` non-NA = 758) |
| Table S7 cell-count arithmetic | Multi-region 4-class sum = 21,808,759; diag median = 1,478,764 | Multi-region total = 18,228,331; diag range upper = 329,544 | Sum mismatch = 3,580,428 cells; reported diagnostic median exceeds stated range maximum |

### Table 3.2 · Complete Survival Model Specification Matrix (TRACERx S4 & LATTICe-A S5)

| Model ID & Specification | Cohort N (Events) | Predictor Term | HR (95% CI) | p-value |
| --- | --- | --- | --- | --- |
| TX-1 · Unadj. cont. (all regional) | 85 (39) | `n_cold_regions` | 1.391 (1.128–1.714) | 0.00201 |
| TX-2 · Unadj. binary `>1` (all regional) | 85 (39) | `cold_gt1` | 2.678 (1.414–5.069) | 0.00249 (KM 0.00170) |
| TX-4 · MV cont. (LUAD+LUSC avail. covs) | 78 (34) | `n_cold_regions` | 1.402 (1.056–1.860) | 0.0193 |
| TX-5 · MV binary `>1` (LUAD+LUSC avail. covs) | 78 (34) | `cold_gt1` | 2.816 (1.319–6.010) | 0.00743 |
| TX-6 · MV joint (LUAD+LUSC avail. covs) | 78 (34) | `n_cold` / `mean_lym` | 1.519 (1.043–2.211) / 1.015 (0.968–1.064) | 0.0292 / 0.529 |
| LA-1 · Unadj. cont. (all LATTICe-A) | 970 (512) | `n_cold_samples` | 1.122 (1.073–1.173) | 4.83e-07 (PH 0.0579) |
| LA-2 · Unadj. binary `>1` (all LATTICe-A) | 970 (512) | `cold_gt1` | 1.459 (1.226–1.738) | 2.18e-05 (KM 1.96e-05) |
| LA-3 · Unadj. joint (all LATTICe-A) | 970 (512) | `n_cold` / `mean_lym` | 1.108 (1.035–1.187) / 0.995 (0.974–1.017) | 0.00324 / 0.647 |
| LA-4 · MV single `n_cold` (stage-complete) | 827 (427) | `n_cold_samples` | 1.113 (1.061–1.168) | 1.09e-05 |
| LA-5 · MV single `mean_lym` (stage-complete) | 827 (427) | `mean_lymphocyte_per` | 0.964 (0.949–0.979) | 6.52e-06 |
| LA-6 · MV joint cont. (stage-complete) | 827 (427) | `n_cold` / `mean_lym` | 1.047 (0.968–1.131) / 0.975 (0.951–0.999) | 0.253 / 0.0448 |
| LA-7 · MV joint binary `>1` (stage-complete) | 827 (427) | `cold_gt1` / `mean_lym` | 1.192 (0.895–1.588) / 0.974 (0.952–0.997) | 0.229 / 0.0291 |
| LA-8 · MV joint binary `>1` (complete-case + pk) | 651 (328) | `cold_gt1` / `mean_lym` | 1.134 (0.817–1.573) / 0.971 (0.944–0.998) | 0.453 / 0.0338 |
| LA-9 · MV joint cont. (all N, missingness ind.) | 970 (512) | `n_cold` / `mean_lym` | 1.053 (0.982–1.129) / 0.982 (0.960–1.004) | 0.144 / 0.107 |
