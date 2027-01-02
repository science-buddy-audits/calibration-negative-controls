# AI powered quantification of nuclear morphology in cancers enables prediction of genome instability and prognosis

**Independent Audit Brief · `CASE_26`** — **Verdict: Fragile (Sensitivity-Dependent)**

*Fragile — selected downstream associations are sensitive to analytical choices and cohort composition.*

- **Paper:** Abel et al., npj Precision Oncology (2024)
- **DOI:** [10.1038/s41698-024-00623-9](https://doi.org/10.1038/s41698-024-00623-9)
- **Full Text:** [PMC11187064](https://pmc.ncbi.nlm.nih.gov/articles/PMC11187064/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_26_audit_brief.pdf](./case_26_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_26
uv run python case_26/reproduce_audit.py
uv run python case_26/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Site sensitivity** | `HR 1.25 → 1.09` | Continuous BRCA PFS weakened under TSS stratification; median-split PFS stayed significant (HR 1.49, p=0.031). |
| **Exploratory size ratio** | `HR 1.27` | The fibroblast-to-lymphocyte nuclear area ratio retained a PFS association within tissue-source sites. |
| **PRAD WGD features** | `AUROC 0.683 vs 0.567` | Separate PRAD WGD models (29 WGD+): color/intensity (0.683) vs size/shape (0.567); BRCA held at 0.782. |

> [!WARNING]
> **What did we find?**
>
> We closely reproduced the principal downstream results examined using the authors' publicly released feature tables and code across 1,704 TCGA patients with breast (BRCA), lung (LUAD), or prostate (PRAD) cancer. Several findings remained robust under additional sensitivity analyses—including breast-cancer whole-genome doubling (WGD) under site-grouped validation, breast-cancer PAM50 subtype discrimination, residual pan-cancer genomic-instability associations, and the TSS-stratified median-split breast-cancer progression-free survival (PFS) association (HR 1.49, p = 0.031)—while other downstream claims warrant qualification under tissue-source-site, dispersion-feature, and feature-family sensitivity checks.
>
> *Audit scope:* This audit evaluated the publicly released downstream slide-level feature matrices and clinical metadata; it did not independently re-run raw whole-slide image processing, nucleus segmentation training, proprietary upstream model weights, external segmentation test sets, or bulk RNA-seq gene-set enrichment analyses.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the balanced implications for clinicians, editors, and domain researchers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the replications, site-stratification checks, and matched feature ablations.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the claim crosswalk, specification tables, and offline reproduction commands.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When a patient has a biopsy or tumor removed, pathologists stain a thin slice of tissue pink and purple and examine it under a microscope. The center of each cell—called the **nucleus**—holds the cell's DNA. Pathologists have long observed that larger, more irregular nuclei often accompany more aggressive cancers, but measuring tens of thousands of nuclei by eye on every slide is impractical.

Abel et al. developed an artificial-intelligence pipeline to automatically outline and measure the nuclei of three cell types on routine microscope slides: **cancer cells**, **support cells** (fibroblasts), and **immune cells** (lymphocytes). They released their slide-level measurement tables and analysis code to test whether these measurements can tell cancer types apart, track chromosome damage and genome doubling inside tumors, identify breast-cancer subtypes, and relate to patient survival in breast cancer.

### What was measured and how

The publicly released tables cover **1,704 cancer patients** from The Cancer Genome Atlas (TCGA) across three tumor types:

- **886 breast cancer patients** (869 with complete stage, age, and follow-up records for survival analysis; 161 had disease progression or recurrence and 119 died during follow-up),
- **426 lung adenocarcinoma patients**, and
- **392 prostate adenocarcinoma patients**.

For each slide, the authors summarized **30 features per cell type**: 14 **size and shape features** (average and spread of nuclear area, roundness, elongation, perimeter, and contour smoothness) and 16 **color and staining-intensity features** (average and spread of darkness and pink/purple hue). Because the underlying image-segmentation software is proprietary and bulk gene-expression tables were not included in the feature release, our audit tested the released measurement tables directly—checking both the authors' original downstream calculations and additional sensitivity analyses.

### Key concepts and numbers, explained

A few everyday ideas make the findings easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Cell nucleus & support cells** | The nucleus is the DNA-containing center of a cell. Fibroblasts are structural support cells surrounding a tumor; lymphocytes are immune cells whose nuclei are normally small and compact. |
| **Tissue-source site (TSS)** | A code identifying which contributing hospital or center submitted a TCGA slide. Differences across sites can reflect patient case mix, clinical care, or slide preparation and scanning. |
| **Exploratory size ratio** | Dividing fibroblast nuclear area by lymphocyte nuclear area on the same slide. This exploratory measure may reduce shared slide-scale variation, though lymphocyte size can also vary biologically. |
| **Hazard ratio (HR)** | Compares the instantaneous rate of disease progression or death between groups under a survival model. An HR of 1.0 means no difference; an HR of 1.81 means an 81% higher relative event rate at a given time (not an 81% higher total probability). |
| **AUROC (0.50 to 1.00)** | A ranking discrimination score measuring how often a model ranks a positive case above a negative case. 0.50 is chance (coin flip); 1.00 is perfect ranking. It is not the same as percent accuracy. |
| **Whole-genome doubling (WGD)** | An event in which a tumor cell duplicates its entire chromosome complement (resulting in a doubled genome), often associated with chromosomal instability and aggressive disease. |

### What our audit found

We independently re-ran the downstream statistical and machine-learning analyses on the authors' released tables and ran targeted sensitivity checks. Overall, the picture is balanced: **several core results held up well**, while **selected downstream associations were sensitive to how site differences, feature families, and covariates were handled**:

1. **The principal downstream estimates reproduced closely, and several breast-cancer findings were notably robust.** Using the authors' setup, breast-cancer patients above the median fibroblast nuclear area had a progression-free survival hazard ratio of **1.81** and an overall survival hazard ratio of **1.77**, closely matching the published Figure 7 estimates. Breast-cancer whole-genome doubling models achieved strong ranking discrimination (**AUROC 0.786** overall, **0.790** when tested across held-out contributing sites, and **0.782** using size and shape features alone), and breast-cancer molecular subtype prediction reached **AUROC 0.840** for Basal-like tumors.
2. **Breast-cancer fibroblast survival was sensitive to tissue-source-site stratification, with an important split between models.** About **27%** of variation in fibroblast nuclear area was associated with tissue-source-site membership, and fibroblast nuclear area tracked closely with lymphocyte nuclear area on the same slide. When patients were compared strictly within the same contributing site (33 sites total), the continuous per-unit fibroblast area measure attenuated from **HR 1.25 to 1.09** (no longer statistically significant, p = 0.326). By contrast, the authors' published binary median-split progression-free survival association attenuated more modestly from **HR 1.81 to 1.49** and **remained statistically significant (p = 0.031)**, while overall survival became non-significant. An exploratory **fibroblast-to-lymphocyte nuclear area ratio** also retained a within-site association (**HR 1.27**, p = 0.0029), as did a jointly adjusted model (**HR 1.47**, p = 0.0051).
3. **Breast–prostate lymphocyte discrimination depended substantially on dispersion features, while non-overlapping collection sites limit biological interpretation.** None of the contributing sites overlapped across the breast, lung, and prostate cohorts, so cancer type and site membership cannot be fully separated in these datasets. On resolution-matched slides (1,272 patients), removing a single spread feature (`STD_SOLIDITY`) nudged lymphocyte ranking discrimination from **0.973 to 0.941**, whereas removing all 7 spread features reduced it to **0.713**.
4. **In prostate cancer, color and intensity features carried most of the available whole-genome doubling signal.** The authors defined nuclear morphology broadly to include color and staining intensity alongside size and shape, and noted that prostate cancer had few WGD-positive cases (**29 of 366** patients). In separately trained models, prostate WGD discrimination reached **AUROC 0.683** with color/intensity features versus **0.567** with size/shape features alone—leaving open whether biological chromatin appearance, technical staining variation, or both drive this small-sample result.
5. **Pooled genomic-instability links held after strict adjustment, whereas lung-cancer variability attenuated.** Across all three cancers pooled (1,536 patients), the link between cancer nuclear area spread and chromosome instability weakened after adjusting for cancer type, site, and average nuclear area, but remained clearly detectable (**partial r = 0.154** for aneuploidy, **0.237** for HRD). Within lung cancer alone (400 patients), however, no statistically significant residual association was detected once average cancer nuclear area was accounted for.

> [!WARNING]
> **What should I take away?**
>
> Abel et al. released clean, reproducible downstream tables and code, and several breast-cancer findings—especially WGD morphometry under site-grouped validation, PAM50 subtype prediction, and the within-site median-split PFS and exploratory size-ratio associations—hold up constructively.
>
> Our verdict is **Fragile** because selected downstream associations (continuous uncalibrated fibroblast survival, inter-cancer lymphocyte separation, small-sample prostate WGD morphometry, and LUAD area-spread instability) are sensitive to site stratification, feature-family choices, and mean-area adjustment. As the authors themselves note in their Discussion, broader independent validation cohorts will be important before clinical deployment.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently evaluates *Abel et al.* (*npj Precision Oncology*, 2024, [PMC11187064](https://pmc.ncbi.nlm.nih.gov/articles/PMC11187064/)), which quantifies cell-type-specific nuclear features across TCGA breast (BRCA, N = 886), lung adenocarcinoma (LUAD, N = 426), and prostate adenocarcinoma (PRAD, N = 392) cohorts. **Scope disclosure:** this audit evaluates the publicly released downstream feature matrices and clinical metadata (N = 1,704 patients) in `Path-AI/nuclear-features`; it did not independently reproduce raw whole-slide image processing, nucleus detection/segmentation training, proprietary upstream model weights, external segmentation test datasets, or bulk RNA-seq gene-set enrichment analyses.

### 1. Clinical and scientific question
Abel et al. extracted 30 human-interpretable nuclear features (nuHIFs)—explicitly defined by the authors to encompass both 14 size/shape descriptors (`Morph14`) and 16 color/intensity/texture descriptors (`Stain16`)—per cell class (cancer, fibroblast, lymphocyte) across TCGA WSIs, and tested their utility for inter-cancer classification, genomic-instability correlation (aneuploidy and HRD), whole-genome doubling (WGD) and BRCA PAM50 prediction, and BRCA survival prognosis.

### 2. What held up (replications and surviving associations)
- **Close downstream replication and open code/data release:** Re-running the authors' age- and ordinal-stage-adjusted Cox models on median-split mean fibroblast nuclear area in BRCA (N = 869; 161 PFS events, 119 OS events) closely reproduces Figure 7: PFS HR = 1.811 (95% CI 1.319–2.484, p = 0.00024 vs. published 1.81, p = 0.0002) and OS HR = 1.773 (95% CI 1.227–2.562, p = 0.0023 vs. published 1.77, p = 0.002). Continuous robust-z fibroblast area yields PFS HR = 1.250 (p = 0.0026) and OS HR = 1.258 (p = 0.0051) (see Figure 1).
- **Retained median-split PFS and multivariable survival associations under TSS stratification:** Stratifying by TCGA Tissue Source Site (33 sites; 20 with PFS events, 18 with OS events) attenuates the binary median-split PFS HR from 1.811 to **1.487** (95% CI 1.037–2.133), which **remains nominally statistically significant (p = 0.0311)**. Furthermore, both an exploratory fibroblast-to-lymphocyte nuclear area ratio (TSS-stratified PFS HR = 1.270, p = 0.0029; OS HR = 1.273, p = 0.0116) and a jointly adjusted multivariable model controlling for TSS strata, lymphocyte area, MPP, stain PCs, and PAM50 subtype (PFS HR = 1.472, p = 0.0051; OS HR = 1.675, p = 0.0025) retain statistically significant associations.
- **Site-robust BRCA WGD prediction and reproducible PAM50 subtype discrimination:** In BRCA (N = 770; 335 WGD+), 5-fold CV Random Forest WGD prediction achieves AUROC = **0.786** overall (`All30`), remains stable under TSS-grouped CV (**0.790**), and is retained by size/shape features alone (`Morph14` = **0.782** vs. `Stain16` = **0.577**). BRCA PAM50 subtype classification reproduces at AUROC = **0.840** for Basal-like and **0.793** for Luminal A (N = 789; 6-feature lymphocyte shape subset alone reaches **0.777** for Basal-like).
- **Significant residual pan-cancer genomic-instability associations:** Pooled pan-cancer correlations between cancer nuclear area STD and genomic instability reproduce at Spearman r = **0.462** (aneuploidy) and **0.420** (HRD, N = 1,536), and remain statistically significant after adjusting for cancer type, TSS, mean cancer nuclear area, and mean lymphocyte nuclear area (partial r = **0.154**, p = 3.69e-09; HRD partial r = **0.237**, p = 5.34e-20; effective-rank df = 1,446).

### 3. What warrants qualification under sensitivity analyses
- **Sensitivity of continuous BRCA fibroblast survival to TSS stratification:** Mean fibroblast nuclear area correlates strongly with slide-level lymphocyte nuclear area (r = 0.707), and approximately 27% of its variance is associated with TSS membership (ANOVA R² = 0.270), while ordinal stage violates proportional hazards in the unstratified model (p = 0.0013). Under TSS stratification, continuous robust-z fibroblast area attenuates from HR = 1.250 to **1.091** (PFS p = 0.326) and from 1.258 to **1.095** (OS p = 0.376), median-split OS attenuates from 1.773 to **1.326** (p = 0.194), and Benjamini–Hochberg FDR < 0.05 survivors across all 30 fibroblast features drop from 10/30 to 1/30 (PFS) and 5/30 to 2/30 (OS) (see Figure 1). Loss of significance within strata can reflect both site-associated variation (case mix, clinical management, or preparation) and reduced within-stratum information.
- **Non-overlapping sites and dispersion-feature dependence in inter-cancer classification:** BRCA, LUAD, and PRAD share zero TCGA TSS codes, so cancer type and contributing site cannot be independently distinguished in these cohorts—a pre-analytic batch-effect caveat the authors themselves flag in their Discussion. On identical MPP-matched slides (N = 1,272), BRCA vs. PRAD lymphocyte AUROC is **0.973** (`Morph14`), drops modestly to **0.941** (-0.032) when removing `STD_SOLIDITY` alone, and drops to **0.713** (-0.260) when removing all 7 dispersion (`STD`) features (`MEAN7`).
- **Feature-family dependence in small-sample PRAD WGD:** The authors reported that PRAD WGD prediction relied on a mix of color and shape features and noted expected variability given the small number of WGD-positive prostate cases (29 of 366 patients, 7.9%). Our separately trained feature-family models further show AUROC = **0.644** (`All30`), **0.683** (`Stain16` color/intensity), **0.567** (`Morph14` size/shape), and **0.604** (lymphocyte `Stain16`; paired patient-level OOF difference `Stain16 - Morph14` = +0.144, 95% CI +0.019 to +0.280). Whether this reflects biological chromatin staining, technical staining variation, or both remains unresolved.
- **Attenuation of LUAD area-STD instability after mean-area adjustment:** Within LUAD (N = 400, df = 397), adjusting for mean cancer nuclear area attenuates cancer nuclear area STD correlations to non-significance for both aneuploidy (partial r = **0.031**, p = 0.542) and HRD (partial r = **0.079**, p = 0.113), though mean nuclear area itself may carry relevant biological signal.
- **Minor cohort accounting notes:** Results prose cites BRCA N = 892 whereas Methods, Table 3, and the released feature workbook contain N = 886; 4 patients represented in Table 1 segmentation training/validation patches also appear in the deployment tables (2 BRCA, 1 LUAD, 1 PRAD), which documents identifier overlap without establishing downstream outcome leakage.

### 4. Clinical and editorial implications
For pathology AI researchers and editors, Abel et al. demonstrate that interpretable nuclear features capture reproducible morphometric structure in breast cancer—most convincingly for WGD and PAM50 subtypes—while highlighting why site-stratified evaluation and feature-family sensitivity checks are essential when interpreting multi-center TCGA cohorts. Exploratory relative-size features (such as the fibroblast-to-lymphocyte nuclear area ratio) and jointly adjusted models offer promising hypotheses, but require prospective external validation.

### 5. What evidence would resolve uncertainty
As the authors already note in their Discussion regarding academically curated cohorts, external multi-institutional validation cohorts—specifically testing site-stratified survival (both absolute and exploratory ratio-normalized fibroblast nuclear area), larger PRAD WGD cohorts evaluating stain-normalized size/shape versus chromatin intensity features, and public release of the BRCA RNA-seq GSEA tables—would resolve the remaining uncertainties.

### Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Tissue-Source-Site Stratification and Exploratory Ratio Adjustment

![Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Tissue-Source-Site Stratification and Exploratory Ratio Adjustment](./figures/fig1_brca_survival_batch_calibration.png)

*Multivariable Cox proportional hazards ratios (with 95% confidence intervals) in TCGA breast cancer (N = 869 patients across 33 tissue-source sites; 161 progression-free survival [PFS] events across 20 sites, 119 overall survival [OS] events across 18 sites). Top two rows (above divider) report binary median-split HRs (above vs. below median fibroblast nuclear area); bottom four rows report continuous HRs per 1 robust-z unit (IQR-scaled). Binary and continuous HRs are on different scales and should only be compared within scale. Under TSS stratification, median-split PFS remains nominally significant (HR 1.49, p = 0.031) while continuous PFS (HR 1.09, p = 0.326) and both OS models are non-significant; both an exploratory fibroblast-to-lymphocyte nuclear area ratio and a jointly adjusted multivariable model retain significant TSS-stratified associations.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We retain the calibration classification **Fragile** (`reproduced_fragile`) because, while the principal downstream estimates reproduce closely and BRCA WGD/PAM50 plus TSS-stratified median-split PFS hold, several headline downstream associations—continuous BRCA fibroblast survival, inter-cancer lymphocyte discrimination, LUAD area-STD instability, and small-sample PRAD WGD morphometry—are sensitive to site stratification, dispersion-feature ablation, and covariate adjustment.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced deterministically offline by `reproduce_audit.py` (`audit_metrics.json`) directly from the public `Path-AI/nuclear-features` feature and metadata workbooks (see Figure 2). Claim IDs follow the canonical crosswalk in Table 3.1 (`C1`–`C5`).

### Table 2.1 · Summary of Core Replications, Sensitivity Controls, and Matched Feature Ablations

| Claim / Check | Cohort & Denominator | Reproduced Original Result | Sensitivity / Control Result | Audit Assessment |
| --- | --- | --- | --- | --- |
| **C1 · BRCA Fibroblast Area Survival** (`c5_*`) | BRCA N = 869 across 33 TSS (161 PFS / 119 OS events) | Median split: PFS HR = **1.811** (p = 0.00024), OS HR = **1.773** (p = 0.0023); Cont. z: PFS **1.250** (p = 0.0026), OS **1.258** (p = 0.0051) | TSS-strat. median split: PFS HR = **1.487** (p = 0.0311), OS **1.326** (p = 0.194). TSS-strat. cont. z: PFS **1.091** (p = 0.326), OS **1.095** (p = 0.376). Exploratory fib/lymph ratio: PFS **1.270** (p = 0.0029). Jointly adj.: PFS **1.472** (p = 0.0051) | Sensitive to TSS & parameterization |
| **C2 · Inter-Cancer Classification** (`c1_*`) | MPP-matched 40× BRCA vs. PRAD (N = 1,272; identical folds) | Lymphocyte `Morph14` 5-fold CV AUROC = **0.973** (Fibroblast = **1.000**; univariate `STD_SOLIDITY` = **0.863**) | 0 shared TSS across cohorts; matched `Morph14` ex. `STD_SOLIDITY` = **0.941** (-0.032); matched `MEAN7` = **0.713** (-0.260); unrestricted `MEAN7` (N = 1,278) = **0.711** | Sensitive to dispersion & site separation |
| **C3 · Cancer Area STD vs. Instability** (`c2_*`) | Pan-cancer N = 1,536 (df = 1,446); LUAD N = 400 (df = 397) | Pan-cancer pooled Spearman: Aneuploidy r = **0.462** (p = 6.2e-82), HRD r = **0.420** (p = 1.2e-66) | Full adj. (cancer + TSS + mean area + lymph): pan-cancer r = **0.154** (p = 3.7e-09) / **0.237** (p = 5.3e-20). LUAD mean-area adj.: Aneuploidy r = **0.031** (p = 0.542), HRD r = **0.079** (p = 0.113) | Mixed (pan-cancer holds; LUAD attenuated) |
| **C4 · BRCA WGD & PAM50 Subtypes** (`c3_*`, `c4_*`) | BRCA WGD N = 770 (335 WGD+); PAM50 N = 789 | WGD `All30` 5-fold CV AUROC = **0.786**; PAM50 Basal = **0.840**, LumA = **0.793** | WGD TSS-grouped CV = **0.790**; pure `Morph14` = **0.782**; `Stain16` = **0.577**; Basal 6-feature lymph shape = **0.777** | Robust |
| **C5 · PRAD WGD Feature Families** (`c3_prad_*`) | PRAD N = 366 (29 WGD+, 7.9%) | 5×5 repeated CV RF `All30` AUROC = **0.644** | Separate models: cancer `Stain16` = **0.683**, `Morph14` = **0.567**, lymphocyte `Stain16` = **0.604** (paired OOF diff +0.144, 95% CI +0.019 to +0.280) | Sensitive to feature family (small WGD+ N) |

### 1. BRCA Fibroblast Survival (C1): TSS Stratification, Parameterization, and Exploratory Adjustment
**Question:** How sensitive is the published breast-cancer fibroblast nuclear area survival association to tissue-source-site (TSS) stratification, continuous versus binary parameterization, and slide-level covariate adjustment?

**What we tested and found:** First, we reproduced the authors' age- and ordinal-stage-adjusted Cox models (N = 869 complete cases across 33 contributing sites; 161 PFS events across 20 sites, 119 OS events across 18 sites), obtaining median-split PFS HR = **1.811** (95% CI 1.319–2.484, p = 0.000236) and OS HR = **1.773** (95% CI 1.227–2.562, p = 0.00229), alongside continuous robust-z PFS HR = **1.250** (p = 0.00258) and OS HR = **1.258** (p = 0.00506). Mean fibroblast nuclear area correlates strongly with mean lymphocyte nuclear area on the same slide (Pearson r = **0.707**), approximately **27.0%** of its variance is associated with TSS membership (ANOVA R² = 0.270), and ordinal stage violates proportional hazards in the unstratified model (rank-time test p = 0.00131).

Stratifying the Cox baseline hazard by TSS compares patients strictly within the same contributing institution (which also reduces effective risk-set information when strata have few events). Crucially, the two parameterizations behave differently under TSS stratification: **median-split PFS attenuates from 1.811 to 1.487 (95% CI 1.037–2.133) but remains nominally significant (p = 0.0311)**, whereas **median-split OS attenuates from 1.773 to 1.326 (p = 0.194)**, and **continuous robust-z fibroblast area attenuates from 1.250 to 1.091 (PFS p = 0.326) and from 1.258 to 1.095 (OS p = 0.376)**. Across all 30 fibroblast features, Benjamini–Hochberg FDR < 0.05 survivors drop from 10/30 to 1/30 (PFS) and from 5/30 to 2/30 (OS).

**Exploratory ratio and jointly adjusted models:** As an exploratory extension, dividing fibroblast nuclear area by same-slide lymphocyte nuclear area may reduce shared multiplicative scale variation (though lymphocyte nuclear area can also vary biologically with immune composition and activation, and cell-type-dependent segmentation effects may remain). Under TSS stratification, this unvalidated exploratory ratio retained associations with PFS (HR = **1.270**, 95% CI 1.085–1.486, p = 0.00287; TSS-clustered SE p = 0.000178) and OS (HR = **1.273**, 95% CI 1.056–1.536, p = 0.0116; clustered SE p = 7.90e-05). Importantly, the ratio is not the only specification that retains an association: jointly adjusting uncalibrated fibroblast area for TSS strata, lymphocyte area, slide resolution (MPP), stain PCs 1–3, and PAM50 subtype likewise retained PFS HR = **1.472** (p = 0.00509) and OS HR = **1.675** (p = 0.00247). In exploratory subtype-stratified models without a formal interaction test, the ratio point estimate was larger in Basal-like BRCA (PFS HR = 1.65, p = 0.0068; OS HR = 1.73, p = 0.0347) than in Luminal A (PFS HR = 1.08, p = 0.601).

### 2. Inter-Cancer Classification (C2): Matched-Sample Dispersion Ablation and Site Overlap
**Question:** How strongly does inter-cancer lymphocyte classification depend on dispersion (`STD`) features and non-overlapping contributing sites?

**What we tested and found:** Across all 1,704 patients, BRCA, LUAD, and PRAD share **zero TCGA TSS codes**, so cancer type and contributing site cannot be independently distinguished in these cohorts. To avoid changing both predictors and sample composition simultaneously, we evaluated all primary BRCA vs. PRAD lymphocyte ablations on **identical MPP-matched 40× slides** (`0.245 <= mpp <= 0.255`, N = 1,272) with identical labels, row ordering, 5-fold CV splits, and classifier settings: `Morph14` achieved AUROC = **0.973** (fibroblast `Morph14` = 1.000; univariate `STD_SOLIDITY` = 0.863); **removing `STD_SOLIDITY` alone** reduced AUROC modestly to **0.941** (-0.032), showing substantial remaining discrimination from other dispersion features; **removing all 7 `STD` dispersion features (`MEAN7`)** reduced matched AUROC to **0.713** (-0.260; secondary unrestricted N = 1,278 `MEAN7` = **0.711**). Median lymphocyte solidity is nearly identical across cohorts (BRCA 0.9673, LUAD 0.9671, PRAD 0.9667), while mean `STD_SOLIDITY` is higher in PRAD (0.0233 vs. 0.0186 and 0.0183)—consistent with a possible contribution from unusual nuclear shapes or segmentation effects, though aggregate slide-level statistics cannot establish the underlying mechanism or disprove biological differences between cancer types (see Figure 2A).

### 3. Genomic Instability (C3): Partial Spearman Correlation with Effective-Rank Degrees of Freedom
**Question:** Does cancer nuclear area dispersion (`STD`) remain associated with aneuploidy and HRD after accounting for cancer type, TSS, and mean nuclear area?

**What we tested and found:** Pooled pan-cancer Spearman correlations reproduced at r = **0.462** (aneuploidy, p = 6.21e-82) and r = **0.420** (HRD, p = 1.19e-66, N = 1,536). Partial Spearman correlations residualize rank-transformed endpoints on original-scale covariates (cancer type, TSS indicators, mean cancer nuclear area, mean lymphocyte nuclear area) with two-sided Student's t p-values using exact effective-rank degrees of freedom (`df = n - matrix_rank([1, Z]) - 1`, handling collinear cohort/TSS dummies). Under full adjustment (df = 1,446), pan-cancer correlations attenuate substantially yet remain clearly significant (aneuploidy partial r = **0.154**, p = 3.69e-09; HRD partial r = **0.237**, p = 5.34e-20). Within LUAD alone (N = 400, df = 397), adjusting for mean cancer nuclear area—which may itself carry biological information—substantially attenuated both associations so no statistically significant residual correlation was detected (aneuploidy partial r = **0.031**, p = 0.542; HRD partial r = **0.079**, p = 0.113) (see Figure 2B). Within BRCA (N = 769, df = 763), adjusting for PAM50 subtype retained HRD partial r = **0.150** (p = 3.24e-05).

### 4. Whole-Genome Doubling (C4–C5) and BRCA PAM50 Subtypes
**Question:** How do separately trained size/shape (`Morph14`) and color/intensity (`Stain16`) classifiers perform for WGD prediction in BRCA versus PRAD?

**What we tested and found:** In BRCA (N = 770; 335 WGD+ [43.5%]), WGD discrimination is strong, site-robust, and retained by size/shape features: `All30` = **0.786**, TSS-grouped CV = **0.790**, `Morph14` = **0.782**, vs. `Stain16` = **0.577**. BRCA PAM50 subtype classification (N = 789) reproduces at AUROC = **0.840** (Basal-like; 6-feature lymphocyte shape subset = **0.777**) and **0.793** (Luminal A). In PRAD (N = 366; **29 WGD+** [7.9%]), where the authors already noted both color/shape contributions and greater expected variability due to low WGD prevalence, 5×5 repeated CV yielded cancer-cell `All30` = **0.644**, cancer-cell `Stain16` = **0.683**, cancer-cell `Morph14` = **0.567**, and non-tumor lymphocyte `Stain16` = **0.604** (paired patient-level OOF bootstrap difference for cancer-cell `Stain16` minus cancer-cell `Morph14` = **+0.144**, 95% CI +0.019 to +0.280). The paired difference (+0.144) is calculated from patient-level out-of-fold predictions averaged across repeats, whereas the individual AUROCs (0.683 and 0.567) are means of fold-level AUROCs; the two aggregation procedures need not yield the same numerical difference. Because these are separately trained models and hematoxylin intensity can reflect either biological chromatin organization or technical staining/scanner differences, these ablations highlight feature-family dependence without proving technical confounding (see Figure 2A).

### Figure 2 · Matched-Sample Feature-Family Ablations and Genomic Instability Partial Correlations

![Figure 2 · Matched-Sample Feature-Family Ablations and Genomic Instability Partial Correlations](./figures/fig2_ablations_and_confounding.png)

*Panel A: Cross-validated AUROC (0 to 1 scale; dashed line = 0.50 chance; hatched bars = sensitivity ablations; dotted bar = color/intensity features). Inter-cancer BRCA vs. PRAD lymphocyte ablations evaluate identical MPP-matched slides (0.245–0.255 MPP, N = 1,272) and identical 5-fold CV splits: Morph14 (0.973), Morph14 excluding STD_SOLIDITY alone (0.941), and MEAN7 excluding all 7 dispersion features (0.713). BRCA WGD (N = 770, 335 WGD+) remains strong with pure size/shape features (0.782 vs. All30 0.786), whereas separately trained PRAD WGD models (N = 366, 29 WGD+, 5x5 repeated CV) achieve 0.683 with Stain16 color/intensity features versus 0.567 with Morph14 size/shape features. Panel B: Pooled Spearman and covariate-adjusted partial Spearman correlations (effective-rank df t-test) between cancer nuclear area STD and aneuploidy (solid) or HRD (hatched); ns denotes p >= 0.05.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

Every metric in this dossier is deterministically generated offline by `reproduce_audit.py` (172 flat metrics in `audit_metrics.json`, 7 sensitivity checks in `intermediate_results.json`) from the public `Path-AI/nuclear-features` workbooks. Upstream WSI segmentation weights and BRCA bulk RNA-seq GSEA matrices are outside the public release.

### Modeling & Statistical Specifications
- **Feature partitions:** `Morph14` = `MEAN` + `STD` of 7 size/shape descriptors (`AREA`, `CIRCULARITY`, `ECCENTRICITY`, `MAJOR_AXIS_LENGTH`, `MINOR_AXIS_LENGTH`, `PERIMETER`, `SOLIDITY`). `Stain16` = `MEAN` + `STD` of 8 color/intensity descriptors (grayscale, HSV saturation, LAB A/B). `All30 = Morph14 + Stain16`; `MEAN7` = `MEAN` size/shape only.
- **Cox & partial Spearman:** Continuous features use IQR robust z-scoring `(x - median) / (IQR / 1.3489795)` with `lifelines.CoxPHFitter` (penalizer ladder `0.0/0.01/0.1`). Partial Spearman residualizes ranked endpoints on original-scale covariates using effective-rank `df = n - matrix_rank([1, Z]) - 1`.
- **Cross-validation & uncertainty:** `RandomForestClassifier(n_estimators=100, class_weight='balanced', random_state=42)` under 5-fold `StratifiedKFold`, 5-fold `GroupKFold(groups=tss)`, and 5×5 repeated `StratifiedKFold` (`seeds=0..4`) for PRAD WGD, with 2,000-resample patient-level stratified bootstrap CI on mean OOF probabilities.

### Reproducible Commands (from cluster repo root)
```bash
uv run --frozen python download_data.py --case case_26
uv run --frozen python case_26/reproduce_audit.py
uv run --frozen python case_26/make_figures.py
```

### Table 3.1 · Claim Crosswalk & Traceability Matrix

| Claim ID (Metric Prefix) | Paper Location | Audit Function & Notebook Section | Primary Metric Key(s) & Cohort | Type |
| --- | --- | --- | --- | --- |
| `C1_BRCA_FIBROBLAST_SURVIVAL` (`c5_*`) | Results / Fig. 7; Suppl. Tables 5–6 | `audit_cohort_and_brca_survival` (Sec. 1) | `c5_author_median_split_pfs_hr`, `c5_tss_strata_median_split_pfs_hr`, `c5_tss_strata_cont_rz_pfs_hr` (N = 869) | Replication + TSS/ratio extension |
| `C2_INTERCANCER_CLASSIFICATION` (`c1_*`) | Results / Fig. 4d | `audit_intercancer_classification` (Sec. 2) | `c1_bp_lymph_morph14_auc`, `c1_bp_lymph_morph14_no_std_sol_matched_auc`, `c1_bp_lymph_mean7_matched_auc` (N = 1,272) | Replication + matched ablation |
| `C3_GENOMIC_INSTABILITY` (`c2_*`) | Results / Fig. 5a–b | `audit_genomic_instability` (Sec. 2) | `c2_pan_aneu_r`, `c2_pan_aneu_adj_r`, `c2_luad_aneu_meanadj_r` (N = 1,536 / 400) | Replication + partial Spearman |
| `C4_BRCA_WGD_AND_PAM50` (`c3_brca_*`, `c4_*`) | Results / Figs. 5c & 6 | `audit_wgd_and_pam50` (Sec. 2) | `c3_brca_wgd_all30_auc`, `c3_brca_wgd_tss_auc`, `c3_brca_wgd_morph14_auc`, `c4_pam50_basal_all3_auc` (N = 770 / 789) | Replication + TSS/feature check |
| `C5_PRAD_WGD_STAIN_ABLATION` (`c3_prad_*`) | Results / Fig. 5c; Suppl. Table 4 | `audit_wgd_and_pam50` (Sec. 2) | `c3_prad_wgd_all30_auc`, `c3_prad_wgd_stain16_auc`, `c3_prad_wgd_morph14_auc` (N = 366; 29 WGD+) | Feature-family ablation |

### Table 3.2 · Input Provenance, Cohort Accounting, and BRCA Cox PH Matrix (N = 869, 33 TSS)

| Model / Cohort Check | Endpoint / Unit | Estimate (95% CI) | p-value | Notes |
| --- | --- | --- | --- | --- |
| Author median split (age + stage) | PFS / OS (binary) | 1.811 (1.319–2.484) / 1.773 (1.227–2.562) | 0.000236 / 0.00229 | Closely matches Fig. 7 (1.81 / 1.77) |
| TSS-stratified median split (33 sites) | PFS / OS (binary) | 1.487 (1.037–2.133) / 1.326 (0.866–2.032) | 0.0311 / 0.194 | PFS remains nominally significant; OS ns |
| Author continuous robust-z (age + stage) | PFS / OS (per z) | 1.250 (1.081–1.446) / 1.258 (1.071–1.477) | 0.00258 / 0.00506 | Unstratified stage PH test p = 0.00131 |
| TSS-stratified continuous robust-z | PFS / OS (per z) | 1.091 (0.917–1.297) / 1.095 (0.896–1.339) | 0.326 / 0.376 | 30-feature FDR < 0.05 drops 10→1 / 5→2 |
| Exploratory fib/lymph ratio (TSS-strat.) | PFS / OS (per z) | 1.270 (1.085–1.486) / 1.273 (1.056–1.536) | 0.00287 / 0.0116 | TSS-clustered SE p = 0.000178 / 7.90e-05 |
| Joint adj. (TSS + lymph + MPP + stain + PAM50) | PFS / OS (per z) | 1.472 (1.123–1.930) / 1.675 (1.199–2.340) | 0.00509 / 0.00247 | Retained without ratio parameterization |
| Cohort counts & provenance checks | BRCA / LUAD / PRAD | 886 / 426 / 392 (total 1,704; 0 shared TSS) | — | Results prose lists BRCA 892 vs Table 3 886; 4 Table 1 IDs appear in deployment (2 BRCA, 1 LUAD, 1 PRAD; no outcome leakage shown) |
