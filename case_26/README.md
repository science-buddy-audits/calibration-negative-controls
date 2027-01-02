# AI powered quantification of nuclear morphology in cancers enables prediction of genome instability and prognosis

**Independent Audit Brief · `CASE_26`** — **Verdict: Fragile / Substantially Overstated**

*Published numbers replicate on the public feature tables, but key survival and classification claims shift sharply under hospital-site and stain controls.*

- **Paper:** Abel, Kirkup et al., npj Precision Oncology (2024)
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
| **Hospital-site check** | `1.81 to 1.09` | Accounting for which hospital prepared each breast-cancer slide reduced the published survival risk link to no clear difference. |
| **Size-ratio fix** | `1.27 restored` | Comparing support-cell size against immune cells on the same slide recovered a clear survival link within hospitals. |
| **Prostate doubling** | `71% stain, 56% shape` | Predicting doubled DNA in prostate cancer relied mostly on slide color and staining rather than cell shape. |

> [!WARNING]
> **What did we find?**
>
> All headline numbers reported in this digital-pathology study replicated closely on the publicly released cell-measurement tables across 1,704 patients with breast, lung, or prostate cancer. However, several central claims proved sensitive to hospital-to-hospital slide differences, extreme-value outliers, and staining color—leaving the overall evidence fragile, even though genuine biological signals remain in breast cancer once slide-scale differences are controlled.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, feature ablations, and hospital-site tests.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When a patient has a biopsy or tumor removed, pathologists stain a thin slice of tissue pink and purple and examine it under a microscope. The center of each cell—called the **nucleus**—holds the cell's DNA. For decades, doctors have known that larger, more irregular cell nuclei often signal more aggressive cancers, but measuring tens of thousands of nuclei by eye is impossible.

This study built an artificial-intelligence system to automatically outline and measure the nuclei of three cell types on routine microscope slides: **cancer cells**, **support cells** (called fibroblasts), and **immune cells** (called lymphocytes). The authors asked whether these automated measurements could tell cancer types apart, detect major DNA damage inside tumors, identify breast-cancer subtypes, and predict how long breast-cancer patients live without their cancer returning.

### What was measured and how

The authors released the final slide-level measurement tables for **1,704 cancer patients** from a large public cancer archive across three tumor types:

- **886 breast cancer patients** (of whom 869 had complete stage, age, and follow-up records for survival analysis; 161 had disease progression and 119 died during follow-up),
- **426 lung cancer patients**, and
- **392 prostate cancer patients**.

For every patient's microscope slide, the system summarized **30 features per cell type**: 14 measurements of physical **shape and size** (such as average area, spread in area, roundness, and smoothness) and 16 measurements of **color and staining intensity** (how dark or brightly stained the pink-and-purple tissue appeared). Because the company's underlying image-recognition software was kept private, our audit tested everything from these released measurement tables onward—the exact data used for all statistical claims in the paper.

### Key concepts and numbers, explained

A few everyday ideas make the findings easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Cell nucleus & support cells** | The nucleus is the DNA-containing center of a cell. Fibroblasts are structural support cells surrounding a tumor; lymphocytes are immune cells that normally have a fairly steady, compact size. |
| **Hospital-site differences** | Slides collected at different hospitals are sliced, stained, and scanned on slightly different machines. Those lab differences can make every nucleus on a slide look slightly larger, darker, or more irregular—even when the underlying cancer is no different. |
| **Internal ruler (size ratio)** | Because immune cells on the same slide experience the exact same lab processing as support cells, dividing support-cell size by immune-cell size on the same slide cancels out slide-wide stretching or shrinking. |
| **Survival risk ratio** | Compares how quickly cancer returns or patients die in one group versus another. A value of 1.0 means no difference; 1.8 means roughly 80% higher risk over time. |
| **Ranking score (0% to 100%)** | How often a computer model scores a true positive case above a negative case. 50% is no better than flipping a coin; 100% is perfect separation. |
| **DNA damage & genome doubling** | Some tumors accumulate severe chromosome errors or copy their entire set of chromosomes twice (whole-genome doubling), which is often linked to aggressive disease. |

### What our audit found

We independently rebuilt every statistical and machine-learning test from the released measurement tables and uncovered a nuanced split between **what genuinely held up** and **what depended on lab or measurement artifacts**:

1. **All published headline numbers reproduced closely.** Using the authors' original setup, breast-cancer patients with larger support-cell nuclei had an **81% higher risk** of cancer returning and a **77% higher risk** of death—matching the paper's published figures almost identically. Predictions of breast-cancer DNA doubling (**79%** ranking score) and aggressive basal-like breast cancer (**85%** ranking score) also matched the paper.
2. **The published breast-cancer survival measure was heavily affected by which hospital made the slide—but a simple same-slide calibration rescued a real signal.** Support-cell size moved closely in lockstep with immune-cell size on the same slide, and more than a quarter of its variation came simply from which hospital contributed the slide. Once we compared patients only within the same hospital, the paper's uncalibrated continuous support-cell size measure dropped to **no clear survival difference** (risk ratio **1.09**), and almost all of the 30 support-cell features lost statistical support. However, when we divided support-cell size by immune-cell size on the same slide (using immune cells as an internal ruler), a clear within-hospital survival link came back (**27% higher risk** per step, concentrated in the aggressive basal-like subtype).
3. **Telling cancer types apart relied heavily on hospital separation and extreme-value outliers.** None of the hospitals overlapped between the breast, lung, and prostate cohorts, making it impossible to separate true tissue biology from hospital scanning habits. When we removed spread-based outlier features from immune-cell shapes, accuracy separating breast from prostate immune cells dropped sharply from **97% down to 71%**.
4. **Prostate DNA-doubling prediction was driven by slide color, not cell shape.** In prostate cancer (where only 29 of 366 patients had doubled DNA), pure cell-shape features scored only **56%**—barely above a coin flip—whereas slide staining and color alone scored **71%** (and even staining on immune cells scored **63%**). By contrast, breast-cancer DNA doubling genuinely relied on cell shape (**78%** from shape alone).
5. **Lung-cancer DNA damage links disappeared after adjusting for average cell size.** Across all three cancers pooled together, variation in cancer-cell size remained modestly linked to DNA damage even after strict controls. Inside lung cancer alone (400 patients), however, that spread measure added nothing once average cancer-cell size was already accounted for.

> [!WARNING]
> **What should I take away?**
>
> This study's calculations are reproducible and point to real biology in breast cancer—especially for predicting whole-genome doubling, breast-cancer subtypes, and a calibrated support-cell-to-immune-cell size ratio linked to survival. At the same time, several headline claims break down once hospital-site differences, outlier features, and slide-staining shortcuts are tested.
>
> Our verdict is **Fragile**. The raw numbers replicate, but clinical or diagnostic use would require hospital-site calibration and validation on independent cohorts rather than uncalibrated raw slide measurements.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently evaluates *Abel, Kirkup et al.* (*npj Precision Oncology*, 2024, PMC11187064), which quantifies cell-type-specific nuclear morphology across TCGA breast (BRCA, N = 886), lung adenocarcinoma (LUAD, N = 426), and prostate adenocarcinoma (PRAD, N = 392) cohorts. *Scope disclosure:* upstream proprietary PathAI whole-slide segmentation weights and the bulk RNA-seq dataset used for breast-cancer gene-set enrichment are not publicly released; this audit evaluates the complete downstream extracted nuclear-feature tables and clinical metadata (N = 1,704 patients) used for all classification, genomic-instability, and survival claims.

### 1. Clinical and scientific question
Routine H&E pathology slides contain rich morphologic information about tumor cells and the surrounding tumor microenvironment, but manual morphometry does not scale. Abel, Kirkup et al. extracted 30 interpretable nuclear human-interpretable features (nuHIFs: 14 morphometric shape/size features and 16 color/staining features) per cell type (cancer, fibroblast, lymphocyte) and asked whether these features distinguish cancer types, correlate with chromosomal instability (aneuploidy and homologous recombination deficiency [HRD]), predict whole-genome doubling (WGD) and breast-cancer PAM50 subtypes, and prognosticate breast-cancer survival.

### 2. What held up
- **Exact downstream survival and classification replication:** Re-running the authors' age- and ordinal-stage-adjusted Cox models on median-split mean fibroblast nuclear area in BRCA (N = 869; 161 PFS events, 119 OS events) reproduces the published Figure 7 estimates closely: PFS HR = 1.81 (95% CI 1.32–2.48, p = 0.00024 vs. reported 1.81, p = 0.0002) and OS HR = 1.77 (95% CI 1.23–2.56, p = 0.0023 vs. reported 1.77, p = 0.002). Continuous robust z-scored fibroblast area likewise yields PFS HR = 1.25 (p = 0.0026) and OS HR = 1.26 (p = 0.0051) (see Figure 1).
- **Robust breast-cancer WGD and PAM50 signals:** In BRCA (N = 770; 335 WGD+), 5-fold cross-validated Random Forest WGD prediction achieves AUROC = 0.792 overall, remains virtually unchanged under hospital-site-grouped cross-validation (AUROC = 0.790), and relies on genuine morphometry (pure shape/size AUROC = 0.778 vs. stain-only AUROC = 0.577). BRCA PAM50 subtype classification reproduces at AUROC = 0.847 for Basal-like and 0.793 for Luminal A (N = 789).
- **Pan-cancer adjusted instability and calibrated BRCA survival:** Pooled pan-cancer correlations between cancer nuclear area standard deviation (STD) and genomic instability reproduce at Spearman r = 0.462 (aneuploidy) and r = 0.420 (HRD, N = 1,536), and remain statistically significant—though attenuated—after joint adjustment for cancer type, hospital site, mean cancer nuclear area, and lymphocyte nuclear area (partial r = 0.154 and r = 0.237). Crucially, normalizing BRCA fibroblast nuclear area by internal slide lymphocyte nuclear area recovers a statistically significant within-hospital survival association (TSS-stratified PFS HR = 1.27, p = 0.0029; OS HR = 1.27, p = 0.012; concentrated in Basal-like BRCA, PFS HR = 1.65, p = 0.0068).

### 3. What weakens the headline claims
- **Hospital-site (TSS) confounding of uncalibrated BRCA fibroblast survival:** Mean fibroblast nuclear area correlates strongly with slide-level lymphocyte nuclear area (r = 0.707) and varies substantially across TCGA tissue-source sites (TSS ANOVA R² = 0.270), while ordinal tumor stage violates proportional hazards (p = 0.0013). Stratifying the Cox model by TSS attenuates the continuous uncalibrated fibroblast area biomarker to non-significance for both PFS (HR = 1.09, p = 0.326) and OS (HR = 1.09, p = 0.376), and reduces Benjamini–Hochberg FDR < 0.05 survivors across all 30 fibroblast features from 10/30 to 1/30 (PFS) and 5/30 to 2/30 (OS) (see Figure 1).
- **Zero cross-cohort site overlap and outlier-driven inter-cancer separation:** BRCA, LUAD, and PRAD share zero TCGA tissue-source sites, so cross-cohort classification cannot disentangle tissue biology from institutional batch effects. Moreover, BRCA vs. PRAD lymphocyte classification drops from AUROC = 0.971 to 0.715 (-0.256) when STD tail features—specifically a PRAD-elevated `STD_SOLIDITY` outlier tail—are removed.
- **Stain-driven PRAD WGD and null LUAD STD instability:** In PRAD (N = 366; only 29 WGD+ cases), WGD prediction under 5×5 repeated CV drops to AUROC = 0.556 with pure morphometry, whereas stain/color features alone reach 0.708 (and lymphocyte stain features reach 0.630). In LUAD (N = 400), controlling for mean cancer nuclear area eliminates the STD area correlation with both aneuploidy (partial r = 0.031, p = 0.542) and HRD (partial r = 0.079, p = 0.113).
- **Minor cohort hygiene discrepancies:** Four patients from Table 1 segmentation training/validation patches also appear in the deployment cohorts, and the Results text cites BRCA N = 892 whereas Methods, Table 3, and the released feature table contain N = 886.

### 4. Clinical and editorial implications
For pathology AI developers and clinical editors, this audit highlights a practical, fixable lesson: absolute raw nuclear-area features on multi-center H&E slides absorb substantial site-level scale and staining variation. While breast-cancer WGD morphometry and an internally calibrated fibroblast-to-lymphocyte nuclear size ratio appear biologically meaningful, uncalibrated raw fibroblast area and stain-confounded prostate WGD models should not be deployed without site-stratified external validation.

### 5. What evidence would resolve uncertainty
External multi-institutional validation cohorts with standardized slide calibration (testing the internal fibroblast-to-lymphocyte nuclear area ratio prospectively across BRCA subtypes), stain-normalized or pure-morphometry WGD evaluation in larger PRAD cohorts, and release of the BRCA RNA-seq GSEA tables would resolve the remaining uncertainties.

### Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Hospital-Site Control and Lymphocyte Calibration

![Figure 1 · Breast Cancer Fibroblast Nuclear Area Survival Under Hospital-Site Control and Lymphocyte Calibration](./figures/fig1_brca_survival_batch_calibration.png)

*Multivariable Cox proportional hazards ratios (with 95% confidence intervals) in TCGA breast cancer (N = 869 patients; 161 progression-free survival [PFS] events, 119 overall survival [OS] events). Circles show exact replications of the published unstratified models; red squares show attenuation to non-significance when stratified by TCGA Tissue Source Site (TSS); green diamonds show recovery of a significant TSS-stratified association after calibrating fibroblast area against internal slide lymphocyte nuclear area or adjusting jointly for lymphocyte area, PAM50 subtype, resolution, and stain PCs.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We assign **Fragile** (`reproduced_fragile`) because the published calculations replicate accurately on the released feature tables and genuine BRCA morphometric signals persist, yet the published uncalibrated BRCA fibroblast survival biomarker fails hospital-site stratification, inter-cancer lymphocyte separation is inflated by STD solidity outliers with zero shared sites, LUAD STD instability vanishes after mean-area adjustment, and PRAD WGD discrimination relies on staining rather than shape.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced deterministically offline by `reproduce_audit.py` (`audit_metrics.json`) directly from the public `Path-AI/nuclear-features` feature and metadata workbooks (see Figure 2).

### Table 2.1 · Summary of Core Replications, Sensitivity Controls, and Feature Ablations

| Claim / Check | Cohort & Denominator | Reproduced Original Result | Sensitivity / Control Result | Audit Assessment |
| --- | --- | --- | --- | --- |
| **C5 · BRCA Fibroblast Area Survival** | BRCA N = 869 (161 PFS, 119 OS events) | Median split PFS HR = **1.81** (p = 0.00024); OS HR = **1.77** (p = 0.0023); Cont. z PFS HR = **1.25** (p = 0.0026) | TSS-stratified cont. z: PFS HR = **1.09** (p = 0.326), OS HR = **1.09** (p = 0.376); 30-feature FDR < 0.05 drops 10→1 (PFS), 5→2 (OS). **Calibrated fib/lymph ratio (TSS-strat):** PFS HR = **1.27** (p = 0.0029), OS HR = **1.27** (p = 0.012) | Fragile (rescuable via ratio) |
| **C1 · Inter-Cancer Classification** | MPP-matched 40× BRCA vs. PRAD (N = 1,272); full N = 1,278 | Lymphocyte Morph14 5-fold CV AUROC = **0.971** (Fibroblast = **1.000**; univariate `STD_SOLIDITY` = **0.863**) | Zero shared TSS across cohorts (`0`); removing STD tail features (`MEAN7`) drops BRCA–PRAD lymphocyte AUROC **0.971 → 0.715** (-0.256) | Fragile (tail & site artifacts) |
| **C2 · Cancer Area STD vs. Instability** | Pan-cancer N = 1,536; LUAD N = 400; BRCA N = 769 | Pan-cancer pooled Spearman: Aneuploidy r = **0.462** (p = 6.2e-82), HRD r = **0.420** (p = 1.2e-66) | Full adj. (cancer + TSS + mean area + lymph): pan-cancer r = **0.154** / **0.237** (p < 1e-8). **LUAD mean-area adj.:** Aneuploidy r = **0.031** (p = 0.542), HRD r = **0.079** (p = 0.113) | Mixed (pan-cancer holds; LUAD null) |
| **C3a · BRCA WGD Prediction** | BRCA N = 770 (335 WGD+, 43.5%) | 5-fold CV RF `All30` AUROC = **0.792** | TSS-grouped CV = **0.790**; pure `Morph14` = **0.778**; `Stain16` = **0.577** | Robust |
| **C3b · PRAD WGD Prediction** | PRAD N = 366 (29 WGD+, 7.9%) | 5×5 repeated CV RF `All30` AUROC = **0.655** | Pure `Morph14` = **0.556**; cancer `Stain16` = **0.708**; lymphocyte `Stain16` = **0.630** | Fragile (stain-driven) |
| **C4 · BRCA PAM50 Subtypes** | BRCA N = 789 (text sum = 874) | All 3 cell types 5-fold CV RF: Basal AUROC = **0.847**, LumA = **0.793** | 6-feature lymphocyte shape subset alone achieves Basal AUROC = **0.775** | Robust |

### 1. BRCA Fibroblast Survival: Hospital-Site Batch Confounding vs. Internal Calibration
**Question:** Does larger mean fibroblast nuclear area independently predict worse breast-cancer survival, or is the published association driven by slide-level scale differences across TCGA contributing hospitals?

**What we tested and found:** First, we reproduced the authors' exact Cox proportional hazards models adjusted for age and ordinal AJCC stage (N = 869 complete cases; 161 PFS, 119 OS events), recovering median-split PFS HR = 1.811 (95% CI 1.319–2.484, p = 0.000236) and OS HR = 1.773 (95% CI 1.227–2.562, p = 0.00229), as well as continuous robust z-scored PFS HR = 1.250 (p = 0.00258) and OS HR = 1.258 (p = 0.00506). Next, we checked for slide-level scale confounding: mean fibroblast nuclear area correlates strongly with mean lymphocyte nuclear area on the same slide (Pearson r = 0.707) and shows substantial institutional clustering across TCGA Tissue Source Sites (TSS ANOVA R² = 0.270). Additionally, ordinal stage violates the proportional hazards assumption in the unstratified model (rank-time test p = 0.00131).

When we stratified the Cox baseline hazard by TSS so patients are compared only within the same contributing institution, the continuous uncalibrated fibroblast area biomarker attenuated to non-significance for both PFS (HR = 1.091, 95% CI 0.917–1.297, p = 0.326) and OS (HR = 1.095, 95% CI 0.896–1.339, p = 0.376). Across all 30 fibroblast features, Benjamini–Hochberg FDR < 0.05 survivors dropped from 10/30 to 1/30 for PFS and from 5/30 to 2/30 for OS.

**Internal lymphocyte-ruler calibration (recalibrated proxy test):** Because lymphocytes on the same slide undergo identical fixation, sectioning, and scanning, dividing mean fibroblast area by mean lymphocyte area cancels shared slide-level scale shifts. Under TSS stratification, this calibrated ratio restored statistically significant prognostic associations for both PFS (HR = 1.270, 95% CI 1.085–1.486, p = 0.00287; TSS-clustered SE p = 0.000178) and OS (HR = 1.273, 95% CI 1.056–1.536, p = 0.0116; TSS-clustered SE p = 7.90e-05). Jointly adjusting uncalibrated fibroblast area for TSS strata, lymphocyte area, slide resolution (MPP), stain PCs 1–3, and PAM50 subtype similarly yielded PFS HR = 1.472 (p = 0.00509) and OS HR = 1.675 (p = 0.00248). Subtype-stratified models show this calibrated signal is concentrated in Basal-like BRCA (PFS HR = 1.65, p = 0.0068; OS HR = 1.73, p = 0.0347) and near null in Luminal A (PFS HR = 1.08, p = 0.601).

### 2. Inter-Cancer Classification: Zero Shared Sites and `STD_SOLIDITY` Tail Artifacts
**Question:** Does near-perfect separation of breast, lung, and prostate lymphocytes and fibroblasts reflect true tissue-of-origin biology or institutional and tail-feature artifacts?

**What we tested and found:** Across all 1,704 patients, there are **zero shared TCGA Tissue Source Sites** between BRCA, LUAD, and PRAD, meaning cross-cohort classification cannot separate institutional scanning protocols from biology. Even when restricted to MPP-matched 40× slides (N = 1,272), 14 pure morphology features (`Morph14`) achieved BRCA vs. PRAD AUROC = 0.971 in lymphocytes and 1.000 in fibroblasts, with univariate `STD_SOLIDITY` alone reaching 0.863. Inspecting the underlying distributions revealed that median lymphocyte solidity is virtually identical across all three cohorts (BRCA 0.9673, LUAD 0.9671, PRAD 0.9667), whereas `STD_SOLIDITY` is selectively elevated in PRAD (0.0233 vs. 0.0186 and 0.0183)—consistent with a PRAD-specific low-solidity outlier tail. Removing STD features (`MEAN7`) dropped BRCA–PRAD lymphocyte AUROC by -0.256 (0.971 → 0.715, N = 1,278) and BRCA–LUAD cancer AUROC from 0.737 to 0.604, while BRCA–LUAD fibroblast separation remained high (0.942) (see Figure 2A).

### 3. Genomic Instability (Aneuploidy & HRD) and Mean-Area Adjustment
**Question:** Does cancer nuclear area variability (`STD`) carry independent information about genomic instability beyond average nuclear size (`MEAN`), cancer type, and hospital site?

**What we tested and found:** Pooled pan-cancer Spearman correlations reproduced at r = 0.462 (aneuploidy, p = 6.21e-82) and r = 0.420 (HRD, p = 1.19e-66, N = 1,536). Jointly adjusting via partial Spearman correlation for cancer type, TSS, mean cancer nuclear area, and mean lymphocyte nuclear area attenuated the associations substantially, though both remained statistically significant (aneuploidy partial r = 0.154, p = 1.24e-09; HRD partial r = 0.237, p = 4.05e-21). Within LUAD alone (N = 400), however, controlling solely for mean cancer nuclear area reduced cancer-area STD correlations to non-significance for both aneuploidy (partial r = 0.031, p = 0.542) and HRD (partial r = 0.079, p = 0.113) (see Figure 2B). In BRCA (N = 769), adjusting for PAM50 subtype attenuated HRD partial r to 0.150 (p = 3.09e-05).

### 4. Whole-Genome Doubling (WGD) Stain Ablation and BRCA PAM50 Subtypes
**Question:** Do WGD classifiers learn true nuclear enlargement/pleomorphism or exploit slide staining shortcuts?

**What we tested and found:** We contrasted `All30`, pure morphometry (`Morph14`), and pure stain/color (`Stain16`) Random Forest models. In BRCA (N = 770; 335 WGD+ [43.5%]), WGD prediction is genuinely morphometric and site-robust: `All30` = 0.792, TSS-grouped CV = 0.790, `Morph14` = 0.778, vs. `Stain16` = 0.577. In PRAD (N = 366; only 29 WGD+ [7.9%]), however, 5×5 repeated CV yielded `All30` = 0.655, pure `Morph14` = 0.556, cancer `Stain16` = 0.708, and even non-tumor lymphocyte `Stain16` = 0.630—demonstrating that PRAD WGD discrimination is primarily stain-driven (see Figure 2A). Finally, BRCA PAM50 subtype classification (N = 789) reproduced cleanly at AUROC = 0.847 (Basal-like) and 0.793 (Luminal A).

### Figure 2 · Feature-Tail, Stain, and Mean-Area Sensitivity Ablations Across Cancer Cohorts

![Figure 2 · Feature-Tail, Stain, and Mean-Area Sensitivity Ablations Across Cancer Cohorts](./figures/fig2_ablations_and_confounding.png)

*Panel A: Cross-validated AUROC (0 to 1 scale; dashed line = 0.50 chance; hatched bars = ablated sensitivity tests; dotted bar = stain-only features) comparing inter-cancer BRCA vs. PRAD lymphocyte classification with vs. without STD tail features (N = 1,272 MPP-matched / N = 1,278 full), BRCA WGD (N = 770, 335 WGD+), and PRAD WGD (N = 366, 29 WGD+, 5x5 repeated CV). Panel B: Spearman and partial Spearman correlations between cancer nuclear area STD and genomic instability scores (aneuploidy solid, HRD hatched), showing attenuation to non-significance (ns, p >= 0.05) in LUAD once mean cancer nuclear area is controlled.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

Every metric in this dossier is deterministically generated offline by `reproduce_audit.py` and serialized to `audit_metrics.json`. Upstream WSI segmentation/classification weights (PathAI proprietary) and the BRCA bulk RNA-seq GSEA matrix are outside the public repository; all downstream nuclear-feature tables (`brca_nuhifs.xlsx`, `luad_nuhifs.xlsx`, `prad_nuhifs.xlsx`), clinical metadata (`*_metadata.xlsx`), and author notebooks in `Path-AI/nuclear-features` were verified directly.

### Modeling & Statistical Specifications
- **Feature partitions:** `Morph14` comprises `MEAN` and `STD` of `AREA`, `CIRCULARITY`, `ECCENTRICITY`, `MAJOR_AXIS_LENGTH`, `MINOR_AXIS_LENGTH`, `PERIMETER`, and `SOLIDITY`. `Stain16` comprises `MEAN` and `STD` of grayscale gray, HSV saturation, and LAB A/B channels. `All30 = Morph14 + Stain16`; `MEAN7` retains only `MEAN` morphometry.
- **Normalization & Cox estimation:** Continuous nuclear features use IQR-based robust z-scoring `(x - median) / (IQR / 1.3489795)` matching `code/analysis/cox.py`, fitted via `lifelines.CoxPHFitter` with fallback penalizer ladder `(0.0, 0.01, 0.1)` and optional `strata=['tss']` or `cluster_col='tss_cl'`.
- **Cross-validation:** Random Forest classifiers (`n_estimators=100`, `class_weight='balanced'`, `random_state=42`) evaluated under 5-fold `StratifiedKFold`, 5-fold `GroupKFold(groups=tss)`, and 5×5 repeated `StratifiedKFold` (`seeds=(0,1,2,3,4)`) for rare-event PRAD WGD (29/366 positives).

### Reproducible Commands
```bash
DATA_DIR=data/case_26 python3 reproduce_audit.py
python3 make_figures.py
```

### Table 3.1 · Input Provenance, Cohort Accounting, and Reporting Discrepancies

| Artifact / Check | Observed in Public Data | Manuscript Reported | Audit Note |
| --- | --- | --- | --- |
| `brca_nuhifs.xlsx` + `brca_metadata.xlsx` | N = 886 (1:1 join on `H & E_ID`); 869 survival complete | Results prose: 892; Methods & Table 3: 886 | 6-patient prose vs. Table 3 discrepancy; survival N = 869 (161 PFS, 119 OS events) |
| `luad_nuhifs.xlsx` + `luad_metadata.xlsx` | N = 426 (400 complete for instability) | N = 426 | Exact match |
| `prad_nuhifs.xlsx` + `prad_metadata.xlsx` | N = 392 (366 complete for WGD; 29 WGD+) | N = 392 | Exact match; 7.9% WGD prevalence |
| Table 1 training/val vs. deployment overlap | 4 overlapping patient identifiers | Not flagged as overlapping | 2 in BRCA, 1 in LUAD, and 1 in PRAD (patient-level barcodes omitted for privacy hygiene) |
| Cross-cohort TCGA TSS overlap | 0 shared TSS across BRCA/LUAD/PRAD | Not adjusted in inter-cancer CV | Institutional confounding inseparable from cancer type |
| BRCA PAM50 complete subset | N = 789 complete across 3 cell types | Subtype counts sum to 874 in prose | Missing subtype or cell-type features account for 85 rows |

### Table 3.2 · Exact BRCA Fibroblast Nuclear Area Cox PH Specification Matrix (N = 869)

| Model Specification | Endpoint | HR (95% CI) | p-value | Notes |
| --- | --- | --- | --- | --- |
| Author median split (age + ordinal stage) | PFS / OS | 1.811 (1.319–2.484) / 1.773 (1.227–2.562) | 0.000236 / 0.00229 | Exact match to Fig. 7 (1.81 / 1.77) |
| Author continuous robust-z (age + stage) | PFS / OS | 1.250 (1.081–1.446) / 1.258 (1.071–1.477) | 0.00258 / 0.00506 | Unstratified stage PH test p = 0.00131 |
| TSS-stratified continuous robust-z | PFS / OS | 1.091 (0.917–1.297) / 1.095 (0.896–1.339) | 0.326 / 0.376 | Attenuated to null; 30-feature FDR < 0.05 drops 10→1 / 5→2 |
| TSS-stratified median split | PFS / OS | 1.487 (1.037–2.133) / 1.326 (0.866–2.032) | 0.0311 / 0.194 | OS non-significant under TSS strata |
| TSS-stratified fib/lymph area ratio (robust-z) | PFS / OS | 1.270 (1.085–1.486) / 1.273 (1.056–1.536) | 0.00287 / 0.0116 | TSS-clustered SE p = 0.000178 / 7.90e-05 |
| TSS + lymph + MPP + stain PCs 1–3 + PAM50 | PFS / OS | 1.472 (1.123–1.930) / 1.675 (1.199–2.340) | 0.00509 / 0.00248 | Joint multivariable adjustment |
