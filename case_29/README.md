# Spatial Organization and Molecular Correlation of Tumor-Infiltrating Lymphocytes Using Deep Learning on Pathology Images

**Independent Audit Brief · `CASE_29`** — **Verdict: Fragile / Substantially Overstated**

*Pan-cancer immune maps and tissue-pattern counts reproduce closely, but the headline survival claim for spatial clustering scores breaks down under tissue-area and nonlinear density controls.*

- **Paper:** Saltz et al., Cell Reports (2018)
- **DOI:** [10.1016/j.celrep.2018.03.086](https://doi.org/10.1016/j.celrep.2018.03.086)
- **Full Text:** [PMC5943714](https://pmc.ncbi.nlm.nih.gov/articles/PMC5943714/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_29_audit_brief.pdf](./case_29_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_29
uv run python case_29/reproduce_audit.py
uv run python case_29/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Survival links** | `5 down to 0 of 52` | Once slide tissue area and curved density effects are controlled within each cancer type, none of the 52 clustering survival tests hold up. |
| **Slide-size overlap** | `69% hospital-driven` | In breast cancer, more than two-thirds of the variation in scanned tissue area came simply from which hospital prepared the slide. |
| **Descriptive maps** | `5,202 slides match` | Pan-cancer immune-cell levels, molecular links, and visual tissue-pattern counts all reproduced closely on the public tables. |

> [!WARNING]
> **What did we find?**
>
> Every descriptive pan-cancer immune map, molecular agreement check, and pathologist-scored tissue pattern count in this landmark digital-pathology study reproduced closely across 4,612 patients and 5,202 microscope slides. However, the headline prognostic claim—that automated local clustering scores predict patient survival beyond overall immune-cell density—proved fragile because the published adjustment left strong overlap with total tissue size and curved immune-density effects, and simpler density alone outperformed the complex clustering scores.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the residualization forensics, survival sensitivity checks, and descriptive replications.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact tables, data provenance, model specifications, and offline commands.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When a tumor is removed or biopsied, the body's immune system often sends white blood cells—especially **lymphocytes**—into and around the cancer to fight it. Pathologists have known for years that patients with more immune cells inside their tumors often live longer, and that *how* those immune cells are arranged (spread evenly across the tumor, clustered in pockets, or lined up around the border) might carry extra clues.

Counting immune cells by eye across thousands of microscope slides is slow and subjective. This study trained an artificial-intelligence system to scan routine pink-and-purple cancer slides from a large public cancer archive and automatically map where immune cells sit. The authors then asked two big questions: first, do these automated immune maps match independent genetic measurements and expert visual categories across 13 cancer types? Second, do mathematical scores describing how tightly immune cells cluster together predict how long patients survive—even after accounting for how many immune cells are present overall?

### What was measured and how

The authors released official summary tables covering **4,612 cancer patients** across **13 tumor types** (with **5,202 individual microscope slides** scored for overall visual patterns). For each slide, the software divided the tissue into tiny square patches and counted what percentage of tissue patches contained immune cells. It then grouped nearby immune patches into clusters and calculated four mathematical clustering scores.

Because raw clustering scores naturally rise or fall whenever a slide simply has more immune cells, the authors created **adjusted clustering scores** meant to strip out overall immune-cell density. Separately, pathologists visually sorted all 5,202 immune maps into six broad categories (such as widespread "brisk" infiltration versus scattered "non-brisk" pockets). Because the raw microscope image files and neural-network training patches were not part of this tabular release, our audit tested every statistical claim from the official released tables onward.

### Key concepts and numbers, explained

A few everyday ideas make the findings easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Tumor-infiltrating lymphocytes** | Immune cells that have moved into or around a tumor. More of them generally signals a stronger immune response against the cancer. |
| **Local clustering scores** | Mathematical summaries of how immune-cell patches are grouped on a slide—for example, whether they form a few wide patches or many separate clusters. |
| **Density and slide-size adjustment** | A straight-line subtraction meant to remove overall immune-cell amount from a clustering score. If the true relationship is curved, or if bigger tissue pieces automatically produce higher scores, a simple straight-line adjustment leaves hidden overlap behind. |
| **Hospital-site differences** | Slides prepared at different hospitals vary dramatically in how large a piece of tissue is placed on the glass slide. That hospital-level geometry can leak into spatial scores. |
| **Survival risk ratio** | Compares how quickly patients die over time as a score rises. A value of 1.0 means no difference; values above 1.0 mean higher risk (shorter survival) and values below 1.0 mean lower risk (longer survival). |
| **Multiple-testing correction** | When you run 52 separate survival tests across 13 cancers and 4 scores, some will look promising purely by chance. A stricter threshold filters out false alarms. |

### What our audit found

We independently rebuilt every calculation on the official released tables and found a sharp divide between the **descriptive mapping resource** (which held up very well) and the **headline survival claim for local clustering scores** (which proved fragile):

1. **All descriptive immune maps and visual pattern counts reproduced closely.** Stomach cancer (**14.7%**) and rectal cancer (**13.0%**) had the highest average immune-cell coverage, while eye melanoma—included as an immune-poor negative control—sat near zero (**0.16%**). Automated slide measurements agreed moderately with independent genetic immune measurements across cancer types and showed no false signal in eye melanoma. All six pathologist visual pattern counts across **5,202 slides** matched the paper down to the exact slide.
2. **The published clustering adjustment left heavy overlap with immune density and total slide size.** Reverse-engineering the authors' adjusted scores showed they behaved like a simple straight-line subtraction across all cancers combined. Inside breast cancer, the "adjusted" cluster-spread score still tracked overall immune density strongly in reverse. Inside skin melanoma, the "adjusted" cluster-count score still tracked total tissue area on the slide very strongly—and in breast cancer, **69%** of the variation in scanned tissue area came simply from which hospital contributed the slide.
3. **The 5-of-52 survival headline dropped to 1 of 52 on the released table, and to 0 of 52 after proper controls.** The paper reported 5 survival links passing multiple-testing correction out of 52 tests while controlling for patient age and sex (two columns that were not included in the public summary table). On the public table alone, only **1 of 52** tests passed correction (skin melanoma cluster count). Once we removed both curved immune-density effects and total slide tissue area within each cancer type, **0 of 52** tests passed correction.
4. **Breast-cancer clustering survival faded under both tissue-area and hospital controls, while simple immune density beat both complex scores.** In breast cancer (919 patients, 130 deaths), the cluster-spread survival link weakened to no clear difference after controlling for tissue area and curved density (risk ratio **1.10**) or when comparing patients only within the same hospital (risk ratio **1.10**). In skin melanoma (368 patients, 177 deaths), the cluster-count link stayed noticeable on its own, yet a simple measure of overall immune-cell density alone predicted survival even more strongly in both breast cancer and skin melanoma.

> [!WARNING]
> **What should I take away?**
>
> This study's pan-cancer immune-cell maps, molecular comparisons, and visual tissue-pattern classifications are solid, reproducible scientific resources. However, the claim that mathematically adjusted local clustering scores provide five independent survival biomarkers beyond overall immune-cell density does not hold up once curved density effects and hospital-linked slide tissue size are accounted for.
>
> Our verdict is **Fragile**. Future pathology studies testing spatial clustering as a survival biomarker should control for both total scanned tissue area and hospital-site differences, and benchmark against simple immune-cell density.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently evaluates *Saltz et al.* (*Cell Reports*, 2018, PMC5943714), which generated convolutional-neural-network (CNN) tumor-infiltrating lymphocyte (TIL) maps across 13 TCGA cancer types (N = 4,612 participants in Table S1; N = 5,202 slides in the global pattern-label table). *Scope disclosure:* raw TCGA whole-slide images and CNN training patches are not staged, so upstream patch classification accuracy (Figure 2) was not re-evaluated; additionally, Table S1 omits clinical age and sex covariates (used in the paper's Figure 6B Cox models) and omits separate molecular CD8/CD4 T-cell columns (reporting aggregate lymphocytes instead).

### 1. Clinical and scientific question
Digital whole-slide H&E pathology images offer a scalable way to quantify tumor-infiltrating lymphocytes (TILs) without expensive multiplex staining. Saltz et al. asked whether automated 50-micron TIL maps across 13 TCGA tumor types correlate with genomic immune estimates, reveal reproducible histopathological patterns, and—crucially—whether local spatial clustering indices derived from affinity propagation add independent overall-survival (OS) prognostic information beyond overall TIL density.

### 2. What held up
- **Pan-cancer spatial TIL distributions and negative control (same-data replication, N = 4,612):** Spatial TIL fractions closely reproduce Figure 3A, with high mean infiltration in gastric (STAD 14.67% vs. reported 14.6%), rectal (READ 13.00% vs. 13.0%), and lung squamous (LUSC 11.71% vs. 11.6%) cancers, and near-zero infiltration in the uveal melanoma negative control (UVM 0.16% vs. ~1%).
- **Spatial-molecular correlation and raw clustering geometry (same-data replication):** Image-derived `til_percentage` correlates positively with molecular TIL estimates across tumors (e.g., BLCA Spearman rho = 0.454, p = 5.16e-16, N = 288) with null correlation in UVM (rho = 0.103, p = 0.423, N = 63). Raw clustering indices match published geometric correlations verbatim: `Ball_Hall` vs. `CE_mean` (rho = 0.946 vs. 0.95) and `Banfeld_Raftery` vs. `number_of_clusters` (rho = 0.955 vs. 0.95).
- **Global structural patterns and aggregate molecular lymphocyte proxy (same-data replication & proxy test):** All six slide-level counts in the global pattern-label table (N = 5,202) match the manuscript verbatim (Brisk Diffuse 1,856; Brisk Band-like 1,185; Non-Brisk Multifocal 1,083; Non-Brisk Focal 874; None 143; Indeterminate 61), and Fisher enrichments replicate strongly (BRCA Non-Brisk Focal BH p = 2.10e-82; SKCM Brisk Band-like BH p = 7.21e-09; Immune Subtype C3 depletion BH p = 5.33e-27). Using aggregate molecular lymphocytes as a proxy (N = 4,263), Brisk patterns retain higher molecular lymphocyte proportion after adjusting for cancer type and spatial TIL percentage (OLS beta = +0.0244, p = 4.94e-06).

### 3. What weakens the headline claim
- **Incomplete linear adjustment and strong tissue-area / hospital confounding:** Reverse-engineering confirms the published adjusted indices match a pooled linear ANCOVA (`Ball_Hall ~ til_percentage + Study`, R² = 0.9934), leaving pronounced within-cancer confounding: BRCA `Ball_Hall_Adjusted` retains Spearman rho = -0.456 with `til_percentage` and rho = +0.515 with slide tissue area (`total_patches`), while SKCM `Banfeld_Raftery_Adjusted` retains rho = +0.835 with tissue area. Within BRCA, TCGA Tissue Source Site (TSS) accounts for R² = 0.687 of the variance in `log_area`, tying spatial cluster indices directly to institutional slide geometry.
- **Collapse of the 5/52 FDR-significant survival claim under nonlinear density and area controls:** On released Table S1 (without omitted `age`/`sex`), baseline 52-test Cox models yield only 1/52 tests at BH < 0.05 (SKCM `Banfeld_Raftery_Adjusted` HR = 0.768, p = 7.50e-04, BH = 0.039; BRCA `Ball_Hall_Adjusted` HR = 1.177, p = 3.24e-03, BH = 0.084). After within-cancer residualization on `log_til + log_area`, **0/52** associations survive BH < 0.05 (see Figure 1).
- **BRCA attenuation and superior simple-density baseline:** In BRCA (N = 919; 130 OS events), `Ball_Hall` attenuates to non-significance under both `log_til + log_area` residualization (HR = 1.098, p = 0.146, BH = 0.823) and TSS stratification (HR = 1.097, p = 0.181, N = 873). In SKCM (N = 368; 177 OS events), `Banfeld_Raftery` remains nominally significant under both controls (HR = 0.758, p = 0.0017, BH = 0.089; TSS-stratified HR = 0.698, p = 4.78e-04, N = 357), yet a matched simple `log_til` baseline outperforms both adjusted clustering indices in unadjusted prognostic signal strength in BRCA (HR = 0.783, p = 0.0039) and SKCM (HR = 0.738, p = 8.34e-06) (see Figure 1).

### 4. Clinical and editorial implications
The TILMap dataset and global histopathological pattern labels remain a high-value descriptive resource for pan-cancer tumor-microenvironment research. However, editors and translational investigators should not treat the published density-adjusted local clustering indices—particularly BRCA `Ball_Hall_Adjusted`—as validated independent prognostic biomarkers without explicit control for scanned tissue area, nonlinear TIL density, institutional TSS batch structure, and clinical covariates.

### 5. What evidence would resolve uncertainty
Releasing the exact age/sex-linked survival analysis table and scripts for the 52 Cox tests, re-evaluating spatial clustering metrics normalized by scanned tissue area and stratified by contributing institution in external multi-center cohorts (especially BRCA and SKCM), and releasing separate molecular CD8/CD4 T-cell tables to directly verify Figure 7B would resolve remaining uncertainties.

### Figure 1 · Pan-Cancer Survival FDR Counts and BRCA/SKCM Hazard Ratio Sensitivity

![Figure 1 · Pan-Cancer Survival FDR Counts and BRCA/SKCM Hazard Ratio Sensitivity](./figures/fig1_survival_fdr_and_hr_sensitivity.png)

*Panel A: Count of Benjamini-Hochberg FDR < 0.05 overall-survival Cox associations out of 52 (4 clustering indices across 13 TCGA tumor types), comparing the published count with age/sex (5/52, dotted), Table S1 baseline without age/sex (1/52, solid), 1%-99% winsorized indices (2/52, hatched), and within-cancer log_til + log_area residualized indices (0/52, cross-hatched). Panel B: Overall survival hazard ratios per 1-SD (with 95% confidence intervals) for BRCA Ball_Hall (N = 919, 130 events; TSS-stratified N = 873) and SKCM Banfeld_Raftery (N = 368, 177 events; TSS-stratified N = 357) compared against a matched simple log_til density baseline (BRCA N = 942; SKCM N = 370).*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We assign **Fragile** (`reproduced_fragile`) because the descriptive pan-cancer TIL maps, molecular correlations, and global pattern enrichments replicate cleanly on the official GDC tables, and SKCM retains nominal prognostic signal under sensitivity controls—yet the primary inferential survival claim (5/52 BH-significant local clustering associations beyond TIL density) drops to 1/52 on Table S1 and 0/52 after nonlinear density and tissue-area adjustment, with BRCA `Ball_Hall` attenuating to null under both tissue-area and hospital-site controls.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced deterministically offline by `reproduce_audit.py` (`audit_metrics.json`) directly from the five official NCI GDC TILMap publication tables (see Figure 2).

### Table 2.1 · Summary of Descriptive Replications, Residualization Forensics, and Survival Sensitivity Checks

| Claim / Check | Evidence Type & Denominator | Reproduced Original Result | Sensitivity / Control Result | Audit Assessment |
| --- | --- | --- | --- | --- |
| **C1 · Pan-Cancer Spatial TIL %** | Same-data replication (Table S1, N = 4,612; 13 cancers) | STAD **14.67%**, READ **13.00%**, LUSC **11.71%**, UVM **0.16%** | Matches paper (14.6%, 13.0%, 11.6%, ~1% negative control) | Replicated |
| **C2 · Spatial vs. Molecular TIL** | Same-data replication (BLCA N = 288; UVM N = 63) | BLCA rho = **0.4535** (p = 5.16e-16); UVM rho = **0.1027** (p = 0.423) | Positive concordance in immunogenic tumors; null in UVM control | Replicated |
| **C3 · Clustering & ANCOVA Forensics** | Same-data replication (N = 4,507; BRCA N = 921; SKCM N = 382) | Raw `Ball_Hall`~`CE_mean` rho = **0.9455**; `Banfeld_R`~`N_cl` rho = **0.9552**; TSV-Table S1 diff = **0.0** | Pooled ANCOVA R² = **0.9934**; BRCA `Ball_Hall_Adj`~`til` rho = **-0.456**; SKCM `BR_Adj`~area rho = **+0.835**; BRCA TSS→`log_area` R² = **0.687** | Confounded adjustment |
| **C4 · 52-Test Cox Survival & Baselines** | Proxy / sensitivity (Table S1 without age/sex; BRCA N = 919, SKCM N = 368) | Model A baseline: **1/52** BH < 0.05 (SKCM HR = **0.768**, BH = 0.039; BRCA HR = **1.177**, BH = 0.084). Model B winsorized: **2/52** | Model C (`log_til + log_area` resid.): **0/52** BH < 0.05 (BRCA HR = **1.098**, p = 0.146; SKCM HR = **0.758**, p = 0.0017, BH = 0.089). Model D TSS-strat: BRCA HR = **1.097** (p = 0.181), SKCM HR = **0.698** (p = 4.78e-04). Model F `log_til`: BRCA **0.783**, SKCM **0.738** (p = 8.34e-06) | Fragile |
| **C5 · Global Structural Patterns** | Same-data replication (`TIL-Pattern-Labels.csv` N = 5,202; Table S1 N = 4,580) | All 6 slide counts match verbatim (e.g., Brisk Diffuse **1,856**, Indeterminate **61**) | Fisher BH: BRCA Non-Brisk Focal **2.10e-82**; SKCM Band-like **7.21e-09**; C3 Band-like **5.33e-27** | Replicated |
| **C6 · Molecular Lymphocytes in Brisk Patterns** | Proxy test (Table S1 N = 4,263; aggregate `Lymphocytes`) | OLS `Lymphocytes ~ Brisk + Study + til_percentage`: beta = **+0.0244** (p = 4.94e-06) | Supports aggregate lymphocyte enrichment; cannot test CD8 vs. CD4 directly | Proxy supported |

### 1. Replicated Pan-Cancer Descriptive Resource (C1, C2, C5, C6)
**Question:** Do the pan-cancer TIL densities, molecular concordance checks, and global histopathological structural patterns reproduce from the official GDC release?

**What we tested and found:** Using `TILMap_TableS1.xlsx` (N = 4,612 participants across 13 TCGA studies) and `TIL-Pattern-Labels.csv` (N = 5,202 slides), every descriptive pillar replicated closely (see Figure 2B). Mean spatial TIL fractions reproduced highest in STAD (14.67%), READ (13.00%), and LUSC (11.71%) and lowest in the UVM negative control (0.16%). Comparing spatial `til_percentage` against molecular TIL (`Leukocyte Fraction` × `Lymphocytes`) yielded Spearman rho = 0.4535 (p = 5.16e-16, N = 288) in BLCA and a null correlation in UVM (rho = 0.1027, p = 0.423, N = 63). All six global structural pattern slide counts matched the manuscript verbatim, and BH-adjusted Fisher exact tests confirmed strong tumor-type and immune-subtype enrichments (BRCA Non-Brisk Focal: 386 observed vs. 167.2 expected, BH p = 2.10e-82; SKCM Brisk Band-like: 134 vs. 84.6, BH p = 7.21e-09; Immune Subtype C3 depletion in Brisk Band-like: 59 vs. 162.9, BH p = 5.33e-27). Because separate `CD8` and `CD4` T-cell columns are absent from Table S1, we ran an aggregate proxy test regressing `Lymphocytes` on `Brisk_bin` controlling for `Study` and `til_percentage` (N = 4,263), finding beta = +0.0244 (p = 4.94e-06). This supports higher aggregate molecular lymphocyte content in Brisk patterns beyond spatial density, though it cannot directly verify the specific CD8 vs. CD4 subset contrast in Figure 7B.

### 2. Residualization Forensics and Institutional Tissue-Area Confounding (C3)
**Question:** Did the authors' density adjustment successfully remove overall TIL density and slide-scale geometry from the affinity-propagation clustering indices?

**What we tested and found:** First, we verified exact identity between `Adjusted_indices_October_23_2017.tsv` and the adjusted columns in `TILMap_TableS1.xlsx` (`max_adj_diff = 0.0`). Raw clustering metrics matched published geometric correlations (`Ball_Hall` vs. `CE_mean` rho = 0.9455, N = 4,506; `Banfeld_Raftery` vs. `number_of_clusters` rho = 0.9552, N = 4,507). Next, we reverse-engineered the adjustment by comparing `Ball_Hall - Ball_Hall_Adjusted` against fitted values from a pooled linear ANCOVA (`Ball_Hall ~ til_percentage + Study`, N = 4,507), achieving R² = 0.9934 (see Figure 2A).

Because clustering indices depend nonlinearly on TIL density and scale monotonically with total tissue foreground area (`total_patches = Number of TIL Patches / (til_percentage / 100)`), a pooled linear subtraction leaves severe within-cancer confounding: in BRCA (N = 921), `Ball_Hall_Adjusted` still correlates negatively with `til_percentage` (rho = -0.4558, p = 1.90e-48) and positively with `total_patches` (rho = +0.5151, p = 1.48e-63). In SKCM (N = 382), `Banfeld_Raftery_Adjusted` correlates at rho = +0.8352 (p = 1.05e-100) with `total_patches`. Furthermore, decomposing `log_area` across TCGA Tissue Source Sites (TSS with >= 5 slides, N = 924) within BRCA shows that hospital site alone explains **R² = 0.6868** of slide tissue-area variance—linking the adjusted spatial indices directly to institutional pathology-processing differences.

### 3. Pan-Cancer Survival Sensitivity Multiverse and Matched Density Baselines (C4)
**Question:** Do the 5/52 reported BH-significant survival associations hold on the released Table S1 cohort once nonlinear TIL density, slide tissue area, outliers, and hospital-site strata are controlled—and do they outperform simple TIL density?

**What we tested and found:** Because `age` and `sex` are absent from Table S1, Models A–F evaluate overall survival on the released Table S1 cohort without `age`/`sex` (an explicit covariate boundary rather than a discrepancy of calculation). Under **Model A** (baseline 52 unadjusted Cox models using the authors' adjusted indices), only **1/52** tests reaches BH < 0.05: SKCM `Banfeld_Raftery_Adjusted` (HR = 0.768, 95% CI 0.658–0.895, p = 7.50e-04, BH = 0.039, N = 368, 177 events), while BRCA `Ball_Hall_Adjusted` retains the reported risk direction and nominal p-value (HR = 1.177, 95% CI 1.056–1.311, p = 3.24e-03, N = 919, 130 events) but misses FDR correction (BH = 0.084). Under **Model B** (1%–99% winsorization), **2/52** tests reach BH < 0.05 (BRCA HR = 1.241, BH = 0.026; SKCM HR = 0.766, BH = 0.026), ruling out extreme tail outliers as the driver.

However, under **Model C** (within-cancer OLS residualization of each raw index on `log_til + log_area` before fitting the 52 Cox models), **0/52** tests reach BH < 0.05: BRCA `Ball_Hall` attenuates to null (HR = 1.098, 95% CI 0.968–1.244, p = 0.146, BH = 0.823), while SKCM `Banfeld_Raftery` retains nominal significance (HR = 0.758, 95% CI 0.637–0.901, p = 0.0017, BH = 0.089). Under **Model D** (stratifying baseline hazard by informative TCGA TSS strata), BRCA `Ball_Hall_Adjusted` again attenuates to null (HR = 1.097, p = 0.181, N = 873), whereas SKCM `Banfeld_Raftery_Adjusted` strengthens (HR = 0.698, p = 4.78e-04, N = 357). **Model E** (SKCM Immune Subtype missingness audit) shows that only 79/368 SKCM cases have non-missing `Immune Subtype`, and both unstratified (HR = 1.006, p = 0.971) and stratified (HR = 0.991, p = 0.960) estimates are identically null on that 79-patient subset—proving that a null result under Immune Subtype stratification in SKCM is a missing-data artifact rather than immune-subtype confounding. Finally, **Model F** (matched simple `log_til` baseline) shows that simple log TIL density alone yields HR = 0.783 (p = 0.0039, N = 942) in BRCA and HR = 0.738 (p = 8.34e-06, N = 370) in SKCM—stronger than the adjusted clustering indices in both highlighted cancer types.

### Figure 2 · Residualization Forensics and Replicated Pan-Cancer Descriptive Metrics

![Figure 2 · Residualization Forensics and Replicated Pan-Cancer Descriptive Metrics](./figures/fig2_forensics_and_descriptive_replication.png)

*Panel A: Residualization and hospital-site forensics on Table S1 (N = 4,612 participants), showing Spearman correlations of published adjusted clustering indices with slide tissue area (total_patches) and nonlinear TIL density (til_percentage) in SKCM (N = 382) and BRCA (N = 921), alongside TCGA Tissue Source Site variance explained in BRCA log_area (R^2 = 0.687, N = 924) and pooled linear ANCOVA reverse-engineering fit for Ball_Hall adjustment (R^2 = 0.993, N = 4,507). Panel B: Exact replications of pan-cancer mean spatial TIL percentage across representative tumor types (top, including UVM negative control hatched at 0.16%) and global histopathological structural pattern counts across all N = 5,202 slides in TIL-Pattern-Labels.csv (bottom).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

Every metric in this dossier is deterministically generated offline by `reproduce_audit.py` and serialized to `audit_metrics.json`. Raw TCGA whole-slide images and CNN patch training sets are outside the tabular GDC release; all five official NCI GDC TILMap tables (`TILMap_TableS1.xlsx`, `TILMap_TableS2.xlsx`, `TILmap_Summary_20171013.tsv`, `Adjusted_indices_October_23_2017.tsv`, `TIL-Pattern-Labels.csv`) were verified directly.

### Modeling & Statistical Specifications
- **Derived slide geometry & density terms:** Total foreground patches are reconstructed from Table S1 as `total_patches = Number of TIL Patches / (til_percentage / 100)` for `til_percentage > 0`, with `log_area = log10(total_patches)`, `log_til = log10(clip(til_percentage, lower=1e-4))`, and institutional site `TSS = ParticipantBarcode[5:7]`.
- **Cox proportional hazards estimation:** All survival predictors are standardized to 1-SD z-scores within each evaluated cohort (`OS_time >= 0`) and fitted via `lifelines.CoxPHFitter` with fallback penalizer ladder `(0.0, 0.01, 0.1)`. Benjamini–Hochberg FDR (`statsmodels.stats.multitest.multipletests(..., method='fdr_bh')`) is applied across all 52 `(Study, Index)` tests.
- **Within-cancer nonlinear density and area residualization (Model C):** Within each cancer type separately, each raw clustering index (`Ball_Hall`, `Banfeld_Raftery`, `C_index`, `Det_Ratio`) is regressed on `[1, log_til, log_area]` via OLS, and the resulting residuals are standardized and entered into the 52 Cox models.
- **TSS stratification (Model D):** Restricted to informative TCGA Tissue Source Sites with at least 1 OS event (BRCA N = 873, SKCM N = 357), stratified via `strata='TSS'`.

### Reproducible Commands
```bash
DATA_DIR=data/case_29 python3 reproduce_audit.py
python3 make_figures.py
```

### Table 3.1 · Input Provenance, Cohort Accounting, and Scope Boundaries

| Artifact / Check | Observed in Public Data | Manuscript Reported | Audit Note |
| --- | --- | --- | --- |
| `TILMap_TableS1.xlsx` | N = 4,612 participants across 13 TCGA studies | N = 4,612 participants (STAR Methods) | Exact row match; omits clinical `age`/`sex` and separate `CD8`/`CD4` columns |
| `TIL-Pattern-Labels.csv` | N = 5,202 slides (6 pattern categories) | N = 5,202 TIL maps (Results) | Exact match across all 6 pattern counts (1,856 / 1,185 / 1,083 / 874 / 143 / 61) |
| `Adjusted_indices_October_23_2017.tsv` | N = 4,509 rows; `max_adj_diff` = 0.0 vs. Table S1 | Density-adjusted clustering indices | Byte-exact numerical agreement with `TILMap_TableS1.xlsx` adjusted columns |
| BRCA / SKCM survival subsets (Table S1) | BRCA N = 919 (130 OS events); SKCM N = 368 (177 OS events) | 4 adjusted indices × 13 tumor types (52 Cox tests with age + sex) | Omission of `age`/`sex` restricts Table S1 survival models to unadjusted / sensitivity baselines |
| SKCM `Immune Subtype` completeness | 79 / 368 non-missing (21.5%; 28 OS events) | Not highlighted as missing in SKCM survival | Null stratified HR (0.991) matches unstratified HR (1.006) on same N = 79 subset |

### Table 3.2 · Survival Sensitivity Matrix Across 52 Tests and Highlighted Cohorts (Models A–F)

| Model / Specification | 52-Test BH < 0.05 | BRCA `Ball_Hall` HR (95% CI), p, BH | SKCM `Banfeld_Raftery` HR (95% CI), p, BH | Sample Size (Events) |
| --- | --- | --- | --- | --- |
| Paper reported (Fig. 6B, with `age` + `sex`) | 5 / 52 | Reported inferior OS (BH < 0.05) | Reported superior OS (BH < 0.05) | Table S1 omits `age`/`sex` |
| Model A: Baseline `paper_adj` (no `age`/`sex`) | 1 / 52 | 1.177 (1.056–1.311), p = 3.24e-03, BH = 0.084 | 0.768 (0.658–0.895), p = 7.50e-04, BH = 0.039 | BRCA 919 (130); SKCM 368 (177) |
| Model B: 1%–99% winsorized `paper_adj` | 2 / 52 | 1.241 (1.094–1.408), p = 7.84e-04, BH = 0.026 | 0.766 (0.653–0.898), p = 1.01e-03, BH = 0.026 | BRCA 919 (130); SKCM 368 (177) |
| Model C: Within-cancer `log_til + log_area` resid. | 0 / 52 | 1.098 (0.968–1.244), p = 0.146, BH = 0.823 | 0.758 (0.637–0.901), p = 1.71e-03, BH = 0.089 | BRCA 919 (130); SKCM 368 (177) |
| Model D: TSS-stratified `paper_adj` | — (targeted) | 1.097 (0.958–1.258), p = 0.181 | 0.698 (0.571–0.854), p = 4.78e-04 | BRCA 873 (130); SKCM 357 (177) |
| Model E: SKCM `Immune Subtype` subset (unstrat / strat) | — (audit) | — | 1.006 (p = 0.971) / 0.991 (p = 0.960) | SKCM 79 (28) |
| Model F: Matched simple `log_til` baseline | — (baseline) | 0.783 (0.664–0.925), p = 3.91e-03 | 0.738 (0.646–0.844), p = 8.34e-06 | BRCA 942 (134); SKCM 370 (179) |

### Table 3.3 · Residualization Forensics and Replicated Descriptive Metrics

| Check / Metric | JSON Key | Computed Value | N | Interpretation |
| --- | --- | --- | --- | --- |
| STAD / READ / UVM mean spatial TIL % | `stad_til_mean` | 14.67% / 13.00% / 0.16% | 4,612 | Matches reported 14.6%, 13.0%, and ~1% UVM negative control |
| BLCA / UVM spatial-molecular Spearman rho | `blca_mol_rho` | 0.4535 (p = 5.16e-16) / 0.1027 (p = 0.423) | 288 / 63 | Replicates positive agreement and UVM null control |
| Pooled ANCOVA reverse-engineering R² | `ancova_r2_bh` | 0.9934 | 4,507 | `Ball_Hall - Ball_Hall_Adjusted` matches `Ball_Hall ~ til_percentage + Study` |
| BRCA `Ball_Hall_Adjusted` vs. `til_percentage` | `brca_bh_adj_til_rho` | -0.4558 (p = 1.90e-48) | 921 | Strong residual nonlinear TIL density confounding |
| SKCM `Banfeld_Raftery_Adjusted` vs. `total_patches` | `skcm_br_adj_area_rho` | +0.8352 (p = 1.05e-100) | 382 | Dominated by scanned slide tissue area |
| BRCA TSS variance explained in `log_area` | `brca_tss_log_area_r2` | 0.6868 | 924 | Hospital site drives two-thirds of BRCA tissue-area variance |
| BRCA Non-Brisk Focal Fisher BH p-value | `c5_brca_non_brisk_focal.p_bh` | 2.10e-82 (386 obs / 167.2 exp) | 4,580 | Strong replication of global pattern enrichment |
| Brisk vs. Non-Brisk molecular `Lymphocytes` OLS | `c6_ols_lymph_beta` | +0.02443 (p = 4.94e-06) | 4,263 | Aggregate proxy supports higher lymphocyte fraction in Brisk patterns |
