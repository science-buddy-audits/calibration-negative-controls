# Immune Determinants of the Association between Tumor Mutational Burden and Immunotherapy Response across Cancer Types

**Independent Audit Brief · `CASE_17`** — **Verdict: Fragile / Substantially Overstated**

*The published two-feature immune model reproduces internally, but weakens when each test cancer is excluded during marker picking, no individual marker passes survival adjustment, and alternate mutation cutoffs break the pattern.*

- **Paper:** Sinha et al., Cancer Research (2022) · Negative Control (Wave 2)
- **DOI:** [10.1158/0008-5472.CAN-21-2542](https://doi.org/10.1158/0008-5472.CAN-21-2542)
- **Full Text:** [PMC9177633](https://pmc.ncbi.nlm.nih.gov/articles/PMC9177633/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_17_audit_brief.pdf](./case_17_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_17
uv run python case_17/reproduce_audit.py
uv run python case_17/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Fresh-cancer drop** | `+0.76 to +0.37` | Excluding each test cancer before picking immune markers cuts the correlation in half and makes predictions worse than guessing the average. |
| **Individual markers** | `0 of 31 survive` | When testing each of the 31 immune markers alone across 13 cancer types, none pass multiple-testing adjustment for overall survival. |
| **Mutation cutoffs** | `Reverses to -0.73` | Switching from a fixed cutoff of 10 to each cancer's top 20% flips the correlation negative; continuous mutation count is weak (-0.02). |

> [!WARNING]
> **What did we find?**
>
> We reproduced the study's internal two-feature immune model across 13 cancer types (from 2,277 treated patients across 14 types) and confirmed it survives fixing a small lung-cancer copy-paste bug. However, when each test cancer is excluded before picking immune markers and fitting the model, performance drops sharply and predictions become worse than guessing the average; separately, 0 of 31 individual immune markers pass multiple-testing adjustment for overall or progression-free survival (2 of 31 for tumor response), and alternative mutation cutoffs reverse or weaken the pattern. These within-treated associations cannot isolate treatment-specific benefit, and a separate five-cancer literature check could not be audited because its data and code were not archived.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Modern cancer immunotherapy helps a patient's own immune system attack tumors. Doctors often look at how many DNA mutations a tumor carries—its **mutation load**—because highly mutated tumors tend to have better survival in some cancers (like melanoma) than in others (like pancreatic or brain cancer). Researchers wanted to know *which* immune cells inside a tumor explain why mutation load predicts survival strongly in some cancer types and poorly in others.

Because every patient in this main dataset received immunotherapy, these survival comparisons measure associations *within treated patients* and cannot by themselves separate treatment-specific benefit from general prognosis.

### What was measured and how

The researchers combined two large public cancer datasets:

- **2,277 patients** treated with immunotherapy across **14 cancer types**: **13 cancer types** were analyzable for overall survival (after excluding kidney cancer, where no deaths occurred in the high-mutation group), **12** for progression-free survival, and **11** finite (10 with positive odds ratios) for tumor response.
- **31 immune-cell and tumor-environment features** measured from a separate large tumor atlas for each cancer type.

They ranked all 31 immune features across survival and tumor-response outcomes, picked the top two positive and bottom two negative features, and tested all 15 combinations of those four to find a **two-feature immune model** (a type of inflammatory immune cell plus a type of resting immune-sentinel cell) that best predicted how strongly mutation load tracked survival across the 13 cancer types.

### Key concepts and numbers, explained

A few everyday definitions will help you read the rest of this summary:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Tumor mutation load** | How many DNA spelling changes a tumor carries. The study mainly split patients at a fixed cutoff of 10 or more mutations per unit of DNA. |
| **Out-of-sample (nested) testing** | Holding out one cancer type completely—even during the step that picks which immune features to use—so the model is graded on a genuinely unseen cancer type. |
| **Multiple-testing adjustment** | When you screen 31 immune features across only 13 cancer types, some will look promising purely by chance. Adjustment raises the bar to guard against false alarms. |
| **Explained variance (R-squared)** | A score showing how well predictions match reality compared with simply guessing the average. A negative score means predictions are worse than guessing the average. |
| **Shuffle (permutation) check** | Randomly scrambling which cancer type gets which survival outcome 2,000 times and re-running the exact same feature-picking steps to see how strong a score pure luck can produce. |
| **Unverified external check** | A separate five-cancer check from published trials in the paper whose data and code were not in the public repository, so we could not test it. |

### What our audit found

We independently rebuilt the full feature-ranking and model-selection workflow from the original public datasets. Four findings stand out:

1. **The paper's internal two-feature model reproduced—and survived a small code fix.** Rebuilding the multi-outcome ranking cleanly recovered all four published immune features and the exact two-feature model (internal rank correlation **+0.76**, explained variance **+0.68** across 13 cancer types). Fixing a small copy-paste mistake in the lung-cancer immune average kept the fixed-pair fit just as strong (**+0.79**), and adjusting for patient age, sex, cancer stage, and treatment year preserved it too.
2. **No individual immune marker passed multiple-testing adjustment for survival.** Separately from the selected two-feature model, when each of the 31 immune markers was tested individually, **0 of 31** passed the standard false-discovery bar for overall survival (13 cancer types) or progression-free survival (12 cancer types), while **2 of 31** passed for tumor response (10 positive odds ratios, 11 finite for ranking).
3. **Excluding each test cancer during marker picking cut performance sharply.** In the paper's internal check, the four immune features were chosen using all 13 cancer types before holding each cancer out. When we instead excluded each test cancer *before* picking markers and fitting the model (genuine nested testing across all 13 cancers), rank correlation fell from **+0.76 to +0.37**—no longer statistically reliable—and explained variance turned **negative (−0.18)**, recovering the original pair in only 7 of 13 folds (5 distinct models). Separately, in a 2,000-run random-shuffle check of the *non-nested* workflow, random chance alone produced a median rank correlation of +0.46—so the non-nested rank score did not clear the 5% chance bar, whereas the non-nested explained-variance score did.
4. **Alternative mutation cutoffs broke or weakened the relationship.** Switching from the fixed cutoff of 10 mutations to each cancer type's top 20% **reversed** the correlation to **−0.73**; using continuous log-transformed mutation counts gave **−0.02** (weak evidence for a relationship, insufficient to claim zero link); on the 7 best-powered cancer types, the top immune marker alone gave **0.00** while the two-feature model gave **+0.57** with negative explained variance (**−0.85**); and recomputing immune averages directly from the atlas weakened the fit to non-significance.

> [!NOTE]
> **What should I take away?**
>
> The study's internal two-feature immune model reproduces numerically and survives localized clinical adjustments. However, with only 13 cancer types and 31 candidate immune markers, excluding each test cancer during marker picking and fitting fails, 0 of 31 individual markers survive multiple-testing adjustment for survival, within-treated associations cannot isolate treatment-specific benefit, and standard alternative mutation cutoffs reverse or weaken the pattern.
>
> Our verdict is **Fragile**—noting that a separate five-cancer literature check in the paper could not be audited because its data and code were not publicly archived.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Sinha et al.* (*Cancer Research*, 2022; PMC9177633), a pan-cancer immuno-oncology study combining 2,277 MSK-IMPACT immune-checkpoint-inhibitor (ICI) patients across 14 cancer types (13 analyzable for overall survival, 12 for progression-free survival, 11 finite / 10 positive odds ratios for response) with TCGA immune-infiltration profiles to explain cross-cancer variation in tumor mutational burden (TMB) survival associations. Because all 2,277 patients received ICI therapy, these within-treated associations cannot isolate treatment-specific benefit from general prognosis. *Scope disclosure:* the MSKCC clinical dataset and TCGA PanImmune tables are publicly staged and fully audited; a separate 5-cancer literature-based validation (Figure 3C) was **not** independently verified because its trial outcomes and code are absent from the staged repository.

### 1. Clinical and scientific question
Clinically, fixed-cutoff TMB (≥10 mutations/Mb) is an FDA-approved pan-tumor immunotherapy biomarker, yet its survival association varies widely across tumor types. Sinha et al. asked whether tumor-immune microenvironment features—specifically M1 macrophages and resting dendritic cells (RDC)—predict which cancer types show stronger TMB-high survival associations.

### 2. What held up
- **Manuscript-aligned reconstruction recovers the published model:** Reconstructing the multi-endpoint ranking across survival and response endpoints recovers all 4 published modulators (tumor purity, M1 macrophages, resting dendritic cells, PD-L1 CPS) and the published two-feature model (M1 + RDC; non-nested LOOCV Spearman **rho = +0.764**, **R² = +0.682** across 13 OS cancers), outperforming the McGrail CD8-neoantigen baseline (rho = −0.099).
- **Survives localized bug fix and clinical adjustment:** Repairing a lung-cancer copy-paste bug in the staged immune-matrix script (averaging LUAD with LUSC rather than LUAD with itself) preserves the fixed-pair fit (**rho = +0.791**, R² = +0.654), as do multivariable Cox models adjusting for age, sex, stage, and treatment year (rho = +0.764, R² = +0.585) and an in-sample inverse-variance-weighted meta-regression on −log(HR) (R² = 0.572, p = 0.014; see Figure 1).
- **Non-nested permutation R² retains nominal significance:** In a matched 2,000-draw joint-outcome permutation test evaluating the selected **non-nested** model statistics, non-nested R² yields p = 0.0080, while non-nested Spearman rho is non-significant at p = 0.0655.

### 3. What weakens the headline claim
- **Individual-marker multiple testing fails on survival:** Separately from the selected two-feature model, testing each of the 31 immune markers individually yields **0 of 31** passing false-discovery adjustment for overall survival (13 types; M1 q = 0.440) or progression-free survival (12 types; min q = 0.409), with **2 of 31** passing for tumor response (10 positive odds ratios, 11 finite for ranking).
- **Genuinely nested cross-validation loses significance and turns R² negative:** Excluding each held-out test cancer simultaneously from all endpoints before repeating feature ranking and model selection inside every fold (13/13 valid folds) drops performance from non-nested rho = +0.764 (R² = +0.682) to **rho = +0.368** (p = 0.216) and **R² = −0.183**, recovering M1 + RDC in only 7 of 13 folds (5 distinct models).
- **Signal breaks under alternative TMB definitions, well-powered subsets, and recomputed TCGA means:** Switching to within-cancer top-20% TMB reverses the correlation to **rho = −0.725** (R² = −0.780); continuous log-transformed TMB gives **rho = −0.022** (p = 0.943; weak evidence for a relationship, insufficient to claim zero link); restricting to the 7 well-powered cancers (at least 10 high-TMB patients) yields **M1 alone rho = 0.000** while the **two-feature model gives rho = +0.571** with negative explained variance (**R² = −0.853**); and recomputing TCGA PanImmune means (rho = +0.456, p = 0.117) or leukocyte-scaled absolute abundance (rho = +0.132, p = 0.668) attenuates the model to non-significance.

### 4. Clinical and editorial implications
For oncologists and biomarker developers, the M1 + RDC rule should not be used to guide pan-cancer immunotherapy stratification without prospective validation: its 13-cancer internal fit does not survive nested validation or standard alternative TMB cutoffs, and within-treated survival associations cannot isolate treatment-specific benefit. For editors, the repository should archive the Figure 3C literature-curated dataset and code, fix the lung-cancer script bug, and clearly separate non-nested from nested validation.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) archiving and auditing the 5-cancer Figure 3C external clinical-trial validation, and (2) prospective validation—including untreated or randomized comparator arms—across a larger panel of well-powered cancer types using preregistered nested selection and prespecified TMB definitions.

### Figure 1 · Plain-English Summary: Headline Fit Attenuates Under Reconstructed Nested CV & Breaks Under Alternate TMB Cutoffs

![Figure 1 · Plain-English Summary: Headline Fit Attenuates Under Reconstructed Nested CV & Breaks Under Alternate TMB Cutoffs](./figures/fig1_layer1_plain_english.png)

*A manuscript-aligned reconstruction of the multi-endpoint selection recovers M1+RDC (non-nested rho = +0.76) and survives fixing the NSCLC LUAD+LUAD bug (+0.79), but attenuates to rho = +0.37 (nominal p = 0.22, R² = -0.18) under genuinely nested LOOCV and reverses to -0.73 under within-cancer top-20% TMB.*

> [!WARNING]
> **Why the Verdict Is 'Fragile' — With Figure 3C Scope Disclosure**
>
> We assign **Fragile** because although the manuscript-aligned reconstruction recovers all 4 modulators and M1 + RDC (non-nested rho = +0.764, R² = +0.682) and survives the NSCLC bug fix and Cox adjustment, 0/31 features survive OS FDR correction, matched non-nested permutation rho is non-significant (p = 0.0655), genuinely nested LOOCV drops to rho = +0.368 (R² = −0.183), and alternative TMB cutoffs and recomputed TCGA matrices break the signal. The separate 5-cancer literature check (Figure 3C) was not archived and is neither verified nor refuted by the 13-cancer nested-CV audit.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_17/reproduce_audit.py` (`audit_metrics.json`) on `mskcc_combined_updated.csv`, `immune_factors_response_joo_v2.csv`, and TCGA PanImmune `mmc2.xlsx` (see Figure 2). Non-nested model statistics, genuinely nested validation, and matched selection permutations of the non-nested statistics are reported separately.

### Table 2.1 · Summary of Non-Nested Reproduction, Nested LOOCV, Permutation Null & Stress Tests

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **(A) Reconstructed Non-Nested Model** | 12-anal signed rank → 4 → 15 (13 OS) | Recovers **M1 + RDC**: **rho = +0.7637** (p = 0.0024, **R² = +0.6817**) | 4/4 published modulators & 2/2 model; beats McGrail baseline (rho = −0.0989) | Reproduced |
| **NSCLC Bug Fix & Clinical Adj.** | Fix LUAD+LUSC; Cox Age/Sex/Stg/Yr | Fixed-NSCLC **rho = +0.7912** (p = 0.0013) | Adj-Cox **rho = +0.7637**; in-sample IV-WLS −log(HR) **R² = 0.5719** (p = 0.0144) | Persists |
| **Individual-Marker BH-FDR (31)** | Separate from 2-feature model: OS (13), PFS (12), ORR (10 pos / 11 fin) | **0 / 31** OS pass FDR < 0.1 (M1 **q = 0.4401**) | PFS **0 / 31** (min q = 0.4092); ORR **2 / 31** (min q = 0.0905) | Fails |
| **(B) Genuinely Nested LOOCV** | Each test cancer excl. from OS+PFS+ORR (13/13) | **rho = +0.3681** (nominal p = 0.2159), **R² = −0.1827** | Recovers M1+RDC in 7/13 folds (5 models); OS-only sens: rho = −0.1978, R² = −0.7091 | Fails |
| **(C) Matched Null (NON-NESTED)** | B = 2,000 joint OS/PFS/ORR perms (14 rows) | Non-nested **rho p = 0.0655** (130/2k; null med +0.4560, p95 +0.7747) | Non-nested **R² p = 0.0080** (15/2k; null med −0.0124, p95 +0.4698; NOT nested R²) | Mixed |
| **Alternative TMB Definitions** | Top-20% in-cancer; log1p(TMB) | Top-20% **rho = −0.7253** (R² = −0.7799) | Continuous log1p(TMB) **rho = −0.0220** (p = 0.9432, R² = −0.3479; weak evidence) | Fails |
| **Well-Powered (N = 7) & TCGA Matrices** | n_hi >= 10 (N = 7); PanImmune means/abs | M1 alone **rho = 0.0000**; 2-feature **rho = +0.5714**, **R² = −0.8528** | TCGA means **rho = +0.4560** (p = 0.117); Abs **rho = +0.1319** (p = 0.668) | Fails |

### 1. Manuscript-Aligned Reconstruction vs. Staged R Scripts
- **Question answered:** Does implementing the manuscript's exact multi-endpoint selection procedure without hardcoded indices reproduce the four modulators and two-feature model?
- **Method and result:** Across 2,277 ICI-treated MSK-IMPACT patients across 14 cancer types (within-treated survival associations cannot isolate treatment-specific benefit; 13 OS-analyzable excluding `KIRC` complete separation; 12 PFS-analyzable; 11 finite ORR with 10 strictly positive) and 31 valid non-constant immune features, we implemented the 12 signed correlation analyses (OS/PFS/ORR × all/BH-FDR < 0.1 × Spearman/Pearson) with uniform 12-decimal tie canonicalization. Ranking selects the exact 4 published modulators (Tumor purity, M1 macrophage, Resting dendritic cells, CPS), and exhaustive 15-subset OS LOOCV selects **M1 + RDC** (rho = +0.7637, p = 0.0024, R² = +0.6817). Fixing the `s0_Build_Immune_matrix.Rmd` L83 copy-paste bug (`0.5*LUAD + 0.5*LUAD` → `0.5*(LUAD + LUSC)`) yields fixed-pair rho = +0.7912, and clinical Cox adjustment (`Age, Sex, stage, year_in_ici`) and an in-sample IV-WLS weighted fit on −log(HR) (R² = 0.5719, p = 0.0144, separate from cross-validated results) preserve the internal fit.

### 2. Separating Non-Nested Fit, Genuinely Nested LOOCV, and Matched Permutations
- **Functional explanation before notation:** Selecting 4 of 31 features and picking the best of 15 models across all 13 cancer types before running leave-one-out scoring leaks information from the held-out cancer type into feature selection. Two distinct checks quantify that optimism: **(B) genuinely nested LOOCV**, which excludes each held-out test cancer from OS, PFS, and ORR *simultaneously* before re-running every ranking, selection, and fitting step, and **(C) matched joint-outcome permutations**, which permute the 14 cancer-type outcome rows (OS, PFS, ORR) together (B = 2,000, `seed = 42`) and apply the identical **non-nested** selection pipeline to each null draw.
- **Results:** Under genuinely nested LOOCV (13/13 valid folds), performance drops to **rho = +0.3681** (nominal p = 0.2159) and **R² = −0.1827**, recovering M1 + RDC in only 7/13 folds (5 unique models; an OS-only sensitivity drops further to rho = −0.1978, R² = −0.7091). In the matched permutation test of the **non-nested** selected statistics, null draws achieve a median rho of +0.4560 (95th pct +0.7747), making observed non-nested rho = +0.7637 non-significant (p = 0.0655, 130/2,000 exceedances), whereas non-nested R² = +0.6817 retains nominal significance (p = 0.0080, 15/2,000 exceedances; null median −0.0124). All permutation results are 100% invariant across 10, 12, and 14 decimal tie-rounding precisions.

### 3. Specification Stress Tests and Figure 3C Scope Boundary
- **TMB cutoff, power, and immune-matrix sensitivity:** Replacing TMB ≥ 10 with within-cancer top-20% TMB reverses LOOCV correlation to **rho = −0.7253** (R² = −0.7799); continuous `log1p(TMB)` gives **rho = −0.0220** (p = 0.9432, R² = −0.3479; weak evidence for a relationship, insufficient to claim zero link); restricting to the 7 well-powered cancers (n_hi ≥ 10) yields **M1 alone rho = 0.0000** (p = 1.0000) while the **two-feature model yields rho = +0.5714** with **R² = −0.8528**; and recomputed TCGA PanImmune means (rho = +0.4560, p = 0.1173) or absolute leukocyte-scaled abundance (rho = +0.1319, p = 0.6676) lose significance.
- **Unverified external check (Figure 3C):** The paper's 5-cancer literature check (MESO, CHOL, PRAD, STAD, CESC; reported rho = 1.00, p = 0.017) is absent from the staged repository and remains unverified; the 13-cancer nested-CV audit does not refute that separate evaluation.

### Figure 2 · Non-Nested Fit & Matched Selection Null vs Nested CV R² Drop & Specification Sensitivity (13 OS Cancers)

![Figure 2 · Non-Nested Fit & Matched Selection Null vs Nested CV R² Drop & Specification Sensitivity (13 OS Cancers)](./figures/fig2_layer2_selection_and_sensitivity.png)

*Left (above dotted line): Reconstructed non-nested LOOCV R² (+0.68), covariate-adjusted Cox LOOCV R² (+0.58), and an in-sample weighted fit on −log(HR) (IV-WLS R² = +0.57, separate from cross-validated results), alongside the matched B=2,000 selection null testing the selected NON-NESTED model (null median R² = -0.01, R² p = 0.0080; non-nested rho p = 0.0655). Left (below dotted line): Separately, genuinely nested multi-endpoint LOOCV yields negative out-of-sample R² (-0.18; OS-only sensitivity nested R² = -0.71). Right: Single-marker M1 alone correlations (top: 13 OS types +0.61; 7 well-powered types 0.00) are separated from two-feature M1+RDC model LOOCV predictions (bottom: TCGA means +0.46, absolute abundance +0.13, top-20% TMB -0.73; on the 7 well-powered types, the 2-feature model gives rho = +0.57, R² = -0.85).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_17/reproduce_audit.py` (`audit_metrics.json`, 105 keys) against `mskcc_combined_updated.csv`, `immune_factors_response_joo_v2.csv`, and TCGA PanImmune `1-s2.0-S1074761318301213-mmc2.xlsx`.

### 1. Input Artifacts, Cohort Eligibility & Tie-Handling Policy
- **Manuscript:** Sinha et al., *Cancer Research* (2022), DOI 10.1158/0008-5472.CAN-21-2542, PMCID PMC9177633 (`ruppinlab/Immune_determinant_for_power_of_TMB`).
- **Cohort & endpoint eligibility:** 2,277 MSK-IMPACT ICI patients across 14 cancer types: OS = 13 (excluding `KIRC` complete separation), PFS = 12 (excluding `GBM` NA and `KIRC`), ORR = 11 finite (10 strictly positive; `PAAD` OR = 0 retained per `is.finite`). 31 valid non-constant immune features (`Hydrophobicity of neoantigen` constant 1.4 dropped).
- **Uniform tie-handling policy (`TIE_DECIMALS = 12`):** Computed correlations and mean ranks are rounded to 12 decimals immediately before `rankdata(..., method='average')` and `mergesort` uniformly across observed, nested-fold, and permutation rankings (raw inputs/outcomes never rounded; 15-subset ties broken by `COMBOS_15` order). Sensitivity across 10, 12, and 14 decimals is 100% invariant (130/2,000 rho exceedances, p = 0.0655; 15/2,000 R² exceedances, p = 0.0080).
- **Unverified scope:** Literature-curated external trial data and script for Figure 3C (MESO, CHOL, PRAD, STAD, CESC) are not present in the staged repository.

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_17
uv run --frozen python case_17/reproduce_audit.py
uv run --frozen python case_17/make_figures.py
```

### Table 3.1 · Cohort Accounting, Non-Nested Model & Clinical Robustness Metrics

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| MSKCC cohort & analyzable cancers | `n_patients_mskcc` / `n_cancer_types_os_analyzable` / `n_valid_immune_features` | 2,277 patients / 13 OS (14 total) / 31 features | PFS = 12, ORR finite = 11 (10 pos); 7 OS cancers HR < 1 at FDR < 0.1 (`PAAD` HR > 1, FDR 0.0607) |
| Reconstructed non-nested model (M1 + RDC) | `faithful_obs_loocv_rho` / `faithful_obs_loocv_r2` | +0.7637 / +0.6817 (p = 0.0024) | 4/4 modulators recovered; beats `mcgrail_cd8_snvneo_rho` = −0.0989 (p = 0.7479) |
| Fixed NSCLC (LUAD+LUSC) & Cox/WLS | `fixed2_fix_nsclc_loocv_rho` / `fixed2_adj_cox_loocv_rho` / `wls_iv_nloghr_r2` | +0.7912 (R² = +0.6543) / +0.7637 (R² = +0.5849) / R² = 0.5719 (p = 0.0144) | Localized script bug fix and covariate adjustment preserve internal fit |
| Univariate BH-FDR multiplicity | `os_n_features_fdr_lt01` / `m1_os_bh_fdr_q` / `pfs_n_features_fdr_lt01` / `orr_n_features_fdr_lt01` | OS 0/31 (M1 q = 0.4401; min q = 0.1891); PFS 0/31 (min 0.4092); ORR 2/31 (min 0.0905) | M1 OS rho = +0.6052 (p = 0.0284); RDC rho = −0.3761 (p = 0.2053, q = 0.7073) |

### Table 3.2 · Nested LOOCV, Matched Permutations & Specification Stress Tests

| Analysis | Metric Key | Computed Value | Interpretation |
| --- | --- | --- | --- |
| Genuinely nested multi-endpoint LOOCV | `faithful_nested_loocv_rho` / `faithful_nested_loocv_p` / `faithful_nested_loocv_r2` | +0.3681 (p = 0.2159) / R² = −0.1827 | 13/13 valid folds; M1 + RDC recovered in 7/13 folds (5 unique models) |
| Matched joint-outcome perm (B = 2,000, non-nested) | `faithful_perm2000_matched_rho_p` / `faithful_perm2000_matched_r2_p` | rho p = 0.0655 (130/2,000) / R² p = 0.0080 (15/2,000) | Null medians: rho +0.4560 (p95 +0.7747), R² −0.0124 (p95 +0.4698); 10/12/14-dec invariant |
| OS-only 31→4→15 sensitivity (quarantined) | `os_only_sensitivity_nested_loocv_rho` / `os_only_sensitivity_nested_loocv_r2` | −0.1978 (p = 0.5171) / R² = −0.7091 | Observed OS-only best-15 selects 3 features (rho = +0.9121, R² = +0.7407) |
| Within-cancer top-20% TMB (2-feature model) | `top20_incancer_loocv_rho` / `top20_incancer_loocv_r2` | −0.7253 / R² = −0.7799 (p = 0.0050) | Fixed TMB >= 10 signal reverses under within-cancer top-20% cutoff |
| Continuous log1p(TMB) (2-feature model) | `continuous_log1p_tmb_loocv_rho` / `continuous_log1p_tmb_loocv_r2` | −0.0220 / R² = −0.3479 (p = 0.9432) | Weak evidence for a relationship under continuous TMB (insufficient to claim zero link) |
| Well-powered subset (n_hi >= 10, N = 7) — M1 alone | `well_powered_m1_rho` / `well_powered_m1_p` | 0.0000 (p = 1.0000) | Single-marker M1 macrophage correlation across 7 well-powered cancer types |
| Well-powered subset (n_hi >= 10, N = 7) — Two-feature model | `well_powered_loocv_rho` / `well_powered_loocv_r2` | +0.5714 / R² = −0.8528 | M1 + RDC two-feature LOOCV on the same 7 well-powered cancer types (separate from M1 alone) |
| Recomputed TCGA PanImmune matrices (2-feature model) | `panimmune_mean_loocv_rho` / `panimmune_abs_loocv_rho` | TCGA mean +0.4560 (p = 0.1173) / Abs +0.1319 (p = 0.6676) | Attenuates to non-significance under recomputed TCGA PanImmune means and absolute abundance |
