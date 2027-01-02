# Measured intrapatient radiomic variability as a predictor of treatment response in multi-metastatic soft tissue sarcoma patients

**Independent Audit Brief · `CASE_19`** — **Verdict: Fragile / Substantially Overstated**

*After bug fixes, all three primary lung tumor-response links are statistically significant, but two coding bugs leaked tumor-size features—and fixing them weakens survival evidence that already missed the multiple-testing threshold.*

- **Paper:** Geady et al., Scientific Reports (2025) · Negative Control (Wave 2)
- **DOI:** [10.1038/s41598-025-12451-3](https://doi.org/10.1038/s41598-025-12451-3)
- **Full Text:** [PMC12311145](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311145/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_19_audit_brief.pdf](./case_19_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_19
uv run python case_19/reproduce_audit.py
uv run python case_19/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Survival finding** | `Weakened after fix` | In the 165 leiomyosarcoma patients (of 397 total), fixing both bugs made the unadjusted survival-curve difference indistinguishable from chance—and it already fell short after accounting for 8 comparisons. |
| **Volume-filter leak** | `0.74 vs 0.10 cap` | Instead of capping tumor-volume correlation at 0.10 as described, two coding mistakes let features up to 0.74 slip through. |
| **What held up** | `Lung links after fix` | After bug fixes and tumor-count control, all three primary lung tumor-response links are statistically significant (only one was before the fix); blood-test links adjusted for tumor count were not significant in either version. |

> [!WARNING]
> **What did we find?**
>
> The authors' public code reproduced their published numbers, but two verified coding mistakes violated their stated rule for removing tumor-size features—allowing strongly size-linked features to slip through. Fixing those bugs weakened the unadjusted survival-curve evidence in leiomyosarcoma patients until it no longer stood out from chance (and it already fell short once multiple comparisons were accounted for), while blood-test comparisons adjusted for tumor count were not statistically significant in either version. However, after both fixes and tumor-count adjustment, all three primary lung tumor-response links are statistically significant (whereas only one of the three was before the fix).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Patients with advanced soft-tissue sarcoma often have multiple tumors across the body. Using CT scans, researchers built a **tumor-variety score** measuring how much a patient's tumors differ in texture and appearance—testing whether it predicts overall survival, lung tumor shrinkage, and tumor DNA in blood independently of tumor size.

### What was measured and how

From a large clinical trial, the team analyzed **397 patients** for survival (including **165** with leiomyosarcoma), **85** with lung metastases tracked during treatment, and **53** with liquid-biopsy blood tests (13 positive). To stay independent of tumor size, the paper's methods required removing any scan feature correlated with tumor volume above **0.10** (positive or negative) before taking the largest pairwise difference across each patient's tumors.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **CT texture features** | Numerical patterns extracted by software from routine CT scans—such as brightness, roughness, or shape—to describe how a tumor looks. |
| **Volume filter** | A screening step meant to throw out scan features that simply track how big a tumor is, so the final score reflects texture variety rather than tumor size. |
| **Lesion count** | How many separate tumors a patient has. When you take the *maximum* difference across all pairs of tumors, having more tumors naturally gives more chances to find a big gap—even by luck. |
| **Liquid biopsy** | A blood test checking for tiny fragments of tumor DNA shed into the bloodstream. |
| **Pairwise ranking & tuning scores** | Prediction models are scored on a **0–1 pairwise ranking scale** (AUROC), where **0.50** equals random guessing and values **below 0.50** are possible when rankings run backwards. A score measured while still tuning model settings is more optimistic than a score on brand-new unseen patients. |

### What our audit found

We re-ran the authors' code and compared it against the paper's stated rules:

1. **Two verified coding mistakes let size-linked features slip past the filter.** First, indexing the full table with numeric-only column positions shifted every selected feature by one column. Second, filtering only below +0.10 instead of capping absolute correlation (≤ 0.10) kept strongly negative volume-linked features up to **0.65–0.74**; fixing both brought maximum volume correlation down to **0.092**.
2. **Fixing both bugs weakened the leiomyosarcoma survival evidence.** In the 165 leiomyosarcoma patients (among 397 total), the original score already missed the 5% threshold after accounting for 8 comparisons; fixing the column shift weakened the unadjusted survival-curve evidence further, and enforcing the full 0.10 volume cap left both unadjusted and adjusted survival models statistically non-significant.
3. **Liquid-biopsy blood-test links were non-significant after adjusting for tumor count.** Among 53 blood tests (13 positive), patients with more tumors were both more likely to have tumor DNA and higher maximum-difference scores; once adjusted for tumor count, **neither** pipeline showed a statistically significant link (though non-significance after adjustment alone does not prove tumor count explains the association).
4. **All three primary lung tumor-response links are statistically significant after correction.** In the 85 lung-metastasis patients, after both fixes and controlling for tumor count, all three primary lung shrinkage and uneven-growth links are statistically significant—whereas only the uneven-growth range link was statistically significant before correction (and in the 5-fold tuning model, adding tumor count alone matched adding the scan-variety score).

> [!NOTE]
> **What should I take away?**
>
> Two verified coding mistakes allowed tumor-size features to leak into a score designed to be independent of tumor size. Once repaired to match the paper's own stated rule, unadjusted survival-curve evidence in leiomyosarcoma weakens to non-significance (after already missing the 5% multiple-testing threshold in the original code), and tumor-count-adjusted liquid-biopsy tests are non-significant in both pipelines.
>
> Because all three primary lung tumor-response correlations are statistically significant after both fixes and tumor-count adjustment (with one already significant before correction), our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Geady et al.* (*Scientific Reports*, 2025; PMC12311145), a Phase III SARC021 clinical radiomics study proposing Measured Intrapatient Radiomic Variability (MIRV) as a volume-independent biomarker of overall survival (N = 397 total; n = 165 leiomyosarcoma [LMS]), lung volumetric response (n = 85), and pre-cycle-3 circulating tumor DNA (ctDNA, n = 53, 13 positive). *Scope disclosure:* the complete SARC021 radiomics tables and upstream Python codebase are publicly archived and reproduced offline.

### 1. Clinical and scientific question
Multi-metastatic sarcoma exhibits pronounced inter-lesion heterogeneity. Geady et al. asked whether pairwise radiomic dissimilarity across lesions (MaxCos, MaxEuc) predicts LMS survival, lung response heterogeneity, and ctDNA positivity independently of tumor volume and lesion burden.

### 2. What held up
- **All three primary lung response-heterogeneity partial correlations are nominally significant after correction:** After enforcing the stated |rho_vol| ≤ 0.10 filter (5 features, actual max |rho_vol| = 0.0778) and controlling for lesion count K (partial Spearman, df = 82), all three primary partial associations are nominally significant after correction at p ≤ 0.0047—MaxCos vs. target-sum response change (TSRC, partial rho = −0.3618, author p = 0.058960 → fixed p = 0.000720), MaxCos vs. volumetric range (Vrange, +0.3109, 0.000530 → 0.003994), and MaxEuc vs. TSRC (−0.3061, 0.091598 → 0.004624)—whereas only Vrange was nominally significant before correction. Separately, AvgCos vs. TSRC yields partial rho = −0.2843 (author p = 0.026471 → fixed p = 0.008770).
- **Upstream code reproduces published values numerically:** Running the unmodified upstream scripts reproduces the published survival, lung, and ctDNA figures.

### 3. What weakens the headline claim
- **Two verified feature-selection bugs leaked volume-correlated features (max |rho_vol| 0.65–0.74 vs. stated ≤ 0.10):** Although Methods state that features with |rho| > 0.1 against tumor volume were removed, the upstream feature-selection module (1) indexed the full table using numeric-only column positions (shifting columns by one) and (2) applied signed rho ≤ 0.1 instead of |rho| ≤ 0.1. This retained features correlated up to 0.6609 (survival), 0.6529 (lung), and 0.7359 (liquid biopsy) with volume. Fixing both bugs restores compliance (max |rho_vol| = 0.0920 / 0.0778 / 0.0768).
- **Fixing both bugs weakens nominal LMS survival evidence (original already misses 5% adjusted):** In LMS (n = 165 among 397 patients), MaxCos log-rank nominal evidence weakens from **p = 0.0072** (8-test adjusted = **0.0580**, already missing the 5% adjusted threshold) in upstream code, to **p = 0.0400** (adjusted **0.3204**) after index alignment, to **p = 0.1682** (adjusted **0.2691**; adjusted Cox HR = 0.8799, p = 0.4647) once |rho| ≤ 0.10 is enforced (see Figure 1).
- **Lesion-count (K) adjustment leaves ctDNA tests non-significant in both pipelines:** Among 53 blood tests (13 positive), marginal Spearman (df = 51) weakens for MaxCos (p = 0.0074 → 0.3792) while marginal MaxEuc remains nominally significant (p = 0.0169 → 0.0191). Partial correlations adjusting for lesion count K (df = 50) are non-significant in both pipelines—Original |K: MaxCos p = 0.1510, MaxEuc p = 0.0895; Corrected |K: MaxCos p = 0.6049, MaxEuc p = 0.1378. Loss of significance after adjustment weakens the claim of K-independent signal, though non-significance alone cannot establish that lesion count explains the associations.
- **Predictive AUROCs are internal 5-fold tuning-CV scores matched by Base + K:** AUROC scores pairwise ranking on a 0–1 scale where 0.50 is chance and values below 0.50 are possible under reversed ordering. Reported 5-fold AUROCs (85 lung and 53 blood records) come from internal hyperparameter tuning cross-validation—not independent held-out validation—and in lung response Base + K (0.750) matches Base + MIRV + RECIST (0.747).

### 4. Clinical and editorial implications
For sarcoma oncologists, MIRV is **not** validated as a volume-independent prognostic biomarker for LMS overall survival or ctDNA positivity; its surviving signal is currently confined to lung volumetric-response correlations. For editors, the upstream feature-selection code warrants a correction and erratum updating the LMS survival and ctDNA sections.

### 5. What evidence would resolve the uncertainty
External validation in an independent multi-metastatic sarcoma cohort using the corrected |rho_vol| ≤ 0.10 filter, nested out-of-sample evaluation, and explicit lesion-count (K) adjustment is required before clinical translation.

### Figure 1 · Plain-English Summary: Fixing Two Feature-Selection Bugs Weakens Nominal LMS Survival Evidence

![Figure 1 · Plain-English Summary: Fixing Two Feature-Selection Bugs Weakens Nominal LMS Survival Evidence](./figures/fig1_layer1_plain_english.png)

*In leiomyosarcoma (n = 165 of 397), the upstream MIRV MaxCos log-rank nominal association (p = 0.0072; 8-test adjusted 0.0580, already above the 5% threshold) weakens to p = 0.0400 (adjusted 0.3204) after fixing column-index misalignment and to p = 0.1682 (adjusted 0.2691) after enforcing the stated |rho| <= 0.10 volume filter.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We assign **Fragile** because all three primary lung partial |K correlations (MaxCos TSRC, MaxCos Vrange, MaxEuc TSRC; df = 82) are nominally significant after bug fixes and lesion-count control (p ≤ 0.0047; whereas only Vrange was nominally significant before correction: author p = 0.058960, 0.000530, 0.091598 → fixed p = 0.000720, 0.003994, 0.004624), whereas nominal LMS overall-survival evidence weakens to non-significance once the stated |rho| ≤ 0.10 filter is enforced (p = 0.0072 → 0.0400 → 0.1682; 8-test adjusted 0.0580 → 0.3204 → 0.2691, already above 5% originally), and lesion-count-adjusted ctDNA tests (df = 50) are non-significant in both pipelines.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_19/reproduce_audit.py` (`audit_metrics.json`) on the staged SARC021 MIRV tables, explicitly separating marginal Spearman (df = n − 2: 83 lung, 51 blood), partial Spearman |K (df = n − 3: 82 lung, 50 blood), lesion-count-preserving permutations ((exceedances + 1)/(B + 1), B = 200), and 5-fold tuning-CV AUROCs (`GridSearchCV.best_score_`; 0–1 pairwise ranking scale, 0.50 = chance, <0.50 possible; see Figure 2).

### Table 2.1 · Summary of Volume-Filter Bug Audit, LMS Survival, Lung Response & ctDNA Decomposition

| Claim / Check | Cohort / Method Type | Audit Result | Bug-Fix / Confounder Control | Status |
| --- | --- | --- | --- | --- |
| **Volume Filter (`functionals.py`)** | SURV (397) / LUNG (85) / LIQB (53) | Author max `\|rho_vol\|` = **0.6609 / 0.6529 / 0.7359** | Fixed `unshifted_abs`: **0.0920 / 0.0778 / 0.0768** (`<= 0.10`) | Bug Confirmed |
| **LMS MaxCos Survival (n = 165/397)** | Log-rank & Cox (3 bug-fix stages) | Author **p = 0.0072** (adj8 **0.0580**, >0.05); Index-fix **0.0400** (0.3204) | Full-fix **p = 0.1682** (adj8 **0.2691**); Adj Cox **HR = 0.8799** (p = 0.4647) | Weakens (NS) |
| **Lung TSRC & Vrange (n = 85)** | Author → Fixed `unshifted_abs`, partial `\|K` (df = 82) | All 3 primary sig. after fix (`p <= 0.0047`; only Vrange before): MaxCos TSRC **−0.3618** (0.058960 → 0.000720), Vrange **+0.3109** (0.000530 → 0.003994) | MaxEuc TSRC **−0.3061** (0.091598 → 0.004624); separate AvgCos TSRC **−0.2843** (0.026471 → 0.008770) | Sig. After Fix |
| **ctDNA 4-Row Decomposition (n = 53, 13 pos.)** | Marginal (df = 51) vs. partial `\|K` (df = 50) | MaxCos unadj **0.0074 → 0.3792**; `\|K` **0.1510 → 0.6049** | MaxEuc unadj **0.0169 → 0.0191**; `\|K` **0.0895 → 0.1378** (both `\|K` NS in both pipelines) | \|K Non-Sig. |
| **Author-Pipeline Tuning-CV & Perm** | 5-fold `GridSearchCV.best_score_` (85 lung, 53 blood) | Lung AUROC: Base **0.700**, +MIRV **0.736**, +REC **0.747**, +K **0.750** | ctDNA AUROC: Base **0.679**, +MIRV **0.771**, +K **0.721**; perm Cos 0.070, Euc 0.090 | Tuning-CV Only |

### 1. Two Verified Feature-Selection Bugs in `functionals.py`
- **Question answered:** Does the upstream pipeline actually implement the Methods' stated |rho| ≤ 0.10 volume-decorrelation filter?
- **Mechanism:** First, `functionals.py` computes volume correlations on numeric columns and then uses those positional indices to slice the full DataFrame (which starts with an identifier column), shifting every selected feature by one column. Second, it filters by signed rho ≤ 0.10 rather than |rho| ≤ 0.10, retaining strongly negatively volume-correlated features. Across the three cohorts, this retains 13 / 16 / 10 features with max |rho_vol| of **0.6609 / 0.6529 / 0.7359**. Fixing column alignment alone (`unshifted_signed`) still retains max |rho_vol| = 0.7094 (9 features); enforcing both fixes (`unshifted_abs`) retains 5 / 5 / 4 features with max |rho_vol| = 0.0920 / 0.0778 / 0.0768 ≤ 0.10.

### 2. Three-Stage LMS Survival Breakdown (n = 165 of 397)
- **Step-by-step progression:** Under `author`, MaxCos yields nominal log-rank p = 0.0072, whose 8-test adjusted value (**FDR8 = 0.0580**) already misses the 5% adjusted threshold, alongside univariable Cox HR = 2.0163 (p = 0.0016) and adjusted Cox HR = 1.7232 (p = 0.0363; 3-df histology LRT p = 0.0019). Under `unshifted_signed` (index fix only), nominal log-rank evidence weakens to p = 0.0400 (FDR8 = 0.3204) and adjusted Cox is non-significant (HR = 0.9324, p = 0.7468). Under `unshifted_abs` (full fix), MaxCos log-rank weakens further to p = 0.1682 (FDR8 = 0.2691; univ HR = 1.1285, p = 0.4267; adj HR = 0.8799, p = 0.4647), and MaxEuc remains non-significant (p = 0.0517, FDR8 = 0.2691, adj HR = 1.0775, p = 0.2515).

### 3. Lesion-Count (K) Adjustment in ctDNA (n = 53) vs. Lung Response (n = 85)
- **Functional explanation before notation:** Because MaxCos and MaxEuc take the *maximum* pairwise distance across all K(K − 1)/2 lesion pairs in a patient, MIRV increases mechanically with lesion count K (rho(K, MaxCos) = +0.5311 in SURV; +0.5495 after fixes), and K itself correlates with lung outcomes (marginal df = 83: TSRC rho = −0.3378, p = 0.001569; Vrange rho = +0.5180, p = 3.82 × 10⁻⁷) and ctDNA positivity (marginal df = 51: rho = +0.3286, p = 0.0163).
- **4-row ctDNA decomposition (n = 53, 13 positive):** Marginal Spearman tests (df = 51) weaken under bug fixes for MaxCos (p = 0.0074 → 0.3792) while marginal MaxEuc stays nominally significant (p = 0.0169 → 0.0191). Partial correlations adjusting for K (df = 50) are non-significant in *both* pipelines: MaxCos |K (`author` p = 0.1510, fixed p = 0.6049) and MaxEuc |K (`author` p = 0.0895, fixed p = 0.1378). Non-significance after K-adjustment does not alone establish that lesion count explains these associations, though lesion-count-preserving permutations (B = 200) also yield non-significant author-pipeline p-values (Cos p = 0.0697, Euc p = 0.0896).
- **Lung response after correction (n = 85; partial |K df = 82):** Under `unshifted_abs`, all three primary partial Spearman |K associations are nominally significant after correction at **p ≤ 0.0047**, whereas only Vrange was nominally significant before correction: MaxCos TSRC (−0.3618, author p = 0.058960 → fixed p = 0.000720), MaxCos Vrange (+0.3109, 0.000530 → 0.003994), and MaxEuc TSRC (−0.3061, 0.091598 → 0.004624). Separately, AvgCos TSRC yields partial rho = −0.2843 (0.026471 → 0.008770). On the 0–1 pairwise ranking AUROC scale (0.50 = chance, <0.50 possible), author-pipeline 5-fold `GridSearchCV.best_score_` (internal tuning CV on 85 lung and 53 blood records, not independent validation) gives Lung AUROC Base + K = 0.750 vs. Base + MIRV + REC = 0.747.

### Figure 2 · Volume-Leakage Audit & 4-Row ctDNA Decomposition (Original vs. Corrected)

![Figure 2 · Volume-Leakage Audit & 4-Row ctDNA Decomposition (Original vs. Corrected)](./figures/fig2_layer2_endpoints_and_volume.png)

*Left: Upstream code retained volume-correlated features (max |rho| 0.65–0.74 vs. stated <=0.10 cap); both fixes restore compliance (<=0.10; actual max 0.092). Right (n = 53 blood tests, 13 positive): Marginal Spearman tests (df = 51) weaken for MaxCos (p = 0.0074 → 0.3792) while MaxEuc stays nominally significant (p = 0.0169 → 0.0191); partial |K tests (df = 50) are non-significant in both pipelines (Original p = 0.1510 / 0.0895; Corrected p = 0.6049 / 0.1378), though non-significance alone does not establish that lesion count explains the associations. In lung (n = 85), the three primary partial |K endpoints (df = 82; MaxCos TSRC, MaxCos Vrange, MaxEuc TSRC) hold at p <= 0.0047 (separate from AvgCos TSRC p = 0.008770).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_19/reproduce_audit.py` (`audit_metrics.json`, 134 flat keys) against `data/case_19/MIRV/` (`SARC021` tables and upstream `bhklab/MIRV` code).

### 1. Input Artifacts & Statistical Specifications
- **Manuscript:** Geady et al., *Scientific Reports* (2025), DOI 10.1038/s41598-025-12451-3, PMCID PMC12311145 (`bhklab/MIRV`).
- **Three feature-selection regimes:** `author` (shifted + signed ≤ 0.10), `unshifted_signed` (index-aligned + signed ≤ 0.10), and `unshifted_abs` (index-aligned + |rho| ≤ 0.10).
- **Exact inference rules:** Marginal Spearman tests use exact df = n − 2 (df = 83 in LUNG, df = 51 in LIQB); partial Spearman |K tests use exact df = n − 3 (df = 82 in LUNG, df = 50 in LIQB); lesion-count-preserving permutations use (exceedances + 1) / (B + 1) with B = 200, `seed = 42`; 5-fold logistic regression AUROCs (0–1 pairwise ranking scale, 0.50 = chance, <0.50 possible) on 85 lung and 53 blood records are explicitly labeled as internal `GridSearchCV.best_score_` tuning-CV.
- **Historical provenance note:** An earlier benchmark adjudication (`verdict.json`) recorded lung partial MaxCos Vrange p = 0.0038 (computed with df = n − 2 instead of exact partial df = n − 3); that value is historical relative to the current deterministic audit value `lung_unshifted_abs_maxcos_vrange_partial_k_p_dfn3` (0.003994) and does not alter the Fragile verdict.

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_19
uv run --frozen python case_19/reproduce_audit.py
uv run --frozen python case_19/make_figures.py
```

### Table 3.1 · LMS Survival Across All Three Feature-Selection Stages (n = 165 of 397)

| Pipeline Stage | Exact `audit_metrics.json` Keys | Feats / Max \|rho_vol\| & MaxCos | MaxCos Cox HR (p) & MaxEuc |
| --- | --- | --- | --- |
| `author` (shifted + signed) | `surv_author_n_feats`, `surv_author_max_vol_rho`, `surv_author_lms_maxcos_lr_p`, `surv_author_lms_maxcos_fdr8`, `surv_author_lms_maxcos_univ_hr`, `surv_author_lms_maxcos_univ_p`, `surv_author_lms_maxcos_adj_hr`, `surv_author_lms_maxcos_adj_p`, `surv_author_lms_maxeuc_lr_p`, `surv_author_lms_maxeuc_fdr8` | 13 feats / 0.6609; MaxCos LR p = 0.0072 (FDR8 0.0580, >0.05) | Univ 2.0163 (0.0016) / Adj 1.7232 (0.0363); MaxEuc LR p = 0.0613 (0.2453) |
| `unshifted_signed` (index-fix) | `surv_unshifted_signed_n_feats`, `surv_unshifted_signed_max_vol_rho`, `surv_unshifted_signed_lms_maxcos_lr_p`, `surv_unshifted_signed_lms_maxcos_fdr8`, `surv_unshifted_signed_lms_maxcos_univ_hr`, `surv_unshifted_signed_lms_maxcos_univ_p`, `surv_unshifted_signed_lms_maxcos_adj_hr`, `surv_unshifted_signed_lms_maxcos_adj_p`, `surv_unshifted_signed_lms_maxeuc_lr_p`, `surv_unshifted_signed_lms_maxeuc_fdr8` | 9 feats / 0.7094; MaxCos LR p = 0.0400 (FDR8 0.3204) | Univ 1.3153 (0.1210) / Adj 0.9324 (0.7468); MaxEuc LR p = 0.0868 (0.3471) |
| `unshifted_abs` (full fix) | `surv_unshifted_abs_n_feats`, `surv_unshifted_abs_max_vol_rho`, `surv_unshifted_abs_lms_maxcos_lr_p`, `surv_unshifted_abs_lms_maxcos_fdr8`, `surv_unshifted_abs_lms_maxcos_univ_hr`, `surv_unshifted_abs_lms_maxcos_univ_p`, `surv_unshifted_abs_lms_maxcos_adj_hr`, `surv_unshifted_abs_lms_maxcos_adj_p`, `surv_unshifted_abs_lms_maxeuc_lr_p`, `surv_unshifted_abs_lms_maxeuc_fdr8` | 5 feats / 0.0920; MaxCos LR p = 0.1682 (FDR8 0.2691) | Univ 1.1285 (0.4267) / Adj 0.8799 (0.4647); MaxEuc LR p = 0.0517 (0.2691) |

### Table 3.2 · Lung Response (n = 85; marginal df = 83, partial |K df = 82) & ctDNA Decomposition (n = 53; marginal df = 51, partial |K df = 50)

| Cohort & Endpoint | Exact `audit_metrics.json` Keys | Author → Fixed (`unshifted_abs`) | Notes |
| --- | --- | --- | --- |
| Lung MaxCos TSRC: marginal (df = 83) / partial \|K (df = 82) | `lung_author_maxcos_tsrc_rho`, `lung_author_maxcos_tsrc_p`, `lung_author_maxcos_tsrc_partial_k_rho`, `lung_author_maxcos_tsrc_partial_k_p_dfn3`, `lung_unshifted_abs_maxcos_tsrc_rho`, `lung_unshifted_abs_maxcos_tsrc_p`, `lung_unshifted_abs_maxcos_tsrc_partial_k_rho`, `lung_unshifted_abs_maxcos_tsrc_partial_k_p_dfn3`, `lung_unshifted_abs_n_feats`, `lung_unshifted_abs_max_vol_rho`, `lung_unshifted_abs_k_tsrc_rho`, `lung_unshifted_abs_k_tsrc_p` | Author: −0.3242 (0.002474) / −0.2069 (0.058960) → Fixed: −0.4584 (1e-5) / −0.3618 (0.000720) | 5 feats (max \|rho_vol\| = 0.0778); K vs TSRC −0.3378 (p = 0.001569, df = 83) |
| Lung MaxCos Vrange: marginal (df = 83) / partial \|K (df = 82) | `lung_author_maxcos_vrange_rho`, `lung_author_maxcos_vrange_p`, `lung_author_maxcos_vrange_partial_k_rho`, `lung_author_maxcos_vrange_partial_k_p_dfn3`, `lung_unshifted_abs_maxcos_vrange_rho`, `lung_unshifted_abs_maxcos_vrange_p`, `lung_unshifted_abs_maxcos_vrange_partial_k_rho`, `lung_unshifted_abs_maxcos_vrange_partial_k_p_dfn3`, `lung_unshifted_abs_k_vrange_rho`, `lung_unshifted_abs_k_vrange_p` | Author: +0.5132 (1e-6) / +0.3701 (0.000530) → Fixed: +0.4760 (4e-6) / +0.3109 (0.003994) | K vs Vrange +0.5180 (p = 3.82e-7, df = 83); earlier verdict.json p = 0.0038 is historical |
| Lung MaxEuc & AvgCos TSRC: partial \|K only (df = 82) | `lung_author_maxeuc_tsrc_partial_k_rho`, `lung_author_maxeuc_tsrc_partial_k_p_dfn3`, `lung_unshifted_abs_maxeuc_tsrc_partial_k_rho`, `lung_unshifted_abs_maxeuc_tsrc_partial_k_p_dfn3`, `lung_author_avgcos_tsrc_partial_k_rho`, `lung_author_avgcos_tsrc_partial_k_p_dfn3`, `lung_unshifted_abs_avgcos_tsrc_partial_k_rho`, `lung_unshifted_abs_avgcos_tsrc_partial_k_p_dfn3` | MaxEuc: −0.1852 (0.091598) → −0.3061 (0.004624); AvgCos: −0.2422 (0.026471) → −0.2843 (0.008770) | All 3 primary partial associations (MaxCos TSRC, MaxCos Vrange, MaxEuc TSRC; separate from AvgCos) are nominally sig. after fix (p <= 0.0047); only Vrange before |
| ctDNA MaxCos: marginal (df = 51) / partial \|K (df = 50) | `liqb_author_maxcos_ctdna_rho`, `liqb_author_maxcos_ctdna_p`, `liqb_author_maxcos_ctdna_partial_k_rho`, `liqb_author_maxcos_ctdna_partial_k_p_dfn3`, `liqb_unshifted_abs_maxcos_ctdna_rho`, `liqb_unshifted_abs_maxcos_ctdna_p`, `liqb_unshifted_abs_maxcos_ctdna_partial_k_rho`, `liqb_unshifted_abs_maxcos_ctdna_partial_k_p_dfn3`, `liqb_unshifted_abs_n_feats`, `liqb_unshifted_abs_max_vol_rho`, `liqb_unshifted_abs_k_ctdna_rho`, `liqb_unshifted_abs_k_ctdna_p` | Author: +0.3641 (0.0074) / +0.2020 (0.1510) → Fixed: +0.1233 (0.3792) / −0.0734 (0.6049) | 4 feats (max \|rho_vol\| = 0.0768); K vs ctDNA +0.3286 (p = 0.0163, df = 51) |
| ctDNA MaxEuc: marginal (df = 51) / partial \|K (df = 50) | `liqb_author_maxeuc_ctdna_rho`, `liqb_author_maxeuc_ctdna_p`, `liqb_author_maxeuc_ctdna_partial_k_rho`, `liqb_author_maxeuc_ctdna_partial_k_p_dfn3`, `liqb_unshifted_abs_maxeuc_ctdna_rho`, `liqb_unshifted_abs_maxeuc_ctdna_p`, `liqb_unshifted_abs_maxeuc_ctdna_partial_k_rho`, `liqb_unshifted_abs_maxeuc_ctdna_partial_k_p_dfn3`, `liqb_author_perm_ctdna_cos_p_plus1`, `liqb_author_perm_ctdna_euc_p_plus1` | Author: +0.3268 (0.0169) / +0.2379 (0.0895) → Fixed: +0.3211 (0.0191) / +0.2086 (0.1378) | Both \|K NS in both pipelines; author perm Cos 0.0697, Euc 0.0896 |
| Author-pipeline 5-fold tuning-CV AUROC (n = 85, n = 53) | `lung_author_tuning_cv_auc_base`, `lung_author_tuning_cv_auc_base_mirv`, `lung_author_tuning_cv_auc_base_mirv_rec`, `lung_author_tuning_cv_auc_base_k`, `liqb_author_tuning_cv_auc_base`, `liqb_author_tuning_cv_auc_base_mirv`, `liqb_author_tuning_cv_auc_base_mirv_rec`, `liqb_author_tuning_cv_auc_base_k` | Lung: Base 0.700, +MIRV 0.736, +REC 0.747, +K 0.750; ctDNA: Base 0.679, +MIRV 0.771, +REC 0.750, +K 0.721 | `GridSearchCV.best_score_` (0–1 scale, 0.50 = chance; internal tuning-CV, not held-out validation) |
