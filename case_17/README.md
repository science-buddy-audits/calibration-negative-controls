# Immune Determinants of the Association between Tumor Mutational Burden and Immunotherapy Response across Cancer Types

**Independent Audit Brief · `CASE_17`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Sinha et al., Cancer Research (2022) · Negative Control (Wave 2)
- **Published:** Cancer Research (2022)
- **DOI:** [10.1158/0008-5472.CAN-21-2542](https://doi.org/10.1158/0008-5472.CAN-21-2542)
- **Full Text:** [PMC9177633](https://pmc.ncbi.nlm.nih.gov/articles/PMC9177633/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_17_audit_brief.pdf](./case_17_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Non-Nested vs Nested** | `rho +0.76 → +0.37` | Reconstructed non-nested R²=+0.68 drops to R²=-0.18 (nominal p=0.22) under nested CV |
| **OS Multiple Testing** | `0 / 31 FDR < 0.1` | Univariate M1 OS p=0.0284 has BH-FDR q=0.4401 across 31 valid features (min q=0.189) |
| **Alternate TMB Cutoffs** | `rho -0.73 / -0.02` | Within-cancer top-20% TMB reverses (-0.73); continuous log1p(TMB) is null (-0.02) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Sinha et al.* (*Cancer Research*, 2022, `PMC9177633`), a pan-cancer immuno-oncology study combining 2,277 MSK-IMPACT immune-checkpoint-inhibitor patients (14 total cancer types; 13 analyzable for overall survival) with TCGA immune-infiltration profiles.
>
> - **Layer 1 (Plain English):** A manuscript-aligned offline reconstruction of the multi-endpoint feature-ranking and model-selection procedure recovers all four published modulators and the published two-feature model (non-nested rho = +0.76) and survives fixing an NSCLC copy-paste bug, but loses significance and yields negative R² under genuinely nested cross-validation, fails multiple-testing correction on overall survival, and breaks under alternative TMB definitions. A separate 5-cancer literature-based validation (Figure 3C) was not independently verified because its clinical-trial data and code are absent from the staged repository.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side separation of (A) reconstructed non-nested fit, (B) genuinely nested multi-endpoint LOOCV, (C) matched joint-outcome permutations testing the non-nested selected statistics (B = 2,000), clinical Cox/WLS robustness, and TMB/TCGA matrix stress tests.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact specification, 12-decimal tie-handling policy and 10/12/14-decimal sensitivity, Figure 3C scope disclosure, and deterministic output of `case_17/reproduce_audit.py` (`audit_metrics.json`) on the staged MSKCC and TCGA PanImmune data.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Sinha et al. (2022) analyzed 2,277 immunotherapy-treated patients across 14 cancer types (13 analyzable for overall survival after excluding kidney cancer) to identify tumor-immune features explaining why high tumor mutational burden (TMB) predicts survival in some cancers but not others. Independent offline replication recovers the headline internal model, but reveals substantial fragility in out-of-sample generalization and specification robustness (see Figure 1).

Four checks explain why the internal 13-cancer findings reproduce numerically yet remain fragile:

1. **A manuscript-aligned reconstruction recovers the published model and survives localized fixes:** Reconstructing the manuscript-described multi-endpoint ranking (OS, PFS, and ORR across all eligible and significant-effect cancer types using both Spearman and Pearson correlations) recovers all four published modulators (tumor purity, M1 macrophages, resting dendritic cells, and PD-L1 CPS) and the published two-feature model (M1 macrophages plus resting dendritic cells, non-nested LOOCV rho = +0.76, R² = +0.68 across 13 OS cancers). Fixing an NSCLC copy-paste bug in the staged author script (which averaged LUAD with itself instead of LUAD plus LUSC) preserves the fixed fit (rho = +0.79), as do covariate-adjusted Cox models (rho = +0.76) and inverse-variance weighted meta-regression (R² = 0.57, p = 0.014).
2. **Zero univariate features pass multiple-testing correction on overall survival:** Across all 31 valid immune features, zero pass Benjamini-Hochberg FDR < 0.1 for overall survival (M1 macrophage q = 0.44; minimum q = 0.19) or progression-free survival (minimum q = 0.41).
3. **Genuinely nested cross-validation loses significance and turns negative in R², distinct from non-nested permutation testing:** When each cancer type is held out simultaneously from OS, PFS, and ORR and the entire ranking and 15-subset selection is repeated inside every fold (13/13 valid folds), out-of-sample performance drops from non-nested rho = +0.76 (R² = +0.68) to **rho = +0.37 (nominal p = 0.22, R² = -0.18)**, with the two-feature model recovered in only 7/13 folds (5 distinct models). Separately, in a matched 2,000-draw joint-outcome permutation test evaluating the selected **non-nested** model statistics (not the nested R²), non-nested Spearman rho is borderline/non-significant (**p = 0.0655**, null median +0.46), whereas non-nested R² retains nominal significance (**p = 0.0080**, null median -0.01).
4. **Results do not survive alternative TMB cutoffs, well-powered subgroups, or recomputed TCGA means:** Switching from TMB >= 10 to a within-cancer top-20% TMB cutoff reverses the correlation to **rho = -0.73**, continuous TMB is null (**rho = -0.02**), restricting to the 7 cancer types with at least 10 TMB-high patients gives M1 rho = **0.00**, and recomputed TCGA PanImmune means attenuate the model to non-significance (rho = +0.46, p = 0.12).

**Scope Note on External Validation (Figure 3C):** The authors additionally report literature-based validation across five cancer types (Figure 3C, Spearman rho = 1.00, p = 0.017). This separate analysis was not independently verified in the present audit because the literature-curated clinical-trial outcomes and Figure 3C code are not present in the staged repository. The nested-validation findings concern the reconstructed 13-cancer overall-survival analysis and do not establish failure of the separate literature-based evaluation.

### Figure 1 · Plain-English Summary: Headline Fit Attenuates Under Reconstructed Nested CV & Breaks Under Alternate TMB Cutoffs

![Figure 1 · Plain-English Summary: Headline Fit Attenuates Under Reconstructed Nested CV & Breaks Under Alternate TMB Cutoffs](./figures/fig1_layer1_plain_english.png)

*A manuscript-aligned reconstruction of the multi-endpoint selection recovers M1+RDC (non-nested rho = +0.76) and survives fixing the NSCLC LUAD+LUAD bug (+0.79), but attenuates to rho = +0.37 (nominal p = 0.22, R² = -0.18) under genuinely nested LOOCV and reverses to -0.73 under within-cancer top-20% TMB.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> The scientific verdict remains **Fragile**: although a manuscript-aligned multi-endpoint reconstruction recovers all four published modulators and the published two-feature model (non-nested rho = +0.76, R² = +0.68), survives the NSCLC copy-paste bug fix and clinical Cox adjustment, and shows matched non-nested permutation R² p = 0.0080, 0/31 features survive OS FDR correction, matched non-nested permutation rho is non-significant (p = 0.0655), genuinely nested multi-endpoint LOOCV drops to rho = +0.37 (nominal p = 0.22) with negative out-of-sample R² (-0.18), and the signal breaks down across alternative TMB cutoffs, well-powered cancer subsets, and recomputed TCGA immune matrices. The authors' separate 5-cancer literature-based evaluation (Figure 3C, Spearman rho = 1.00, p = 0.017) was not independently verified in this audit and is not refuted by the 13-cancer nested-CV findings.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_17/reproduce_audit.py` (`audit_metrics.json`) on `mskcc_combined_updated.csv`, `immune_factors_response_joo_v2.csv`, and TCGA PanImmune `mmc2.xlsx` (see Figure 2). Non-nested model statistics, genuinely nested validation, and matched selection permutations of the non-nested statistics are reported in separate rows.

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **(A) Reconstructed Non-Nested Model** | 12-anal signed rank -> 4 -> 15 (13 OS) | Recovers **M1 + RDC**: **rho = +0.7637** (p=0.0024, **R²=+0.6817**) | 4/4 published modulators & 2/2 model; beats McGrail baseline (rho=-0.0989) | Reproduced |
| **NSCLC Bug Fix & Clinical Adj.** | Fix LUAD+LUSC; Cox Age/Sex/Stg/Yr | Fixed-NSCLC **rho = +0.7912** (p=0.0013) | Adj-Cox **rho = +0.7637**; IV-WLS -log(HR) **R²=0.5719** (p=0.0144) | Persists |
| **Univariate BH-FDR (31 Features)** | OS (13), PFS (12), ORR (10 pos / 11 fin) | **0 / 31** OS pass FDR < 0.1 (M1 **q = 0.4401**) | PFS **0 / 31** (min q=0.4092); ORR 2/31 (min q=0.0905) | Fails |
| **(B) Genuinely Nested LOOCV** | Hold-out excl from OS+PFS+ORR (13/13) | **rho = +0.3681** (nominal p=0.2159), **R² = -0.1827** | Recovers M1+RDC in 7/13 folds (5 models); OS-only sens: rho=-0.1978, R²=-0.7091 | Fails |
| **(C) Matched Null (Non-Nested Model)** | B=2,000 joint OS/PFS/ORR perms (14 rows) | Non-nested **rho p = 0.0655** (130/2k; null med +0.4560, p95 +0.7747) | Non-nested **R² p = 0.0080** (15/2k; null med -0.0124, p95 +0.4698; NOT nested R²) | Mixed |
| **Alternative TMB Definitions** | Top-20% in-cancer; log1p(TMB) | Top-20% **rho = -0.7253** (R²=-0.7799) | Continuous log1p(TMB) **rho = -0.0220** (p=0.9432, R²=-0.3479) | Fails |
| **Well-Powered & TCGA Matrices** | n_hi>=10 (N=7); PanImmune means/abs | Well-powered M1 **rho = 0.0000** (R²=-0.8528) | TCGA means **rho = +0.4560** (p=0.117); Abs **rho = +0.1319** (p=0.668) | Fails |

### Figure 2 · Non-Nested Fit & Matched Selection Null vs Nested CV R² Drop & Specification Sensitivity (13 OS Cancers)

![Figure 2 · Non-Nested Fit & Matched Selection Null vs Nested CV R² Drop & Specification Sensitivity (13 OS Cancers)](./figures/fig2_layer2_selection_and_sensitivity.png)

*Left (above dotted line): Reconstructed non-nested R² (+0.68), covariate-adjusted Cox R² (+0.58), and IV-WLS R² (+0.57) with the matched B=2,000 selection null testing the selected NON-NESTED model (null median R² = -0.01, R² p = 0.0080; non-nested rho p = 0.0655). Left (below dotted line): Separately, genuinely nested multi-endpoint LOOCV yields negative out-of-sample R² (-0.18; OS-only sensitivity nested R² = -0.71). Right: Signal attenuates under TCGA PanImmune means (+0.46), absolute abundance (+0.13), well-powered cancers (n=7, M1 rho = 0.00), and top-20% TMB (-0.73).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_17/reproduce_audit.py` (`audit_metrics.json`) using `mskcc_combined_updated.csv`, `immune_factors_response_joo_v2.csv`, and `1-s2.0-S1074761318301213-mmc2.xlsx` in `data/case_17/Immune_determinant_for_power_of_TMB/data/`.

### 1. Manuscript-Aligned Reconstruction Specification (`paper.md` Methods vs Staged `.Rmd` Scripts)
- **Cohort & Endpoint Eligibility:** N = 2,277 MSK-IMPACT ICI patients across 14 total cancer types. For TMB >= 10: **OS** has 13 analyzable cancer types (`KIRC` excluded due to complete CoxPH separation: 0 events in TMB-high, `1/HR ≈ 8.31e6`, `p = 0.995`; 7 cancers have log-rank `HR < 1` at BH-FDR < 0.1 and `PAAD` has `HR > 1` at BH-FDR = 0.0607); **PFS** has 12 analyzable cancer types (`GBM` missing PFS, `KIRC` separation); **ORR** has 11 finite ORs (`GBM` missing ORR, `BRCA`/`KIRC` `OR = Inf`, `PAAD` `OR = 0` retained per `Figure2_and_sup_figure_2.Rmd`'s `is.finite` filter; 10 strictly positive finite ORR cancers).
- **Feature Universe & Degeneracy:** After dropping `ORR`, adding `sex` (Male/Female ratio), and requiring `> 8` non-zero values across all TCGA cancer types (32 columns), `Hydrophobicity of neoantigen` is constant (`1.4`) across all 14 MSKCC cancers and dropped, leaving **31 valid non-constant immune features** with zero missing values.
- **Stage 1 (12-Analysis Signed Rank Aggregation -> Top-2 + Bottom-2):** Compute signed correlations across 12 analyses: 3 endpoints (`OS`, `PFS`, `ORR`) × 2 subsets (`all eligible`, `BH-FDR < 0.1` significant using two-sided Cox Wald `p` for OS/PFS [OS=8, PFS=4] and Fisher exact `p` for ORR [ORR=3]; subsets with `< 3` cancers skipped) × 2 correlation metrics (`Spearman`, `Pearson`). Operational assumptions required beyond the prose Methods include the BH-FDR < 0.1 threshold, two-sided Cox Wald `p` (vs. log-rank `p`), `is.finite` ORR handling, degenerate-feature `NaN` exclusion from mean ranks, and 12-decimal tie canonicalization. Sorted descending with deterministic `mergesort` tie-breaking, the 2 highest (`Tumor purity`, `M1 macrophage`) and 2 lowest (`Resting dendritic cells`, `CPS`) modulators are selected (4/4 match to published modulators).
- **Stage 2 (Exhaustive 15-Combination OS LOOCV) & Script Discrepancy:** Evaluating all 15 non-empty subsets of those 4 modulators by OS LOOCV Spearman `rho` selects **`M1 macrophage + Resting dendritic cells`** (`k = 2`, `rho = +0.7637`, `p = 0.0024`, `R² = +0.6817`), matching the published headline (`rho = 0.76`, `P = 0.0036` via R `cor.test`). Note: the staged R scripts (`Figure2_and_sup_figure_2.Rmd`, `Figure_3_mulivariate_model.Rmd`) coded only 6 Spearman `abs(rho)` analyses with one-sided `p/2 < 0.1` and hardcoded feature indices; our manuscript-aligned reconstruction implements the 12-analysis signed procedure described in `paper.md` Methods without hardcoding.

### 2. Separation of Non-Nested, Nested, and Permutation Analyses & Tie-Handling Sensitivity
- **(A) Observed Selected Non-Nested Model:** `M1 macrophage + Resting dendritic cells`, `rho = +0.7637`, `R² = +0.6817` (13 OS cancers).
- **(B) Genuinely Nested Multi-Endpoint LOOCV:** Holding out each of the 13 OS-analyzable cancer types from **OS, PFS, and ORR simultaneously** and re-running eligibility, BH-FDR < 0.1 subsets, 12-analysis signed rank aggregation, top-2/bottom-2 selection, and 15-subset OS LOOCV inside every training fold yields **13/13 valid folds** (0 failures), **`rho = +0.3681`** (nominal/descriptive conventional Spearman `p = 0.2159`), **`R² = -0.1827`**, recovering `M1 + RDC` in 7/13 folds (5 unique models across 13 folds; aggregate per-fold records stored in `audit_metrics.json`).
- **(C) Matched Joint-Outcome Permutations (`B = 2,000`, `seed = 42`, Testing Non-Nested Observed Statistics):** Permuting the 14 cancer-type outcome rows jointly across `(OS, PFS, ORR)` preserves cross-endpoint dependence and missingness/significance-count structure while applying the identical reconstructed selection procedure to observed and permuted data. These p-values test the selected **non-nested** observed `rho = +0.7637` and `R² = +0.6817` (not the nested `R² = -0.1827`). Exact `(exceedances + 1) / (B + 1)` p-values with boundary-safe exceedance (`>= obs - 1e-12`): Spearman **`rho p = 0.0655`** (`130/2,000` exceedances; null median `+0.4560`, 95th pct `+0.7747`); LOOCV **`R² p = 0.0080`** (`15/2,000` exceedances; null median `-0.0124`, 95th pct `+0.4698`).
- **Uniform Tie-Handling Policy & 10/12/14-Decimal Sensitivity:** Computed correlations and mean ranks are rounded to 12 decimal places (`np.round(..., 12)`) immediately before `scipy.stats.rankdata(..., method='average')` and `mergesort` uniformly across observed, nested training-fold, and permutation rankings (raw inputs, outcomes, and predictions are never rounded; 15-subset selection breaks `round(rho, 12)` ties by `COMBOS_15` order). Without rounding, float64 ULP noise (`~1.1e-16`) splits mathematically identical small-sample correlations (e.g., draw 963 `pfs/sig/spearman` 7-way tie at `0.8`, shifting `Resting mast cells` into the top 4 and changing draw 963 `rho` from `+0.6978` to `+0.7692`). Across 10, 12, and 14 decimal places, all observed, nested, and permutation metrics are **100% invariant**: `130/2,000` `rho` exceedances (`p = 0.0655`), `15/2,000` `R²` exceedances (`p = 0.0080`), null median `rho = +0.4560` (p95 `+0.7747`), null median `R² = -0.0124` (p95 `+0.4698`), `40/2,000` draws with changed feature sets vs. unrounded, and `1/2,000` draw (draw 963) with changed `rho` exceedance classification (`0` for `R²`).

### 3. External Literature-Based Validation Disclosure (Figure 3C — Unverified)
- **Distinction of Paper Cohorts:** Beyond the 13-cancer internal MSKCC OS model (Figure 3A), the authors applied the two-feature model to 17 additional TCGA cancer types, restricted predictions to **9 cancer types** within the training feature interpolation range (Figure 3B), and conducted a literature survey of immunotherapy clinical trials finding TMB and response data for **5 of those 9 cancer types** (`MESO`, `CHOL`, `PRAD`, `STAD`, `CESC`; Figure 3C), reporting **Spearman `rho = 1.00, p = 0.017`** and **Pearson `r = 0.93, p = 0.02`** between predicted and literature-observed TMB power.
- **Reason Unverified in This Audit:** In the staged repository (`Immune_determinant_for_power_of_TMB`), `Figure_3_mulivariate_model.Rmd` reproduces only `panel_3_A` (13-cancer LOOCV) and `panel_3_B` (9-cancer interpolation predictions); neither the literature-curated observed TMB power values from external clinical trials for `MESO`/`CHOL`/`PRAD`/`STAD`/`CESC` nor any script generating Figure 3C is present in the staged files. Accordingly, Figure 3C remains unverified here, and the internal 13-cancer nested-CV findings do not establish failure of that separate evaluation.

### 4. Additional Sensitivity & Robustness Metrics (`audit_metrics.json`)
- **OS-Only `31->4->15` Sensitivity (Quarantined):** Retained solely as a labeled sensitivity (`os_only_sensitivity_*`): nested LOOCV `rho = -0.1978` (`p = 0.5171`, `R² = -0.7091`); observed OS-only best-15 selects 3 features (`Tumor purity; CD4+ resting T-cells; M1 macrophage`, `rho = +0.9121`, `R² = +0.7407`; matched OS-only perm `rho p = 0.0030`, `R² p = 0.0035`; max-of-31 univariate `|rho|` perm `p = 0.1689`).
- **Univariate Multiplicity, Bug Fix & Clinical Robustness:** M1 OS Spearman `rho = +0.6052` (`p = 0.0284`, BH-FDR `q = 0.4401`); RDC `rho = -0.3761` (`p = 0.2053`, `q = 0.7073`). OS features at BH-FDR < 0.1 = `0/31` (min `q = 0.1891`); PFS = `0/31` (min `q = 0.4092`); ORR = `2/31` (min `q = 0.0905`). Fixing `s0_Build_Immune_matrix.Rmd` L83 `0.5*LUAD + 0.5*LUAD` to `0.5*(LUAD + LUSC)` yields `rho = +0.7912` (`p = 0.0013`, `R² = +0.6543`); multivariable Cox (Age, Sex, stage, ICI year) yields `rho = +0.7637` (`p = 0.0024`, `R² = +0.5849`); IV-WLS on `-log(HR)` yields `R² = 0.5719` (`F_p = 0.0144`); McGrail CD8-SNV baseline `rho = -0.0989` (`p = 0.7479`).
- **Specification Stress Tests:** Within-cancer top-20% TMB LOOCV `rho = -0.7253` (`p = 0.0050`, `R² = -0.7799`); continuous `log1p(TMB)` `rho = -0.0220` (`p = 0.9432`, `R² = -0.3479`); well-powered subset (`n_hi >= 10`, N = 7 cancers) M1 `rho = 0.0000` (`p = 1.0000`), 2-feature LOOCV `R² = -0.8528`; recomputed TCGA PanImmune means `rho = +0.4560` (`p = 0.1173`, `R² = +0.1746`); absolute leukocyte-scaled abundance (`CIBERSORT * LF`) `rho = +0.1319` (`p = 0.6676`, `R² = -0.3358`).
