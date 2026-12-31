# Multivariable association discovery in population-scale meta-omics studies

**Independent Audit Brief · `CASE_03`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Mallick et al., PLOS Computational Biology (2021) · Negative Control
- **Published:** PLOS Computational Biology (2021)
- **DOI:** [10.1371/journal.pcbi.1009442](https://doi.org/10.1371/journal.pcbi.1009442)
- **Full Text:** [PMC8714082](https://pmc.ncbi.nlm.nih.gov/articles/PMC8714082/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_03_audit_brief.pdf](./case_03_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_03
uv run python case_03/reproduce_audit.py
uv run python case_03/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Longitudinal FDR (s010)** | `0.080 vs. 0.556 ZIB` | Beats ZIB/CPLM, yet exceeds 0.05 target in 70.8% of cells (max 0.253) |
| **B. ovatus Sign Reversal** | `β = −2.88 / −1.81` | Reported as increased in UC/CD dysbiosis; negative in all models & R run1 |
| **HMP2 BH & Spec Sensitivity** | `40 → 9 / 6 Hits` | Pooled vs. unpooled BH (fit.R L334) & site FE; CLR Jaccard = 0.436 |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Mallick et al.* (*PLOS Computational Biology*, 2021, `PMC8714082`, `MaAsLin 2`), included in our preregistered negative-control calibration batch. Direct verification confirms MaAsLin 2's core comparative advantages while surfacing four concrete quantitative fragilities.
>
> - **Layer 1 (Plain English):** Separates what holds (better longitudinal FDR than ZIB/CPLM, calibrated subject-block permutation Type I error, canonical *F. prausnitzii*/*E. coli* hits) from four verified fragilities (exceeding 0.05 FDR in 71%–80% of SparseDOSSA cells, a sign reversal on *B. ovatus*, non-diagnostic row permutations, and HMP2 BH/normalization sensitivity).
> - **Layer 2 (Methodological Walkthrough):** Exact SparseDOSSA simulation tables, HMP2 nested site+subject multiverse sensitivity, and `expected_results_run1` verification.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_03/reproduce_audit.py` (`audit_metrics.json`) on `biobakery/Maaslin2`, including full LMM fit diagnostics.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Mallick et al. (2021) introduced MaAsLin 2, a widely used multivariable linear mixed-effects tool for microbiome association studies, benchmarking it on longitudinal SparseDOSSA simulations and the HMP2 inflammatory bowel disease cohort. Auditing the authors' public `biobakery/Maaslin2` repository confirms the tool's core comparative strengths while uncovering four specific quantitative fragilities (see Figure 1).

Direct testing separates genuine methodological strengths from fragile claims:

1. **Core strengths genuinely hold:** MaAsLin 2's default linear mixed model achieves much lower longitudinal false discovery rates than ZIB and CPLM, maintains well-calibrated Type I error (0.037) under subject-block permutations (versus 0.522 for naive OLS), and cleanly reproduces canonical HMP2 dysbiosis associations (*Faecalibacterium prausnitzii* depleted, *Escherichia coli* enriched).
2. **Default longitudinal FDR still exceeds the nominal 0.05 target in most simulation cells:** In the authors' own multivariable longitudinal SparseDOSSA benchmark (`s010`), `LM.TSS.LOG` exceeds 0.05 FDR in **70.8% of cells** (mean 0.080, rising to 0.238 at n = 200 and large effect size), and reaches mean FDR 0.132–0.180 (max 0.408–0.580) in univariate longitudinal grids (`s008`–`s009`).
3. **Named novel *Bacteroides ovatus* finding has the opposite sign in every model:** The paper highlights a significant *increase* in *B. ovatus* in UC and CD dysbiotic patients, yet *B. ovatus* is **strongly negative** across every MaAsLin 2 model (default site+subject M1 CD −2.88, UC −1.81; CLR −1.20, −0.76; and the authors' own R `expected_results_run1` −0.023, −0.040) as well as raw prevalence and medians.
4. **HMP2 discovery sets are sensitive to pooled BH and normalization:** Because `fit.R` (line 334) pools p-values across all covariates into a single BH adjustment, switching to per-covariate unpooled BH cuts M1 diagnosis hits from 40 to 9 (and to 6 with site fixed effects), while switching to CLR normalization yields Jaccard overlap 0.436.

### Figure 1 · Plain-English Summary: MaAsLin 2 Beats ZIB/CPLM Yet Exceeds 0.05 Nominal FDR

![Figure 1 · Plain-English Summary: MaAsLin 2 Beats ZIB/CPLM Yet Exceeds 0.05 Nominal FDR](./figures/fig1_layer1_plain_english.png)

*MaAsLin 2's default longitudinal model (LM.TSS.LOG) has much lower FDR than ZIB (0.556) and CPLM (0.628), but still exceeds the nominal 0.05 FDR target across 71%–80% of author-supplied SparseDOSSA simulation cells (mean 0.080–0.180).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The verdict is **Fragile** because MaAsLin 2's core mixed-effects advantages and canonical HMP2 dysbiosis findings genuinely hold on the original data, while four specific published claims (nominal 0.05 FDR control in longitudinal grids, the *B. ovatus* direction of effect, row-permutation diagnosticity, and HMP2 specification stability) do not.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_03/reproduce_audit.py` (`audit_metrics.json`) directly on `biobakery/Maaslin2` using the nested site+subject random-intercept LMM (see Figure 2).

| Check / Benchmark | Paper Claim | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Canonical HMP2 Dysbiosis** | *F. prausnitzii* ↓, *E. coli* ↑ | *F. prausnitzii* β=−5.431; *E. coli* +2.361 | Matches R `expected_results_run1` (r = **0.999986**) | Holds |
| **SparseDOSSA s010 Multiv.** | Controls FDR at 0.05 | LM.TSS.LOG mean **0.0800** (70.8% > 0.05; max 0.253) | Far better than ZIB (**0.556**) & CPLM (**0.628**) | Fragile |
| **SparseDOSSA s008 / s009** | Slight univariate inflation | Mean **0.1798 / 0.1318** (75%–80% > 0.05; max 0.580) | ZIB 0.337 / 0.246; CPLM 0.369 / 0.338 | Fragile |
| **B. ovatus in UC/CD Dysbiosis** | Significant **increase** | M1 **−2.885 (CD) / −1.811 (UC)**; CLR **−1.203 / −0.756** | Author R `expected_results_run1`: **−0.0228 / −0.0399** | Sign flip |
| **HMP2 Multiverse & BH** | Robust HMP2 discoveries | M1 diag hits: **40 pooled → 9 unpooled** | Site FE: **22 → 6** (Jaccard 0.842); CLR Jaccard **0.436** | Sensitive |
| **Subject-Block Permutations** | Type I error calibrated | LMM block-perm **0.0367** vs. naive OLS **0.5217** | Row-perm (S13 Fig) passes naive OLS at 0.0450 | Mixed |

### Figure 2 · B. ovatus Sign Reversal & HMP2 Diagnosis Discovery Sensitivity

![Figure 2 · B. ovatus Sign Reversal & HMP2 Diagnosis Discovery Sensitivity](./figures/fig2_layer2_bovatus_and_multiverse.png)

*Left: B. ovatus (described in text as increased in UC/CD dysbiosis) is negative across every model including the authors' own R expected_results_run1. Right: Under the nested site+subject LMM, HMP2 diagnosis hits drop sharply from pooled to unpooled BH (40 → 9) and under site fixed effects (22 → 6).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_03/reproduce_audit.py` (`audit_metrics.json`) using `biobakery/Maaslin2` in `data/case_03/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_03/reproduce_audit.py` → `audit_metrics.json`)
- **SparseDOSSA Longitudinal Simulations:** `s008_univ1` (N=60) LM.TSS.LOG mean FDR = 0.1798 (median 0.1277, max 0.5796, 75.0% > 0.05, n200/e10 = 0.5540) vs. ZIB 0.3368, CPLM 0.3689; `s009_univ2` (N=60) mean 0.1318 (80.0% > 0.05, max 0.4076); `s010_multiv` (N=48) mean 0.0800 (70.8% > 0.05, max 0.2534, n200/e10 = 0.2385) vs. ZIB 0.5564, CPLM 0.6276.
- **HMP2 Nesting, R Parity & Fit Diagnostics:** All 124 complete-case subjects are strictly nested within 5 sites (max 1 site/subject). Nested REML LMM (`groups=site, re_formula='1', vc_formula={'subject': '0 + C(subject)'}`, `k_re=1, k_vc=1`, deterministic fallback `lbfgs → powell → nm`) matches R `expected_results_run1` at Pearson r = 0.999986 (`r1_coef_r`, N=207; 86/87 converged, 6 Powell fallbacks, 12 missing-p rows excluded from pooled BH denom 597). *B. ovatus* in R `expected_results_run1`: CD = −0.0228, UC = −0.0399; median ICC = 0.6513 (design effect = 8.63).
- **Pooled BH (`fit.R` L334 `p.adjust(paras$pval, method = correction)`) & Multiverse (N=1,576, 87 species):** `M1` (site+subject RE; 87/87 converged, 7 Powell fallbacks, 4 nonfinite-p rows excluded from BH denom 605) yields 234 all / 176 IBD+dysbiosis / 40 pooled / 9 unpooled diagnosis hits; subject-only RE sensitivity (`M1_subjonly`, 87/87 converged, 0 missing-p) yields 255 all / 51 pooled / 28 unpooled (Jaccard 0.906); `M6_siteFE_coll` 22 pooled / 6 unpooled (Jaccard 0.842); `M8_globalPC` 37 pooled / 10 unpooled (Jaccard 0.927); `M11_CLR` 39 pooled / 10 unpooled (Jaccard 0.436); `SubjMean_OLS_N124` (N=124) 0 diagnosis hits.
