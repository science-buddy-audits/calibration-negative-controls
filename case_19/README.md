# Measured intrapatient radiomic variability as a predictor of treatment response in multi-metastatic soft tissue sarcoma patients

**Independent Audit Brief · `CASE_19`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Geady et al., Scientific Reports (2025) · Negative Control (Wave 2)
- **Published:** Scientific Reports (2025)
- **DOI:** [10.1038/s41598-025-12451-3](https://doi.org/10.1038/s41598-025-12451-3)
- **Full Text:** [PMC12311145](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311145/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_19_audit_brief.pdf](./case_19_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **LMS Survival Log-Rank** | `p 0.007 → 0.168` | Original p=0.0072 → index-fix 0.0400 → \|rho\|<=0.10 fix 0.1682 (adj HR 0.88) |
| **Volume Filter Leakage** | `max \|rho\| 0.74` | Buggy code retained max \|rho_vol\| 0.65–0.74 vs stated <=0.10 cap (fixed <=0.10, max 0.092) |
| **Lung \|K vs. ctDNA \|K** | `Lung Yes; ctDNA No` | Lung \|K holds (p<=0.0047); K adj. renders both ctDNA NS in both pipelines |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Geady et al.* (*Scientific Reports*, 2025, `PMC12311145`), a Phase III SARC021 clinical radiomics study proposing Measured Intrapatient Radiomic Variability (MIRV) as a volume-independent biomarker of treatment response, ctDNA positivity, and leiomyosarcoma (LMS) overall survival.
>
> - **Layer 1 (Plain English):** Upstream code reproduces the published numbers, but two `functionals.py` bugs retained volume-correlated features; fixing them eliminates LMS survival significance and weakens unadjusted ctDNA `MaxCos`, while lesion-count (`K`) adjustment already renders both ctDNA associations non-significant in both pipelines, and lung volumetric-response correlations hold.
> - **Layer 2 (Methodological Walkthrough):** Separate LMS log-rank runs across all three bug-fix stages, volume-leakage audit, exact 4-row ctDNA decomposition, partial Spearman (`df = n - 3`), `(exceedances+1)/(B+1)` permutations, and author-pipeline tuning-CV ROC-AUC labeling.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_19/reproduce_audit.py` (`audit_metrics.json`) on the staged SARC021 MIRV pipeline.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Geady et al. (2025) analyzed CT radiomics from the SARC021 sarcoma trial (397 multi-metastatic patients, 165 with leiomyosarcoma, 85 with lung response tracking, and 53 with liquid-biopsy ctDNA) to test whether inter-lesion radiomic heterogeneity (MIRV) predicts outcomes independently of tumor volume (see Figure 1).

Four checks on the original SARC021 tables and upstream Python pipeline separate what holds from what fails:

1. **Two verified code bugs violated the stated volume-decorrelation protocol:** Although the Methods state that features with `|rho| > 0.1` against tumor volume were excluded, `functionals.py` indexed the full DataFrame with numeric-only positions (shifting columns by one) and applied signed `rho <= 0.1` instead of `|rho| <= 0.1`, retaining features up to **0.65–0.74** with volume (fixed pipeline `<= 0.10`, actual max `0.092`).
2. **Fixing both bugs removes the leiomyosarcoma survival finding:** In LMS (n = 165), the headline MaxCos log-rank p-value weakens from **0.0072** (FDR = 0.058) in upstream code, to **0.0400** (FDR = 0.320) after index alignment, and to **0.1682** (FDR = 0.269; adjusted Cox HR 0.88, p = 0.46) once `|rho| <= 0.10` is enforced.
3. **ctDNA associations are confounded by lesion count K, with distinct bug-fix effects:** Adjusting for lesion count `K` (`df = 50`) already renders BOTH ctDNA associations non-significant in BOTH pipelines—Original `|K`: MaxCos `p = 0.1510`, MaxEuc `p = 0.0895`; Corrected `|K`: MaxCos `p = 0.6049`, MaxEuc `p = 0.1378`. Independently, feature-selection fixes weaken unadjusted MaxCos (`p = 0.0074 → 0.3792`), whereas unadjusted MaxEuc stays nominally significant (`p = 0.0169 → 0.0191`).
4. **Lung response-heterogeneity correlations survive:** Under the corrected 5-feature pipeline and partial Spearman `|K` (`df = 82`), lung MaxCos TSRC (`rho = -0.362, p = 0.00072`), Vrange (`+0.311, p = 0.00399`), and MaxEuc TSRC (`-0.306, p = 0.004624`) remain significant (`p <= 0.0047`), though author-pipeline 5-fold tuning-CV ROC-AUC for `Base + K` (`0.750`) matches `Base + MIRV + RECIST` (`0.747`).

### Figure 1 · Plain-English Summary: Fixing Two Feature-Selection Bugs Removes LMS Survival Significance

![Figure 1 · Plain-English Summary: Fixing Two Feature-Selection Bugs Removes LMS Survival Significance](./figures/fig1_layer1_plain_english.png)

*In leiomyosarcoma (n=165), the upstream MIRV MaxCos log-rank association (p=0.0072, FDR=0.058) weakens to p=0.0400 (FDR=0.320) after fixing column-index misalignment and becomes non-significant (p=0.1682, FDR=0.269) after enforcing the stated |rho| <= 0.10 volume filter.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> The verdict is **Fragile** because lung TSRC and volumetric-response correlations survive both bug fixes and `K` adjustment (`p <= 0.0047`), whereas LMS overall survival loses significance once `functionals.py` matches `|rho| <= 0.10` (`p = 0.0072 → 0.1682`), and lesion-count (`K`) adjustment already renders both ctDNA associations non-significant in both pipelines (while feature-selection fixes independently weaken unadjusted MaxCos to `p = 0.3792`).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_19/reproduce_audit.py` (`audit_metrics.json`), explicitly distinguishing marginal Spearman, partial Spearman `|K` (`df = n - 3`), author-pipeline lesion-count-preserving permutations (`(exceedances+1)/(B+1)`, `B = 200`), and author-pipeline 5-fold tuning-CV (`GridSearchCV.best_score_`) (see Figure 2).

| Claim / Check | Cohort / Method Type | Audit Result | Bug-Fix / Confounder Control | Status |
| --- | --- | --- | --- | --- |
| **Volume Filter (`functionals.py`)** | SURV (397) / LUNG (85) / LIQB (53) | Author max `\|rho_vol\|` = **0.661 / 0.653 / 0.736** | Fixed `unshifted_abs`: **0.092 / 0.078 / 0.077** (`<= 0.10`) | Bug Confirmed |
| **LMS MaxCos Survival (n=165)** | Log-rank & Cox (3 bug-fix stages) | Author **p = 0.0072** (FDR8 0.058); Index-fix **p = 0.0400** (0.320) | Full-fix **p = 0.1682** (FDR8 0.269); Adj Cox **HR = 0.880** (p=0.465) | Fails |
| **Lung TSRC & Vrange (n=85)** | Fixed `unshifted_abs`, partial `\|K` (df=82) | MaxCos TSRC **-0.362** (p=0.00072); Vrange **+0.311** (p=0.00399) | MaxEuc TSRC **-0.306** (`p=0.004624`, all `p<=0.0047`); author perm Vrange p=0.025, TSRC p=0.124 | Holds |
| **ctDNA 4-Row Decomposition (n=53)** | Marginal vs. partial `\|K` (df=50) | MaxCos unadj **0.0074→0.3792**; `\|K` **0.1510→0.6049** | MaxEuc unadj **0.0169→0.0191**; `\|K` **0.0895→0.1378** (both `\|K` NS in both pipelines) | K-Confounded |
| **Author-Pipeline Tuning-CV & Perm** | 5-fold `GridSearchCV.best_score_` & perm | Lung AUC: Base **0.700**, +MIRV **0.736**, +REC **0.747**, +K **0.750** | ctDNA AUC: Base **0.679**, +MIRV **0.771**, +K **0.721**; perm Cos p=0.070, Euc p=0.090 | Tuning-CV Only |

### Figure 2 · Volume-Leakage Audit & 4-Row ctDNA Decomposition (Original vs. Corrected)

![Figure 2 · Volume-Leakage Audit & 4-Row ctDNA Decomposition (Original vs. Corrected)](./figures/fig2_layer2_endpoints_and_volume.png)

*Left: Upstream code retained volume-correlated features (max |rho| 0.65–0.74 vs. stated <=0.10 cap); both fixes restore compliance (<=0.10; actual max 0.092). Right: Lesion-count (K) adjustment already renders both ctDNA associations non-significant in both pipelines (Original |K p=0.1510 / 0.0895; Corrected |K p=0.6049 / 0.1378), whereas feature-selection fixes independently weaken unadjusted MaxCos (p=0.0074 → 0.3792) while unadjusted MaxEuc stays nominally significant (p=0.0169 → 0.0191). Lung |K endpoints hold (p<=0.0047).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_19/reproduce_audit.py` (`audit_metrics.json`) on `data/case_19/MIRV/` (`SARC021` tables).

### 1. Executed Metrics (`case_19/reproduce_audit.py` → `audit_metrics.json`)
- **Separate LMS Survival Runs (n = 397 full; n = 165 LMS):** `author` (13 feats, max `|rho_vol| = 0.6609`): MaxCos log-rank `p = 0.0072` (`FDR8 = 0.0580`), univ Cox `HR = 2.0163` (`p = 0.0016`), adj Cox `HR = 1.7232` (`p = 0.0363`), MaxEuc `p = 0.0613`, 3-df histology LRT `p = 0.0019`. `unshifted_signed` (9 feats, max `|rho_vol| = 0.7094`): MaxCos log-rank `p = 0.0400` (`FDR8 = 0.3204`), adj `HR = 0.9324` (`p = 0.7468`). `unshifted_abs` (5 feats, max `|rho_vol| = 0.0920 <= 0.10`): MaxCos log-rank `p = 0.1682` (`FDR8 = 0.2691`), univ `HR = 1.1285` (`p = 0.4267`), adj `HR = 0.8799` (`p = 0.4647`); MaxEuc `p = 0.0517` (`FDR8 = 0.2691`), adj `HR = 1.0775` (`p = 0.2515`).
- **Lung Cohort (n = 85; Marginal vs. Partial `|K` `df = 82` vs. Author Perm & Tuning-CV):** Marginal `K` vs TSRC `rho = -0.3378` (`p = 0.001569`), vs Vrange `+0.5180` (`p = 3.82e-07`). Fixed `unshifted_abs` (5 feats, max `|rho_vol| = 0.0778`): marginal MaxCos TSRC `-0.4584` (partial `|K = -0.3618`, `p = 0.000720`), marginal Vrange `+0.4760` (partial `|K = +0.3109`, `p = 0.003994`), partial `|K` MaxEuc TSRC `-0.3061` (`p = 0.004624`), AvgCos TSRC `-0.2843` (`p = 0.008770`). Author-pipeline permutation (`(exceed+1)/(B+1)`, `B = 200`): Vrange Cos `p = 0.0249`, Euc `p = 0.0100`, TSRC Cos `p = 0.1244`. Author-pipeline 5-fold tuning-CV (`GridSearchCV.best_score_`, not held-out): Base `0.7000`, +MIRV `0.7361`, +MIRV+REC `0.7472`, +K `0.7500`.
- **Liquid Biopsy ctDNA 4-Row Decomposition (n = 53, 13 positive; Partial `|K` `df = 50`):** Marginal `K` vs Pre-cycle3 ctDNA `rho = +0.3286` (`p = 0.0163`). (1) `MaxCos` unadjusted: Original `rho = +0.3641, p = 0.0074` → Corrected (`4` feats, max `|rho_vol| = 0.0768`) `rho = +0.1233, p = 0.3792`. (2) `MaxCos` partial `|K`: Original `rho = +0.2020, p = 0.1510` → Corrected `rho = -0.0734, p = 0.6049`. (3) `MaxEuc` unadjusted: Original `rho = +0.3268, p = 0.0169` → Corrected `rho = +0.3211, p = 0.0191`. (4) `MaxEuc` partial `|K`: Original `rho = +0.2379, p = 0.0895` → Corrected `rho = +0.2086, p = 0.1378`. Author-pipeline permutation (`(exceed+1)/(B+1)`): Cos `p = 0.0697`, Euc `p = 0.0896`. Author-pipeline 5-fold tuning-CV (`GridSearchCV.best_score_`): Base `0.6792`, +MIRV `0.7708`, +MIRV+REC `0.7500`, +K `0.7208`.
