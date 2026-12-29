# Exaggerated false positives by popular differential expression methods when analyzing human population samples

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Li et al., Genome Biology (2022) · Negative Control
- **Published:** Genome Biology (2022)
- **DOI:** [10.1186/s13059-022-02648-4](https://doi.org/10.1186/s13059-022-02648-4)
- **Full Text:** [PMC8922736](https://pmc.ncbi.nlm.nih.gov/articles/PMC8922736/)
- **Audit Date:** 2026-12-28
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
| **Author Script Taxonomy** | `1 Confirmed Discrepancy` | TCGA real-data NOISeq -s=l (L286 vs -s=n L308); +1 choice, +1 sensitivity, +1 provenance |
| **Unmodeled TCGA Pairing** | `401 / 401 (100%)` | 802 samples (401 tumor + 401 matched normal) noted paired in paper, analyzed unpaired |
| **Estimand Sensitivity** | `73.1%–100.0%` | Equal-mean NB rank prob 0.658 (n=50–200) vs 0.0% exchangeable-null family FDR (20 fam) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*Genome Biology*, 2022, `PMC8922736`), which argues that DESeq2 and edgeR suffer exaggerated false positives on large human RNA-seq cohorts and recommends the Wilcoxon rank-sum test instead. Direct auditing of the staged TCGA matrices and `xihuimeijing/DEGs_Analysis_FDR` scripts confirms Wilcoxon's exchangeable-null FDR control while separating a single confirmed implementation discrepancy from methodological choices, unmodeled donor pairing, and estimand sensitivity (note: `GSE91061` and `GTEx` were outside the staged local inputs, and parametric checks used a Python NB-Log proxy rather than R Bioconductor DESeq2/edgeR).
>
> - **Layer 1 (Plain English):** Separates what holds (0.0 mean FP on balanced TCGA permutations and 0.0% family empirical FDR across 20 exchangeable NB null families) from 1 confirmed TCGA NOISeq dispatch discrepancy, 100% unmodeled donor pairing across 401 pairs, and Wilcoxon's 73.1%–100.0% rejection under an equal-mean unequal-dispersion estimand-sensitivity stress test.
> - **Layer 2 (Methodological Walkthrough):** Evidence-based script taxonomy, TCGA donor-pairing & permutation strata, exchangeable null vs. estimand-sensitivity stress test, and exploratory log2-CPM variance-ratio context.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_09/reproduce_audit.py` (`audit_metrics.json`) on `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Li et al. (2022) argued that standard parametric RNA-seq tools (DESeq2, edgeR) produce severe false positives on large human cohorts and recommended switching to the non-parametric Wilcoxon rank-sum test. Auditing the authors' public GitHub repository (`xihuimeijing/DEGs_Analysis_FDR`) and staged Zenodo TCGA matrices (`6326786`) confirms Wilcoxon's FDR control under exchangeable nulls—while identifying concrete scope, design, and estimand qualifications that make the paper's broad comparative recommendation **fragile** (see Figure 1).

Four verified findings on the staged TCGA matrices, synthetic benchmarks, and author scripts define the scope of fragility:

1. **What holds (exchangeable-null FDR control):** On staged TCGA-LIHC (100 samples) and TCGA-LUAD (114 samples), Wilcoxon rank-sum yields **0.0 mean false positives** under balanced IQR and random permutations at BH < 0.01 (and **0.060** across 200 permutations on the 100-gene example matrix at BH < 0.05). Under a matched-distribution exchangeable Negative Binomial null control (`NB(μ=100, size=1.0)` in both groups; **20 independent families × 1,000 genes**, n = 50/group), Wilcoxon achieves **0.0%** per-gene rejection and **0.0%** family-level empirical FDR (`0/20` families with any BH < 0.05 discovery).
2. **Evidence-based author-script taxonomy (1 confirmed discrepancy, not 4 bugs):** Line-level inspection of `xihuimeijing/DEGs_Analysis_FDR` distinguishes four separate categories: (i) **1 confirmed implementation discrepancy**—`dataProcessing.sh` line 286 passes `-s=l` (limma-voom) instead of `-s=n` (NOISeq) for the TCGA real-data NOISeq call, whereas line 308 (TCGA permutations) and GSE91061/GTEx calls correctly pass `-s=n`; (ii) **1 documented methodological choice**—running DESeq2 without `filterByExpr`, consistent with the manuscript Methods; (iii) **1 sensitivity concern**—running edgeR without `robust=TRUE` despite the paper's outlier diagnosis; and (iv) **1 unresolved provenance inconsistency**—`figure1Plots.R` references `1st-3rd` files whereas `scripts_plot/` references `1000Perm` files without resolving which generated the published figures.
3. **100% unmodeled donor pairing & extreme-overlap permutation leakage:** Although the manuscript explicitly notes that the six TCGA cancer types have paired normal tissues, all 6 staged TCGA cohorts (**802 samples = 401 tumor + 401 matched normal from 401 / 401 exact donor pairs, 100%**) are analyzed unpaired with unrestricted permutations. Under top-15 extreme-overlap TCGA-LUAD permutations, true tumor-normal signal leaks into Wilcoxon (**9.6 mean FP**); under within-patient paired sign-flips, a Python method-of-moments NB-Log proxy yields **2.1 mean FP** vs. 0.0 on balanced shuffles (distinct from R Bioconductor DESeq2/edgeR re-execution).
4. **Estimand sensitivity under unequal dispersion (not exchangeable-null Type I error):** When two groups share an identical mean (`μ = 100`) but differ in dispersion (`size = 5.0 [disp 0.2]` vs. `size = 0.5 [disp 2.0]`), the exact tie-adjusted rank probability `P(X > Y) + 0.5·P(X == Y)` is **0.657953** (far from 0.5). In 1 simulated family of 1,000 genes per setting, Wilcoxon rejects **73.1%** (n = 50/group) and **100.0%** (n = 200/group) at BH < 0.05 versus **1.5%** and **0.0%** for Welch's t-test on raw counts. This reflects Wilcoxon's stochastic-equality estimand (which the authors note in their Discussion) rather than exchangeable-null Type I error. As exploratory context only, **75.5%** (TCGA-LIHC) and **58.1%** (TCGA-LUAD) of genes not rejected by Welch's t-test on log2-CPM (BH ≥ 0.05) exhibit > 2× log2-CPM variance ratios; this exploratory check does not establish which genes are true non-DEGs or prove a synthetic raw-count NB model.

### Figure 1 · Plain-English Summary: Exchangeable-Null FDR Control vs. Unequal-Dispersion Estimand Sensitivity

![Figure 1 · Plain-English Summary: Exchangeable-Null FDR Control vs. Unequal-Dispersion Estimand Sensitivity](./figures/fig1_layer1_plain_english.png)

*Under a matched-distribution exchangeable NB null (20 independent families × 1,000 genes, rank probability 0.500), Wilcoxon controls family empirical FDR at 0.0%. Under an equal-mean unequal-dispersion NB estimand-sensitivity stress test (disp 0.2 vs 2.0, exact tie-adjusted rank probability 0.658), Wilcoxon rejects 73.1% (n=50) to 100.0% (n=200) of genes at BH<0.05 vs. 1.5% for Welch's raw t-test—reflecting stochastic-equality vs. mean-equality estimands rather than exchangeable-null Type I error.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated' (With Scope Disclosure)**
>
> The study-level verdict is **Fragile** because Wilcoxon's exchangeable-null FDR control genuinely reproduces on balanced TCGA permutations (0.0 mean FP) and matched-distribution NB null controls (0.0% family FDR across 20 families), while the broad comparative indictment of parametric DEG tools is weakened by unstaged headline cohorts (`GSE91061` and `GTEx`), 1 confirmed TCGA real-data NOISeq `-s=l` dispatch discrepancy plus unresolved plot provenance and edgeR `robust=TRUE` sensitivity, 100% unmodeled TCGA donor pairing across 401 pairs, and estimand sensitivity under unequal dispersion. *Scope note:* `GSE91061` and `GTEx` matrices were outside the staged local inputs, and Negative Binomial checks used a Python method-of-moments proxy rather than R Bioconductor DESeq2/edgeR.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_09/reproduce_audit.py` (`audit_metrics.json`) on `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786` (`permuted_datasets_TCGA.zip`; see Figure 2).

| Audit Check | Input / Scope | Observed Result | Control / Comparison | Status |
| --- | --- | --- | --- | --- |
| **Wilcoxon Balanced Permutations** | TCGA-LIHC (N=100), LUAD (N=114) | IQR & random mean FP = **0.0** (BH<0.01) | 100-gene example (200 perms): **0.060** (BH<0.05) | Holds |
| **Exchangeable NB Null Control** | 20 independent families × 1,000 genes (n=50/grp) | Wilcoxon per-gene rej = **0.0%**, family FDR = **0.0%** (0/20) | Identical NB(μ=100, size=1.0), rank prob = **0.500**; Welch raw = **0.0%** | Holds |
| **Estimand-Sensitivity Stress Test** | 1 family × 1,000 genes; NB(μ=100, disp 0.2 vs 2.0) | Wilcoxon BH<0.05: **73.1%** (n=50), **100.0%** (n=200) | Tie-adj rank prob = **0.657953** (≠0.5); Welch raw: **1.5%** (n=50), **0.0%** (n=200) | Fragile |
| **TCGA Donor Pairing & Leakage** | 6 staged TCGA cohorts (802 samples = 401 tumor + 401 normal) | **401 / 401 (100%)** exact donor pairs analyzed unpaired | LUAD extreme-overlap Wilc = **9.6** FP; paired-flip Python NB-Log proxy = **2.1** FP | Fragile |
| **Author-Script Taxonomy (4 checks)** | `xihuimeijing/DEGs_Analysis_FDR` | **1 Confirmed** discrepancy (`dataProcessing.sh:286` NOISeq `-s=l` vs L308 `-s=n`) | 1 choice (DESeq2 no `filterByExpr`), 1 sensitivity (edgeR no `robust=TRUE`), 1 provenance (`1st-3rd` vs `1000Perm`) | Fragile |
| **Exploratory TCGA Variance Ratios** | Welch-nonsignificant log2-CPM genes (BH≥0.05) | LIHC **75.5%**, LUAD **58.1%** have log2-CPM var ratio > 2× | Exploratory heterogeneity only; does not identify true non-DEGs or prove raw-count NB model | Context |

### Figure 2 · TCGA Permutation Leakage & Evidence-Based Author-Script Taxonomy

![Figure 2 · TCGA Permutation Leakage & Evidence-Based Author-Script Taxonomy](./figures/fig2_layer2_perm_and_pairing.png)

*Left: Wilcoxon yields 0.00 mean FP on balanced TCGA IQR/random shuffles, but leaks 9.60 mean FP on top-15 extreme-overlap TCGA-LUAD permutations; within-patient paired sign-flips give 2.10 mean FP for a Python MOM NB-Log proxy (distinct from R DESeq2/edgeR). Right: Evidence-based classification of 4 audited script checks distinguishes 1 confirmed TCGA real-data NOISeq -s=l discrepancy (L286 vs. -s=n at L308) from 1 documented methodological choice, 1 sensitivity concern, and 1 unresolved plot-filename provenance inconsistency.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_09/reproduce_audit.py` (`audit_metrics.json`) using `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786` in `data/case_09/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_09/reproduce_audit.py` → `audit_metrics.json`)
- **Author-Script Taxonomy (4 audited checks):** `confirmed_implementation_discrepancy_count = 1` (`noiseq_tcga_real_s_l_discrepancy = True`: `dataProcessing.sh` L286 uses `-s=l` for TCGA real-data NOISeq output whereas L308 uses `-s=n` for TCGA permutations), `methodological_choice_count = 1` (`deseq2_no_filter_by_expr_choice = True`, consistent with manuscript Methods), `sensitivity_concern_count = 1` (`edger_no_robust_sensitivity = True`), `unresolved_provenance_inconsistency_count = 1` (`perm_1st3rd_vs_1000perm_provenance = True`).
- **TCGA Pairing & Permutations:** 6 staged TCGA cohorts (`tcga_6cohort_total_samples = 802`: 401 tumor + 401 matched normal samples from `tcga_6cohort_paired_donors = 401`, `tcga_6cohort_prop_paired = 1.0`). Balanced IQR/random permutations: Wilcoxon mean FP = `0.0`, Python MOM NB-Log proxy mean FP = `0.0` (distinct from R Bioconductor DESeq2/edgeR). Example 100-gene matrix (200 perms, BH < 0.05): Wilcoxon mean FP = `0.060`. Extreme-overlap TCGA-LUAD permutations: Wilcoxon mean FP = `9.6`; within-patient paired sign-flip Python NB-Log proxy mean FP = `2.1`.
- **Exchangeable Null Control vs. Estimand-Sensitivity Stress Test:** Matched-distribution exchangeable null (`NB(μ=100, size=1.0)` vs. `NB(μ=100, size=1.0)`, `exch_nb_n_independent_families = 20`, `exch_nb_n_genes_per_family = 1000`, n = 50/group, seed = 109): Wilcoxon per-gene rejection = `0.0`, family-level empirical FDR `mean(any_BH_discovery)` = `0.0` (Welch raw: `0.0` / `0.0`). Equal-mean unequal-dispersion estimand-sensitivity stress test (`NB(μ=100, size=5.0 [disp=0.2])` vs. `NB(μ=100, size=0.5 [disp=2.0])`, `het_nb_n_independent_families = 1`, `het_nb_n_genes_per_family = 1000`, seed = 42): exact tie-adjusted rank probability `het_nb_tie_adj_rank_prob = 0.657953`; BH < 0.05 rejection proportions at n = 50/group: Wilcoxon = `0.731` vs. Welch raw = `0.015`; at n = 200/group: Wilcoxon = `1.000` vs. Welch raw = `0.000`.
- **Exploratory TCGA Log2-CPM Variance Ratios:** Among genes with Welch log2-CPM BH ≥ 0.05, `lihc_welch_nonsig_lcpm_var_ratio_gt2 = 0.755485` (75.5%) and `luad_welch_nonsig_lcpm_var_ratio_gt2 = 0.580528` (58.1%).
