# Exaggerated false positives by popular differential expression methods when analyzing human population samples

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Li et al., Genome Biology (2022) · Negative Control
- **Published:** Genome Biology (2022)
- **DOI:** [10.1186/s13059-022-02648-4](https://doi.org/10.1186/s13059-022-02648-4)
- **Full Text:** [PMC8922736](https://pmc.ncbi.nlm.nih.gov/articles/PMC8922736/)
- **Audit Date:** 2026-12-27
- **PDF Brief:** [case_09_audit_brief.pdf](./case_09_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Author Pipeline Defects** | `4 / 4 Verified` | NOISeq -s=l bug (L286), DESeq2 no filterByExpr, edgeR no robust=TRUE, 1st-3rd mismatch |
| **Unmodeled TCGA Pairing** | `401 / 401 (100%)` | All 6 staged TCGA cohorts (N=802) are exact tumor-normal donor pairs analyzed unpaired |
| **Heteroskedastic NB Null** | `73.1%–100% FP` | Wilcoxon BH<0.05 at n=50–200 vs. 1.5%–0.0% Welch raw; 58%–76% non-DEGs var ratio >2× |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*Genome Biology*, 2022, `PMC8922736`), which argues that DESeq2 and edgeR suffer exaggerated false positives on large human RNA-seq cohorts and recommends the Wilcoxon rank-sum test instead. Direct auditing of the staged TCGA matrices and `xihuimeijing/DEGs_Analysis_FDR` scripts confirms Wilcoxon's permutation FDR control while exposing four pipeline defects and key statistical fragilities (note: `GSE91061` and `GTEx` were outside the staged local inputs).
>
> - **Layer 1 (Plain English):** Separates what holds (Wilcoxon permutation FDR = 0.0 on balanced TCGA shuffles) from four verified script bugs, 100% unmodeled donor pairing across 401 TCGA pairs, and Wilcoxon's 73%–100% false-positive rate under unequal tumor-normal variance.
> - **Layer 2 (Methodological Walkthrough):** Line-level script audit, TCGA pairing & permutation checks, and heteroskedastic Negative Binomial stress tests.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_09/reproduce_audit.py` (`audit_metrics.json`) on `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Li et al. (2022) argued that standard parametric RNA-seq tools (DESeq2, edgeR) produce severe false positives on large human cohorts and recommended switching to the non-parametric Wilcoxon rank-sum test. Auditing the authors' public GitHub repository (`xihuimeijing/DEGs_Analysis_FDR`) and staged Zenodo TCGA matrices (`6326786`) confirms Wilcoxon's balanced-permutation FDR control—but uncovers four concrete code/design defects that make the paper's broad comparative claims **fragile** (see Figure 1).

Four verified findings on the staged TCGA matrices and author scripts define the scope of fragility:

1. **What holds (balanced-permutation FDR control):** On staged TCGA-LIHC (100 samples) and TCGA-LUAD (114 samples), Wilcoxon rank-sum cleanly yields **0.0 mean false positives** under balanced IQR and random permutations at BH < 0.01 (and 0.060 across 200 permutations on the 100-gene example matrix at BH < 0.05).
2. **Four verified pipeline defects in the author scripts:** Line-level inspection confirms (i) a copy-paste bug in `dataProcessing.sh` (line 286) passing `-s=l` instead of `-s=n` for TCGA NOISeq, (ii) asymmetric pre-filtering omitting `filterByExpr` in DESeq2, (iii) omitting `robust=TRUE` in edgeR, and (iv) a repository mismatch between `1st-3rd` quartile and `1000Perm` plot files.
3. **100% unmodeled donor pairing & extreme-overlap permutation leakage:** Across all 6 staged TCGA cohorts (802 samples), **100% (401 of 401)** are matched tumor-normal donor pairs yet are analyzed unpaired. Under extreme-overlap TCGA-LUAD permutations, true signal leaks into Wilcoxon (mean 9.6 FP, max 144).
4. **Wilcoxon fails severely under unequal group variance (heteroskedasticity):** In real TCGA data, **75.5%** of LIHC and **58.1%** of LUAD non-DEGs have tumor-normal variance ratios > 2×. Under an equal-mean heteroskedastic Negative Binomial null, Wilcoxon rejects at **73.1%** (n = 50/group) and **100.0%** (n = 200/group), versus 1.5% and 0.0% for Welch's t-test on raw counts.

### Figure 1 · Plain-English Summary: Wilcoxon Fails Under Unequal Tumor-Normal Variance

![Figure 1 · Plain-English Summary: Wilcoxon Fails Under Unequal Tumor-Normal Variance](./figures/fig1_layer1_plain_english.png)

*While Wilcoxon controls permutation FDR under balanced shuffles, 58%–76% of TCGA non-DEGs have >2× tumor-normal variance ratios—where Wilcoxon rejects equal-mean heteroskedastic Negative Binomial nulls at 73.1% (n=50) to 100.0% (n=200), vs. 1.5% for Welch t-test.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated' (With Scope Disclosure)**
>
> The automated pipeline verdict is **Fragile** because Wilcoxon's balanced-permutation FDR control genuinely reproduces on the staged TCGA cohorts, while the broad comparative indictment of DESeq2/edgeR is weakened by four verified author-script bugs, 100% unmodeled TCGA donor pairing, and Wilcoxon's 73%–100% false-positive rate under realistic tumor-normal heteroskedasticity. *Scope note:* `GSE91061` immunotherapy and `GTEx` matrices were outside the staged local inputs, and Negative Binomial checks used a Python method-of-moments proxy rather than R's DESeq2/edgeR.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_09/reproduce_audit.py` (`audit_metrics.json`) on `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786` (`permuted datasets_TCGA.zip`; see Figure 2).

| Audit Check | Input / Scope | Observed Result | Control / Stress Test | Status |
| --- | --- | --- | --- | --- |
| **Wilcoxon Balanced Permutations** | TCGA-LIHC (N=100), LUAD (N=114) | IQR & random mean FP = **0.0** (BH<0.01) | 100-gene example (200 perms): **0.060** (BH<0.05) | Holds |
| **Author Script Code Audit** | `xihuimeijing/DEGs_Analysis_FDR` | **4 / 4 defects** verified (`dataProcessing.sh:286` `-s=l`) | No `filterByExpr` (DESeq2), no `robust=TRUE` (edgeR), `1st-3rd` mismatch | Fragile |
| **TCGA Donor Pairing Audit** | 6 staged TCGA cohorts (N=802) | **401 / 401 (100%)** exact tumor-normal donor pairs | Analyzed unpaired; LUAD extreme-overlap Wilc mean FP = **9.6** (max 144) | Fragile |
| **Heteroskedastic NB Null** | Equal-mean μ=100, disp 0.2 vs 2.0 | Wilcoxon BH<0.05: **73.1%** (n=50), **100.0%** (n=200) | Welch raw t-test: **1.5%** (n=50), **0.0%** (n=200) | Fragile |
| **Real TCGA Variance Ratio > 2×** | Non-Welch-DEGs (LIHC & LUAD) | LIHC **75.5%**, LUAD **58.1%** have var ratio > 2× | Confirms heteroskedasticity is pervasive in TCGA | Fragile |

### Figure 2 · TCGA Permutation Leakage, 100% Unmodeled Donor Pairing & Heteroskedastic Nulls

![Figure 2 · TCGA Permutation Leakage, 100% Unmodeled Donor Pairing & Heteroskedastic Nulls](./figures/fig2_layer2_perm_and_pairing.png)

*Left: Wilcoxon gives 0.0 mean FP on balanced IQR/random shuffles, but leaks 9.6 mean FP (max 144) under extreme-overlap TCGA-LUAD permutations. Right: All 6 staged TCGA cohorts (N=802) are 100% matched donor pairs analyzed unpaired alongside 4 verified script bugs.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_09/reproduce_audit.py` (`audit_metrics.json`) using `xihuimeijing/DEGs_Analysis_FDR` and Zenodo `6326786` in `data/case_09/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_09/reproduce_audit.py` → `audit_metrics.json`)
- **Code Audit (`code_defects_count = 4`):** `noiseq_-s=l_bug = True` (`dataProcessing.sh` line 286), `deseq2_no_filterByExpr = True`, `edger_no_robust = True`, `perm_1st3rd_vs_1000Perm_mismatch = True`.
- **TCGA Pairing & Permutations:** 6 staged TCGA cohorts (`tcga_6cohort_total_samples = 802`, `401` exact donor pairs, `tcga_6cohort_prop_paired = 1.0`). Balanced IQR/random permutations: Wilcoxon mean FP = 0.0, NB-Log proxy mean FP = 0.0. Example 100-gene matrix (200 perms, BH < 0.05): Wilcoxon mean FP = 0.060. Extreme-overlap TCGA-LUAD permutations: Wilcoxon mean FP = 9.6 (max 144); paired flip NB-Log mean FP = 2.1.
- **Heteroskedasticity & NB Null:** Non-DEG variance ratio > 2×: TCGA-LIHC = 0.7555 (75.5%), TCGA-LUAD = 0.5805 (58.1%). Equal-mean heteroskedastic NB null (μ = 100, dispersion 0.2 vs. 2.0, BH < 0.05): n = 50/group Wilcoxon = 0.731 vs. Welch raw = 0.015; n = 200/group Wilcoxon = 1.000 vs. Welch raw = 0.000.
