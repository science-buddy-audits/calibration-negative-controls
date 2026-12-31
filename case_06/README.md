# Host variables confound gut microbiota studies of human disease

**Independent Audit Brief · `CASE_06`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Vujkovic-Cvijin et al., Nature (2020) · Negative Control
- **Published:** Nature (2020)
- **DOI:** [10.1038/s41586-020-2881-9](https://doi.org/10.1038/s41586-020-2881-9)
- **Full Text:** [PMC7677204](https://pmc.ncbi.nlm.nih.gov/articles/PMC7677204/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Diseases Attenuated** | `15 / 18 (83.3%)` | Q-weighted, uniform & Mahalanobis matching (N=4,324; paper: 13/19) |
| **Table S4B Concordance** | `r = 0.895 / 0.894` | Unmatched & matched Canberra F vs. Supplementary Table 4B (18 diseases) |
| **T2D vs. Persistent IBD** | `F: 1.79 → 1.37 / 1.77` | T2D attenuates (p=0.006); IBD persists (p=0.002) |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Vujkovic-Cvijin et al.* (*Nature*, 2020, `PMC7677204`), which uses the American Gut Project (N = 4,324 complete-case subjects) to show that host covariates (BMI, age, sex, alcohol, bowel movement quality) systematically confound gut microbiome disease studies.
>
> - **Layer 1 (Plain English):** Independent replication confirms that confounder matching reduces microbiome disease effect sizes across 83.3% of testable diseases (15/18), reproduces T2D attenuation vs. persistent IBD signal, and confirms independent alcohol associations.
> - **Layer 2 (Methodological Walkthrough):** Exact 18-disease matching robustness (Q-weighted, uniform, Mahalanobis), Table S4B correlations, and Aitchison marginal PERMANOVA checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_06/reproduce_audit.py` (`audit_metrics.json`) on `ivanvujkc/AGP_confounders`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Vujkovic-Cvijin et al. (2020) showed that everyday host characteristics—such as body mass index, age, sex, bowel movement quality, and alcohol intake—can create spurious microbiome–disease links unless cases and controls are matched on those covariates. Independent replication on the original 4,324-subject American Gut Project dataset confirms every core conclusion (see Figure 1).

Four independent checks on the original dataset confirm the paper's findings:

1. **Confounder matching consistently reduces disease effect sizes:** Matching cases and controls using the authors' Q-weighted algorithm lowers Canberra PERMANOVA F-statistics in **15 of 18 testable diseases (83.3%)**, closely matching and exceeding the paper's 13 of 19. Uniform-weight matching (15/18, 83.3%) and Mahalanobis matching (15/18, 83.3%) yield the exact same attenuation rate.
2. **Strong numerical agreement with the published supplementary tables:** Across all 18 diseases, our independently computed unmatched and matched F-statistics correlate at **r = 0.895** and **r = 0.894** with Supplementary Table 4B.
3. **Type 2 diabetes attenuates sharply while IBD remains strong:** Matching reduces the Type 2 diabetes microbiome F-statistic from 1.79 down to 1.37 (p = 0.006), whereas inflammatory bowel disease retains a strong matched signal (F = 1.77, p = 0.002).
4. **Alcohol and batch effects hold under full covariate adjustment:** Alcohol frequency remains significantly associated with Shannon diversity (β = +0.032, p = 1.5 × 10⁻⁵, N = 4,324) and beta-diversity (USA alcohol 4 vs. 0 F = 1.84, p = 0.002) even after controlling for host covariates, country, and sequencing accession.

### Figure 1 · Plain-English Summary: Confounder Matching Attenuates 83% of Diseases

![Figure 1 · Plain-English Summary: Confounder Matching Attenuates 83% of Diseases](./figures/fig1_layer1_plain_english.png)

*Across 4,324 American Gut Project participants, matching on host variables reduces microbiome PERMANOVA F-statistics in 15/18 testable diseases (83.3%) under Q-weighted, uniform, and Mahalanobis matching (paper benchmark: 13/19).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because the core confounder-matching attenuation replicates on the original 4,324-subject AGP dataset (15/18 across Q-weighted, uniform, and Mahalanobis matching; r = 0.895 / 0.894 vs. Table S4B) and survives alternative distance metrics (Aitchison marginal PERMANOVA) and covariate-adjusted alcohol/batch checks.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_06/reproduce_audit.py` (`audit_metrics.json`) on `ivanvujkc/AGP_confounders` (see Figure 2).

| Check / Model | Design / Cohort | Audit Result | Sensitivity / Benchmark | Status |
| --- | --- | --- | --- | --- |
| **18-Disease Q-Weighted Matching** | AGP complete-case (N=4,324) | **15 / 18 (83.3%)** reduced | Paper: 13/19; r_Fu **0.895**, r_Fm **0.894** vs. Table S4B | Holds |
| **Alternative Matching Schemes** | 18 testable diseases | Uniform **15 / 18 (83.3%)** | Mahalanobis **15 / 18 (83.3%)** | Holds |
| **T2D vs. IBD Canberra PERMANOVA** | Matched cohorts | T2D Fu **1.792 → Fm 1.374** (p=0.006) | IBD Fm **1.773** (p=0.002) | Holds |
| **Alcohol & Sequencing Batch** | OLS (N=4,324) & PERMANOVA | Shannon β = **+0.0324** (p=1.5×10⁻⁵) | USA Alc F = **1.835** (p=0.002); Batch F = **3.478** | Holds |
| **Aitchison Marginal PERMANOVA** | Full-core sensitivity (N=2,943) | Depression ratio **0.918** | Thyroid ratio **0.461** | Holds |

### Figure 2 · T2D Attenuation vs. Persistent IBD & Table S4B Replication

![Figure 2 · T2D Attenuation vs. Persistent IBD & Table S4B Replication](./figures/fig2_layer2_t2d_ibd_and_corr.png)

*Left: Matching attenuates T2D Canberra F from 1.79 to 1.37 (p=0.006), while IBD (F=1.77, p=0.002) and alcohol consumption (F=1.84, p=0.002) remain strong. Right: Unmatched and matched F-statistics correlate at r=0.895 and r=0.894 with Supplementary Table 4B.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_06/reproduce_audit.py` (`audit_metrics.json`) using `ivanvujkc/AGP_confounders` in `data/case_06/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_06/reproduce_audit.py` → `audit_metrics.json`)
- **Matching Across 18 Testable Diseases (N = 4,324 complete-case subjects):** Q-weighted reduced 15/18 (0.8333); Uniform reduced 15/18 (0.8333); Mahalanobis reduced 15/18 (0.8333). Correlation with Supplementary Table 4B: `r_fu` = 0.8949, `r_fm` = 0.8944 (minor stochastic tie-breaker variation under alternative tie-breaking: 14/18, `r_fm` = 0.930).
- **T2D, IBD & Alcohol:** T2D Canberra F drops 1.7922 → 1.3737 (p = 0.006); IBD matched F = 1.7732 (p = 0.002); Alcohol Shannon OLS β = +0.03236 (p = 1.52 × 10⁻⁵), USA alcohol 4 vs. 0 F = 1.8353 (p = 0.002), USA sequencing-accession proxy F = 3.4778 (p = 0.0033).
- **LOO/SV Confounding & LMM:** T2D–Alcohol SV = 0.8903, Migraine–BMQ LOO = 0.0952, ASD–BMQ LOO = 0.000; Supplementary Table 5 BH q < 0.05 counts `[5, 2, 0]`, independent draw `[0, 0, 0]`; Aitchison marginal PERMANOVA ratios: Depression 0.9182, Thyroid 0.4607.
