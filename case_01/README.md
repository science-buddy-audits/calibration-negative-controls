# Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer

**Independent Audit Brief · `CASE_01`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Wirbel et al., Nature Medicine (2019) · Negative Control
- **Published:** Nature Medicine (2019)
- **DOI:** [10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6)
- **Full Text:** [PMC7984229](https://pmc.ncbi.nlm.nih.gov/articles/PMC7984229/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_01_audit_brief.pdf](./case_01_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_01
uv run python case_01/reproduce_audit.py
uv run python case_01/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Core CRC Markers** | `29 / 29 Hold` | FDR < 1e-5 across 849 species; 29/29 survive CLR+covariate OLS (N=567) |
| **LOSO & External AUROC** | `0.839 / 0.802` | 5-study LOSO (n=575) & 3 unseen cohorts (n=193) vs. 0.743 single-study |
| **External Control FPR** | `18.8% → 9.1%` | Multi-study pooling halves external control FPR (n=409); KEGG LOSO = 0.834 |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Wirbel et al.* (*Nature Medicine*, 2019, `PMC7984229`), a landmark 8-cohort international fecal metagenomics meta-analysis of colorectal cancer (N = 768) included in our preregistered negative-control calibration batch.
>
> - **Layer 1 (Plain English):** Independent replication on the original 8-country dataset confirms that all 29 core CRC species, leave-one-country-out classifiers (AUROC 0.839), unseen-country external validation (0.802), and specificity gains hold cleanly.
> - **Layer 2 (Methodological Walkthrough):** Per-cohort LOSO and external validation performance across all 8 studies, CLR covariate-adjusted OLS robustness, KEGG functional models, and baiF qPCR checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_01/reproduce_audit.py` (`audit_metrics.json`) on the official Zenodo `crc_meta` release.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Unlike TCGA tumor-tissue microbiome papers that fail when tested on unseen hospitals, Wirbel et al. (2019) pooled fecal shotgun metagenomes from 768 participants across 8 independent international cohorts (575 discovery across France, Austria, China, the US, and Germany; 193 external validation across two Italian cohorts and Japan). Independent offline replication confirms that every major scientific claim holds (see Figure 1).

Four independent checks on the original 8-study dataset confirm the robustness of the paper's findings:

1. **All 29 core colorectal cancer species survive strict covariate adjustment:** Screening 849 filtered bacterial species reproduces the exact 29 core CRC markers (28 enriched, 1 depleted at FDR < 10⁻⁵). All 29 of 29 remain significant with identical direction after centered log-ratio (CLR) transformation and covariate adjustment (N = 567), and all 29 hold even when the largest cohort (Germany) is dropped entirely.
2. **Diagnostic accuracy transfers cleanly across countries and unseen cohorts:** Leave-one-country-out cross-validation achieves a mean AUROC of **0.839** (ranging from 0.734 in the US to 0.925 in Germany), outperforming single-study transfer (0.743) by +0.096. On the three completely unseen external cohorts (IT1, IT2, JP; 193 patients), the pooled model maintains **0.802** AUROC, and functional KEGG gene profiles independently achieve **0.834**.
3. **Multi-study training cuts false positives in half:** Pooling training cohorts reduces the false-positive rate on 409 external healthy controls from **18.8% down to 9.1%**, and lowers cross-disease false positives across 310 non-CRC patients from 26.3% to 20.5%.
4. **Secondary qPCR and anatomical associations replicate:** Independent DNA qPCR validation of the bile-acid gene *baiF* replicates (N = 47, AUROC = 0.782, two-sided p = 0.0011), and tumor-location/sex associations replicate (*Porphyromonas* in rectum OR = 2.51, p = 0.0011).

### Figure 1 · Plain-English Summary: Cross-Country CRC Signatures Replicate Cleanly

![Figure 1 · Plain-English Summary: Cross-Country CRC Signatures Replicate Cleanly](./figures/fig1_layer1_plain_english.png)

*Multi-study leave-one-country-out models achieve mean AUROC 0.839 (species) and 0.834 (KEGG) across 5 discovery cohorts and 0.802 across 3 completely unseen external cohorts (IT1, IT2, JP), beating single-study transfer (0.743).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because every primary empirical claim—29/29 core CRC species, leave-one-country-out generalization (AUROC 0.839), unseen 3-country external validation (0.802), KEGG functional transfer (0.834), and reduced external false-positive rates—reproduces directly on the original 768-sample multi-cohort dataset and survives CLR covariate adjustment and cohort-drop stress tests.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_01/reproduce_audit.py` (`audit_metrics.json`) on the official Zenodo `crc_meta` species, KEGG, and metadata matrices (see Figure 2).

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **Core CRC Taxa (FDR < 10⁻⁵)** | 5 discovery cohorts (N=575, 849 species) | **29 core species** (28 enr., 1 depl.); 87 at FDR<0.005 | CLR+Cov OLS (N=567): **29/29**; No-DE (N=455): **29/29** | Holds |
| **Species LASSO LOSO** | Leave-one-study-out (5 cohorts) | Mean **AUROC = 0.8392** (0.734–0.925) | Beats single-study transfer (**0.7428**, +0.0964) | Holds |
| **3-Cohort External Validation** | IT1, IT2, JP (N=193, 0 dup IDs) | Mean **AUROC = 0.8021** (0.809 / 0.777 / 0.821) | Early stage **0.805** vs. Late **0.873** (p=0.048) | Holds |
| **Cross-Disease Specificity** | Ext. controls (409) & non-CRC (310) | Control FPR **18.8% → 9.1%**; Disease **26.3% → 20.5%** | CD AUROC 0.684; CN-T2D 0.611 | Holds |
| **KEGG Functional LOSO** | 7,955 KEGG KOs (N=575) | Mean **AUROC = 0.8336** (0.803–0.870) | Matches species-level accuracy | Holds |
| **qPCR baiF & CMH Clusters** | DE qPCR (N=47) & CMH (N=268–285) | gDNA **AUROC = 0.7815** (p=0.0011); Rectum OR **2.51** | 16S-adjusted OLS p=0.0101; RNA censored 17/47 (p=0.10) | Holds |

### Figure 2 · Per-Cohort AUROC Across 8 Countries & Cross-Disease Specificity

![Figure 2 · Per-Cohort AUROC Across 8 Countries & Cross-Disease Specificity](./figures/fig2_layer2_per_cohort_and_specificity.png)

*Left: Every discovery (LOSO) and external validation cohort achieves strong CRC discrimination (0.734–0.925). Right: Pooling training studies cuts external control FPR from 18.8% to 9.1% and non-CRC disease FPR from 26.3% to 20.5%.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_01/reproduce_audit.py` (`audit_metrics.json`) using `meta_all.tsv`, `species_profiles_g2_l75_motus2.0.0.tsv`, `KEGG_profiles_crc_meta.tsv`, and `zellerlab/crc_meta` in `data/case_01/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_01/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort Integrity:** 8 studies, N = 768 total (575 discovery, 193 external validation), 0 cross-study duplicate sample IDs.
- **Taxonomic Markers:** 849 filtered species (`max >= 1e-3` in >= 3 studies); 87 markers at blocked-Wilcoxon BH-FDR < 0.005; 29 core markers at FDR < 1e-5; 29/29 significant and same-sign under CLR + covariate OLS (N = 567) and under German-cohort exclusion (N = 455).
- **Species LASSO LOSO & External Validation:** Discovery LOSO mean AUROC = 0.8392 (`FR-CRC` 0.8157, `AT-CRC` 0.8585, `CN-CRC` 0.8624, `US-CRC` 0.7341, `DE-CRC` 0.9253) vs. study-to-study transfer 0.7428; External validation mean AUROC = 0.8021 (`IT-CRC` 0.8089, `IT-CRC-2` 0.7768, `JP-CRC` 0.8206); Early stage 0.8054 vs. Late stage 0.8732 (p = 0.04803).
- **Specificity, Functional & qPCR:** External control FPR 0.1883 (single) → 0.0905 (LOSO); External disease FPR 0.2632 → 0.2052; KEGG LOSO mean AUROC = 0.8336 across 7,955 KOs; gDNA *baiF* ΔCt AUROC = 0.7815 (two-sided p = 0.001115, 16S-adjusted OLS p = 0.01011); CMH *Porphyromonas* Rectum OR = 2.514 (p = 0.001132), *Clostridiales* Female OR = 1.749 (p = 0.02687).
