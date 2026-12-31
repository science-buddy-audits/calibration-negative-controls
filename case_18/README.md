# The case for using mapped exonic non-duplicate reads when reporting RNA-sequencing depth: examples from pediatric cancer datasets

**Independent Audit Brief · `CASE_18`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Beale et al., GigaScience (2021) · Negative Control (Wave 2)
- **Published:** GigaScience (2021)
- **DOI:** [10.1093/gigascience/giab011](https://doi.org/10.1093/gigascience/giab011)
- **Full Text:** [PMC7955155](https://pmc.ncbi.nlm.nih.gov/articles/PMC7955155/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_18_audit_brief.pdf](./case_18_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_18
uv run python case_18/reproduce_audit.py
uv run python case_18/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Median MEND Fraction** | `50.22% MEND` | IQR 30.44%–61.27% across 2,179 datasets / 48 cohorts (cohort-weighted 58.91%) |
| **ENCODE >30M Mapped** | `16.3% < 25% MEND` | 339/2,078 (<25% MEND); <50% MEND is 1,042/2,078 (50.14%) vs Rmd 261/2,083 (12.53%) |
| **Depth vs Duplicates** | `rho 0.516 → 0.220` | Pooled Spearman 0.516 attenuates within cohorts (0.220), showing weaker within-cohort association |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Beale et al.* (*GigaScience*, 2021, `PMC7955155`), a 48-cohort bulk RNA-sequencing quality-control survey (2,179 datasets) from the preregistered Wave 2 negative-control calibration batch.
>
> - **Layer 1 (Plain English):** Independent offline replication confirms that roughly half of total RNA-seq reads are informative MEND reads (median 50.22%), with wide heterogeneity persisting across weighting schemes, count-vector deduplication, and outlier-cohort exclusion.
> - **Layer 2 (Methodological Walkthrough):** Dataset-weighted vs cohort-weighted estimates, depth-duplicate confounding checks, ENCODE threshold audit (including one localized prose mislabeling), runtime verification, and the non-exonic gene-detection proxy qualification.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_18/reproduce_audit.py` (`audit_metrics.json`) on the staged `MEND_qc_survey` matrix.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Beale et al. (2021) surveyed 2,179 public bulk RNA-sequencing datasets spanning 48 tumor cohorts to evaluate whether standard total or mapped read-count guidelines guarantee usable gene-expression data. Independent offline replication confirms that every primary descriptive conclusion holds cleanly (see Figure 1).

Four checks on the original 2,179-dataset table confirm the robustness of the paper's core message:

1. **Informative reads average half of total sequencing depth with wide spread:** Sequential read accounting holds to machine precision, yielding a dataset-weighted median of **50.22%** mapped, exonic, non-duplicate (MEND) reads (interquartile range 30.44% to 61.27%), alongside medians of 3.41% unmapped, 26.89% duplicate, and 24.77% non-exonic reads.
2. **Heterogeneity persists under sensitivity and weighting checks:** Treating 9 identical count vectors as a deduplication sensitivity leaves the median MEND share at **50.21%**. Dropping the outlier-heavy Cohort 4 (which contains 72 libraries with more than 98% duplicates) shifts the median only to **52.06%**, while giving all 48 cohorts equal weight yields **58.91%**. Even inside individual cohorts, the typical interquartile spread in MEND reads is 13.9 percentage points.
3. **Standard depth guidelines still miss low-information libraries:** Among 2,078 datasets exceeding the ENCODE benchmark of 30 million mapped reads, **16.3%** (339 datasets) still contain fewer than 25% MEND reads, and the pooled depth–duplicate association attenuates substantially within cohorts.
4. **Minor prose and proxy caveats do not alter the verdict:** One concluding sentence mislabels an absolute-count filter—**261 / 2,083 (12.53%)** datasets with `Total_reads > 31M` and `MEND <= 15.5M` (reported as `13% (261)` in the manuscript)—as having fewer than 50% MEND reads, whereas under `Mapped > 30M` the share with `MEND fraction < 50%` is **1,042 / 2,078 (50.14%)**; additionally, non-exonic reads still correlate with binary gene detection under Gencode v23.

### Figure 1 · Plain-English Summary: Half of Bulk RNA-Seq Reads Are Non-Informative

![Figure 1 · Plain-English Summary: Half of Bulk RNA-Seq Reads Are Non-Informative](./figures/fig1_layer1_plain_english.png)

*Across 2,179 bulk RNA-seq datasets from 48 cohorts, the median informative (MEND) read fraction is 50.22% (IQR 30.44%–61.27%), remaining stable under count-vector deduplication (50.21%), Cohort 4 exclusion (52.06%), and cohort-equal weighting (58.91%).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because all primary empirical findings—the 50.22% median MEND fraction, wide within- and between-cohort compositional spread, 16.3% low-MEND rate among ENCODE-qualifying libraries, weaker within-cohort depth-duplicate association, and ~50% runtime overhead—reproduce directly from the unmodified 2,179-dataset matrix.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_18/reproduce_audit.py` (`audit_metrics.json`) on `survey_data.2020-12-24_13.49.16.txt` (see Figure 2).

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Qualification | Status |
| --- | --- | --- | --- | --- |
| **Headline MEND Composition** | N=2,179 datasets, 48 cohorts | Median **50.224698%** (IQR **30.435429%–61.269912%**) | Cluster 95% CI 37.16%–57.98%; accounting err 2.22e-16 | Holds |
| **Weighting & Dedup Sensitivity** | Dedup (2,170), No-C4 (2,052), k=48 | Count-vector dedup **50.21%**; Excl. C4 **52.06%** | Cohort-weighted (k=48) **58.91%**; within-cohort IQR 13.9 pp | Holds |
| **Depth vs Duplicate Fraction** | Pooled vs within-cohort (k=45) | Pooled Spearman **rho = 0.5161** (p=1.28e-148) | Within-cohort med **0.2199**; cohort-FE OLS beta **+0.163** | Holds |
| **ENCODE >30M Mapped Audit** | Mapped > 30M (n=2,078) | **16.31%** (339/2,078) have <25% MEND | Excl. Cohort 4: **12.15%**; C4 has 72 >98%-dup libraries | Holds |
| **ENCODE Prose Mislabeling** | Total>31M (n=2,083) vs Mapped>30M (n=2,078) | Total>31M & MEND<=15.5M: **261/2,083 (12.53%)** (ms: 13% [261]) | Mapped>30M & MEND<50%: **1,042/2,078 (50.14%)** | Minor Caveat |
| **Non-Exonic Proxy & Runtime** | Normal QC (n=2,081); Runtime (n=218) | Runtime **289.38** vs **143.28 min** (ratio **0.502**) | Proxy >=1-count gene detection: NonEx med rho **+0.785** > MEND **+0.536** | Qualified |

### Figure 2 · Read-Type Composition & ENCODE Guideline Audit

![Figure 2 · Read-Type Composition & ENCODE Guideline Audit](./figures/fig2_layer2_composition_and_encode.png)

*Left: Dataset-weighted (N=2,179) vs cohort-weighted (k=48) medians for unmapped, duplicate, non-exonic, and MEND fractions. Right: Among 2,078 datasets meeting Mapped >30M, 339/2,078 (16.31%) have <25% MEND (12.15% excluding Cohort 4) and 1,042/2,078 (50.14%) have MEND fraction <50%—distinct in both numerator and denominator from the 261/2,083 (12.53%) subset under Total_reads >31M and MEND <=15.5M (manuscript reports 13% [261]).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_18/reproduce_audit.py` (`audit_metrics.json`) using `MEND_qc_survey/inputs/survey_data.2020-12-24_13.49.16.txt` in `data/case_18/`.

### 1. Executed Metrics (`case_18/reproduce_audit.py` → `audit_metrics.json`)
- **Dataset-Weighted Headline Survey (N = 2,179; 48 cohorts):** Total reads median = 61.169449M (IQR 48.819693M–102.116162M); Unmapped median = 3.413874% (77 > 25%); Duplicate of mapped median = 26.886522% (426 > 50%); Non-exonic of MND median = 24.769147% (330 > 50%); MEND median = **50.224698%** (IQR **30.435429%–61.269912%**, 1,000-draw cohort-clustered bootstrap 95% CI 37.161283%–57.975073%); max compositional accounting error = `2.220446e-16`.
- **Cohort-Weighted vs Sensitivity Analyses:** Cohort-equal median (k = 48) = **58.910576%** (IQR 40.951403%–63.230938%); count-vector deduplication sensitivity (n = 2,170, removing 9 exact count ties) = 50.210554%; Cohort 4 exclusion (n = 2,052) = 52.055755%; within-cohort dispersion (k = 36 cohorts with n >= 10): median MEND IQR = 13.891734 pp, median range = 50.328744 pp; cohort fixed-effects R² = 0.632058 (MEND), 0.711792 (non-exonic), 0.596965 (duplicate), 0.604453 (unmapped).
- **Depth-Duplicate Association:** Global Spearman rho = 0.516086 (`p = 1.281914e-148`), excluding Cohort 4 = 0.437275, within-cohort median (k = 45) = 0.219867, cohort-FE rank partial r = 0.117273 (`p = 4.017865e-08`), cohort-clustered OLS `pct_dup ~ log10(Total_reads)` beta = +0.413365 (`p = 1.468743e-12`, +seq_length) attenuating to +0.163345 (`p = 0.010036`, +cohort FE).
- **ENCODE, Runtime, Age Metadata & Proxy Check:** `Mapped > 30M` (n = 2,078): `<25%` MEND = 339 (16.313763%; excl. Cohort 4 = 12.147617%), `<50%` MEND = 1,042 (50.144370%); Rmd `Total_reads > 31M` (n = 2,083): `MEND <= 15.5M` = 261/2,083 (12.530005%; manuscript reports 13% [261]), `<10%` MEND = 134 (6.433029%). Runtime (51–71M, n = 218): expression median = 289.3763 min, MEND median = 143.2796 min, paired ratio = 0.502230. Staged `pedaya` counts: 2,088 ped/AYA, 67 adult, 24 unknown (vs 2,018/66/95 in prose). Normal-QC (n = 2,081) proxy gene-detection (`genes_with_at_least_1_count`): within-cohort median Spearman (k = 35) NonExonic +0.784615 vs MEND +0.535961 (28/35 cohorts, `p = 5.082604e-04`), partial `r(pct_nonex, genes | FE, log10 MEND)` = +0.530116 (`p = 3.744565e-151`).
