# Major data analysis errors invalidate cancer microbiome findings

**Independent Audit Brief · `CASE_10`** — **Verdict: Headline Conclusion Holds**

*Original microbial read counts exceeded human-filtered reanalyzed counts by ≥10× across 235,374 pairs (reproducing Table 2 to the exact integer), and zero raw counts with varying adjusted values still separated 32 cancers.*

- **Paper:** Gihawi et al., mBio (2023) · Negative Control
- **DOI:** [10.1128/mbio.01607-23](https://doi.org/10.1128/mbio.01607-23)
- **Full Text:** [PMC10653788](https://pmc.ncbi.nlm.nih.gov/articles/PMC10653788/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_10_audit_brief.pdf](./case_10_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_10
uv run python case_10/reproduce_audit.py
uv run python case_10/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **10× count gap** | `93% to 99% exact` | Original counts were ≥10× higher than human-filtered reanalyzed counts, matching Table 2 to the exact integer across 235,374 pairs in 728 samples. |
| **Zero-raw ranking** | `0.82 to 0.88 score` | Median one-cancer-versus-rest ranking across 32 cancers from zero raw counts with varying adjusted values (0.50 = chance). |
| **Zero-read marker** | `0.995 magnitude` | Lower adjusted values of a zero-read microbe separated 46 kidney tumors from 38 normals (direct ranking score 0.005; direction-free magnitude 0.995). |

> [!TIP]
> **What did we find?**
>
> Comparing Poore et al.'s original microbial read counts against Gihawi et al.'s stricter human-filtered reanalyzed counts confirmed both core findings of Gihawi et al.'s critique: the ≥10× count inflation in Table 2 reproduced to the exact integer across all three tested cancers (728 samples; 235,374 eligible sample–genus pairs), and zero raw counts with varying adjusted values still separated 32 cancer types in pairwise ranking after the earlier study's scaling and batch-correction steps. Upstream sequencing and read-alignment operations were not independently repeated from raw sequence files.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

In 2020, Poore et al. claimed machine-learning models could diagnose 32 cancer types from microbial DNA in tumors. In 2023, Gihawi et al. reanalyzed a subset of those tumors with stricter human-DNA filtering and argued that Poore et al.'s signatures reflected two errors: (1) original microbial read counts were vastly higher than the human-filtered reanalyzed counts because human DNA was mislabeled as microbes, and (2) batch correction turned strictly zero raw counts into varying adjusted values that carried cancer-type clues. We audited Gihawi et al.'s released numbers under the same independent verification checks.

### What was measured and how

We compared Gihawi et al.'s released human-filtered reanalyzed count tables directly against Poore et al.'s original raw and adjusted matrices (upstream DNA sequencing and raw-file read alignment were not independently repeated):

- **Original vs. reanalyzed counts (Table 2):** **728 samples** (**156 bladder**, **334 head-and-neck**, **238 breast**) yielding **235,374 eligible sample-by-microbe pairs** where the original study reported ≥10 reads (because each sample contributes many microbe pairs, pairs are not statistically independent).
- **Zero raw counts with varying adjusted values:** **13,508 primary tumors** (9,630 patients) across **32 cancers** restricted to 24 microbes with zero raw reads (V24), plus a 34-microbe subset across **12,862 samples** (9,412 patients, 32 cancers; V34) and a single-center subset of **8,347 samples** across **28 cancers**.
- **Single-microbe check:** **84 kidney samples** (**46 tumors** and **38 normal tissues**) where *Thiorhodospira* had zero raw reads in every sample.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Human DNA contamination** | When human genetic fragments are not fully filtered out before searching for microbes, incomplete microbial databases can mistakenly count human DNA as bacteria or viruses. |
| **10-fold read inflation** | When the earlier study reported at least 10 times as many microbial DNA reads as the stricter, human-filtered reanalysis found for the exact same sample and microbe. |
| **All-zero matrix test** | Selecting only microbes that had strictly zero raw reads in a set of tumors. Because zero reads carry no microbial biology, any remaining ability to tell cancers apart must come from the mathematical scaling step itself. |
| **One-versus-rest ranking score (0.00 to 1.00)** | For a given cancer type, how often a model gives a higher score to a tumor of that cancer type than to a tumor of another cancer type. On this 0.00-to-1.00 scale, 0.50 is random guessing, 1.00 is perfect separation, and scores below 0.50 indicate inverted predictions. A median of 0.82 across 32 cancers measures typical pairwise separation—not that 82% of all samples were assigned the single right cancer out of 32. |
| **Database restriction check** | Limiting the comparison strictly to microbes verified to exist in the newer reference database, ensuring lower read counts are not just caused by missing microbes. |

### What our audit found

In our cross-check of the released count matrices and reanalysis tables, both central findings held up:

1. **Table 2's 10-fold read inflation reproduced to the exact integer.** Across **728 samples** (**235,374 eligible sample–genus pairs** with ≥10 original reads; repeated samples limit independence across pairs), every published count matched exactly: **98.5%** in bladder (**36,714 of 37,258**), **92.9%** in head-and-neck (**106,544 of 114,640**), and **97.9%** in breast (**81,736 of 83,476**) had original counts ≥10× the reanalyzed counts.
2. **The inflation persisted under the broader database check.** Expanding bladder cancer from 760 shared genera to all **1,353** genera verified in the newer database (**47,031 pairs**, filling absent reanalysis columns with zero) gave **98.8%** inflation; rates persisted across bacteria (**92%–98%**), viruses (**98%–100%**), and archaea (**99.9%–100%**).
3. **Zero raw counts with varying adjusted values still separated 32 cancers in pairwise ranking.** Using only 24 microbes with **zero raw reads** across **13,508 tumors** (9,630 patients, 32 cancers), a simple classifier achieved a median one-versus-rest ranking score of **0.82** (**0.86** for 34 microbes across 12,862 samples / 9,412 patients; **0.88** using batch-linked components)—meaning a typical cancer ranked above another cancer 82%–88% of the time in pairwise comparisons, not that 82%–88% of all samples were assigned the single right cancer out of 32. Inside one sequencing center (**8,347 tumors**, **28 cancers**), median ranking stayed **0.77**; six batch variables explained **99.97%** of full-cohort component variance, while tissue source site alone explained **90.40%** within that single center.
4. **The single-microbe example replicated closely, with lower adjusted values identifying tumors.** Across **84 all-zero kidney samples** (46 tumors, 38 normals) for *Thiorhodospira*, **lower** adjusted values identified tumors: direct tumor-positive AUROC was **0.005** post-correction (**0.000** pre-correction), giving direction-free separation magnitudes of **0.995** and **1.000** when scored without fixing direction in advance. One minor prose caveat: for *Nitrospira* in lung cancer, raw counts already ranked at **0.80** vs. **0.76** after transformation.

> [!NOTE]
> **What should I take away?**
>
> Across the released count matrices and reanalysis tables audited here, both core findings of Gihawi et al.'s critique replicated directly: Table 2's 10-fold read inflation matched to the exact integer, and strictly zero-read entries still separated 32 cancers after scaling and batch correction. Upstream sequencing and read alignment were not independently repeated.
>
> Our verdict is **Holds**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Gihawi et al.* (*mBio*, 2023, PMC10653788), a critique of Poore et al. (2020), tested under the same independent verification protocol. *Scope disclosure:* this audit compared the publicly released raw and normalized cancer-microbiome count matrices from Poore et al. (17,625 samples by 1,993 microbial genera) against Gihawi et al.'s released reanalyzed whole-genome sequencing count tables across three cancer types; upstream raw sequencing and read-alignment pipelines were not independently repeated.

### 1. Clinical and scientific question
Poore et al. (2020) reported near-perfect pan-cancer microbiome diagnostics across 32 TCGA cancer types. Gihawi et al. (2023) argued that those findings were invalidated by (1) massive human-read misclassification in Poore's raw Kraken counts and (2) normalization leakage in Poore's Voom-SNM pipeline that assigned cancer-type-specific non-zero values to strictly zero raw counts. Auditing Gihawi et al. tests whether the critique's own released tables, numbers, and mechanistic demonstrations reproduce directly.

### 2. What held up
- **Exact integer reproduction of Table 2 ≥10× read inflation:** Comparing Poore original raw Kraken counts (≥10 reads) against Gihawi's human-filtered KrakenUniq tables across **728 samples** (156 BLCA, 334 HNSC, 238 BRCA; **235,374 eligible sample–genus pairs**, where repeated samples limit pair independence) reproduces every Table 2 count to the exact integer: **BLCA 98.54%** (36,714 / 37,258), **HNSC 92.94%** (106,544 / 114,640), and **BRCA 97.92%** (81,736 / 83,476; see Figure 1). Paired one-sided Wilcoxon tests compare **summed counts per sample** (not pair inflation proportions): BLCA p = 1.19 × 10⁻²⁷, HNSC p = 8.37 × 10⁻⁵⁷, BRCA p = 4.27 × 10⁻⁴¹. Pairs ≥100 reads show **95.35%–99.41%** ≥10× inflation.
- **Database-presence and kingdom-wide persistence:** Expanding BLCA beyond the 760 shared genera to all **1,353 / 1,993** Poore genera verified present in the KrakenUniq reference database (**47,031 pairs**, zero-filling absent Table S8 columns) yields **98.84%** ≥10× inflation, showing persistence under this database check. Inflation spans Bacteria (**92.5%–98.5%**), Viruses (**98.5%–99.8%**), and Archaea (**99.9%–100.0%**).
- **Zero raw counts with varying adjusted values separate 32 cancer types:** Taking 24 genera (V24: **13,508 samples / 9,630 case IDs**, **32 eligible types**) or 34 genera (V34: **12,862 samples / 9,412 case IDs**, **32 eligible types**) with strictly zero raw reads in Poore's Voom-SNM Full matrix yields median patient-grouped 3-fold CV one-versus-rest **AUROC = 0.8211** (V24), **0.8616** (V34), and **0.8818** (PC2–24; all p = 2.33 × 10⁻¹⁰; note SVD precedes CV splitting). Inside a single homogeneous batch (UNC RNA-Seq HiSeq: **8,347 rows**, **28 eligible types**), median AUROC remains **0.7666** (PC2–24 **0.8591**). Across full V24, six batch variables explain **99.97%** (R² = 0.999729) of PC2–24 variance, whereas within UNC alone tissue source site explains **90.40%** (R² = 0.904022; see Figure 2).
- **All-zero single-genus artifact (lower values = tumor) and tumor-vs-normal drop:** In kidney chromophobe WGS (KICH, N = 84 all-zero samples: **46 tumors, 38 normals**), **lower** adjusted *Thiorhodospira* values identify tumors (direct tumor-positive AUROC = **0.005149** on Voom-SNM and **0.000000** on the pre-SNM library-size step; corresponding direction-free separation magnitudes = **0.9949** and **1.0000**, with two-sided Mann–Whitney p = 4.16 × 10⁻¹⁵ attached strictly to the pre-SNM comparison; see Layers 2–3 for the offset and orientation formula). In HNSC WGS primary tumor vs. solid tissue normal (**194 samples / 156 case IDs**), patient-grouped Random Forest AUROC is **0.8757** on Poore raw counts vs. **0.6322** on Gihawi's reanalyzed counts (separate model p-values do not directly test the difference between models).

### 3. Minor bounded prose caveat
- ***Nitrospira* in LUSC:** Contrary to a secondary prose remark implying no raw right-shift, raw Poore counts for *Nitrospira* already separate TCGA-LUSC primary tumors (AUROC = 0.8034, p = 1.55 × 10⁻¹²⁷) slightly more strongly than Voom-SNM (0.7600). Also, within shared Harvard HG19 WGS primary tumors, Gihawi's reanalyzed relative abundances still separate BLCA/HNSC/BRCA at 0.988–1.000 AUROC alongside large sequencing-depth differences (median reads 577 vs. 4,637 vs. 11,997), underscoring that even cleaned counts retain technical depth structure.

### 4. Clinical and editorial implications
For editors, reviewers, and oncology researchers, both core quantitative claims evaluated in this audit are reproduced directly from the released count matrices and reanalysis tables: massive raw-count inflation and Voom-SNM zero-imputation leakage genuinely undermine the original pan-cancer microbial classification claims.

### 5. What additional evidence would extend the evaluation
Independent raw-FASTQ re-alignment across all 32 TCGA cohorts was outside the scope of this matrix-level audit and beyond the three WGS cancers released by Gihawi et al., though the released tables and full-TCGA all-zero Voom-SNM analysis already substantiate both core mechanisms.

### Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation

![Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation](./figures/fig1_layer1_plain_english.png)

*Gihawi et al.'s Table 2 raw-count inflation reproduces to the exact integer across BLCA (98.54%), BRCA (97.92%), and HNSC (92.94%), and persists at 98.84% across the 1,353 genera verified present in the KrakenUniq database (zero-filling absent Table S8 columns).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because both core empirical checks evaluated from the released matrices—Table 2's ≥10× raw-count inflation across BLCA, HNSC, and BRCA (reproduced to the exact integer across 235,374 pairs in 728 samples and persisting under the 1,353-genus KrakenUniq-DB check) and Voom-SNM normalization leakage into zero raw counts with varying adjusted values (median one-vs-rest AUROC 0.8211–0.8818 across 32 cancers; KICH *Thiorhodospira* separation magnitude 0.9949 with lower values identifying tumors)—replicated directly.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_10/reproduce_audit.py` (`audit_metrics.json`) by comparing `yge15/Cancer_Microbiome_Reanalyzed` released tables against Poore et al.'s TCGA Kraken raw and Voom-SNM Full matrices without re-running upstream FASTQ alignment (see Figure 2).

### Table 2.1 · Summary of Core Verification Checks and Sensitivity Controls

| Claim / Test | Cohort / Scope | Reconstructed Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **Table 2 BLCA Inflation** | N = 156, 37,258 pairs ≥10 | **36,714 / 37,258 (98.54%)** ≥10× (p = 1.19 × 10⁻²⁷) | `KrakenUniq`-DB verified 1,353 genera: **98.84%** | Holds |
| **Table 2 HNSC Inflation** | N = 334, 114,640 pairs ≥10 | **106,544 / 114,640 (92.94%)** ≥10× (p = 8.37 × 10⁻⁵⁷) | ≥100-read pairs: **95.35%**; Archaea **99.86%** | Holds |
| **Table 2 BRCA Inflation** | N = 238, 83,476 pairs ≥10 | **81,736 / 83,476 (97.92%)** ≥10× (p = 4.27 × 10⁻⁴¹) | ≥100-read pairs: **99.26%**; Viruses **99.71%** | Holds |
| **All-Zero Voom-SNM (V24/V34)** | V24 13,508/9,630 IDs (32); V34 12,862/9,412 (32) | Patient 3-CV med OVR AUROC **0.8211** (V24) / **0.8616** (V34) | PC2–24 **0.8818**; single-batch UNC **0.7666** (8,347 rows, 28 types) | Holds |
| ***Thiorhodospira* KICH All-Zero** | KICH WGS (N = 84: 46 PT, 38 STN) | Lower = tumor; direct **0.0051**, \|AUC\| **0.9949** | Pre-SNM `voom0` direct **0.0000**, \|AUC\| **1.0000** (p = 4.16 × 10⁻¹⁵) | Holds |

### 1. Exact Table 2 Read-Inflation Verification and Database/Kingdom Controls
- **Question answered:** Do Gihawi et al.'s Table 2 ≥10× inflation counts reproduce against Poore's raw Kraken matrix, and do they persist under a broader database-presence check and across microbial kingdoms?
- **Method and result:** Aligning Poore's raw Kraken counts (17,625 × 1,993, 60.00% exact zeros) with Gihawi's `TableS8_BLCA.all.xlsx` (N = 156 samples, 760 shared genera), `TableS9_HNSC_all.xlsx` (N = 334 samples, 1,070 shared genera), and `TableS10_BRCA_WGS.xlsx` (N = 238 samples, 848 shared genera) reproduces every ≥10-read pair count across **728 samples** (**235,374 eligible pairs**; repeated samples limit pair independence) to the exact integer: **BLCA 98.54%** (36,714/37,258, only 90 within 50%), **HNSC 92.94%** (106,544/114,640, 1,190 within 50%), and **BRCA 97.92%** (81,736/83,476, 172 within 50%). Paired one-sided Wilcoxon tests compare **summed counts per sample** rather than pair inflation proportions (BLCA p = 1.19 × 10⁻²⁷, HNSC p = 8.37 × 10⁻⁵⁷, BRCA p = 4.27 × 10⁻⁴¹). Spot-checking sample `s2707` confirms *Streptococcus* **327,985 → 1**; *Waddlia* is absent from the `TableS8` header, so **20,673 → 0** uses a coded zero fallback. Expanding BLCA beyond the 760 shared genera to all **1,353** Poore genera verified in `Suppl_data_file_2_kdb20200816_allgenera.txt` (**47,031 pairs**, zero-filling absent reanalysis columns) yields **98.84%** ≥10× inflation, demonstrating persistence under this database check. Inflation holds across Bacteria (92.46%–98.46%), Viruses (98.50%–99.81%), and Archaea (99.86%–100.00%).

### 2. Zero Raw Counts with Varying Adjusted Values: SVD & Patient-Grouped Classification
- **Question answered:** Can zero raw-count submatrices with varying adjusted values in Poore's `Voom-SNM` matrix rank 32 cancer types above chance in one-versus-rest evaluation, and what technical variables explain the injected non-zero variance?
- **Functional mechanism:** Adding a +0.5 pseudocount before log2-CPM (`voom`) converts every raw zero into a library-size-dependent number `voom0` = log2(0.5 / (lib + 1) × 10⁶), and subsequent supervised normalization (`SNM`) adjusts each genus for batch covariates while protecting disease type—imprinting technical batch and cancer-type structure directly onto zero raw-count entries.
- **SVD & classifier results:** Across **V24** (24 ultra-sparse genera with zero raw reads in **13,508 samples / 9,630 case IDs**, **32 eligible cancer types**), PC1 captures **99.96%** of variance, while PC2–24 are **99.97%** explained (R² = 0.999729) by 6 batch variables (center, strategy, platform, reference genome, FFPE, tissue source site). Inside a single technical batch (UNC RNA-Seq HiSeq: **8,347 rows**, **28 eligible cancer types**), tissue source site alone explains **90.40%** (R² = 0.904022) of PC2–24 (99.97% with `voom0` + FFPE). Note that SVD is computed on the full submatrix prior to cross-validation splitting (fold-specific scaling and logistic fitting do not make the SVD itself out-of-sample). Under patient-grouped 3-fold CV (`StratifiedGroupKFold` on `case_uuid`), balanced logistic regression achieves median one-versus-rest AUROC **0.8211** (V24, 32 types), **0.8616** (V34: **12,862 samples / 9,412 case IDs**, 32 types), **0.8818** (V24 PC2–24), **0.5946** (1D `voom0`), and **0.7666** (single-batch UNC V24, 28 types; **0.8591** on PC2–24). Under **grouped center holdout** (M8/M9: **8** centers grouped into **5** folds of **1/1/1/2/3** centers with ≥5 positives per side, leaving **24** evaluable cancer types), median AUROC is **0.5912** (V24) and **0.7115** (PC2–24).

### 3. Single-Genus Examples and Reanalyzed WGS Classifiers
- ***Thiorhodospira* (KICH WGS, N = 84 all-zero: 46 PT, 38 STN):** **Lower** adjusted values identify tumors. With tumor coded positive, direct pre-SNM `voom0` AUROC is **0.000000** and direct Voom-SNM AUROC is **0.005149** (0.0051487414). Applying retrospective direction selection (`max(AUC, 1 − AUC)`) yields direction-free separation magnitudes of **1.000000** (pre-SNM, two-sided Mann–Whitney p = 4.16 × 10⁻¹⁵ attached strictly to the pre-SNM comparison) and **0.994851** (Voom-SNM).
- ***Nitrospira* (LUSC PT) & viral zeros:** Raw Poore counts for *Nitrospira* already achieve AUROC = 0.8034 (CPM 0.8174, Voom-SNM 0.7600); *Hepandensovirus* is zero in 17,624 / 17,625 samples and *Mulikevirus* has 0 non-zero HNSC samples.
- **Reanalyzed HNSC WGS (194 samples / 156 case IDs):** Patient-grouped Random Forest PT vs. STN AUROC is **0.875735** (p = 1.33 × 10⁻⁹) on Poore raw counts and **0.632230** (p = 0.0182) on Gihawi's human-filtered counts; these separate one-sided rank tests on pooled predictions do not formally test the difference between the two models.

### Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Ranking Verification

![Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Ranking Verification](./figures/fig2_layer2_kingdoms_and_zeros.png)

*Left (restricted axis, 90%–100%): ≥10× inflation persists across Bacteria (92.5%–98.5%), Viruses (98.5%–99.8%), and Archaea (99.9%–100.0%). Right (0–1 scale): Zero raw counts with varying adjusted values in Poore's Voom-SNM Full matrix yield median one-versus-rest AUROC 0.821–0.882 across 32 cancers (and 0.995 direction-free separation magnitude for Thiorhodospira in KICH, where lower adjusted values identify tumors).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics are produced offline by `case_10/reproduce_audit.py` against released matrices in `data/case_10/` (`data_manifest.json` SHA-256 pinned; upstream FASTQ alignment not re-run) and written to `audit_metrics.json` (98 metrics).

### 1. Input Artifacts, Specifications & Baseline Reconciliation
- **Provenance:** Gihawi et al., *mBio* (2023), DOI `10.1128/mbio.01607-23`, `PMC10653788`; `yge15/Cancer_Microbiome_Reanalyzed` (`TableS8`–`TableS10`, `Suppl_data_file_2_kdb20200816_allgenera.txt`) and Poore et al. TCGA matrices (`Metadata`, `Raw-Data`, `Voom-SNM-Full-Data`).
- **Classifiers:** Zero-raw-count Voom-SNM (`_eval_lr_cv`): in-fold `StandardScaler` + balanced `LogisticRegression(C=1.0, max_iter=200)` with 3-fold `StratifiedGroupKFold` (`case_uuid`) or grouped center holdout `GroupKFold(n_splits=5)` across 8 centers grouped into 5 folds of 1/1/1/2/3 centers (24 evaluable types with ≥5 positives per side); SVD precedes CV splitting. One-sided Wilcoxon tests check median OVR AUROC > 0.5 (cancer-level tests share controls). WGS RF: `RandomForestClassifier(n_estimators=100, max_depth=6, class_weight='balanced', random_state=42)` on `log1p` counts (HNSC: 194 samples / 156 case IDs) and relative abundance (Harvard HG19).
- **Reconciliation of `clf_m2_v34_med_auc`:** Two clean single-threaded runs (`OPENBLAS/VECLIB/OMP/MKL/NUMEXPR_NUM_THREADS=1`) in the active supported environment (`Python 3.11.11`, `NumPy 2.4.6`, `SciPy 1.16.0`, `scikit-learn 1.7.0`) deterministically reproduced `clf_m2_v34_med_auc = 0.861615` (vs. 0.861937 in the prior saved baseline, Δ = −0.000322) while matching all other 97/98 metrics identically; `audit_metrics.json` and all displayed values were reconciled to 0.861615 (0.8616) without speculating on internal solver causes.

### 2. Reproducible Commands
```bash
uv sync --frozen && uv run --frozen python download_data.py --case case_10
uv run --frozen python case_10/reproduce_audit.py && uv run --frozen python case_10/make_figures.py
```

### Table 3.1 · Cohort & Matrix Accounting

| Dataset / Subset | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| Poore raw Kraken matrix | `Kraken-TCGA-Raw-Data-17625-Samples.csv` | 17,625 samples × 1,993 genera (60.00% zeros) | Baseline counts & DB overlap (1,353 genera) |
| Table 2 BLCA / HNSC / BRCA | `TableS8`–`TableS10` | 156 / 334 / 238 WGS samples (235,374 pairs ≥10) | Exact Table 2 ≥10× inflation & kingdom audit |
| Zero-raw V24 / V34 / UNC batch | `Kraken-TCGA-Voom-SNM-Full-Data.csv` | 13,508 (9,630 IDs, 32) / 12,862 (9,412 IDs, 32) / 8,347 (28) | SVD (pre-CV) batch R² & patient-grouped CV |
| KICH WGS *Thiorhodospira* | Poore raw + Voom-SNM | 84 all-zero samples (46 PT, 38 STN) | Lower = tumor; direct 0.0000 / 0.005149; \|AUC\| 1.0000 / 0.9949 |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| Table 2 BLCA ≥10× inflation | `table2_blca_rate10` / `blca_db1353_rate10` | 0.985399 / 0.988433 | 36,714/37,258 shared; 47,031 pairs in 1,353 DB genera |
| Table 2 HNSC / BRCA ≥10× inflation | `table2_hnsc_rate10` / `table2_brca_rate10` | 0.929379 / 0.979156 | 106,544/114,640 (HNSC) & 81,736/83,476 (BRCA) |
| Zero-raw V24 / V34 median OVR AUROC | `clf_m1_v24_med_auc` / `clf_m2_v34_med_auc` | 0.821124 / 0.861615 | 32 cancers, patient 3-CV (p = 2.33e-10); PC2–24 = 0.881788 |
| Single-batch UNC V24 / PC2–24 | `clf_m5_sb_v24_med_auc` / `clf_m6_sb_pc2to24_med_auc` | 0.766626 / 0.859110 | UNC RNA-Seq HiSeq (8,347 rows, 28 types, p = 3.73e-09) |
| Zero-raw V24 PC2–24 batch R² | `v24_pc2to24_r2_6batch` / `v24_sb_pc2to24_r2_tss` | 0.999729 / 0.904022 | Full V24 6-batch R² = 0.999729; within-UNC TSS alone = 0.904022 |
| KICH *Thiorhodospira* (`voom0` / `Voom-SNM`) | `kich_wgs_thiorhodospira_voom0_auc` / `kich_wgs_thiorhodospira_voom_auc` | 1.000000 / 0.994851 | N = 84 (46 PT, 38 STN); lower = tumor (direct 0.0000 / 0.005149; \|AUC\| via max(AUC, 1−AUC); pre-SNM p = 4.16e-15) |
| HNSC WGS PT vs. STN (Poore vs. Gihawi) | `clf_poore_raw_hnsc_pt_vs_stn_auc` / `clf_rean_hnsc_pt_vs_stn_auc` | 0.875735 / 0.632230 | 194 samples / 156 IDs, patient 3-CV RF (separate p = 1.33e-09, 0.0182) |
