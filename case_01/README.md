# Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer

**Independent Audit Brief · `CASE_01`** — **Verdict: Headline Conclusion Holds**

*All core gut-bacteria markers and cross-country prediction results replicated cleanly on the public data.*

- **Paper:** Wirbel et al., Nature Medicine (2019) · Negative Control
- **DOI:** [10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6)
- **Full Text:** [PMC7984229](https://pmc.ncbi.nlm.nih.gov/articles/PMC7984229/)
- **Audit Date:** 2027-01-01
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
| **Core bacteria** | `29 of 29 held` | Every key gut species remained linked to bowel cancer after stricter adjustments and dropping the entire German cohort. |
| **Cross-country score** | `84% / 80%` | Strong ability to rank cancer patients above healthy volunteers across five discovery countries and three external cohorts in two additional countries. |
| **False alarms** | `Cut in half` | Combining data from several countries cut average false alarms in outside healthy volunteers from 19% down to 9%. |

> [!TIP]
> **What did we find?**
>
> The primary scientific claims in this eight-cohort, seven-country gut-bacteria study held up under independent reanalysis. Combining stool samples from multiple countries reliably separated colorectal cancer patients from healthy volunteers and cut average false alarms in outside healthy volunteers in half, with only minor caveats on secondary checks.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Colorectal cancer (cancer of the large bowel) is easier to treat when found early. Researchers wanted to know whether patterns of bacteria living in the gut—measured from ordinary stool samples—could consistently distinguish people with colorectal cancer from healthy volunteers across different countries, diets, and hospitals.

Earlier studies often looked at one hospital or one country at a time, which made it hard to tell whether a bacterial pattern was a true sign of cancer or just a local quirk of diet or lab equipment. This study pooled stool data from eight separate cohorts across seven countries to test whether a shared, worldwide gut-bacteria pattern exists.

This paper was audited as a check of whether our independent process recognizes solid, reproducible science when it holds up.

### What was measured and how

The researchers collected genetic measurements of gut bacteria from **768 stool samples** across eight studies in seven countries across Europe, Asia, and North America:

- **575 samples** (285 cancer cases, 290 healthy volunteers) in five main discovery studies—China (128, the largest cohort), Germany (120), France (114), Austria (109), and the United States (104)—used to identify cancer-linked bacteria and build prediction tools.
- **193 samples** in three separate validation studies across **two additional countries**—two cohorts in Italy (53 and 60 samples) and one in Japan (80 samples)—reserved as a fresh test.

To check whether the bacterial pattern was specific to colorectal cancer rather than general illness, the researchers also tested their prediction tools on two additional outside groups:

- **409 healthy volunteers** from five unrelated studies, and
- **310 patients** with other conditions (such as type 2 diabetes, Parkinson's disease, or inflammatory bowel disease).

Finally, in a smaller group of **47 participants** from the German cohort, they ran a targeted lab test for a specific bacterial gene linked to bile acids.

### Key concepts and numbers, explained

A few everyday definitions will help you read the rest of this summary:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Gut microbiome** | The community of trillions of bacteria and other microbes living in the human digestive tract, measured here by reading microbial DNA in stool samples. |
| **Leave-one-country-out test** | A fairness test where the computer learns the cancer pattern from four countries and is then graded on the fifth country held out from model fitting—repeating until every discovery country has served as the held-out test (note: the initial 849-species screen used all five discovery studies). |
| **Ranking score (0% to 100%)** | How often the test gives a higher cancer risk score to a randomly chosen cancer patient than to a randomly chosen healthy volunteer. 50% is no better than a coin flip; 100% is perfect separation. |
| **False alarms** | When the test flags someone as having colorectal cancer even though they are healthy or have a different medical condition. |
| **Adjusting for personal factors** | Mathematically accounting for differences in age, sex, body weight, country, and sample sequencing depth so those background differences do not masquerade as a cancer signal. |
| **Bacterial gene functions** | Instead of naming individual bacterial species, researchers can count what chemical jobs the bacteria are equipped to do (such as breaking down bile acids). |

### What our audit found

We independently rebuilt the analyses from the publicly released data files and code. Four clear findings emerged:

1. **All 29 key cancer-linked bacteria held up under stricter checks.** Out of 849 bacterial species tested across the five main countries, our reanalysis recovered the exact 29 core species reported in the paper at the strict discovery threshold (28 higher in cancer patients, 1 lower). All **29 of 29** remained clearly linked to colorectal cancer—in the exact same direction—after adjusting for age, sex, body weight, and sequencing depth (across 567 complete records), and all 29 still held at the standard sensitivity threshold (5% false-discovery rate) even when the entire German study (120 samples, leaving 455) was removed.
2. **Predictions transferred reliably across countries.** When the computer was trained on four countries and tested on the held-out fifth country, it achieved an average ranking score of **84%** (compared with 74% when trained on only one country at a time). On the three separate validation cohorts across two additional countries (two in Italy and one in Japan, 193 samples), the pooled model maintained an **80%** ranking score. A separate test based on bacterial gene functions instead of species names performed just as well (**83%**).
3. **Combining countries cut average false alarms in healthy volunteers in half.** Averaged across the five fitted model setups, training on multiple countries reduced false alarms in the 409 outside healthy volunteers from **19% down to 9%** (halving applies to healthy volunteers only), and reduced false alarms in the 310 patients with other diseases from **26% down to 21%**.
4. **Secondary checks mostly held, with clear boundaries.** The targeted lab test for a bile-acid bacterial gene replicated in stool DNA (47 samples), and links between certain bacteria and tumor location or patient sex held up. We noted three minor boundaries: participant IDs in the US study all used a placeholder label (`TODO`), so cross-study ID checks cannot independently verify 768 unique people (though there is no evidence of duplication); false alarms in patients with other illnesses (especially Crohn's disease and type 2 diabetes) stayed somewhat higher than the paper's lowest reported figures; and the RNA version of the small lab test had 17 of 47 samples at the detection limit, making it too sparse to be conclusive on its own.

> [!NOTE]
> **What should I take away?**
>
> This study's core conclusions are solid and reproducible. Across eight cohorts in seven countries (768 samples), a consistent set of gut bacteria distinguished colorectal cancer patients from healthy volunteers, transferred well to three external cohorts in two additional countries, and showed halved average false alarms in outside healthy volunteers when data were pooled across studies.
>
> Our verdict is **Holds**. The main findings replicated cleanly, with only minor caveats on metadata completeness and secondary cross-disease and small-sample lab checks.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Wirbel et al.* (*Nature Medicine*, 2019, PMC7984229), a landmark 8-cohort, 7-country fecal shotgun metagenomics meta-analysis of colorectal cancer (CRC; N = 768 samples). *Scope disclosure:* primary species abundance profiles, bacterial gene-function (KEGG) profiles, participant metadata, German-cohort qPCR tables, and the authors' public analysis code were publicly available and re-executed offline; secondary gene-family and virulence-gene tables not included in the public bundle were outside this audit's verification scope.

### 1. Clinical and scientific question
Non-invasive stool biomarkers for colorectal cancer face a classic generalizability hurdle: signatures trained in a single hospital or country frequently degrade when applied to populations with different diets, recruitment protocols, and sequencing pipelines. Wirbel et al. tested whether pooling five geographically distinct discovery cohorts (N = 575 samples: 285 CRC, 290 controls across China [128], Germany [120], France [114], Austria [109], and the US [104]) identifies a universal taxonomic and functional CRC signature that generalizes to three external cohorts across two additional countries (N = 193 across two Italian cohorts [53, 60] and one Japanese cohort [80]) and avoids false positives in non-CRC diseases.

### 2. What held up
- **Cohort accounting and exact core marker replication:** The public metadata contain 768 CRC and control samples across 8 cohorts in 7 countries (575 discovery, 193 external validation). Cross-study participant-identifier checks find zero identifiers shared across studies, but all 104 US-CRC records carry a placeholder label instead of individual IDs; thus, the ID check cannot prove 768 unique individuals or rule out all overlap, though there is no evidence of patient duplication. Filtering across the five discovery studies yields 849 species and reproduces all **29 core CRC markers** at the discovery threshold of FDR < 10⁻⁵ (28 CRC-enriched, 1 CRC-depleted; 87 markers at FDR < 0.005). All **29 of 29** survive compositional centered log-ratio (CLR) transformation with covariate adjustment for study/colonoscopy block, age, sex, BMI, and library size (N = 567 complete records) at the sensitivity threshold of FDR < 0.05, and all **29 of 29** survive excluding the entire German cohort (120 samples; remaining N = 455) at FDR < 0.05 (see Figure 1).
- **Cross-country classification and external validation:** Leave-one-study-out (LOSO) species classifiers (using the 849-species universe pre-filtered across all five discovery studies) achieve mean **AUROC = 0.839** across the five discovery cohorts (range 0.734 in the US to 0.925 in Germany), outperforming single-study cross-cohort transfer (0.743) by **+0.096**. When evaluated on the three external cohorts in two additional countries (IT-CRC 53, IT-CRC-2 60, JP-CRC 80; N = 193), the pooled discovery model maintains mean **AUROC = 0.802**. Discovery LOSO achieves AUROC 0.805 in early-stage and 0.873 in late-stage CRC (each vs. 290 controls), with predicted scores significantly higher in 138 late-stage than 135 early-stage cases (p = 0.048).
- **Functional redundancy and specificity gains:** Functional KEGG orthology LOSO models independently achieve mean **AUROC = 0.834** across 7,955 filtered gene families. Averaged across five fitted model configurations, multi-study pooling halves the false-positive rate (FPR) on the same 409 external healthy controls, from **18.8% (single-study) down to 9.1% (LOSO)**, and lowers external non-CRC disease FPR on the same 310 patients from 26.3% to 20.5% (halving applies to healthy controls only).
- **Secondary qPCR and anatomical cluster replication:** In the German sub-cohort (N = 47), genomic DNA qPCR of the bile-acid gene *baiF* (normalized to 16S) replicates CRC discrimination (**AUROC = 0.782**, two-sided p = 0.0011; 16S-adjusted OLS p = 0.0101). Stratified Cochran–Mantel–Haenszel tests confirm higher *Porphyromonas* cluster prevalence in rectal tumors (OR = 2.51, p = 0.0011, N = 268) and *Clostridiales* cluster prevalence in female CRC patients (OR = 1.75, p = 0.027, N = 285).

### 3. Bounded caveats on secondary claims
- **Residual cross-disease elevation:** Although multi-study pooling lowers average non-CRC disease FPR from 26.3% to 20.5% across the 310 patients, absolute cross-disease FPR in our Python re-implementation exceeds the paper's 9%–13% range, with residual score elevation in US Crohn's disease (AUROC = 0.684, p = 0.0090) and Chinese type 2 diabetes (AUROC = 0.611, p = 0.00095).
- **qPCR denominator and RNA censoring:** The *baiF* gDNA ΔCt contrast partly reflects a strong shift in the 16S denominator (raw *baiF* p = 0.372 vs. raw 16S p = 8.02 × 10⁻⁶), though 16S-adjusted OLS confirms an independent *baiF* association (p = 0.0101). For fecal RNA qPCR, 17 of 47 samples are right-censored at the detection limit (CT ≥ 39.9), yielding a borderline two-sided result (AUROC = 0.643, two-sided p = 0.100, covariate-adjusted OLS p = 0.553).
- **Metadata and scope notes:** All 104 US-CRC records carry a placeholder participant identifier (limiting cross-study uniqueness checks), the 29 core markers include 1 CRC-depleted species (noted in Methods though omitted in Results prose), and secondary gene-family and virulence-gene tables not staged in the public bundle were not audited.

### 4. Clinical and editorial implications
For clinicians and editors, this study exemplifies how multi-cohort design and external geographic validation produce durable microbiome biomarkers. While stool metagenomics alone is not a standalone replacement for colonoscopy—and non-CRC gastrointestinal inflammation such as Crohn's disease can still elevate risk scores—the underlying cross-population signal is robust and reproducible.

### 5. What additional evidence would complete full scope
Staging the remaining secondary gene-family and virulence-gene tables would allow verification of the secondary pathway-enrichment claims not covered in this offline bundle, though the primary taxonomic, functional, and cross-cohort classification conclusions already hold.

### Figure 1 · Plain-English Summary: Cross-Country CRC Signatures Replicate Cleanly

![Figure 1 · Plain-English Summary: Cross-Country CRC Signatures Replicate Cleanly](./figures/fig1_layer1_plain_english.png)

*Multi-study leave-one-country-out models achieve mean AUROC 0.839 (species) and 0.834 (KEGG) across 5 discovery cohorts (575 samples) and 0.802 across 3 external cohorts in 2 unseen countries (two in Italy, one in Japan; 193 samples), beating single-study transfer (0.743).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the primary empirical claims—29/29 core CRC species (discovery FDR < 10⁻⁵) surviving CLR covariate adjustment and German-cohort exclusion (sensitivity FDR < 0.05), cross-country LOSO discrimination (AUROC 0.839), 3-cohort / 2-additional-country external validation (AUROC 0.802), KEGG functional transfer (AUROC 0.834), and halved average external healthy-control false-positive rates—replicate cleanly on the original 768-sample, 7-country dataset.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_01/reproduce_audit.py` (`audit_metrics.json`) directly on the official Zenodo `crc_meta` species, KEGG, qPCR, and metadata tables (see Figure 2).

### Table 2.1 · Summary of Core Replication Checks and Stress Tests

| Claim / Check | Cohort / Design | Reconstructed Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **Core CRC Taxa** (FDR < 10⁻⁵) | 5 discovery cohorts (N = 575, 849 species) | **29 core species** (28 enriched, 1 depleted); 87 at FDR < 0.005 | CLR + Covariate OLS (N = 567, FDR < 0.05): **29/29**; No-DE (N = 455, FDR < 0.05): **29/29** | Holds |
| **Species LASSO LOSO** | Leave-one-study-out (5 cohorts, N = 575) | Mean **AUROC = 0.8392** (range 0.7341–0.9253) | Beats single-study transfer (**0.7428**, gain +0.0964); 849-species screen pooled | Holds |
| **3-Cohort External Validation** | IT-CRC (53), IT-CRC-2 (60), JP-CRC (80) (N = 193, 2 countries) | Mean **AUROC = 0.8021** (0.8089 / 0.7768 / 0.8206) | Early **0.8054** / Late **0.8732**; score diff 135 vs 138 cases p = 0.0480 | Holds |
| **Cross-Disease Specificity** | 5-model avg on ext. controls (409) & diseases (310) | Control FPR **18.83% → 9.05%** (halved); Disease **26.32% → 20.52%** | US-HMP CD AUROC **0.6838**; CN-T2D **0.6109** | Holds (bounded) |
| **KEGG Functional LOSO** | 7,955 filtered KEGG KOs (N = 575) | Mean **AUROC = 0.8336** | Matches species-level cross-country discrimination | Holds |
| **qPCR *baiF* & CMH Clusters** | DE qPCR (N = 47) & CMH (N = 268–285) | gDNA **AUROC = 0.7815** (p = 0.0011); Rectum OR **2.514** | 16S-adjusted OLS p = 0.0101; RNA censored 17/47 (p = 0.100) | Holds (bounded) |

### 1. Cohort Accounting and Univariate Marker Robustness
- **Question answered:** How are the 768 samples distributed across cohorts and countries, what does the participant-ID check establish, and do the 29 core CRC species survive compositional transformation, confounder adjustment, and dropping the German cohort?
- **Method and result:** Across the **768** CRC and control samples in 8 cohorts spanning 7 countries—5 discovery cohorts (N = 575: 285 CRC, 290 controls; `CN-CRC` 128 [largest], `DE-CRC` 120, `FR-CRC` 114, `AT-CRC` 109, `US-CRC` 104) and 3 external cohorts in 2 additional countries (N = 193: `IT-CRC` 53, `IT-CRC-2` 60, `JP-CRC` 80)—zero `External_ID` strings appear in more than one study (`n_cross_study_dup_ids = 0`). However, all **104** `US-CRC` records carry the placeholder `TODO` (`us_crc_external_id_todo_count = 104`); this check therefore cannot prove 768 unique participants or rule out all overlap, though it provides no evidence of duplication. Applying the paper's exact prevalence/abundance filter (relative abundance > 10⁻³ in at least 3 of 5 discovery studies) retains **849 species**. Stratified (blocked) Wilcoxon testing—accounting for study and China colonoscopy-timing strata—identifies **87 species** at BH-FDR < 0.005 and exactly **29 core species** at the discovery threshold of **BH-FDR < 10⁻⁵** (max p = 3.02 × 10⁻⁷; 28 enriched, 1 depleted). Re-testing all 849 species after a centered log-ratio (CLR) transformation via OLS adjusting for study/colonoscopy block, age, sex, BMI, and log library size across all **567** complete records retains all **29 of 29** core species at the sensitivity threshold of **BH-FDR < 0.05** (max FDR = 4.08 × 10⁻⁵) with identical sign. Dropping the entire German cohort (`DE-CRC`, 120 samples, where cases were sampled post-colonoscopy; remaining N = 455) likewise retains **29 of 29** core species at sensitivity **BH-FDR < 0.05**.
- **What this establishes:** The univariate CRC microbiome signature is not an artifact of compositionality, basic demographic confounding, or the post-colonoscopy German cohort.

### 2. Cross-Country Classification: Single-Study Transfer vs. Multi-Study LOSO and External Validation
- **Question answered:** Does pooling training cohorts improve out-of-country discrimination compared with training on a single country, and does the pooled model hold up on three external cohorts in two additional countries?
- **Method and result:** Using a SIAMCAT-style L1-penalized logistic regression (LASSO) pipeline with log10 transformation, training-set-only standardization, and inner cross-validation for regularization selection—note that the initial 849-species prevalence/abundance filter used all 5 discovery studies prior to study holdout, so the feature universe (unlike model weights) was not strictly unseen—we evaluated all 20 single-study-to-study transfers (mean **AUROC = 0.7428**) against 5-cohort leave-one-study-out (LOSO) models (mean **AUROC = 0.8392**, a gain of **+0.0964**; per-cohort AUROCs: `FR-CRC` 0.8157, `AT-CRC` 0.8585, `CN-CRC` 0.8624, `US-CRC` 0.7341, `DE-CRC` 0.9253). Training on all 5 discovery cohorts and predicting the 3 reserved external cohorts across 2 additional countries (N = 193) yields mean **AUROC = 0.8021** (`IT-CRC` 0.8089, `IT-CRC-2` 0.7768, `JP-CRC` 0.8206). Stratifying discovery LOSO predictions by AJCC stage shows strong early-stage discrimination (**0.8054** for 135 stages I–II cases vs. 290 controls) and late-stage discrimination (**0.8732** for 138 stages III–IV cases vs. 290 controls); the reported Mann–Whitney test (**p = 0.04803**) compares predicted risk scores directly between the 135 early-stage and 138 late-stage cases (not a formal test of the difference between the two AUROCs).
- **Qualification:** External validation confirms cross-cohort reproducibility on the original 8-study release, not prospective clinical screening performance in asymptomatic general populations.

### 3. External Specificity Against Healthy Controls and Non-CRC Diseases
- **Question answered:** When a decision cutoff is calibrated to a 10% false-positive rate on training controls, does multi-study pooling reduce false positives in unrelated external cohorts?
- **Method and result:** Averaging false-positive rates across the five fitted single-study models versus the five fitted LOSO models on the same **409 external healthy controls** and **310 non-CRC disease patients** (type 2 diabetes, Parkinson's disease, ulcerative colitis, Crohn's disease) from 5 non-CRC studies shows that pooling halves healthy-control FPR (**18.83% → 9.05%**, halving applies to controls only) and lowers non-CRC disease FPR (**26.32% → 20.52%**). However, within-cohort ranking shows residual score elevation in US Crohn's disease (AUROC = 0.6838, p = 0.00902) and Chinese type 2 diabetes (AUROC = 0.6109, p = 0.00095), confirming that cross-disease specificity is improved by pooling but remains imperfect.

### 4. Functional KEGG LOSO, *baiF* qPCR, and Co-Occurrence Clusters
- **KEGG functional LOSO:** Filtering `KEGG_profiles_crc_meta.tsv` (max > 10⁻⁶ in ≥ 3 discovery studies) yields **7,955** KEGG orthologues. An approximate LASSO LOSO re-implementation (nested top-1,600 AUC pre-filter, fixed C = 0.2) achieves mean **AUROC = 0.8336**, closely matching taxonomic performance.
- ***baiF* qPCR validation (N = 47):** Genomic DNA ΔCt (*baiF* − 16S) reproduces CRC discrimination (**AUROC = 0.7815**, two-sided p = 0.001115) and correlates with metagenomic *Clostridium* bile-acid producers (r = 0.3747, p = 0.00945). Decomposing ΔCt reveals that raw *baiF* Ct alone is non-significant (p = 0.3719) whereas raw 16S Ct differs strongly (p = 8.02 × 10⁻⁶); nonetheless, regressing *baiF* on CRC while adjusting for 16S, age, sex, and BMI confirms an independent CRC signal (p = 0.01011). Fecal RNA qPCR is right-censored in **17 of 47** samples (CT ≥ 39.9), yielding AUROC = 0.6426 (one-sided p = 0.04988, two-sided p = 0.09976, covariate OLS p = 0.5525).
- **Co-occurrence clusters:** Ward/Jaccard clustering of the 28 CRC-enriched core species and stratified Cochran–Mantel–Haenszel testing replicate enrichment of the *Porphyromonas* cluster in rectal tumors (**OR = 2.5142**, p = 0.001132, N = 268) and the *Clostridiales* cluster in female CRC patients (**OR = 1.7492**, p = 0.026868, N = 285).

### Figure 2 · Per-Cohort AUROC Across 8 Studies (7 Countries) & Cross-Disease Specificity

![Figure 2 · Per-Cohort AUROC Across 8 Studies (7 Countries) & Cross-Disease Specificity](./figures/fig2_layer2_per_cohort_and_specificity.png)

*Left: Every discovery (LOSO) and external validation cohort achieves strong CRC discrimination (0.734–0.925). Right: Average false-positive rates across 5 model configurations drop from 18.8% to 9.1% on 409 external controls (halved) and from 26.3% to 20.5% on 310 non-CRC disease samples.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_01/reproduce_audit.py` against `data/case_01/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (61 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Wirbel et al., *Nature Medicine* (2019), DOI `10.1038/s41591-019-0406-6`, PMCID `PMC7984229`.
- **Deposited code & data:** `zellerlab/crc_meta` (including `files/qPCR/qPCR_values.tsv`) and Zenodo release tables `meta_all.tsv`, `species_profiles_g2_l75_motus2.0.0.tsv`, and `KEGG_profiles_crc_meta.tsv`.
- **Unstaged artifacts (outside audit scope):** eggNOG orthologous-group profiles, KO-to-GMM mappings, and pan-cohort HMM virulence abundance matrices (*fadA*, *pks*, *bai*, *bft*).

### 2. Model Specifications & Departures from Original R Pipeline
- **Blocked Wilcoxon & CLR OLS:** Exact stratified rank-sum test blocking by `Study` (with `CN-CRC` split by `Sampling_rel_to_colonoscopy`) plus BH-FDR across 849 filtered species (max > 1e-3 in ≥ 3 discovery studies). CLR sensitivity adds pseudocount 1e-5, centers per sample, and fits OLS `y ~ CRC + Age + BMI + log_lib + Gender + block` on N = 567 complete cases.
- **SIAMCAT-style Species LASSO (`_siamcat_lasso`):** `log10(x + 1e-5)` followed by training-split z-scoring (`ddof=1`), 10-fold `StratifiedKFold(random_state=42)` with inner 3-fold `StratifiedKFold(random_state=100)` selecting `C` over `np.logspace(-2, 1, 7)` by average precision (requiring mean ≥ 5 non-zero features) using `LogisticRegression(penalty='l1', solver='liblinear')`. External FPR thresholds are calibrated at the 90th percentile of out-of-fold training-control probabilities.
- **KEGG Functional LOSO (approximate re-implementation):** 5-fold CV, `pseudo=1e-9`, nested in-fold top-1,600 univariate AUC feature pre-filter, fixed C = 0.2 across 7,955 filtered KOs.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_01
uv run --frozen python case_01/reproduce_audit.py
uv run --frozen python case_01/make_figures.py
```

### Table 3.1 · Cohort Accounting and Eligibility

| Cohort / Subset | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| 8-study CRC total (7 countries) | `meta_all.tsv` | 768 samples (0 cross-study dup IDs; 104 US-CRC `TODO`) | Full discovery + validation dataset (ID check limited by US placeholders) |
| Discovery (5 studies, 5 countries) | `meta_all.tsv` | 575 samples (285 CRC, 290 CTR: CN 128, DE 120, FR 114, AT 109, US 104) | Core markers (849 species), LOSO, KEGG LOSO |
| CLR complete-case / No-DE | `meta_all.tsv` | 567 complete records / 455 samples (excl. DE-CRC) | Covariate-adjusted CLR OLS & DE-exclusion stress tests (FDR < 0.05) |
| External validation (3 studies, 2 countries) | `meta_all.tsv` | 193 samples (IT-CRC 53, IT-CRC-2 60, JP-CRC 80) | External-cohort generalization benchmark |
| External non-CRC cohorts | `meta_all.tsv` | 409 healthy controls; 310 disease patients | Specificity testing across T2D, PD, UC, CD |
| DE *baiF* qPCR / CMH subsets | `qPCR_values.tsv` / `meta_all.tsv` | 47 paired DNA/RNA; 268–285 CRC cases | Targeted qPCR validation & anatomical/sex CMH |

### Table 3.2 · Core Markers, LOSO, External Validation & Specificity Metrics

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| External_ID cross-study check & US placeholders | `n_cross_study_dup_ids` / `us_crc_external_id_todo_count` | 0 / 104 | 0 shared IDs across studies, but all 104 US-CRC records use `TODO`; cannot prove 768 unique people |
| Core CRC species (discovery FDR < 10⁻⁵) | `n_core_fdr_1e5` | 29 | 28 enriched, 1 depleted (`core29_max_p` = 3.02069e-07); 87 at FDR < 0.005 |
| CLR + covariate OLS survival | `n_core_clr_cov_sig` | 29 | 29/29 same sign at sensitivity FDR < 0.05 (N = 567, `core29_clr_cov_max_fdr` = 4.07954e-05) |
| DE-cohort exclusion survival | `n_core_no_de_sig` | 29 | 29/29 at sensitivity FDR < 0.05 (N = 455; CN-CRC 128 is largest) |
| Species LASSO LOSO mean AUROC | `species_loso_mean_auc` | 0.8392 | FR 0.8157, AT 0.8585, CN 0.8624, US 0.7341, DE 0.9253 (849-species screen pooled) |
| Single-study transfer mean AUROC | `species_transfer_mean_auc` | 0.7428 | 20 ordered single-study pairs; LOSO gain = +0.0964 |
| 3-cohort external validation AUROC (2 countries) | `species_ext_val_mean_auc` | 0.8021 | IT-CRC 0.8089, IT-CRC-2 0.7768, JP-CRC 0.8206; Early 0.8054 / Late 0.8732 (`stage_p` = 0.04803 compares 135 early vs 138 late scores) |
| External healthy-control FPR (5-model avg) | `ext_ctr_fpr_single` / `ext_ctr_fpr_loso` | 0.1883 → 0.0905 | Average over 5 model configs on same 409 external controls (halved applies to controls only) |
| External non-CRC disease FPR (5-model avg) | `ext_dis_fpr_single` / `ext_dis_fpr_loso` | 0.2632 → 0.2052 | Average over 5 model configs on same 310 disease samples (US-HMP CD `ushmp_cd_auc` = 0.6838; CN-T2D `cnt2d_auc` = 0.6109) |
| KEGG functional LOSO AUROC | `kegg_loso_mean_auc` | 0.8336 | 7,955 filtered KOs (`n_kegg_filtered`) |
| DE *baiF* qPCR gDNA / RNA | `qpcr_dna_auc` / `qpcr_rna_auc` | 0.7815 / 0.6426 | gDNA p = 0.001115 (16S-OLS p = 0.01011); RNA 17/47 censored (p = 0.09976) |
| CMH *Porphyromonas* / *Clostridiales* | `cmh_porph_rectum_or` / `cmh_clost_female_or` | 2.5142 / 1.7492 | Rectum p = 0.001132 (N = 268); Female p = 0.026868 (N = 285) |
