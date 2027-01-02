# Multimodal integration of radiology, pathology and genomics for prediction of response to PD-(L)1 blockade in patients with non-small cell lung cancer

**Independent Audit Brief · `CASE_28`** — **Verdict: Fragile / Substantially Overstated**

*Published accuracy scores reproduce closely from the released tables, but gains over the standard protein stain are not statistically clear and the 'automated' model encodes pathologist gating.*

- **Paper:** Vanguri et al., Nature Cancer (2022)
- **DOI:** [10.1038/s43018-022-00416-8](https://doi.org/10.1038/s43018-022-00416-8)
- **Full Text:** [PMC9586871](https://pmc.ncbi.nlm.nih.gov/articles/PMC9586871/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_28_audit_brief.pdf](./case_28_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_28
uv run python case_28/reproduce_audit.py
uv run python case_28/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Published top score** | `80% replicated` | The main AI model's overall ranking score reproduced cleanly from the released tables and clearly beat mutation-count and simple averaging baselines. |
| **Vs. standard stain** | `No clear edge` | On the same 201 patients, the full AI model did not clearly outperform the standard protein-stain score alone or simpler two-data and tabular models. |
| **Automated model leak** | `105/105 pre-gated` | The 'fully automated' model only received tissue-texture scores when a pathologist had already marked the stain positive—and scored worse when missing. |

> [!WARNING]
> **What did we find?**
>
> The headline prediction scores in this lung-cancer immunotherapy study reproduced closely from the journal's released patient-level tables across 247 patients, and the main AI model genuinely outperformed a mutation-count score, a scan-only score, and a simple average of all tests. However, when compared fairly on the same patients, the full AI model did not show a statistically clear advantage over the routine protein-stain test already used in clinics, a simpler two-test version without tissue slides, or basic statistical combinations. In addition, the version described as 'fully automated' still depended on whether a pathologist had already judged the tissue stain positive, and several survival and confidence numbers in the article text differed from the released data tables.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the paired statistical checks, missingness tests, and table audits.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact tables, provenance, discrepancies, and commands to reproduce everything.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Modern immunotherapy drugs help a patient's own immune system recognize and attack lung cancer. These treatments can produce dramatic, long-lasting remissions, yet only about **1 in 4 patients** with advanced lung cancer actually respond. Right now, doctors rely mainly on two routine lab tests to guess who will benefit: a microscope stain that checks whether tumor cells display a specific immune-checkpoint protein, and a genetic test that counts how many DNA mutations the tumor carries. Neither test is accurate enough on its own.

This study asked whether an artificial-intelligence model could predict immunotherapy response much more accurately by combining **three routine sources of hospital data** collected before treatment: chest CT scans, digitized microscope slides of the tumor stain, and DNA sequencing results from tumor biopsies.

### What was measured and how

The authors assembled records for **247 patients** with advanced non-small cell lung cancer treated with immunotherapy at a single cancer center (Memorial Sloan Kettering). Across those 247 patients, **62 patients (25%) responded** (their tumors shrank or disappeared) and **185 patients (75%) did not respond** (their cancer stayed the same or grew).

Not every patient had every test available:

- **247 patients** had tumor DNA sequencing,
- **201 patients** had a recorded routine protein-stain percentage from a pathologist (46 were missing in the released patient table),
- **187 patients** had chest CT scans with clearly measurable tumor spots outlined by radiologists, and
- **105 patients** had automated texture measurements extracted from digitized microscope slides—specifically those whose tumors had already been marked stain-positive by a pathologist.

Because the raw CT scan images, gigapixel microscope slides, and neural-network training code were not included in the public data release, our audit checked everything directly from the **official patient-level prediction, feature, and survival tables** published alongside the article.

### Key concepts and numbers, explained

A few everyday ideas make the results easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Immunotherapy & response** | Drugs that release the brakes on immune cells so they can attack tumors. A 'responder' is a patient whose tumor shrank substantially or disappeared after treatment. |
| **Protein-stain score & mutation count** | The two standard clinic tests already approved to guide treatment: the percentage of tumor cells showing a target protein under the microscope, and the total number of DNA mutations in the tumor. |
| **Ranking score (0% to 100%)** | How often a model gives a higher risk score to a non-responder than to a responder. 50% is no better than a coin flip; 100% is perfect separation. |
| **Matched-patient comparison** | Comparing two prediction tools on the exact same set of patients. If one tool is tested on 247 people and another on 201 people, raw scores can look further apart than they really are. |
| **Informative missingness** | When the mere fact that a measurement is present or missing gives away the answer. Here, automated microscope texture was only computed for patients already judged stain-positive by a pathologist—so 'having texture data' quietly signaled a much higher chance of responding. |
| **Four-month progression ratio** | Compares how many patients in the highest-risk quarter had their cancer worsen within 4 months versus patients in the lowest-risk quarter. |

### What our audit found

We independently recomputed every major comparison from the journal's released tables and found a clear split between **what replicated** and **what proved fragile**:

1. **The headline scores reproduced cleanly.** Recomputing the main multi-data AI model from the released out-of-sample predictions gave an **80% ranking score** across all 247 patients—matching the paper's published headline. That model clearly beat the mutation-count test (**61%**), the scan-only average (**65%**), and a simple average of all tests (**72%**).
2. **On the same patients, the full AI model did not clearly beat the standard protein stain or simpler models.** Among the 201 patients who had a routine protein-stain score, the full AI model scored **80%** versus **73% to 74%** for the protein stain alone—a gap small enough that it could easily occur by chance in a 201-patient sample. Likewise, removing the microscope slides altogether (keeping only CT scans plus DNA) scored **76%**, and simple standard statistical models built on the exact same cross-validation splits scored **74% to 75%**, with no statistically clear gap behind the full deep-learning model.
3. **The 'fully automated' version still relied on a pathologist's yes-or-no gate.** The paper highlighted a **78%** three-data model that left out the pathologist's numeric stain percentage. However, automated slide texture was only extracted for the **105 patients** whose slides a pathologist had already judged stain-positive—and **40%** of those patients responded, compared with only **14%** of the **142 patients** without slide texture. Just knowing whether a patient had slide-texture data or not scored **67%** all by itself. Even more telling, among the 142 patients without slide texture, adding that automated slide channel actually lowered accuracy (**74% vs. 80%** for scans plus DNA alone).
4. **Several numbers in the article text did not match the journal's own data tables.** The gene-mutation survival risk numbers in the text differed noticeably from the released survival table, two published confidence ranges were narrower or shifted relative to the tables, the 4-month cancer-progression ratio recomputed from the released survival curves was **3.1** (with a wide uncertainty range of **2.0 to 4.8**) rather than the text's **3.8** (with an unusually tight **3.7 to 4.0**), and the released patient table had **46 missing protein-stain values** even though Table 1 listed zero missing.

> [!WARNING]
> **What should I take away?**
>
> Combining chest scans, pathology, and tumor DNA is a sensible direction, and the main published ranking scores replicate faithfully on the released tables. At the same time, the study's sample of 247 patients from a single hospital is too small to establish a clear statistical edge over the routine protein-stain test or simpler models, the 'fully automated' version implicitly reuses a pathologist's positive-stain filter, and several reported text statistics conflict with the official data tables.
>
> Our verdict is **Fragile**. Prospective multi-hospital testing—where automated slide analysis runs without pathologist pre-screening and is tested head-to-head against routine clinical scores—is needed before clinical adoption.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently evaluates *Vanguri et al.* (*Nature Cancer*, 2022, PMC9586871), which integrates chest CT radiomics, digitized PD-L1 immunohistochemistry (IHC) texture, and MSK-IMPACT genomic features using a dynamic attention-based multiple-instance learning model with masking (DyAM) to predict objective response (CR/PR vs. SD/PD) to PD-(L)1 blockade in 247 patients with advanced non-small cell lung cancer (NSCLC). *Scope disclosure:* raw DICOM CT scans, gigapixel PD-L1 whole-slide images, and end-to-end DyAM neural training scripts are not included in the public release (the linked `luna` repository provides data-ingestion and tile-processing utilities only). Accordingly, this audit evaluates the complete patient-level 10-fold cross-validation predictions, feature tables, and survival/summary tables released as official Nature Cancer Source Data.

### 1. Clinical and scientific question
FDA-approved single-modality biomarkers for PD-(L)1 blockade in advanced NSCLC—tumor PD-L1 tumor proportion score (TPS) and tumor mutational burden (TMB)—leave substantial response heterogeneity unexplained. Vanguri et al. asked whether an attention-weighted multimodal deep-learning model (DyAM) combining CT radiomics, PD-L1 IHC texture, and clinical sequencing improves response discrimination and early progression-free survival (PFS) stratification over unimodal clinical biomarkers and linear averaging, and whether an automated IHC texture variant (IHC-G) can replace manual pathologist TPS scoring.

### 2. What held up
- **Exact headline AUC replication with minimal fold-pooling inflation:** Recomputing pooled 10-fold cross-validation ROC-AUCs and DeLong 95% confidence intervals from the released out-of-fold predictions closely reproduces Abstract and Figure 5c estimates: primary multimodal DyAM (`DyAM Rad+IHC-A+Gen+PDL1`) achieves AUC = 0.798 (95% CI 0.735–0.861, N = 247; reported 0.80), with per-fold mean AUC = 0.779, within-fold z-standardized pooled AUC = 0.782, and responder average precision = 0.560. Automated 3-mode DyAM (`DyAM Rad+IHC-G+Gen`) reproduces at AUC = 0.783 (reported 0.78), bimodal `DyAM Rad+Gen` at 0.759 (reported 0.76), `LR PDL1-TPS` at 0.729 (N = 201; reported 0.73), `LR Gen-Only-TMB` at 0.606 (N = 247; reported 0.61), and `LR Multimodal-Average` at 0.724 (N = 247; reported 0.72) (see Figure 1).
- **Statistically significant superiority over TMB, radiology averaging, and multimodal LR averaging:** On matched patient denominators, two-sided paired DeLong tests confirm that primary DyAM significantly outperforms `LR Gen-Only-TMB` (dAUC = +0.192, p = 8.54e-06, N = 247), `LR Rad-Average` (dAUC = +0.154, p = 0.00046, N = 187), and `LR Multimodal-Average` (dAUC = +0.074, p = 0.0127, N = 247).
- **Stronger early PFS quartile separation than LR averaging:** Recomputing 4-month Kaplan–Meier progression rates from Source Data confirms that DyAM separates extreme quartiles more sharply than linear multimodal averaging (Q4/Q1 progression ratio = 3.11 vs. 1.71 for LR averaging; N = 62 per quartile).

### 3. What weakens the headline claims
- **No statistically significant gain over PD-L1 TPS, bimodal Rad+Gen, or matched-fold tabular baselines:** On the matched PD-L1 cohort (N = 201), primary DyAM (AUC = 0.803) does not significantly outperform `LR PDL1-TPS` (AUC = 0.729; dAUC = +0.074, 95% CI -0.016 to +0.164, p = 0.105) or the raw continuous PD-L1 Score directly (AUC = 0.744; dAUC = +0.060, 95% CI -0.026 to +0.145, p = 0.172). Across all 247 patients, full 3-mode DyAM does not significantly beat bimodal `DyAM Rad+Gen` (AUC = 0.759; dAUC = +0.039, p = 0.131), a matched-fold 10-fold logistic stack of unimodal scores without missingness indicators (AUC = 0.751; dAUC = +0.047, p = 0.129), or a simple 10-fold logistic model on raw PD-L1 and TMB features alone (AUC = 0.738; dAUC = +0.060, p = 0.094) (see Figure 1).
- **Pathologist-gated informative missingness in the 'fully automated' IHC-G model:** IHC texture features were extracted only for slides judged PD-L1-positive (TPS >= 1%) by a thoracic pathologist: 105 of 105 IHC-present patients have PD-L1 > 0 (40.0% responders, 42/105), whereas the remaining 142 IHC-missing patients have only a 14.1% responder rate (20/142). Consequently, the binary missingness mask alone achieves AUC = 0.668 (95% CI 0.601–0.736, Fisher p = 5.98e-06, N = 247). Inside the IHC-missing subgroup (N = 142), `DyAM Rad+IHC-G+Gen` actually underperforms bimodal `DyAM Rad+Gen` (AUC = 0.736 vs. 0.797; paired DeLong dAUC = -0.061, p = 0.0493), showing that the automated model's apparent lift depends on the pathologist-defined presence mask rather than independent automated pathology gain.
- **Prose-versus-Source-Data numerical discrepancies:** Multiple published text figures diverge materially from the journal's own Source Data tables, including Figure 4a multivariable genomic Cox hazard ratios (EGFR 2.14 vs. 3.47; STK11 2.53 vs. 1.61; TMB 0.14 vs. 0.08), Figure 4c and Figure 3e 95% CIs, Figure 6b 4-month PFS progression rates and ratio (reported 21% vs. 79%, ratio 3.8 [95% CI 3.7–4.0] vs. Source Data 25.8% vs. 80.3%, ratio 3.11 [binomial 95% CI 2.00–4.83]), and Table 1 PD-L1 missingness (0 missing reported vs. 46 missing in patient-level Source Data).

### 4. Clinical and editorial implications
For clinical oncologists and editors, this audit underscores two actionable cautions. First, in single-center multimodal cohorts of modest size (N = 247, 62 responders), point-estimate AUC gains over an established single biomarker (PD-L1 TPS) require formal matched-denominator hypothesis testing and stronger statistical power before claiming clinical superiority. Second, masking architectures that treat absent modalities as an input channel can inadvertently absorb clinical triage or pathologist gating—so any 'fully automated' pathology claim must extract features uniformly across PD-L1-negative and PD-L1-positive slides alike.

### 5. What evidence would resolve uncertainty
A multi-institutional external validation cohort powered for paired DeLong comparisons against routine PD-L1 TPS and simple tabular baselines, end-to-end automated IHC extraction run identically on PD-L1-negative and PD-L1-positive slides (eliminating pathologist gating), release of the complete DyAM training code, and an editorial erratum reconciling the Figure 4a, 4c, 3e, 6b, and Table 1 discrepancies with the published Source Data would resolve the remaining uncertainties.

### Figure 1 · Pooled 10-Fold Cross-Validated ROC-AUC Comparison Against Clinical, Bimodal, and Tabular Baselines

![Figure 1 · Pooled 10-Fold Cross-Validated ROC-AUC Comparison Against Clinical, Bimodal, and Tabular Baselines](./figures/fig1_model_auc_comparison.png)

*Pooled out-of-fold ROC-AUC with 95% DeLong confidence intervals recomputed from Nature Cancer Source Data (MOESM17 and MOESM3; N = 247 NSCLC patients total, N = 201 with recorded PD-L1 TPS, N = 187 with segmented CT lesions). Vertical dashed line = 0.50 chance; dotted line = 0.798 primary DyAM reference. Brackets report two-sided paired DeLong p-values versus DyAM Rad+IHC-A+Gen+PDL1 on matched patient denominators (ns = p >= 0.05), except the binary IHC missingness mask alone, which reports its two-sided Fisher exact p-value against response.*

> [!WARNING]
> **Why the Verdict Is 'Fragile'**
>
> We assign **Fragile** (`reproduced_fragile`) because the headline out-of-fold AUCs replicate faithfully and confirm real gains over TMB, radiology averaging, and simple multimodal averaging, yet matched paired tests show no statistically significant advantage over PD-L1 TPS, bimodal Rad+Gen, or matched-fold tabular logistic baselines; the 'fully automated' IHC-G model relies on a pathologist-gated missingness mask and degrades in IHC-missing patients; and multiple prose statistics diverge from the released Nature Cancer Source Data.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed statistics in this walkthrough are deterministically reproduced offline by `reproduce_audit.py` (`audit_metrics.json`) directly from the official Nature Cancer Source Data Excel workbooks (`MOESM3`, `MOESM5`, `MOESM6`, `MOESM8`, and `MOESM17`) across the N = 247 NSCLC multimodal cohort (see Figure 2).

### Table 2.1 · Summary of Core Replications, Matched Comparisons, Missingness Tests, and Source-Data Audits

| Audit Check / Claim | Cohort & Denominator | Published / Replicated Result | Audit Control / Comparison Result | Audit Assessment |
| --- | --- | --- | --- | --- |
| **C1a · Headline DyAM Discrimination & Weak Baselines** | Full N = 247 (62 R / 185 NR); Rad N = 187 | DyAM pooled AUC = **0.798** (95% CI 0.735–0.861; text 0.80); foldMean = **0.779**, zPool = **0.782** | Paired DeLong vs. TMB (0.606): **dAUC = +0.192** (p = 8.54e-06); vs. Rad-Avg (0.647): **+0.154** (p = 0.00046); vs. LR Multimodal-Avg (0.724): **+0.074** (p = 0.0127) | Replicated & significant |
| **C1b · Matched Tests vs. PD-L1 TPS, Bimodal & Tabular Baselines** | PD-L1 N = 201; Full N = 247 (same 10 folds) | DyAM = **0.803** (N = 201) / **0.798** (N = 247) | vs. `LR PDL1-TPS` (0.729): **p = 0.105**; vs. raw PD-L1 Score (0.744): **p = 0.172**; vs. `DyAM Rad+Gen` (0.759): **p = 0.131**; vs. 10-fold LR Stack (0.751): **p = 0.129**; vs. Raw TPS+TMB LR (0.738): **p = 0.094** | Fragile (all p >= 0.05) |
| **C2 · Informative Missingness in 'Automated' IHC-G Model** | Full N = 247; IHC+ N = 105; IHC- N = 142 | `DyAM Rad+IHC-G+Gen` pooled AUC = **0.783** (text 0.78) | **105/105** IHC+ patients have PD-L1 > 0 (40.0% vs. 14.1% responders); binary mask alone AUC = **0.668** (Fisher p = 5.98e-06). Inside IHC- (N = 142): IHC-G **0.736** vs. Rad+Gen **0.797** (**dAUC = -0.061**, p = 0.0493) | Fragile (pathologist-gated) |
| **C3 · Fig. 6b/6c 4-Month PFS Quartile Progression Ratio** | Q1 (N = 62) vs. Q4 (N = 62) in `MOESM8` | Prose: 21% vs. 79%, ratio **3.8** (95% CI **3.7–4.0**) | KM Source Data (`6B-DyAM`): 25.8% (16/62) vs. 80.3% (49/62), ratio = **3.110** (binomial 95% CI **2.00–4.83**; Poisson **1.77–5.47**). Matches `6C` m = 1 (**3.841 ± 0.130**), not `6B`; still beats LR (**1.705**) | Discrepant CI & ratio |
| **C4 · Fig. 4a Cox aHRs, Fig. 4c/3e CIs & Table 1 Missingness** | Full N = 247 (`MOESM3`, `MOESM5`, `MOESM6`) | Prose aHRs: EGFR **2.14**, STK11 **2.53**, TMB **0.14**; Table 1 PD-L1 missing = **0** | Source Data (`4A`): EGFR **3.469**, STK11 **1.605**, TMB **0.079**; `4C` Gen-Comb CI **[0.577, 0.733]** (text [0.60, 0.80]); `3E` IHC-G-Valid CI **[0.601, 0.887]** (text [0.67, 0.81]); `1A` PD-L1 NaN = **46** | Multiple text-table mismatches |

### 1. Headline Discrimination Reproduction and Fold-Pooling Check
**Question:** Do the published 10-fold cross-validation ROC-AUCs reproduce from the released out-of-fold predictions, and is the pooled AUC inflated by score-scale shifts across folds?

**What we tested and found:** Merging patient-level metadata (`MOESM3` sheet `1A`) with out-of-fold prediction scores (`MOESM17`) on `main_index` yields an exact 247-patient alignment where the binary non-responder label (`SD/PD` = 1; 185 non-responders, 62 responders) matches `MOESM17` in 247/247 rows. Recomputing pooled ROC-AUCs and exact DeLong 95% confidence intervals reproduces every headline point estimate: `DyAM Rad+IHC-A+Gen+PDL1` = 0.7982 (95% CI 0.7353–0.8610; reported 0.80), `DyAM Rad+IHC-G+Gen` = 0.7826 (0.7160–0.8492; reported 0.78), `DyAM Rad+Gen` = 0.7593 (0.6928–0.8258; reported 0.76), `LR PDL1-TPS` = 0.7289 (0.6467–0.8111, N = 201; reported 0.73), `LR Gen-Only-TMB` = 0.6064 (0.5206–0.6923, N = 247; reported 0.61), `LR Gen-Combined` = 0.6548 (0.5766–0.7330, N = 247), `LR Rad-Average` = 0.6472 (0.5628–0.7316, N = 187), and `LR Multimodal-Average` = 0.7239 (0.6534–0.7944, N = 247; reported 0.72). Checking for cross-fold calibration drift shows only modest attenuation between pooled AUC (0.7982), within-fold z-standardized pooled AUC (0.7823), and unweighted 10-fold mean AUC (0.7787), ruling out severe fold-pooling inflation.

### 2. Matched-Denominator Paired DeLong Tests and Tabular Logistic Baselines
**Question:** When evaluated on identical patient denominators using formal paired hypothesis tests, does primary DyAM significantly outperform routine clinical biomarkers, bimodal DyAM, or simple matched-fold tabular baselines?

**What we tested and found:** Because `LR PDL1-TPS` is evaluated on N = 201 patients and `LR Rad-Average` on N = 187 patients whereas DyAM is evaluated on N = 247, fair statistical inference requires paired DeLong covariance tests restricted to each comparator's non-missing subset. Primary DyAM significantly outperforms `LR Gen-Only-TMB` (dAUC = +0.1918, 95% CI +0.1073 to +0.2762, p = 8.54e-06, N = 247), `LR Rad-Average` (dAUC = +0.1544, 95% CI +0.0680 to +0.2408, p = 0.000463, N = 187), and `LR Multimodal-Average` (dAUC = +0.0743, 95% CI +0.0158 to +0.1327, p = 0.0127, N = 247). However, on the matched PD-L1 subset (N = 201), DyAM (AUC = 0.8032) does not significantly outperform `LR PDL1-TPS` (AUC = 0.7289; dAUC = +0.0743, 95% CI -0.0156 to +0.1641, p = 0.105) or the raw `PD-L1 Score` from `MOESM3` (AUC = 0.7436; dAUC = +0.0595, 95% CI -0.0259 to +0.1449, p = 0.172). Across all 247 patients, adding pathology to bimodal `DyAM Rad+Gen` (AUC = 0.7593) is likewise non-significant (dAUC = +0.0389, p = 0.131).

**Matched-fold tabular proxy tests:** Using the exact 10 cross-validation fold assignments from `MOESM17`, we fit two lightweight L2-regularized logistic regression baselines (median imputation, standardization, `C=0.5`, `class_weight='balanced'`): (1) a stack of the four unimodal out-of-fold scores (`Rad`, `TPS`, `IHC`, `Gen`) with no missingness indicators (`Stack(Rad+TPS+IHC+Gen,nomiss)`), which achieves AUC = 0.7508 (95% CI 0.6849–0.8168; paired DeLong vs. DyAM dAUC = +0.0473, p = 0.129); and (2) a raw clinical-feature logistic model on `PD-L1 Score`, its missingness and positivity indicators, and `TMB` (`Raw(TPS+miss+pos+TMB,same10F)`), which achieves AUC = 0.7381 (95% CI 0.6685–0.8077; paired DeLong vs. DyAM dAUC = +0.0601, p = 0.0943). Thus, the public evidence cannot rule out that DyAM's numerical edge over PD-L1 TPS or simple tabular baselines reflects sampling variability in N = 247 patients.

### 3. Informative Missingness Confounding in the 'Fully Automated' IHC-G Model
**Question:** Does `DyAM Rad+IHC-G+Gen` (AUC = 0.7826) genuinely achieve automated multimodal gains without manual pathologist PD-L1 assessment?

**What we tested and found:** In the study workflow, digitized IHC texture extraction was performed only on slides adjudicated by a thoracic pathologist as PD-L1-positive (TPS >= 1%). Cross-tabulating `MOESM3 1A` against `MOESM17` confirms that **105 of 105 (100%)** patients with IHC scores have `PD-L1 Score > 0`, whereas the remaining **142 patients** have missing IHC features. Because PD-L1 positivity strongly predicts immunotherapy response, responder prevalence is **40.0% (42/105)** in IHC-present patients versus **14.1% (20/142)** in IHC-missing patients. Consequently, the binary missingness indicator alone (`~has_ihc`, encoding only whether the IHC channel is masked) attains AUC = **0.6684** (95% CI 0.6005–0.7364, two-sided Fisher exact p = 5.98e-06, N = 247) (see Figure 2A).

Evaluating `DyAM Rad+IHC-G+Gen` versus bimodal `DyAM Rad+Gen` within each stratum exposes the consequence of this gating: inside the IHC-missing subgroup (N = 142), `DyAM Rad+IHC-G+Gen` performs **significantly worse** than `DyAM Rad+Gen` (AUC = 0.7361 vs. 0.7971; paired DeLong dAUC = -0.0611, 95% CI -0.1219 to -0.0002, p = 0.0493). Inside the IHC-present subgroup (N = 105), the difference is non-significant (AUC = 0.7902 vs. 0.7430; dAUC = +0.0472, p = 0.239). Because DyAM's masking mechanism explicitly receives the IHC presence indicator—which is itself a pathologist-adjudicated TPS >= 1% flag—the model cannot be interpreted as independent of manual PD-L1 scoring.

### 4. Prose-Versus-Source-Data Reporting Discrepancies
**Question:** Do the secondary survival, confidence-interval, and cohort-table numbers reported in the manuscript text agree with the official Nature Cancer Source Data?

**What we tested and found:** Four quantitative discrepancies emerge directly from comparing the manuscript prose against the released Source Data workbooks (see Figure 2B): (1) In `MOESM6` sheet `4A` (N = 247 multivariable genomic Cox model), adjusted hazard ratios are EGFR = 3.469 (p = 0.000143), STK11 = 1.605 (p = 0.0104), and TMB = 0.079 (p = 0.000846), whereas the manuscript prose reports EGFR = 2.14 (p = 0.03), STK11 = 2.53 (p < 0.005), and TMB = 0.14 (p = 0.04); (2) confidence intervals in prose diverge from Source Data for `LR Gen-Combined` (`MOESM6 4C`: [0.5766, 0.7330] vs. prose [0.60, 0.80]) and `LR IHC-G-Valid` (`MOESM5 3E`: [0.6012, 0.8875] vs. prose [0.67, 0.81]); (3) recomputing 4-month Kaplan–Meier progression from `MOESM8 6B-DyAM` yields Q1 = 25.8% (16/62) and Q4 = 80.3% (49/62), giving ratio = 3.110 with binomial 95% CI [2.00, 4.83] and Poisson 95% CI [1.77, 5.47], whereas the prose reports 21% vs. 79% and ratio = 3.8 with an unusually narrow 95% CI [3.7, 4.0] that closely tracks the `MOESM8 6C-PFSR` reweighting table at multiplier m = 1 (3.841 ± 0.130) rather than the Figure 6b Kaplan–Meier curves; and (4) `MOESM3 1A` contains 91 patients at PD-L1 0%, 40 at 1–49%, 70 at >= 50%, and 46 missing (`NaN`), whereas Table 1 reports 114, 51, and 82 with zero missing values.

### Figure 2 · Informative IHC Missingness Confounding and Manuscript-Versus-Source-Data Discrepancies

![Figure 2 · Informative IHC Missingness Confounding and Manuscript-Versus-Source-Data Discrepancies](./figures/fig2_missingness_and_discrepancies.png)

*Panel A: ROC-AUC (truthful 0 to 1 scale with 95% DeLong CIs) for the binary IHC presence mask alone (cross-hatched red; 40% vs. 14% responder rate across IHC-present vs. IHC-missing patients, N = 247) and subgroup comparisons of automated DyAM Rad+IHC-G+Gen (hatched orange) versus bimodal DyAM Rad+Gen (solid navy) inside IHC-missing (N = 142, paired DeLong p = 0.049) and IHC-present (N = 105, all 105/105 with PD-L1 > 0, p = 0.239) patients. Panel B: Direct comparison of manuscript prose values (solid blue) against released Nature Cancer Source Data (hatched red) for Fig. 4a multivariable Cox adjusted hazard ratios (MOESM6 4A, N = 247) and the Fig. 6b 4-month PFS progression risk ratio (Q4 vs. Q1, N = 62 per quartile; whiskers show reported 95% CI [3.7, 4.0] versus recomputed binomial 95% CI [2.00, 4.83] from MOESM8 6B-DyAM).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

Every metric in this dossier is deterministically generated offline by `reproduce_audit.py` and serialized to `audit_metrics.json`. Raw DICOM CT scans, gigapixel PD-L1 whole-slide images, and DyAM neural training scripts are outside the public release (`luna` contains data-ingestion and tile-processing utilities only); all downstream analyses operate directly on the official Nature Cancer Source Data Excel workbooks (`MOESM3`, `MOESM5`, `MOESM6`, `MOESM8`, and `MOESM17`).

### Modeling & Statistical Specifications
- **ROC-AUC & paired DeLong inference:** Exact midrank structural-component DeLong covariance (`delong_roc_cov`, `delong_ci`, `paired_delong`) using two-sided normal approximation (`1.96 * SE`) on matched non-missing patient subsets. Responder average precision (`AP(R)`) is computed on `1 - y` against `-score` because `MOESM17` encodes non-responders (`SD/PD`) as 1.
- **Matched-fold tabular baselines:** Evaluated strictly on the exact `DyAM Rad+IHC-A+Gen+PDL1 fold` 10-fold partition using `Pipeline([SimpleImputer(strategy='median'), StandardScaler(), LogisticRegression(C=0.5, class_weight='balanced', max_iter=500)])`.
- **Kaplan–Meier 4-month progression ratio:** Computed from `MOESM8` sheets `6B-DyAM` and `6B-LR` by multiplying `1 - observed / at_risk` over `event_at <= 4.0` for `Q1` and `Q4` (N = 62 each), with log-scale binomial and Poisson 95% CIs.

### Reproducible Commands
```bash
DATA_DIR=data/case_28 python3 reproduce_audit.py
python3 make_figures.py
```

### Table 3.1 · Input Provenance, Cohort Accounting, and Scope Boundaries

| Artifact / Cohort Slice | Observed in Source Data | Manuscript Reported | Audit Note |
| --- | --- | --- | --- |
| `43018_2022_416_MOESM3_ESM.xlsx` (`1A`) | N = 247 (62 CR/PR, 185 SD/PD); PD-L1 known = 201, NaN = 46 | N = 247 (62 CR/PR, 185 SD/PD); Table 1 lists 0 missing PD-L1 | Exact 1:1 join on `main_index` with `MOESM17`; 247/247 response labels agree |
| `43018_2022_416_MOESM17_ESM.xlsx` | 10-fold CV out-of-fold scores, labels, and fold IDs (N = 247) | Pooled 10-fold CV ROC-AUCs (Abstract & Fig. 5c) | Primary source for exact DeLong CIs, fold-pooling checks, and paired tests |
| Modality availability (`MOESM17` + `MOESM3`) | Genomics = 247; PD-L1 TPS = 201; CT Rad = 187; IHC texture = 105 | Genomics = 247; PD-L1 TPS = 201; CT Rad = 187; IHC texture = 105 | 105/105 IHC-present patients have `PD-L1 Score > 0` (42/105 responders vs. 20/142 in IHC-missing) |
| `MOESM5` (`3E`), `MOESM6` (`4A`, `4C`), `MOESM8` (`6B`, `6C`) | Summary tables for pathology validation, genomic Cox/AUC, and KM PFS | Figs. 3e, 4a, 4c, 6b, 6c | Source for prose-vs-table discrepancy audit |
| MSK-MIND `luna` repository | Data-ingestion and pathology tile-processing utilities | Referenced as open-source software | Does not contain end-to-end DyAM multimodal training/inference pipeline |

### Table 3.2 · Complete 10-Fold CV Model Performance and Paired DeLong Matrix vs. Primary DyAM

| Model / Comparator | Matched N | Pooled AUC (95% DeLong CI) | dAUC vs. Primary DyAM (95% CI) | Paired DeLong p |
| --- | --- | --- | --- | --- |
| `DyAM Rad+IHC-A+Gen+PDL1` (Primary) | 247 | 0.7982 (0.7353–0.8610) | Reference (foldMean = 0.7787, zPool = 0.7823, AP = 0.560) | — |
| `DyAM Rad+IHC-G+Gen` (Automated 3-mode) | 247 | 0.7826 (0.7160–0.8492) | foldMean = 0.7663, zPool = 0.7704, AP = 0.554 | — |
| `DyAM Rad+Gen` (Bimodal) | 247 | 0.7593 (0.6928–0.8258) | +0.0389 (-0.0116 to +0.0894) | 0.1311 (ns) |
| `Stack(Rad+TPS+IHC+Gen,nomiss)` (10-fold LR) | 247 | 0.7508 (0.6849–0.8168) | +0.0473 (-0.0138 to +0.1085) | 0.1290 (ns) |
| Raw `PD-L1 Score` (`MOESM3 1A`) | 201 | 0.7436 (0.6677–0.8195) | +0.0595 (-0.0259 to +0.1449) | 0.1719 (ns) |
| `Raw(TPS+miss+pos+TMB,same10F)` (10-fold LR) | 247 | 0.7381 (0.6685–0.8077) | +0.0601 (-0.0103 to +0.1305) | 0.0943 (ns) |
| `LR PDL1-TPS` | 201 | 0.7289 (0.6467–0.8111) | +0.0743 (-0.0156 to +0.1641) | 0.1051 (ns) |
| `LR Multimodal-Average` | 247 | 0.7239 (0.6534–0.7944) | +0.0743 (+0.0158 to +0.1327) | 0.0127 |
| Binary IHC Mask (`~has_ihc` alone) | 247 | 0.6684 (0.6005–0.7364) | Informative missingness stress test (105/105 PD-L1 > 0) | Fisher 5.98e-06 |
| `LR Rad-Average` | 187 | 0.6472 (0.5628–0.7316) | +0.1544 (+0.0680 to +0.2408) | 0.000463 |
| `LR Gen-Only-TMB` | 247 | 0.6064 (0.5206–0.6923) | +0.1918 (+0.1073 to +0.2762) | 8.54e-06 |
| IHC-Missing Subgroup: `DyAM Rad+IHC-G+Gen` vs. `Rad+Gen` | 142 | 0.7361 vs. 0.7971 | -0.0611 (-0.1219 to -0.0002) | 0.0493 |

### Table 3.3 · Prose-Versus-Source-Data Reporting Discrepancies

| Figure / Table | Quantity | Manuscript Prose | Official Nature Source Data |
| --- | --- | --- | --- |
| Fig. 4a (`MOESM6 4A`, N = 247) | EGFR Mutation Cox aHR (p) | 2.14 (p = 0.03) | 3.469 (p = 0.000143) |
| Fig. 4a (`MOESM6 4A`, N = 247) | STK11 Mutation Cox aHR (p) | 2.53 (p < 0.005) | 1.605 (p = 0.0104) |
| Fig. 4a (`MOESM6 4A`, N = 247) | TMB Cox aHR (p) | 0.14 (p = 0.04) | 0.079 (p = 0.000846) |
| Fig. 4c (`MOESM6 4C`, N = 247) | `LR Gen-Combined` 95% CI | 0.60–0.80 | 0.5766–0.7330 |
| Fig. 3e (`MOESM5 3E`, N = 52) | `LR IHC-G-Valid` 95% CI | 0.67–0.81 | 0.6012–0.8875 |
| Fig. 6b/6c (`MOESM8 6B-DyAM`) | 4-mo PFS progression Q1 vs. Q4 & ratio (95% CI) | 21% vs. 79%; ratio 3.8 (3.7–4.0) | 25.8% (16/62) vs. 80.3% (49/62); ratio 3.110 (binom 2.00–4.83, Poiss 1.77–5.47); `6C` m = 1 is 3.841 ± 0.130 |
| Table 1 (`MOESM3 1A`, N = 247) | PD-L1 TPS distribution (0% / 1–49% / >= 50% / NaN) | 114 / 51 / 82 / 0 missing | 91 / 40 / 70 / 46 missing |
