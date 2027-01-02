# Machine learning for ECG diagnosis and risk stratification of occlusion myocardial infarction

**Independent Audit Brief · `CASE_24`** — **Verdict: Fragile / Substantially Overstated**

*Genuine multi-lead heart-tracing signal holds up strongly. Clinical superiority claims rely on an uneven three-tier vs. one-threshold comparison, and one external feature has a major sign shift.*

- **Paper:** Al-Zaiti et al., Nature Medicine (2023) · Multi-Center External Validation
- **DOI:** [10.1038/s41591-023-02396-3](https://doi.org/10.1038/s41591-023-02396-3)
- **Full Text:** [PMC10353937](https://pmc.ncbi.nlm.nih.gov/articles/PMC10353937/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_24_audit_brief.pdf](./case_24_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_24
uv run python case_24/reproduce_audit.py
uv run python case_24/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Multi-lead ranking** | `0.87 ranking score` | When comparing a patient with a blocked artery with one without, the published model ranked the blocked-artery patient higher about 87% of the time (vs. 66% for a simple rule). |
| **External feature shift** | `90.8% negative` | One heart-tracing measurement was negative in 2,985 of 3,287 new patients, compared with none of the original 4,026 patients. |
| **Matched comparison** | `59% vs. 58% ref.` | At the same 7% false-alarm rate, interpolated model detection was similar to the fixed clinician reference (59% vs. 58%) and lower than commercial software at 20% (76% vs. 79%). |

> [!WARNING]
> **What did we find?**
>
> The published heart-tracing risk score reproduced its reported external ranking performance: when comparing a patient with a blocked artery with a patient without one, the model gave the higher risk score to the patient with the blockage about 87% of the time (far above 66% for a simple single-segment rule). However, two issues weaken the headline claim of major clinical superiority: the paper compared a two-cutoff, three-tier triage system (which leaves 23% of patients in a gray zone) against single-cutoff benchmarks for clinicians and commercial software, and one heart-tracing wave measurement in the public external dataset showed negative values in 90.8% of patients versus none in the original training group.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When a chest-pain patient arrives in an emergency room, doctors record a 12-lead heart tracing (electrocardiogram) to detect a completely blocked coronary artery needing immediate treatment. Standard textbook rules miss many blockages. Researchers trained a machine-learning model on detailed 12-lead shape measurements to test whether it could spot blocked arteries better than clinicians and commercial heart-tracing software.

### What was measured and how

The study analyzed two multi-center cohorts: a **training group of 4,026 patients** (**210**, 5.2%, with a blocked artery) and an **external validation group of 3,287 patients** (**209**, 6.4%, with a blocked artery). The published model used 74 features to output a 0–100 score sorted into **three tiers**: Low (<5), Intermediate gray zone (5–20), and High (>20).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Pairwise ranking score (0.00–1.00)** | How often the score ranks a blocked-artery patient above a non-blocked patient (0.50 = coin flip; 1.00 = perfect; <0.50 = inverted). Measures pairwise ranking, not overall percentage accuracy. |
| **Three-tier vs. single cutoff** | Sorting into Low, Gray Zone, and High sets aside the hardest cases, whereas a single yes/no cutoff must classify every patient. |
| **Matched false-alarm comparison** | Comparing interpolated model detection against fixed published clinician or software references at the same false-alarm rate; descriptive, not formal equivalence or superiority. |
| **Distribution / sign shift** | When a measurement behaves differently in the external file than in training—such as switching from positive to negative. |
| **Subgroup performance** | Checking whether the model still ranks blocked arteries well in harder tracings (wide complexes or subtle non-classic patterns). |

### What our audit found

We re-ran the published notebook and tested exploratory alternative models, matched cutoffs, and subgroups on the 3,287 external patients:

1. **Genuine multi-lead heart-tracing signal held up.** Reconstructing the published 74-feature model reproduced its internal (**0.91**) and external (**0.87**) ranking scores: when comparing a patient with a blocked artery with a patient without one, the model gave the higher risk score to the patient with the blockage about 87% of the time. Exploratory models trained after dropping four shifted features reached **0.89–0.91** externally (far above a simple ST-segment baseline at **0.66**), though because feature removal was informed by inspecting external distributions, these 70-feature scores are exploratory proof-of-concept rather than a blind external test.
2. **Headline gains compared a three-tier score against single cutoffs.** Externally, the three-tier score reached 82% Low-cutoff detection and 45% High-cutoff precision while deferring **758 of 3,287 patients (23.1%)** and **71 of 209 true cases (34.0%)** to the gray zone. At matched single false-alarm rates, the reconstructed model's interpolated detection was **similar to the fixed clinician reference (59% vs. 58%)** and **lower than commercial software (76% vs. 79%)**; an exploratory 70-feature model reached 67% and 83%.
3. **One wave measurement showed a major external sign shift.** In the external file, **2,985 of 3,287 rows (90.8%)** had negative values on a T-wave amplitude measure versus **0 of 4,026** in training, inverting its univariate direction. Without upstream extraction logs, we report this strictly as an unexplained distribution/sign discrepancy rather than proven corruption—though it severely breaks linear models on all 74 features.
4. **Ranking dropped in harder subgroups.** Reconstructed ranking fell from 0.88 to **0.78** in wide-complex tracings (472 patients; High-tier precision 27%) and to **0.73** in subtle non-contiguous-ST tracings (2,221 patients; Low-cutoff detection **41%**).

> [!NOTE]
> **What should I take away?**
>
> Multi-lead heart-tracing machine learning genuinely detects blocked arteries far better than simple ST-segment rules. However, headline clinical gains conflate three-tier triage with single-cutoff benchmarks, one external wave feature is negative in 90.8% of new patients, and ranking drops in harder subgroups. Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Al-Zaiti et al.* (*Nature Medicine*, 2023; `PMC10353937`), a multi-center 12-lead ECG machine-learning study for acute coronary occlusion myocardial infarction (OMI) across derivation (n = 4,026, 210 cases, 5.22% OMI) and external validation (n = 3,287, 209 cases, 6.36% OMI) cohorts. *Scope disclosure:* the complete derivation and external validation CSVs and published training pipeline are publicly archived, whereas upstream raw ECG waveform extraction logs are not publicly deposited.

### 1. Clinical and scientific question
Emergency physicians need accurate early ECG triage for OMI beyond standard STEMI criteria. This study trained a 20-tree calibrated Random Forest on 74 features (73 morphological 12-lead ECG features plus demographics) and claimed large gains in sensitivity and precision over clinicians and commercial Philips DXL software.

### 2. What held up
- **Headline AUROC and genuine multi-lead ECG signal hold:** Re-executing the published training pipeline reproduces the original 74-feature model's internal test AUROC = **0.9109** (reported 0.91) and external validation AUROC = **0.8678** (95% CI 0.8418–0.8954; reported 0.87)—meaning that when comparing an OMI patient with a non-OMI patient, the model ranked the OMI patient higher about 87% of the time. Exploratory alternative models trained on the 70 unshifted ECG features achieve higher external discrimination—gradient-boosted trees **0.9051** and 300-tree RF **0.8944**—far outperforming an ST80-only baseline (**0.6591**; see Figure 1). Because removing the four shifted features was informed by inspecting external distributions, these 70-feature models serve as exploratory proof-of-concept rather than a strictly blind external validation.
- **50-split external stability holds:** Across 50 random derivation splits, external AUROC averages 0.8680 ± 0.0060 (published split 99 sits at the 46th percentile externally and 84th percentile internally).

### 3. What weakens the headline claim
- **2-threshold (3-tier) triage vs. single-threshold clinical comparators:** Headline gains (+28 pp sensitivity, +32 pp precision) compare a 3-tier system—Low <5 rule-out (Sens = 0.818, NPV = 0.984) and High >20 rule-in (Spec = 0.960, PPV = 0.450), leaving **758/3,287 (23.1%)** of patients and **71/209 (34.0%)** of OMIs in the Intermediate 5–20 tier—against single binary thresholds for clinicians (fixed published reference: Sens 0.58, Spec 0.93) and Philips DXL (Sens 0.79, Spec 0.80). When interpolated on the external ROC curve at matched specificities, the reconstructed published 20-tree RF shows a **similar observed sensitivity estimate to the fixed clinician reference** (**Sens = 0.5885**, 95% CI 0.5190–0.6596 vs. 0.58 at Spec 0.93) and **lower observed sensitivity than the fixed DXL reference** (**Sens = 0.7608**, 95% CI 0.7030–0.8238 vs. 0.79 at Spec 0.80); because this compares interpolated model curves against fixed published point estimates, it is descriptive and establishes neither equivalence nor superiority. Exploratory 70-feature gradient-boosted trees reach 0.6651 and 0.8325.
- **External distribution/sign discrepancy in a T-wave amplitude feature:** In the released external table, **2,985/3,287 (90.8%)** rows have negative values for a relative T-wave amplitude measurement (vs. 0/4,026 in derivation), inverting its univariate OMI AUROC from 0.6574 to 0.3570 and shifting a companion T-wave ratio median from 2.4088 to 0.8657. Under frozen z-score scaling, linear L2 logistic regression drops to external AUROC **0.3604** on all 74 features but recovers to **0.8559** on the 70 unshifted features. Without upstream waveform extraction logs, this is framed strictly as a distribution/sign discrepancy rather than proven data corruption.
- **Subgroup degradation and library sensitivity:** Reconstructed external RF performance drops in wide-QRS ECGs (≥120 ms, n = 472, AUROC **0.7764**, PPV **0.269**) and non-contiguous-ST80 ECGs (n = 2,221, AUROC **0.7252**, rule-out Sens **0.412**), and exact 20-tree RF operating metrics drift slightly across machine-learning library versions (0.8687 in Rev. 1 vs. 0.8678 in version 1.7.0).

### 4. Clinical and editorial implications
For emergency clinicians and hospital committees, multi-lead ECG machine learning is genuinely promising, but the released 20-tree model should not be deployed on the assumption of a +28 pp single-threshold advantage over clinicians—especially in wide-QRS or non-contiguous-ST80 presentations. For editors, the external T-wave amplitude sign discrepancy warrants clarification from the waveform-extraction pipeline.

### 5. What evidence would resolve the uncertainty
Publishing the ECG feature-extraction code to resolve the external T-wave amplitude sign shift, reporting matched single-threshold ROC comparisons alongside 3-tier triage utility, and prospectively validating a pre-specified, higher-capacity model across wide-QRS and subtle-OMI subgroups on an unseen cohort would resolve the Fragile verdict.

### Figure 1 · Plain-English Summary: Multi-Lead ECG Ranking Performance & TrelAmp Shift Sensitivity

![Figure 1 · Plain-English Summary: Multi-Lead ECG Ranking Performance & TrelAmp Shift Sensitivity](./figures/fig1_layer1_plain_english.png)

*External pairwise ranking performance (AUROC, 0–1 scale) across reconstructed and exploratory models. Exploratory models trained on the 70 unshifted ECG features (HistGB 0.905, 300-tree RF 0.894, L2 LogReg 0.856) and the reconstructed published RF (0.868) strongly outperform the ST80-only baseline (0.659), confirming genuine multi-lead diagnostic signal. Under frozen z-score scaling on all 74 features, the external TrelAmp sign/distribution discrepancy (2,985/3,287 negative values) drops linear LogReg to AUROC 0.360.*

> [!WARNING]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because genuine multi-lead ECG signal clearly exists well beyond ST80 amplitudes (reconstructed RF AUROC 0.8678 and exploratory 70-feature gradient-boosted trees 0.9051 vs. ST80-only 0.6591), whereas the published 20-tree RF's headline clinical gains conflate 3-tier triage with single-threshold comparators, 90.8% of external values for one relative T-wave amplitude feature exhibit an unexplained distribution/sign discrepancy, and discrimination drops markedly in wide-QRS and non-contiguous-ST80 subgroups.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_24/reproduce_audit.py` (`audit_metrics.json`, `scikit-learn` 1.7.0) on the unmodified derivation (n = 4,026, 210 OMI) and external validation (n = 3,287, 209 OMI) CSVs (see Figure 2).

### Table 2.1 · Summary of Reproduction, Multi-Lead Signal, Threshold Matching & Subgroup Checks

| Claim / Check | Cohort / Design | Audit Result (sklearn 1.7.0) | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **Reconstructed Headline AUROC** | Internal (806) & External (3,287) | Int **0.9109**; Ext **0.8678** [0.842–0.895] | 50-split Int mean 0.8809 (split 99 84th pctile) | Holds (Rev. 1: 0.8687) |
| **Exploratory Multi-Lead vs. ST80** | 70 unshifted feat. vs. 10 ST80 | HistGB **0.9051**; RF300 **0.8944** | ST80-only LogReg **0.6591** (+0.246 gain) | Exploratory Signal |
| **3-Tier vs. Single-Threshold** | External (n = 3,287, 209 OMI) | 3-tier Low <5 Sens **0.818**, High >20 PPV **0.450** (23.1% Int.) | Interp. Spec 0.93 **0.589** (vs. 0.58 ref.); Spec 0.80 **0.761** (vs. 0.79 ref.) | Comparator Gap |
| **External TrelAmp Discrepancy** | Derivation vs. External (74 feat.) | **2,985/3,287** (90.8%) neg; univ. AUROC 0.657 → **0.357** | LogReg74 **0.3604** → LogReg70 **0.8559**; RF drop TrelAmp 0.8772 | Distribution Shift |
| **QRS & ST80 Subgroups** | External Reconstructed RF | Wide QRS (n = 472) **0.7764** (PPV 0.269) | Narrow QRS **0.8815**; Non-contig ST80 **0.7252** (RO Sens 0.412) | Heterogeneous |

### 1. Reconstructing the Published Pipeline & Testing Exploratory Multi-Lead Models
- **Question answered:** Does `main.ipynb` reproduce the published AUROCs, and does multi-lead ECG machine learning genuinely outperform a simple ST80-only baseline?
- **Original reconstructed model vs. exploratory 70-feature alternatives:** Re-running the published 20-tree calibrated RF on split 99 reproduces internal test AUROC = 0.9109 (AUPRC = 0.5615, Brier = 0.0324) and external AUROC = 0.8678 (0.867775, 95% CI [0.8418, 0.8954], AUPRC = 0.4653, Brier = 0.0447; minor drift vs. Rev. 1 audit 0.8687 reflects `scikit-learn` version sensitivity). Across 50 splits, internal AUROC averages 0.8809 ± 0.0251 (split 99 at 84th percentile) while external AUROC averages 0.8680 ± 0.0060 (46th percentile). Separately, we fit **exploratory alternative models** on the 70 unshifted features: `HistGradientBoosting` (isotonic calibration) reaches external AUROC = 0.9051 (0.905102, 95% CI [0.8861, 0.9237]) and 300-tree RF (sigmoid calibration) reaches 0.8944, far exceeding an ST80-only logistic baseline (0.659104). Because dropping the 4 shifted features was informed by inspecting external feature distributions, these 70-feature estimates are diagnostic proof-of-concept rather than strictly blind external validation.

### 2. Separating 2-Threshold (3-Tier) Triage from Matched Single-Threshold Comparisons
- **Functional explanation before notation:** Evaluating a 3-tier system (<5 rule-out, 5–20 intermediate, >20 rule-in) against single binary cutoffs is asymmetric because the 3-tier system defers 23.06% of external patients (758/3,287, containing 71/209 = 33.97% of all OMIs) to the intermediate tier. Comparing sensitivity at matched single specificities (0.93 for clinicians, 0.80 for Philips DXL) places operating points on a single-threshold scale, though comparing an interpolated model ROC curve against fixed published reference values remains descriptive and does not establish formal equivalence or superiority.
- **Matched operating points:** At Spec = 0.93, the reconstructed notebook RF yields interpolated Sens = 0.5885 (0.588517, 95% CI [0.5190, 0.6596], descriptive bootstrap fraction >0.58 = 0.595), a similar observed estimate to the fixed clinician reference (0.58); at Spec = 0.80, it yields Sens = 0.7608 (0.760766, 95% CI [0.7030, 0.8238], descriptive fraction >0.79 = 0.209), below the fixed Philips DXL reference (0.79). By contrast, exploratory 70-feature `HistGB` reaches 0.6651 at Spec = 0.93 (0.994 bootstrap fraction >0.58) and 0.8325 at Spec = 0.80 (0.944 >0.79).

### 3. External Distribution/Sign Discrepancy & Clinical Subgroups
- **Distribution shift diagnostics:** A 5-fold adversarial classifier separates derivation from external rows with AUROC = 0.9921. Specifically, `TrelAmp` is negative in 2,985/3,287 (90.81%) external rows vs. 0/4,026 derivation rows, inverting its univariate OMI AUROC (0.6574 → 0.3570) and shifting median `Tamp/TampInfl1` (2.4088 → 0.8657). Frozen-scaler L2 logistic regression drops to 0.3604 on all 74 features but rebounds to 0.8559 on 70 unshifted features; simply dropping `TrelAmp` raises reconstructed RF external AUROC from 0.8678 to 0.8772. Without upstream waveform extraction logs, we frame this strictly as an external distribution/sign discrepancy, not proven data corruption.
- **Subgroup heterogeneity:** External reconstructed RF AUROC drops from 0.8815 (PPV = 0.506) in narrow-QRS ECGs (<120 ms, n = 2,815) to 0.7764 (PPV = 0.269, 47.5% intermediate) in wide-QRS ECGs (≥120 ms, n = 472), and from 0.8683 (rule-out Sens = 0.949) in contiguous-ST80-flagged ECGs (n = 1,066) to 0.7252 (rule-out Sens = 0.412, PPV = 0.154) in non-flagged ECGs (n = 2,221).

### Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity

![Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity](./figures/fig2_layer2_thresholds_and_subgroups.png)

*Left: Separating matched single-threshold comparisons from the 2-threshold (3-tier) Low<5 rule-out shows that interpolated Reconstructed RF sensitivity is similar to the fixed clinician reference at Spec=0.93 (0.589 vs. 0.58) and lower than the fixed Philips DXL reference at Spec=0.80 (0.761 vs. 0.79), whereas exploratory 70-feature HistGB shows higher observed sensitivity (0.665 and 0.833). Right (0–1 scale): External Reconstructed RF ranking performance declines in wide-QRS (≥120 ms, AUROC 0.776) and non-contiguous-ST80 ECGs (AUROC 0.725).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All metrics below are reproduced offline by `case_24/reproduce_audit.py` (`audit_metrics.json`, `scikit-learn` 1.7.0) on `Derivation_dataset.csv` and `External_validation_dataset.csv`.

### 1. Provenance, Models & Bootstrap
- **Reconstructed RF (`_make_nb_rf`):** Al-Zaiti et al., *Nature Medicine* (2023), `10.1038/s41591-023-02396-3` (`PMC10353937`); `main.ipynb` 20-tree `RandomForestClassifier(criterion='entropy', class_weight='balanced_subsample', max_features='log2', min_samples_split=0.01, min_samples_leaf=0.005, min_impurity_decrease=1e-2, ccp_alpha=1e-2, max_samples=0.75, random_state=42)` calibrated on split 99.
- **Exploratory models & bootstrap (`_boot_roc()`):** 70-feature `HistGradientBoostingClassifier` (isotonic), 300-tree RF (sigmoid), L2 `LogisticRegression` (74 vs. 70), and 10-feature ST80 `LogisticRegression` (feature removal was informed by external shifts, so 70-feature metrics are exploratory). Percentile 95% CIs use 1,000 **ordinary patient-level bootstrap** resamples (`rng.integers(0, n, n)`, uniform with replacement, not stratified).

### 2. Reproducible Commands
```bash
uv sync --frozen && uv run --frozen python download_data.py --case case_24
uv run --frozen python case_24/reproduce_audit.py && uv run --frozen python case_24/make_figures.py
```

### Table 3.1 · Cohort Accounting, Model Discrimination & Matched Single-Threshold Metrics

| Model / Cohort | Metric Key | External AUROC [95% CI] | Sens @ Spec 0.93 / 0.80 |
| --- | --- | --- | --- |
| Derivation / External | `n_derivation` / `n_external` | 4,026 (210, 5.22%) / 3,287 (209, 6.36%) | Internal n=806 (42 OMI), 0.910901 |
| Reconstructed 20-tree RF (74) | `notebook_rf_external_val` | 0.867775 [0.8418, 0.8954] | 0.588517 [0.519–0.660] / 0.760766 [0.703–0.824] |
| Exploratory HistGB (70) | `multilead_signal_comparison.histgb_70_unshifted_ext` | 0.905102 [0.8861, 0.9237] | 0.665072 [0.601–0.728] / 0.832536 [0.783–0.884] |
| Exploratory 300-tree RF (70) | `multilead_signal_comparison.rf300_70_unshifted_ext` | 0.894437 [0.8720, 0.9169] | 0.674641 [0.599–0.740] / 0.822967 [0.773–0.875] |
| ST80 & L2 LogReg (74 vs. 70) | `multilead_signal_comparison.st80_only_logreg_ext_auroc`, `external_distribution_sign_discrepancy.logreg_74_frozen_scaler_ext_auroc`, `external_distribution_sign_discrepancy.logreg_70_unshifted_ext_auroc` | ST80 0.659104; LR74 0.360356 → LR70 0.855900 | RF drop `TrelAmp`: 0.877216 |

### Table 3.2 · External TrelAmp Shift, 3-Tier Triage & Subgroup Performance (External Reconstructed RF)

| Check / Subgroup | Metric Key | N (OMI) | Computed Result |
| --- | --- | --- | --- |
| 3-tier triage (<5 / 5–20 / >20) | `notebook_rf_external_val` | 3,287 (209) | Low 70.19% (Sens 0.818, NPV 0.984); Int 23.06% (758 pts; 71/209 OMI); High 6.75% (Spec 0.960, PPV 0.450) |
| `TrelAmp` sign/distribution shift | `external_distribution_sign_discrepancy` | 3,287 vs. 4,026 | 2,985/3,287 (90.81%) <0 vs. 0/4,026; univ. AUROC 0.6574 → 0.3570; adv. AUROC 0.9921 |
| Narrow vs. Wide QRS (<120 / ≥120 ms) | `subgroups_external_notebook_rf` | 2,815 (178) / 472 (31) | Narrow 0.8815 (PPV 0.506) vs. Wide 0.7764 (PPV 0.269, 47.5% Int) |
| Contig. ST80 flagged vs. non-flagged | `subgroups_external_notebook_rf` | 1,066 (158) / 2,221 (51) | Flagged 0.8683 (RO Sens 0.949) vs. Non-flagged 0.7252 (RO Sens 0.412, PPV 0.154) |
