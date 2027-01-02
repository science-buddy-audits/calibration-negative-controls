# Concordant inter-laboratory derived concentrations of ceramides in human plasma reference materials via authentic standards

**Independent Audit Brief · `CASE_25`** — **Verdict: Headline Conclusion Holds**

*Multi-lab measurement results reproduce from all 39 raw spreadsheets. Matched chemical standards keep variation across labs at 8.3%–13.7% in the reference pool, and aligning labs to a shared blood plasma cuts spread 2- to 6-fold.*

- **Paper:** Torta et al., Nature Communications (2024) · Negative Control (Wave 2)
- **DOI:** [10.1038/s41467-024-52087-x](https://doi.org/10.1038/s41467-024-52087-x)
- **Full Text:** [PMC11449902](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449902/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_25_audit_brief.pdf](./case_25_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_25
uv run python case_25/reproduce_audit.py
uv run python case_25/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Variation across labs** | `8.3% to 13.7%` | In the shared reference blood pool, all four ceramides stayed below 14% between-lab spread using matched chemical standards. |
| **Mismatched standard** | `Jumps to 58.3%` | For Cer 24:0 across 34 retained spreadsheets, swapping in a mismatched standard raised between-lab spread 5.16-fold (11.3% to 58.3%). |
| **Shared blood alignment** | `2.1x to 6.2x lower` | Adjusting each lab's measurements using a shared reference blood sample cut spread 2- to 6-fold across three test pools. |

> [!TIP]
> **What did we find?**
>
> The main multi-laboratory measurement findings reproduced directly from all 39 raw spreadsheets submitted by 34 international labs. Adding a matched heavy-isotope chemical twin of each target fat molecule as a built-in measuring stick kept variation across labs between 8.3% and 13.7% in the shared reference blood pool, swapping in a mismatched standard for one molecule (Cer 24:0) raised variation more than 5-fold, and adjusting results against a shared reference blood sample cut variation across labs 2- to 6-fold.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

**Ceramides** are blood fat molecules studied for cardiovascular risk. For results to be comparable across hospitals, different labs must get similar numbers on the same blood sample. An international group of **34 laboratories** ran a coordinated multi-lab test—a **ring trial**—to ask: (1) how closely do labs agree when every lab adds an **authentic internal standard** (a heavy-isotope chemical twin of each target ceramide)? and (2) does **recalibration**—adjusting results using a shared reference plasma—further cut variation across labs?

### What was measured and how

The **34 distinct labs** submitted **39 active spreadsheets** before outlier filtering (**23** using a shared standard recipe; **16** using in-house methods; five labs submitted two spreadsheets). After analyte-specific outlier filtering, **29–34 spreadsheets** (**27–30 unique labs**) were retained per molecule. Each lab measured four ceramides (**Cer 16:0, Cer 18:0, Cer 24:0, Cer 24:1**) across four standardized human plasma pools from NIST: a general reference pool (SRM 1950), a diabetic pool, a high-triglyceride pool, and a young African American pool.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ceramide** | A type of fatty molecule in blood plasma studied in heart and metabolic research. This study measured four specific ceramides. |
| **Authentic internal standard** | A heavy-isotope chemical twin of the exact ceramide being measured, added to every sample as a built-in measuring stick to account for instrument quirks. |
| **Variation across labs (CV)** | A percentage measuring how widely different labs' results spread around their group average on the same blood sample. Low spread means high precision, but it does not by itself prove absolute accuracy or clinical acceptability. |
| **Recalibration (shared-plasma alignment)** | Rescaling each lab's measurements of test blood samples based on how much that lab shifted on a shared reference blood pool. |
| **Ring trial & standard vs. in-house methods** | A coordinated multi-lab test comparing labs that followed one uniform written recipe against labs that used their own preferred instruments and methods. |

### What our audit found

Rebuilding every concentration, variability score, recalibration check, and pool comparison directly from all 39 spreadsheets confirmed four findings:

1. **Authentic standards kept reference-pool variability at 8.3%–13.7%.** Across **29–34 retained spreadsheets** (**27–30 unique labs** per molecule), average concentrations were within 1.4% of published Table 2, with between-lab variability of **8.3%–13.7%**. Specifically for **Cer 24:0 (34 spreadsheets)**, a mismatched standard raised variability **5.16-fold** (**11.3% to 58.3%**). Low variability shows precision, not independent proof of absolute accuracy or clinical acceptability.
2. **No statistically significant average gap between standard-recipe and in-house labs.** Across all 16 pool-by-molecule cells, averages did not differ significantly by protocol or instrument brand—though lack of significance does not prove strict equivalence.
3. **Shared-plasma recalibration cut between-lab spread 2- to 6-fold.** Rescaling each spreadsheet by the shared reference plasma cut variability **6.2-fold** (diabetic), **2.7-fold** (high-triglyceride), and **2.1-fold** (young African American) across all 39 spreadsheets (**2.0- to 2.9-fold** after outlier filtering), holding when leaving out one spreadsheet at a time.
4. **Pool differences replicated alongside minor Table 2 differences.** High-triglyceride plasma was higher (up to 1.55x) and young African American plasma lower (0.58x–0.68x). Minor nuances—small Table 2 count/spread differences (e.g., Cer 24:0: 34 vs. 35 entries, 11.3% vs. 10.1% spread), slightly higher within-lab spread on two molecules, small diabetic paired shifts, and weaker outlier evidence when clustering by lab—do not change the main conclusions.

> [!NOTE]
> **What should I take away?**
>
> This international multi-laboratory study replicated cleanly from all 39 raw lab spreadsheets. Authentic matched standards kept between-laboratory variability at 8.3% to 13.7% in the shared reference pool, a mismatched standard for Cer 24:0 raised variability more than 5-fold, and shared-plasma recalibration sharply reduced spread across laboratories.
>
> Our verdict is **Holds**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Torta et al.* (*Nature Communications*, 2024; PMC11449902), an International Lipidomics Society targeted LC-MS/MS ring trial comprising **39 active laboratory workbooks** from **34 distinct laboratories** before analyte-specific Tukey filtering (23 SOP, 16 OTHER), quantifying four clinical plasma ceramides (Cer 16:0, Cer 18:0, Cer 24:0, Cer 24:1) across NIST SRM 1950 and RM 8231 reference materials. *Scope disclosure:* all 39 raw laboratory workbooks are publicly archived, enabling complete end-to-end offline recomputation.

### 1. Clinical and scientific question
Harmonizing plasma ceramide measurements across mass-spectrometry platforms requires low between-laboratory variability. Torta et al. tested whether authentic stable-isotope-labeled internal standards (IS) keep inter-laboratory CV low in NIST SRM 1950, how strongly a mismatched IS degrades Cer 24:0 precision, and whether shared SRM 1950 recalibration reduces between-laboratory spread across RM 8231 plasma pools.

### 2. What held up
- **SRM 1950 consensus concentrations and 8.33%–13.69% between-laboratory variability:** Recomputing 1/x² weighted linear calibration curves from all 39 workbooks yields SRM 1950 means of 0.2456, 0.0835, 2.4461, and 0.8569 uM (within ~1.43% of published Table 2), with between-laboratory CVs of **8.33% to 13.69%** across **29–34 retained workbooks** (**8.35% to 13.62%** when deduplicated to **27–30 unique retained laboratories** per analyte; see Figure 1). Precision across laboratories does not independently establish absolute accuracy or a clinical error threshold.
- **Mismatched IS inflates Cer 24:0 variability 5.16-fold:** Specifically for **Cer 24:0 across 34 retained workbooks**, normalizing to non-authentic D7-Cer 16:0 inflates between-laboratory CV from **11.29% to 58.28%** (5.16x). This verifies the paper's specific Cer 24:0 demonstration without extrapolating the exact factor to every ceramide or mismatched standard.
- **Stoichiometry, protocol comparison, and SRM 1950 recalibration:** Calibration stoichiometry constants (K = 1.361 for Cer 16:0, 0.657 for Cer 18:0, 1.043 for Cer 24:0, 0.964 for Cer 24:1) show no statistically significant vendor differences (Kruskal–Wallis p ≥ 0.099). SOP and OTHER means show no statistically significant differences across all 16 matrix-by-analyte cells (min filtered Welch p = 0.0725), though absence of significance does not establish equivalence. SRM 1950 recalibration reduces RM 8231 between-laboratory CVs by **6.23x** (DB), **2.66x** (hTAG), and **2.12x** (YAA) unfiltered—and by arithmetic means of **2.85x**, **2.02x**, and **2.06x** after Tukey filtering—holding under leave-one-workbook-out rescaling.

### 3. Reconstructed vs. published Table 2 and secondary qualifications
- **Minor differences from published Table 2:** Reconstructed counts and CVs differ slightly from published Table 2—for example, Cer 24:0 retains **34 vs. 35** entries, yields **11.29% vs. 10.1%** between-laboratory variability, and differs by **~1.43%** in mean concentration (2.4461 vs. 2.4116 uM). Recomputed median intra-lab CVs are also slightly higher than Table 2 for Cer 16:0 (4.81% vs. 4.2%) and Cer 18:0 (5.22% vs. 4.2%).
- **Outlier clustering and paired DB shifts:** Raw Tukey outlier rates are higher in OTHER (27.34%) than SOP (9.78%), but lab-clustered logistic regression across 34 labs (**p = 0.1487**) and workbook-level Mann–Whitney U across 39 workbooks (**p = 0.0216**) differ in both grouping unit and statistical test. Matched paired intersections also detect modest DB shifts for Cer 16:0 (0.89x) and Cer 18:0 (1.15x) alongside strong hTAG elevation (up to 1.55x) and YAA depletion (0.58x–0.68x).

### 4. Clinical and editorial implications
For clinical chemistry laboratories and lipidomics consortia, these results provide reproducible metrological evidence that authentic isotope-labeled standards and shared SRM 1950 recalibration substantially improve between-laboratory precision for plasma ceramide assays, while absolute trueness and clinical decision limits still require separate validation.

### 5. What evidence would further extend this work
Independent accuracy benchmarking against certified reference values and longitudinal multi-month drift assessments would complement these between-laboratory precision results.

### Figure 1 · Authentic Standards Kept SRM 1950 Variability at 8.3%–13.7%

![Figure 1 · Authentic Standards Kept SRM 1950 Variability at 8.3%–13.7%](./figures/fig1_layer1_plain_english.png)

*Across 39 active workbooks (34 distinct laboratories before analyte-specific Tukey filtering; 29–34 retained workbooks and 27–30 unique laboratories per analyte), authentic isotope-labeled internal standards yield 8.33%–13.69% between-laboratory variability (CV) in the NIST SRM 1950 reference pool. Specifically for Cer 24:0 across 34 retained workbooks, normalizing with non-authentic D7-Cer 16:0 increases variability 5.16-fold from 11.29% to 58.28%.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the primary metrological findings—8.33%–13.69% between-laboratory variability in SRM 1950 across 29–34 retained workbooks (27–30 unique labs), 5.16x Cer 24:0 CV inflation under non-authentic D7-Cer 16:0, stoichiometry patterns, and 2.12x–6.23x unfiltered (2.02x–2.85x filtered) SRM 1950 recalibration gains—reproduce directly from all 39 raw laboratory workbooks.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_25/reproduce_audit.py` (`audit_metrics.json`) directly from all 39 active Excel workbooks (23 SOP, 16 OTHER; 34 distinct laboratories before analyte-specific Tukey filtering; see Figure 2). Low between-laboratory CV measures precision (reproducibility across labs), not absolute accuracy.

### Table 2.1 · Summary of Consensus, Stoichiometry, Recalibration & Lab-Clustered Checks

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Qualification | Status |
| --- | --- | --- | --- | --- |
| **SRM 1950 Consensus & Inter-CV** | 39 wb (34 labs pre-filter; 29–34 wb / 27–30 labs post) | Means **0.2456 / 0.0835 / 2.4461 / 0.8569 uM** | Inter-CV **13.69% / 11.63% / 11.29% / 8.33%** (uniq-lab 8.35%–13.62%) | Holds |
| **Calibration Stoichiometry (K)** | WLS 1/x² across vendors (n = 35–38) | Cer 16:0 **K = 1.361**, Cer 18:0 **K = 0.657** | Cer 24:0 1.043, Cer 24:1 0.964; no sig. vendor diff (KW **p >= 0.099**) | Holds |
| **SOP vs. OTHER & Cer 24:0 Mismatch** | 16 cells; Cer 24:0 w/ D7-Cer 16:0 (n = 34 wb) | Min Welch **p = 0.0725** (flt) / 0.1586 (unf) | Cer 24:0 CV **11.29% → 58.28%** (**5.16x**); non-sig. != equivalence | Holds |
| **SRM 1950 Recalibration (LOO)** | DB, hTAG, YAA (39 wb; LOO drops 1 wb ID) | Unf. mean: **6.23x / 2.66x / 2.12x** | Flt. mean: **2.85x / 2.02x / 2.06x**; LOO max CV 5.7% / 14.8% / 25.0% | Holds |
| **Table 2 Diffs & Outlier Clustering** | 34-lab clustered logit vs. 39-wb MWU | Cer 24:0: 34 vs. 35 n, **11.29% vs. 10.1%** CV | OTHER 27.3% vs. SOP 9.8%; **lab logit p = 0.1487** vs. **wb MWU p = 0.0216** | Minor Caveat |
| **Matched Paired Fold Changes** | hTAG, YAA, DB vs. SRM 1950 (n = 28–34 wb) | hTAG Cer24:0 **1.55x**; YAA Cer16:0 **0.60x** (p < 1e-25) | DB Cer16 **0.89x** (p = 2.28e-19), Cer18 **1.15x** (p = 1.07e-17) | Minor Caveat |

### 1. Raw-Workbook Consensus, Table 2 Comparison & Unique-Lab Deduplication
- **Question answered:** How closely do 1/x² weighted calibration curves recomputed from raw Excel workbooks match published Table 2, and does multi-workbook submission from 5 labs affect between-laboratory variability?
- **Results:** Starting from **39 active workbooks** (**34 distinct laboratories**), Tukey 1.5×IQR filtering retains **34 / 31 / 34 / 29 workbooks** (**30 / 28 / 30 / 27 unique laboratories**) for Cer 16:0 / 18:0 / 24:0 / 24:1 in NIST SRM 1950. Between-laboratory CVs (**13.69%, 11.63%, 11.29%, 8.33%**) remain nearly unchanged when deduplicated to unique labs (**13.62%, 11.94%, 10.86%, 8.35%**). Small reconstruction differences from published Table 2 appear—most visibly for **Cer 24:0** (**34 vs. 35** retained entries, **11.29% vs. 10.1%** between-laboratory CV, and **~1.43%** mean concentration difference: 2.4461 vs. 2.4116 uM), plus slightly higher median intra-lab CVs for Cer 16:0 (4.81% vs. 4.2%) and Cer 18:0 (5.22% vs. 4.2%). Specifically for **Cer 24:0 across 34 retained workbooks**, normalizing to non-authentic D7-Cer 16:0 inflates between-laboratory CV **5.16-fold** to **58.28%** (mean = 3.1502 uM); this result is specific to Cer 24:0 and D7-Cer 16:0 rather than every possible standard pair.

### 2. Calibration Stoichiometry, Protocol Comparison & Leave-One-Workbook-Out Recalibration
- **Stoichiometry & SOP vs. OTHER:** Single-point vs. multi-point ratios (SP/MP: 1.406 for Cer 16:0, 0.656 for Cer 18:0) closely match `K = Slope * ISConc` (1.361 and 0.657), with no statistically significant vendor differences across platforms (KW p = 0.099–0.892). Across all 16 matrix × analyte cells, SOP and OTHER means show no statistically significant difference (min filtered Welch p = 0.0725, unfiltered = 0.1586); because failure to reject the null is not an equivalence test, this does not prove exact protocol equivalence.
- **SRM 1950 recalibration:** Rescaling RM 8231 pools by each workbook's SRM 1950 ratio cuts unfiltered between-laboratory CVs across all 39 workbooks by arithmetic means of **6.23x** (DB, range 5.61x–7.53x), **2.66x** (hTAG, 2.07x–3.54x), and **2.12x** (YAA, 1.55x–3.10x). After analyte-specific Tukey filtering, the exact arithmetic means of the four unrounded analyte-level fold reductions are **2.85x** (DB, range 2.08x–3.65x), **2.02x** (hTAG, 1.48x–2.41x), and **2.06x** (YAA, 1.76x–2.25x). Leave-one-out recalibration excludes **one workbook ID at a time** (rather than an entire multi-workbook laboratory) and yields maximum LOO CVs of **5.69%** (DB), **14.79%** (hTAG), and **25.01%** (YAA).

### 3. Secondary Qualifications: Outlier Clustering & Matched Paired Fold Changes
- **Outlier clustering vs. workbook-level test:** Cell-level Tukey outlier rates are higher for OTHER (27.34%, 70/256; FIA 66.67%) than SOP (9.78%, 36/368; ratio 2.80x). Clustering on the 34 unique `LabNum` identifiers with logistic regression yields OR = 3.471 (**p = 0.1487**; clustered LPM +17.56 pp, p = 0.1537), whereas the workbook-level Mann–Whitney U test across 39 workbooks gives **p = 0.0216**—the two p-values differ in both **grouping unit** (34 labs vs. 39 workbooks) and **statistical test** (parametric clustered regression vs. non-parametric rank test).
- **Matched paired fold changes:** On matched paired workbook intersections (n = 28–34), hTAG is elevated 1.18x–1.55x (max p = 8.67 × 10⁻¹⁵) and YAA is reduced 0.58x–0.68x (max p = 2.32 × 10⁻²⁶), while DB shows modest paired shifts for Cer 16:0 (0.8891x, p = 2.28 × 10⁻¹⁹) and Cer 18:0 (1.1475x, p = 1.07 × 10⁻¹⁷; Cer 24:1 = 1.0019x, p = 0.842).

### Figure 2 · SRM 1950 Recalibration & Matched Biological Fold Changes

![Figure 2 · SRM 1950 Recalibration & Matched Biological Fold Changes](./figures/fig2_layer2_recal_and_foldchange.png)

*Left: Rescaling RM 8231 materials by shared SRM 1950 cuts mean between-laboratory CV 6.23x (DB), 2.66x (hTAG), and 2.12x (YAA) across all 39 workbooks, and 2.85x (DB), 2.02x (hTAG), and 2.06x (YAA) as arithmetic means across the four analytes after Tukey filtering. Right: Matched paired intersections (paired workbook counts shown) confirm hTAG elevation (up to 1.55x) and YAA depletion (0.60x), plus modest DB shifts for Cer 16:0 (0.89x) and Cer 18:0 (1.15x).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_25/reproduce_audit.py` (`audit_metrics.json`, 137 flat keys) directly from all 39 Excel workbooks (23 SOP, 16 OTHER; 34 unique `LabNum` laboratories) in `data/case_25/ils-ceramide-ring-trial/`.

### 1. Input Artifacts & Metrological Specifications
- **Manuscript:** Torta et al., *Nature Communications* (2024), DOI 10.1038/s41467-024-52087-x, PMCID PMC11449902 (`ils-ceramide-ring-trial`).
- **Raw workbook parsing:** Reads `Calibration Line 1/2` (`B7:Z12`, `B18:Z23`) and `NIST SRM / hTAG / T1D / YAA` blocks across 39 active workbooks (34 unique `LabNum` values); fits 1/x² weighted linear regression per analyte, applies Tukey 1.5×IQR outlier filtering, runs leave-one-workbook-ID-out SRM 1950 recalibration, exports both unfiltered and Tukey-filtered arithmetic mean fold reductions, and evaluates lab-clustered logistic/LPM models alongside workbook-level Mann–Whitney U.

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_25
uv run --frozen python case_25/reproduce_audit.py
uv run --frozen python case_25/make_figures.py
```

### Table 3.1 · SRM 1950 Multi-Point Consensus, Variability & Table 2 Comparison (39 Workbooks / 34 Labs Pre-Filter)

| Analyte | Reconstructed Mean uM (Pub. Table 2) | Inter-CV / Uniq-Lab CV | Intra-CV / Retained wb (Uniq Labs) | Stoich. K (Vendor KW p) |
| --- | --- | --- | --- | --- |
| Cer 16:0 | 0.2456 (0.2438) | 13.69% / 13.62% | 4.81% / 34 (30) | 1.3612 (p = 0.8919) |
| Cer 18:0 | 0.0835 (0.0835) | 11.63% / 11.94% | 5.22% / 31 (28) | 0.6574 (p = 0.2553) |
| Cer 24:0 | 2.4461 (2.4116; +1.43%) | 11.29% (pub. 10.1%) / 10.86% | 3.71% / 34 (pub. 35; 30 labs) | 1.0426 (p = 0.0988) |
| Cer 24:1 | 0.8569 (0.8554) | 8.33% / 8.35% | 4.00% / 29 (27) | 0.9637 (p = 0.2994) |

### Table 3.2 · Mismatched IS, Recalibration Means, Matched Fold Changes & Outlier Inference

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Non-authentic IS (Cer 24:0 w/ D7-Cer 16:0) | `cer24_0_nonauth_is1_cv_pct` / `cer24_0_nonauth_to_auth_cv_ratio` | 58.28% (mean 3.1502 uM, n = 34 wb) / 5.16x | Cer 24:0 specific; SOP vs. OTHER min Welch p = 0.0725 (flt), 0.1586 (unf) |
| SRM 1950 recalibration (unfiltered arithmetic means) | `recal_db_mean_fold` / `recal_htag_mean_fold` / `recal_yaa_mean_fold` | DB 6.23x / hTAG 2.66x / YAA 2.12x | All 39 workbooks; LOO drops 1 workbook ID (max LOO CV: 5.69% / 14.79% / 25.01%) |
| SRM 1950 recalibration (Tukey-filtered arithmetic means) | `recal_db_flt_mean_fold` / `recal_htag_flt_mean_fold` / `recal_yaa_flt_mean_fold` | DB 2.85x / hTAG 2.02x / YAA 2.06x | Arithmetic means of four unrounded analyte-level fold reductions after Tukey filtering |
| Matched paired fold changes (hTAG & YAA vs. SRM 1950) | `htag_vs_srm_cer24_0_matched_fc` / `yaa_vs_srm_cer16_0_matched_fc` | hTAG Cer 24:0 1.5472x (n=34); YAA Cer 16:0 0.6026x (n=32) | hTAG 1.18x–1.55x (max p = 8.67e-15); YAA 0.58x–0.68x (max p = 2.32e-26) |
| Matched paired fold changes (DB vs. SRM 1950) | `db_vs_srm_cer16_0_matched_fc` / `db_vs_srm_cer18_0_matched_fc` / `db_vs_srm_cer24_1_matched_fc` | Cer 16:0 0.8891x (n=33); Cer 18:0 1.1475x (n=31); Cer 24:1 1.0019x (n=29) | DB Cer 16:0 p = 2.28e-19; Cer 18:0 p = 1.07e-17; Cer 24:1 p = 0.842 |
| Outlier inference (34-lab logit vs. 39-wb MWU) | `outlier_lab_clustered_logit_p` / `outlier_workbook_mwu_p` | OTHER 27.34% vs. SOP 9.78%; lab logit p = 0.1487; wb MWU p = 0.0216 | Differ in grouping unit & test; clustered LPM +17.56 pp (p = 0.1537); FIA 66.67% |
