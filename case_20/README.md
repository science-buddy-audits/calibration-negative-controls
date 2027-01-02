# Wastewater Speaks: Evaluating SARS-CoV-2 Surveillance, Sampling Methods, and Seasonal Infection Trends on a University Campus

**Independent Audit Brief · `CASE_20`** — **Recommendation: Retraction / Major Correction**

*Single-scoop grab samples and 24-hour pooled composite wastewater samples tracked coronavirus genetic levels (copies per liter) closely, but 48 of 148 dates were misread and Spring 2022 geometric-mean positive readings were 214x higher than Spring 2021—opposite to a statement in the text.*

- **Paper:** Bhatia et al., Microorganisms (2025) · Code Ocean Executable Capsule
- **DOI:** [10.3390/microorganisms13040924](https://doi.org/10.3390/microorganisms13040924)
- **Full Text:** [PMC12029416](https://pmc.ncbi.nlm.nih.gov/articles/PMC12029416/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_20_audit_brief.pdf](./case_20_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_20
uv run python case_20/reproduce_audit.py
uv run python case_20/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Sampling tracking** | `Strong rank tracking` | Single-scoop grab and 24-hour composite samples rose and fell together very closely in both dormitories (64 and 76 paired dates), tracking trends without proving identical values. |
| **Mixed-format dates** | `48 of 148 dates` | Nearly a third of sampling dates used day/month/year order instead of month/day/year, causing 29 timeline reversals (29 to 0 once repaired). |
| **Seasonal reversal** | `214x higher in '22` | Spring 2022 geometric-mean positive readings (6.72M, N = 183) were 214x Spring 2021 (31.4K, N = 91) across methods, alongside a lab-machine switch. |

> [!CAUTION]
> **What did we find?**
>
> Quick single-scoop grab samples and 24-hour pooled composite wastewater samples tracked coronavirus genetic levels (virus copies per liter of sewage) closely across both tested dormitories, supporting the paper's sampling-method conclusion while distinguishing trend tracking from identical readings. However, two real data and reporting issues stand out: 48 of 148 sampling dates were stored in day/month/year order and misread, and Spring 2022 geometric-mean positive readings (6,718,326.18 copies/L, N = 183) were 214 times higher than Spring 2021 (31,391.45, N = 91) across sampling methods—conflicting with a sentence in the paper's text and coinciding with a lab-machine switch. Our frozen automated verdict is Invalidated, while an independent post-execution review caught a multi-change error in our initial check—correcting the dates alone left the campus-case conclusion uncertain rather than reversing it—and separately endorses Fragile.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Universities tested dormitory sewage for fragments of coronavirus genetic material—measured as **virus copies per liter of wastewater**—to spot outbreaks early. Researchers asked three questions: (1) does a quick single-scoop "grab" sample track viral trends like a 24-hour pooled "composite" sample? (2) Do weekly dormitory readings track reported campus COVID-19 cases? (3) Did viral levels differ across semesters or dormitories?

### What was measured and how

From 2021–2023, the team sampled **11 dormitories** over **148 dates**, measuring coronavirus copies per liter plus a pepper-virus dilution control. In two dormitories (**64** paired dates in Aggie Village 4; **76** in Barbee Hall), grab and composite samples were paired side by side, and 2021 readings were compared against weekly campus cases.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Virus copies per liter** | A lab count of how many fragments of coronavirus genetic material (RNA) were detected in one liter of dormitory sewage—higher numbers mean more virus in the sample, not an exact headcount of sick students. |
| **Grab vs. composite sample** | A grab sample is a single scoop collected at one moment; a composite sample pools small amounts collected automatically over 24 hours. |
| **Tracking vs. identical agreement** | High rank correlation means two methods rise and fall together in the same order; it shows they track trends well, without proving they give the exact same number. |
| **Geometric mean of positive readings** | A typical value calculated on a powers-of-10 scale across samples where virus was detected, so a few extreme spikes do not distort the average. |
| **Date-format swap** | Mixing US month/day/year dates with day/month/year dates in the same spreadsheet (for example, reading June 4 as April 6), which scrambles timelines. |
| **Instrument switch & auditor self-correction** | The lab switched PCR testing machines between 2021 and 2022–2023, which can shift readings without a real outbreak change. Separately, our post-execution review caught that our first automated check changed five settings at once instead of testing the date fix alone. |

### What our audit found

1. **Grab and composite sampling tracked each other closely.** Paired rankings moved together tightly (squared rank correlations **0.85** across 64 dates in Aggie Village 4 and **0.81** across 76 dates in Barbee Hall), with strong residual tracking after controlling for campus waves (**r = 0.70** and **0.66**). On common pepper-virus dates (53 and 58), dilution normalization did not improve tracking.
2. **48 of 148 sampling dates were misparsed.** Day/month/year entries caused **29 backwards timeline jumps** (**0** once repaired) and 18 missed 2022 pepper-virus overlaps; month rounding shifted **45.5%** of observations.
3. **Date repair alone left the campus-case conclusion uncertain.** Across 32 model combinations, correcting the dates alone changed the fitted comparison from **209 to 191 dorm-weeks** while keeping the raw-scale result uncertain (see Layers 1–3 for exact statistics); switching to a powers-of-10 scale—even on unfixed dates—drove significance. Because our first automated check changed five settings at once, our independent review separately endorsed Fragile rather than Invalidated.
4. **Spring 2022 geometric-mean positive readings were 214× higher than Spring 2021.** Across sampling methods, Spring 2022 (**6,718,326** copies/L, 183 readings) was **214×** Spring 2021 (**31,391**, 91 readings)—conflicting with a sentence in the text (though the results section also notes high 2022 levels) and coinciding with a lab-machine switch. Date adjustment plus removing ≥10¹² outliers also revealed across-dormitory differences.

> [!NOTE]
> **What should I take away?**
>
> Quick single-scoop grab samples track 24-hour composite samples reliably. However, 48/148 dates were misparsed and Spring 2022 geometric-mean positive readings were 214× Spring 2021 across methods (conflicting with a prose sentence, alongside a lab-machine switch). Frozen automated verdict: **Invalidated**; independent post-execution review caught a verifier multi-change error and separately endorses **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Bhatia et al.* (*Microorganisms*, 2025; PMC12029416), a Code Ocean executable study comparing grab vs. 24-h composite wastewater SARS-CoV-2 surveillance across 11 university dormitories (2021–2023, 148 sampling dates) against campus clinical cases. *Dual verdict & governance record:* **Frozen Automated Rev. 1 Verdict: INVALIDATED** (preserved unchanged). **Independent Post-Execution Review Endorsement: FRAGILE**, after identifying an explicit auditor-side multi-change error in the Rev. 1 verifier (which altered five modeling settings simultaneously); under faithful single-factor date repair, the authors' raw-scale mixed model remains null (p = 0.705 → 0.715).

### 1. Clinical and scientific question
Campus wastewater surveillance programs need to know whether low-cost grab sampling tracks 24-hour composite sampling, whether dormitory-level viral loads track reported clinical cases, and how viral levels vary by semester and dormitory.

### 2. What held up
- **Grab vs. composite trend tracking holds cleanly (distinct from identical measurement agreement):** Across paired dates at two dormitories, raw Spearman rank correlations reproduce closely (Aggie Village 4 **ρ² = 0.8466**, N = 64; Barbee Hall **ρ² = 0.8079**, N = 76). After excluding readings ≥10¹² and controlling for other dormitories, residual log-scale Pearson correlations remain strong (**r = 0.7032**, N = 62; **r = 0.6581**, N = 75; ordinary residual Pearson tests). On the like-for-like common PMMoV subset (**N = 53 / 58**), unnormalized ρ² (**0.8281 / 0.7886**) slightly exceeds PMMoV-normalized ρ² (**0.8153 / 0.7849**), confirming normalization does not improve tracking.
- **Authors' raw-scale 2021 mixed-model null persists under date-only repair:** Across a complete 32-specification (2⁵) factorial audit, repairing the 48 misparsed dates alone (209 → 191 dorm-weeks) leaves the raw-scale profiled REML LME non-significant (**p = 0.704570 → 0.714655**; Spearman ρ² rises modestly from 0.0360 to 0.0639; see Figure 1).

### 3. What weakens the headline claim
- **Verified 48/148 mixed-format date bug and month-rounding shifts:** In the main viral-load table, **48 of 148** rows (two-digit-year 2021–2022 entries) are stored in day/month/year order rather than month/day/year order, creating **29 chronological reversals** under month-first parsing (reduced to **0** upon repair) and dropping 2022 PMMoV date overlap from **60/61 to 42/61**. Rounding dates to the nearest month also shifts **45.5%** of non-missing observations into the adjacent month.
- **Spring 2022 vs. Spring 2021 geometric-mean shift (+2.3304 log10 / 214×):** Comparing **geometric means of positive readings** across sampling methods, Spring 2022 (**6,718,326.18 copies/L**, N = 183) is **+2.3304 log10 (214.0×, p = 4.13 × 10⁻²⁸)** higher than Spring 2021 (**31,391.45**, N = 91). This conflicts with a prose sentence claiming Spring 2021 was higher (even though the manuscript's results section also describes high 2022 levels) and coincides with a PCR instrument switch (CFX Connect in 2021 to CFX96 Touch in 2022–2023), limiting interpretation as a pure infection trend.
- **Raw vs. log10 scale sensitivity and across-dormitory ANOVA changes:** Every one of the 16 raw-scale LME specifications is non-significant (p = 0.091–0.715), whereas every one of the 16 log10-scale specifications is strongly significant (p = **0.000002**–0.0075), including log-only on unfixed author dates (**p = 0.000009**) and repaired-log (**p = 0.000002**). Similarly, comparing unadjusted 1-way dormitory ANOVA (**N = 933**, F = 0.8614, p = 0.5694) with date-adjusted ANOVA (**N = 921**, F = 4.8256, p = 9.26 × 10⁻⁷) reflects **both** date adjustment and excluding readings ≥10¹² (N = 933 → 921).

### 4. Clinical and editorial implications
For campus public-health teams, grab sampling is well-supported as a practical trend-tracking proxy for composite sampling, but raw-scale linear modeling of highly skewed viral copies and cross-year comparisons spanning a PCR instrument change can produce misleading conclusions. For editors, the manuscript warrants a data-date correction and erratum for the conflicting Spring 2021 vs. 2022 prose statement.

### 5. What evidence would resolve the uncertainty
Re-issuing the Code Ocean capsule with standardized ISO-8601 dates, explicit log10-scale modeling alongside raw-scale checks, and instrument-calibration adjustments between CFX Connect (2021) and CFX96 Touch (2022–2023) would resolve all open discrepancies.

### Figure 1 · Plain-English Summary: Date-Only Repair Preserves Author Null; log10 Scale Drives Reversal

![Figure 1 · Plain-English Summary: Date-Only Repair Preserves Author Null; log10 Scale Drives Reversal](./figures/fig1_layer1_plain_english.png)

*Repairing the 48/148 mixed-format dates alone (209 -> 191 dorm-weeks) preserves the authors' raw-scale profiled REML null (p = 0.7046 -> 0.7147). Switching RNA from raw to log10 scale—even on the authors' unfixed dates (p = 0.000009; repaired-log p = 0.000002)—is what drives statistical significance, exposing a multi-change error in the Rev. 1 automated verifier.*

> [!WARNING]
> **Distinct Verdict Records: Frozen Rev. 1 ('Invalidated') vs. Post-Execution Review ('Fragile')**
>
> **Frozen Rev. 1 Automated Verdict: INVALIDATED** (preserved unchanged as the automated pipeline record). **Independent Post-Execution Review Endorsement: FRAGILE** — after identifying an auditor-side multi-change error in the Rev. 1 verifier (which altered dates, week binning, aggregation, NA handling, and log10 scale all at once, dropping N from 209 to 59). Date-only repair preserves the raw LME null (p = 0.705 → 0.715), while the 48/148 date bug, Spring 2022 vs. 2021 reversal, and across-dormitory date confounding remain genuine.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_20/reproduce_audit.py` (`audit_metrics.json`) using exact profiled REML with finite-sample `nlme`-consistent degrees of freedom (`df = N - n_dorms - 1`) alongside separate `statsmodels` MixedLM comparisons (see Figure 2).

### Table 2.1 · Key Rows of the 32-Specification Factorial Decomposition & Seasonal/Dorm Checks

| Specification / Check | Factors Varied | N | Spearman ρ² (p) | LME p-value & Inference |
| --- | --- | --- | --- | --- |
| **Grab vs. Composite (C1, C2)** | Aggie V4 & Barbee raw / true S/P | 64 / 76 | **0.847 / 0.808** (p < 1e-26) | Resid r = 0.703 / 0.658; tracks |
| **Author Faithful Spec** | author, round, max, zero, raw | 209 | 0.0360 (p = 0.0060) | Profiled REML t = −0.380, df = 197, **p = 0.7046** |
| **Date-Only Repair** | repaired, round, max, zero, raw | 191 | 0.0639 (p = 0.0004) | Profiled REML t = −0.366, df = 179, **p = 0.7147** |
| **Scale-Only Change (log10)** | author, round, max, zero, log10 | 209 | 0.0360 (p = 0.0060) | Profiled REML t = +4.552, df = 197, **p = 9.0e-6** |
| **Rev. 1 Multi-Change (Raw / log10)** | repaired, floor, mean, drop | 59 | 0.1788 (p = 0.0008) | REML t: raw p = 0.191 / log10 p = 0.0075; SM z: **0.264 / 0.0082** |
| **Seasonal Shift & Dorm ANOVA** | Jan–Apr Spring; date-adj. <1e12 | 274 / 921 | Sp '22−'21: **+2.330 log10** | 214× (p = 4.13e-28); Dorm F = 0.86 → **4.83** (p = 9.3e-7) |

### 1. Mixed-Format Date Integrity Audit
- **Question answered:** How many dates in `RNA_copies_2021-2023.txt` are misparsed by `lubridate::mdy()`, and what downstream artifacts do they cause?
- **Results:** Exactly **48 of 148** date rows (two-digit-year 2021–2022 rows) are formatted `DD/MM/YY` rather than `MM/DD/YY`. Repairing them reduces chronological reversals from **29 to 0**, improves weekday consistency from **138/148 to 148/148**, and increases 2022 PMMoV date overlap from **42/61 to 60/61**. Separately, `round_date()` month binning shifts **43.92%** of date rows and **45.50%** of non-missing observations (1,090 total) into the adjacent month, and 15 observations exceed 10¹² copies/L.

### 2. Complete 32-Row (2⁵) Factorial Decomposition of the 2021 Dormitory–Case Model
- **Functional explanation before notation:** To separate the effect of date repair from every other analytic choice, we crossed all 5 binary factors—`date_mode` (author vs. repaired), `week_binning` (round vs. floor), `weekly_agg` (max vs. mean), `missing_clinical` (zero_fill vs. drop_na), and `rna_scale` (raw vs. log10)—yielding 32 specifications evaluated with exact profiled REML (df = N − 11 − 1).
- **Isolating the driver:** Across all **16 raw-scale** specifications, LME p stays non-significant (0.0906 to 0.7147): faithful author spec gives N = 209, p = 0.704570, and date-only repair gives N = 191, p = 0.714655. Across all **16 log10-scale** specifications, LME p is strongly significant (0.000002 to 0.0075), including log-only on unfixed author dates (N = 209, p = 0.000009) and repaired-log (N = 191, p = 0.000002). This demonstrates that the **RNA scale transformation**, not date repair alone, flips LME significance—and confirms that the Rev. 1 verifier confounded five simultaneous changes (N = 209 → 59).

### 3. Seasonal Shift, Across-Dormitory ANOVA & Grab-vs-Composite Tracking
- **Manuscript-aligned semesters (Jan–Apr Spring, May–Jul Summer, Aug–Dec Fall; geometric means of positive readings across sampling methods):** Mean `log10(RNA)` is 4.4968 in Spring 2021 (geometric mean **31,391.45**, N = 91), 4.2067 in Summer 2021 (n = 34), and 4.5773 in Fall 2021 (n = 219, 2021 KW p = 0.631), jumping to 6.8273 in Spring 2022 (geometric mean **6,718,326.18**, N = 183), 5.7753 in Summer 2022 (n = 64), 6.5630 in Fall 2022 (n = 241, 2022 KW p = 8.60 × 10⁻⁶), and 6.6530 in Spring 2023 (n = 258). Spring 2022 exceeds Spring 2021 by **+2.3304 log10 (214.0×, p = 4.13 × 10⁻²⁸)** (overall 2022 vs. 2021: +2.0394 log10, 109.5×), conflicting with a prose sentence claiming Spring 2021 was higher (while the results section also notes high 2022 levels) and coinciding with the CFX Connect → CFX96 Touch instrument switch.
- **Dormitory ANOVA & sampling tracking:** Unadjusted 1-way log10 dormitory ANOVA (**N = 933**) gives F = 0.8614 (p = 0.5694), whereas date-adjusted ANOVA excluding ≥10¹² readings (**N = 921**) gives F = 4.8256 (p = 9.26 × 10⁻⁷)—attributable to both date adjustment and outlier exclusion (N = 933 → 921). Grab-vs-composite tracking (distinct from measurement interchangeability) holds in Aggie Village 4 (raw Spearman **ρ² = 0.8466**, N = 64; residual log Pearson **r = 0.7032**, N = 62) and Barbee Hall (raw **ρ² = 0.8079**, N = 76; residual **r = 0.6581**, N = 75; ordinary residual Pearson tests). On the like-for-like common PMMoV subsets (**N = 53 / 58**), unnormalized ρ² (**0.8281 / 0.7886**) vs. PMMoV-normalized ρ² (**0.8153 / 0.7849**) confirms normalization does not improve tracking.

### Figure 2 · 32-Specification Factorial Sensitivity Matrix & Manuscript-Aligned Seasonal Shift

![Figure 2 · 32-Specification Factorial Sensitivity Matrix & Manuscript-Aligned Seasonal Shift](./figures/fig2_layer2_factorial_and_seasons.png)

*Left: Across all 32 combinations of date parsing, week binning, aggregation, NA handling, and RNA scale, every raw-scale LME is non-significant (p > 0.09) while every log10-scale LME is significant (p < 0.008). Right: Across sampling methods on repaired dates (Jan–Apr Spring, May–Jul Summer), Spring 2022 geometric-mean positive readings (6,718,326.18, N = 183) are +2.3304 log10 (214x) higher than Spring 2021 (31,391.45, N = 91), conflicting with a prose sentence and coinciding with the CFX Connect to CFX96 Touch instrument switch.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_20/reproduce_audit.py` (`audit_metrics.json`) against `FodorLab/SARS-CoV-2_wastewater_NCAT` (`RNA_copies_2021-2023.txt`, `reported-pos-tests_all_2021_byWeek.txt`, and `PMMoV_{2022,2023}_by-dorm_2024-07-08.txt`).

### 1. Input Artifacts & Estimator Specifications
- **Manuscript:** Bhatia et al., *Microorganisms* (2025), DOI 10.3390/microorganisms13040924, PMCID PMC12029416.
- **Profiled REML LME (`_profiled_reml_lme`):** Exact 1D profiled REML random-intercept model with `nlme`-consistent finite-sample t degrees of freedom (df = N − n_dorms − 1, n_dorms = 11).
- **Separate `statsmodels` MixedLM comparison:** REML asymptotic z-test on `repaired_floor_mean_drop` (N = 59) to document exact estimator differences vs. profiled REML.

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_20
uv run --frozen python case_20/reproduce_audit.py
uv run --frozen python case_20/make_figures.py
```

### Table 3.1 · Date Integrity Audit & Grab-vs-Composite Concordance

| Check | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Mixed-format date repair | `date_audit.dates_changed_by_repair`, `date_audit.total_date_rows` | 48 / 148 rows | Chronological reversals 29 → 0; weekday consistency 138 → 148/148 |
| 2022 PMMoV overlap & month rounding | `date_audit.pmmov22_overlap_author`, `date_audit.pmmov22_overlap_repaired`, `date_audit.obs_weighted_month_round_shift_pct` | 42 → 60 / 61; 45.50% obs shifted | Row-weighted month shift 43.92%; `outliers_gt_1e12` = 15 |
| Aggie Village 4 grab vs. composite | `grab_vs_composite` (Aggie.V4) | n = 64, rho² = 0.8466 (p = 6.32e-27); resid r = 0.7032 (n = 62) | Common PMMoV n = 53: raw rho² = 0.8281 vs. S/P 0.8153 (p = 2.43e-20) |
| Barbee Hall grab vs. composite | `grab_vs_composite.Barbee` | n = 76, rho² = 0.8079 (p = 3.17e-28); resid r = 0.6581 (n = 75) | Common PMMoV n = 58: raw rho² = 0.7886 vs. S/P 0.7849 (p = 2.46e-20) |

### Table 3.2 · Key Factorial Specifications, Estimator Comparison & Seasonal/Dorm Checks

| Specification / Check | Metric Key | N (df) | Computed Result |
| --- | --- | --- | --- |
| Author faithful (raw) | `key_factorial_specs.author_faithful_raw` | 209 (197) | rho² = 0.035962, t = −0.37971, p = 0.704570 |
| Date-only repair (raw) | `key_factorial_specs.date_only_repair_raw` | 191 (179) | rho² = 0.063914, t = −0.36619, p = 0.714655 |
| Scale-only log10 (author dates) | `key_factorial_specs.author_scale_only_log10` | 209 (197) | coef = +0.6666, t = +4.55192, p = 9.0e-06 |
| Date + log10 repair | `key_factorial_specs.date_and_scale_log10` | 191 (179) | coef = +0.7403, t = +4.91509, p = 2.0e-06 |
| Rev. 1 multi-change (`repaired_floor_mean_drop`) | `key_factorial_specs.rev1_profiled_reml_raw`, `key_factorial_specs.rev1_profiled_reml_log10`, `rev1_statsmodels_estimator_comparison` | 59 (47) | Raw: REML p_t = 0.190978, SM p_z = 0.264143 (conv=False); log10: REML 0.007539, SM 0.008172 |
| Spring 2022 vs. Spring 2021 & Dorm ANOVA | `seasonal_and_year_shift` / `across_dormitory_anova` | 274 (91/183) / 933→921 | Geom. mean 31,391.45 → 6,718,326.18 (+2.3304 log10, 214.0×, p = 4.13e-28); Dorm F = 0.8614 (N=933) → 4.8256 (N=921, date+outlier) |
