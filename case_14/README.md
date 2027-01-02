# Age differences in COVID-19 risk-taking, and the relationship with risk attitude and numerical ability

**Independent Audit Brief · `CASE_14`** — **Verdict: Fragile / Substantially Overstated**

*Checked published estimates reproduce cleanly. Older adults self-reported fewer COVID-19 risks, while statistical explanations for that gap shift depending on how math skill and risk attitude are measured.*

- **Paper:** Wolfe, Sirota, & Clarke, Royal Society Open Science (2021) · Stage 2 Registered Report
- **DOI:** [10.1098/rsos.201445](https://doi.org/10.1098/rsos.201445)
- **Full Text:** [PMC8479338](https://pmc.ncbi.nlm.nih.gov/articles/PMC8479338/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_14_audit_brief.pdf](./case_14_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_14
uv run python case_14/reproduce_audit.py
uv run python case_14/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Self-reported behavior** | `Direct age gap` | Older adults self-reported fewer COVID-19 risky behaviors than younger adults, even after adjusting for gender, education, and income. |
| **Math-skill pathway** | `1 of 11 questions` | Only 1 of 11 math questions stood out on its own (without adjusting for testing 11 items); the full 11-question score did not—already disclosed by the authors. |
| **Risk-attitude measure** | `Scoring-dependent` | The paper's custom risk score showed no clear link; two separate standard models compare an indirect estimate with the total observed age-group difference. |

> [!WARNING]
> **What did we find?**
>
> Every checked estimate in this study reproduced cleanly on the public dataset (469 of 489 survey responses). Older adults self-reported taking fewer COVID-19 health risks than younger adults, and people who answered a specific math question correctly self-reported slightly more risk-taking. However, statistical explanations for *why* those self-reported behaviors differed—tested by mediation models rather than causal experiments—shift substantially depending on how math skill and risk attitude are scored, including a full 11-question math nonmediation that the authors themselves transparently disclosed.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

During the COVID-19 pandemic, older adults faced much higher medical danger from infection than younger adults. Researchers tested whether older adults reported taking fewer everyday COVID-19 health risks (such as skipping handwashing or visiting crowded indoor spaces) and *why*, examining three explanations: (1) **objective medical risk** (higher medical vulnerability), (2) **general attitude toward risk** (being more cautious in general), and (3) **everyday math skill (numeracy)** (comfort with numbers and probabilities).

### What was measured and how

The team surveyed **489 UK adults** online and, using preregistered rules, kept **469 verified responses** (**232 younger adults**, ages 18–35; **237 older adults**, ages 65+). Participants answered 10 COVID-19 safety-behavior items, an objective medical-risk checklist (age, sex, ethnicity, health conditions), standard health-and-safety risk-attitude items, and an 11-question math quiz.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Self-reported behavior** | What survey participants said they did (such as handwashing or avoiding crowds), rather than directly observed actions. |
| **Statistical explanation (mediation)** | A statistical model testing whether another measured factor (like math skill or risk attitude) accounts for part of the survey gap between age groups—this tests statistical overlap, not proven cause and effect. |
| **Scale reliability** | A check of whether all questions in a multi-question quiz hang together consistently. Before seeing the data, the authors set a cutoff of 0.70; the 11-question math quiz scored 0.66, just below that cutoff. |
| **Operationalization (how a concept is measured)** | The specific scoring rule chosen to turn survey answers into a number. Two reasonable ways of scoring the same questionnaire can sometimes tell very different stories. |
| **Demographic adjustment** | Statistically accounting for background differences—like gender, education, and household income—to see whether a pattern still holds among people with similar backgrounds. |
| **Disclosed limitation** | A weakness or null sensitivity check that the original authors already reported openly in their paper rather than hiding. |

### What our audit found

We verified the cohort filter (489 → 469 rows, confirming alignment on shared survey columns) and re-ran the checked regression and mediation estimates:

1. **Checked estimates reproduced cleanly, and the observational age gap held up.** Older adults self-reported fewer COVID-19 risky behaviors than younger adults, even after adjusting for gender, education, and income; answering the main math question correctly tracked slightly *more* risk-taking.
2. **The math-skill explanation rested on 1 of 11 items—already disclosed by the authors.** Because the 11-item quiz scored just below the preregistered reliability cutoff, the authors substituted one math question (about **13.9%** of the age gap). Only **1 of 11** items excluded zero alone (without multiple-testing correction); neither the 11-item total nor the adjusted single item excluded zero (openly disclosed by the authors; exact age unadjusted narrowly excluded zero before crossing zero with adjustment).
3. **The risk-attitude explanation depended on scoring.** The custom per-person slope showed no clear link, whereas separate standard health-and-safety models yielded **63.4%** (likelihood) and **24.8%** (perception) ratios—not additive or proven causal shares.
4. **Objective medical risk tracked built-in age points more than non-age items.** In separate regressions, embedded age points tracked self-reported behavior strongly while non-age items were non-significant (not proving zero link).

> [!NOTE]
> **What should I take away?**
>
> Every checked estimate matched the public files, and older adults consistently self-reported lower COVID-19 risk-taking. Our verdict is **Fragile** because statistical explanations for *why* behaviors differed shift with measurement choice (1 vs. 11 math items; custom slope vs. standard scores). Since the authors openly disclosed the 11-item math nonmediation, this is a transparent measurement limitation rather than an undisclosed mistake.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Wolfe, Sirota, & Clarke* (*Royal Society Open Science*, 2021; PMC8479338), a Stage 2 Registered Report comparing younger (18–35 years, n = 232) and older (≥65 years, n = 237) UK adults (N = 469 analytic sample from 489 raw responses) on self-reported COVID-19 risk-taking, objective medical risk, DOSPERT risk attitude, and numerical ability. *Materiality disclosure:* this is a borderline materiality-review case—the checked published OLS estimates reproduce cleanly, and the authors **already disclosed** in the manuscript that the full 11-item numeracy score does not mediate the age gap.

### 1. Clinical and scientific question
Public-health messaging often assumes that age differences in protective health behavior stem from objective vulnerability, general risk aversion, or numeracy. This Registered Report tested observational associations with self-reported COVID-19 risk-taking (H1a–H1d) and statistical mediation via objective risk (H2a) or numeracy (H2c).

### 2. What held up
- **Checked cohort filter and direct observational estimates reproduce:** Filtering the 489 raw responses reproduces the 469-participant analytic cohort (232 younger, 237 older) with verified row alignment across shared survey columns. Older adults self-reported lower COVID-19 risk-taking (H1a: B = **−0.1697**, p = 0.00018), persisting after adjusting for the single math item, sex, education, and household income (B = **−0.1462**, p = 0.0014) and after excluding public-transport mask use (B = −0.1972).
- **Unexpected single-item numeracy association holds under full adjustment:** Answering the single math question correctly predicted *greater* self-reported COVID-19 risk-taking (H1d: B = **+0.2160**, p = 3.65 × 10⁻⁶), remaining robust after demographic and risk-perception adjustment (B = +0.1249, p = 0.0026).
- **Exploratory COVID-19 risk-perception mediation replicates:** Perceived risk to self (ab = +0.0346) and to others (ab = +0.0538) both show 95% bootstrap intervals excluding zero (5,000 seeded audit draws vs. the authors' 500 unseeded draws).

### 3. What weakens the headline claim
- **Single-item numeracy mediation is fragile (already disclosed by authors):** Because the 11-item numeracy battery yielded KR-20 = **0.658** (just below the preregistered 0.70 cutoff), the authors substituted a single math question, yielding **ab = −0.023593** (95% CI **[−0.045403, −0.006139]**, 13.9% indirect-to-total ratio). Only **1 of 11** items individually excludes zero **without multiplicity correction**. The full 11-item total score (**ab = −0.013571**, 95% CI **[−0.030114, +0.002631]**—explicitly disclosed as nonmediating by the authors), the first principal component (ab = −0.0090), and the demographic-adjusted single math item (**ab = −0.007852**, 95% CI **[−0.024138, +0.005431]**) all cross zero (see Figure 1). Using continuous exact age rather than two age groups makes the unadjusted 11-item model narrowly exclude zero (ab = −0.000373, p = 0.0404), before crossing zero again after demographic adjustment (p = 0.4028).
- **Risk-attitude null is specific to the per-person slope metric:** The per-person DOSPERT risk-benefit slope shows no clear linear link to self-reported COVID-19 risk-taking (H1c: B = −0.0057, p = 0.864, N = 441), whereas separate models using standard DOSPERT health/safety likelihood and perception subscales yield indirect-to-total ratios of **63.4%** (ab = −0.1076) and **24.79%** (ab = −0.0421). Because these come from separate single-mediator models, the two percentages cannot be added together or interpreted as proven causal shares.
- **Objective-risk association tracks embedded age points rather than non-age items:** In separate regressions, the embedded age-point component is strongly associated with self-reported risk-taking (**B = −0.055357**, p = 0.000186), whereas the non-age component (**B = +0.014788**, p = 0.448175) and age/sex-adjusted comorbidities (B = −0.0287, p = 0.204) are statistically non-significant (noting that non-significance does not establish absence of an association).

### 4. Clinical and editorial implications
For public-health researchers, the study reliably documents lower self-reported COVID-19 risk-taking among older UK adults in this observational survey, but mechanistic attribution to numeracy should be treated cautiously because it rests on one of 11 items without multiplicity correction and attenuates under demographic controls. For editors and peer reviewers, this case illustrates the importance of distinguishing **transparently disclosed measurement limitations** from undisclosed analytic errors—and notes that unseeded resampling (500 draws vs. our 5,000 seeded draws) introduces minor CI jitter even when OLS point estimates are deterministic.

### 5. What evidence would resolve the uncertainty
Testing whether numeracy genuinely mediates age differences in health risk-taking requires a validated, high-reliability numeracy instrument administered alongside demographic covariates and standard risk-attitude subscales in an independent cohort.

### Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations

![Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations](./figures/fig1_layer1_plain_english.png)

*The single math question yields ab = -0.0236 (95% CI [-0.0454, -0.0061], 13.9% indirect-to-total ratio; 1/11 items without multiplicity correction), whereas the full 11-item math score (ab = -0.0136, CI [-0.0301, +0.0026], already disclosed by the authors), first principal component (ab = -0.0090), and demographic-adjusted single item (ab = -0.0079, CI [-0.0241, +0.0054]) cross zero. Separate DOSPERT health/safety models yield 24.79% (perception) and 63.4% (likelihood) ratios—not additive or proven causal shares.*

> [!WARNING]
> **Materiality Note: Disclosed Measurement Limitation vs. Undisclosed Error**
>
> **Automated Rev. 1 Verdict: FRAGILE** (preserved unchanged). **Independent Post-Execution Materiality Review:** This is a borderline materiality case—**not** an undisclosed author error. Because the authors followed their preregistered reliability cutoff and **explicitly disclosed** in the manuscript that the full 11-item numeracy score did not mediate the age effect, **Holds** with a disclosed measurement limitation is also plausible alongside **Fragile**.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_14/reproduce_audit.py` (`audit_metrics.json`) using exact OLS and seeded 5,000-repetition percentile bootstraps (`seed = 42`) on the OSF `u6exb` files (`youngeradults.csv`, `olderadults.csv`, and `data_analysis.csv`; see Figure 2).

### Table 2.1 · Summary of Direct-Effect Reproductions and Operationalization Checks

| Claim / Check | Specification (N = 469) | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **H1a: Age → Risk-Taking** | OLS binary age group | **B = −0.1697** (t = −3.77, p = 1.83e-4) | SEI-adj B = −0.1462 (p = 0.0014, VIF = 1.12) | Holds |
| **H1d: Numeracy3 → Risk-Taking** | OLS single-item numeracy3 | **B = +0.2160** (t = 4.69, p = 3.65e-6) | Full-adj B = +0.1249 (p = 0.0026) | Holds |
| **H2c: Numeracy Mediation** | Parallel med. (with obj. risk) | numeracy3 **ab = −0.0236** [−0.045, −0.006] (13.9%) | 11-item **ab = −0.0136** (NS, *disclosed*); SEI −0.0079 (NS); 1/11 sig. | Disclosed Limit / Fragile |
| **H1c: DOSPERT Risk Attitude** | Per-person slope (N = 441) | dospert_beta **B = −0.0057** (p = 0.864) | Standard subscales mediate **63.4%** (lik) & **24.8%** (per) | Metric-Specific |
| **H1b / H2a: Objective Risk** | Total score & parallel med. | B = −0.0262 (p = 0.019); med ab = +0.0091 (NS) | Age pts B = −0.0554 (p = 1.9e-4) vs. Non-age B = +0.0148 (p = 0.448) | Age-Driven |
| **Exploratory Risk Perception** | Self & others mediation | Self ab = +0.0346; Others ab = +0.0538 | Both 95% CIs exclude zero | Holds |

### 1. Cohort Alignment and Direct Observational Regressions (H1a & H1d)
- **Question answered:** Does filtering the raw younger- and older-adult surveys align with `data_analysis.csv` and reproduce the checked direct regressions?
- **What we verified:** Applying the preregistered inclusion filters (`progress == 100`, no cognitive impairment, no prior COVID-19 diagnosis, passed attention check, age 18–35 or ≥65) retains **469 of 489** respondents (**95.91%**: 232 younger, 237 older). Explicit assertions confirm row-by-row alignment on `agegroup`, `covid_numbers`, and `policies_UK` across all 469 rows when attaching prepared columns from `data_analysis.csv` (supporting row alignment without independently reconstructing every derived column). Older age group is observationally associated with lower self-reported risk-taking (B = −0.169677, p = 0.000183), persisting when excluding public-transport mask use (B = −0.197221, p = 2.79 × 10⁻⁵) and when adjusting for `numeracy3`, sex, education, and income (SEI-adjusted B = −0.146202, p = 0.00141, VIF = 1.12). Adding employment status raises collinearity (VIF = 3.33, retirement vs. student/employed) and widens the SE (B = −0.143135, p = 0.0691). Single-item `numeracy3` positively predicts self-reported risk-taking bivariate (B = +0.216023, p = 3.65 × 10⁻⁶), SEI-adjusted (B = +0.149454, p = 0.00169), and fully adjusted (B = +0.124933, p = 0.00258).

### 2. Numeracy Reliability and Item-by-Item Mediation Audit (H2c)
- **Functional explanation before notation:** Parallel mediation decomposes the observational age-to-risk-taking link into a direct path (c') and an indirect path (a × b) through numeracy while holding objective risk constant. Because the authors' R script called unseeded `psych::mediate(n.iter = 500)`, bootstrap confidence intervals fluctuate slightly across runs, whereas OLS a, b, and ab point estimates are deterministic; this audit uses seeded 5,000-repetition percentile bootstraps for primary/sensitivity models (and 2,000 seeded draws per item).
- **Sensitivity across operationalizations:** The 11-item battery yields KR-20 = 0.6576 (standardized alpha = 0.6797), just below the preregistered 0.70 threshold. Substituting `numeracy3` yields ab = −0.023593 (95% CI [−0.045403, −0.006139], 13.9% indirect-to-total ratio). Testing each of the 11 items individually shows **only 1 of 11** (`numeracy3`) has a 95% CI excluding zero **without multiplicity correction**; the 11-item total score (ab = −0.013571, CI [−0.030114, +0.002631]—*already disclosed as nonmediating by the authors*), first principal component (ab = −0.009018), and SEI-adjusted `numeracy3` (ab = −0.007852, CI [−0.024138, +0.005431], where the age → `numeracy3` path drops to p = 0.2428 alongside an age × education interaction p = 0.0383) all cross zero. Using continuous exact age with `numeracy_total` narrowly excludes zero unadjusted (ab = −0.000373, CI [−0.000749, −0.000026], p = 0.0404) and crosses zero after SEI adjustment (ab = −0.000121, p = 0.4028).

### 3. DOSPERT Operationalization and Objective-Risk Decomposition (H1b, H1c, H2a)
- **DOSPERT slope vs. standard subscales:** The authors' `dospert_beta` (a per-person within-subject regression slope of risk-taking on perceived risk and benefit, available for N = 441) is non-significant (B = −0.005685, p = 0.8636). By contrast, standard mean DOSPERT health/safety subscales strongly associate with self-reported COVID-19 risk-taking (likelihood B = +0.198767, p = 1.36 × 10⁻²⁰; perception B = −0.225044, p = 2.88 × 10⁻²⁴) and yield separate indirect-to-total ratios of **63.4%** (ab = −0.107576) and **24.79%** (ab = −0.042062). Because these come from separate single-mediator models, they cannot be summed into a joint explained share or interpreted as proven causal explanations.
- **Objective-risk decomposition:** In separate regressions separating embedded age points (>50/+1, >60/+2, >70/+4, >80/+6) from non-age points (sex, ethnicity, comorbidities), the bivariate H1b score (B = −0.026167, p = 0.0188) aligns with a strong age-point association (**B = −0.055357**, p = 0.000186), whereas non-age points (**B = +0.014788**, p = 0.448175) and age/sex-adjusted comorbidities (B = −0.028724, p = 0.204) are statistically non-significant—consistent with the authors' own non-significant H2a mediation (ab = +0.009137, p = 0.83), without proving that age alone accounts for everything or establishing absence of a non-age link.

### Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition

![Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition](./figures/fig2_layer2_items_and_decomposition.png)

*Left: Across all 11 objective numeracy items (KR-20 = 0.658), only numeracy3 shows a 95% bootstrap interval excluding zero (without multiplicity correction). Right: Observational associations for older age (H1a) and numeracy3 (H1d) persist under adjustment; in separate regressions, embedded age points associate with self-reported risk-taking (B = -0.0554, p = 0.000186) while non-age points (B = +0.0148, p = 0.448) are non-significant.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_14/reproduce_audit.py` (`audit_metrics.json`) against OSF `u6exb` (`youngeradults.csv`, `olderadults.csv`, and `data_analysis.csv`).

### 1. Input Artifacts & Cohort Accounting
- **Manuscript:** Wolfe, Sirota, & Clarke, *Royal Society Open Science* (2021), DOI `10.1098/rsos.201445`, PMCID `PMC8479338`.
- **OSF `u6exb` source files:** `Analysis/Data/youngeradults.csv`, `olderadults.csv`, `data_analysis.csv`.
- **Inclusion mask & alignment checks:** `progress == 100`, `cognitiveimpairment == 5`, `covid_diagnosis != 1`, `attention_check == 4`, and age in 18–35 or ≥ 65 -> 469 of 489 raw rows (95.91%: 232 younger, 237 older); explicit row-alignment assertions verify exact agreement on `agegroup`, `covid_numbers`, and `policies_UK` across all 469 rows when attaching `data_analysis.csv` columns.

### 2. Model & Bootstrap Specifications
- **OLS models (`_ols_est`):** Exact `statsmodels.formula.api.ols` regressions on `an_risktaking_mean` (10-item composite) and `rt_no_transport` (9 items excluding `risktaking_facemasktransport`).
- **Mediation (`_boot_med`):** Exact OLS `a`, `b`, `c'`, `ab` with seeded percentile bootstrap (`np.random.default_rng(42)`, `n_boot = 5000` for primary/sensitivity models; `n_boot = 2000`, `seed = 42 + k` for per-item `numeracy1`–`numeracy11`). Contrasted with author R script's unseeded `psych::mediate(n.iter = 500)`.
- **SEI covariates (`cov_sei`):** `male`, `C(educationlevel)`, and `C(householdincome)`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_14
uv run --frozen python case_14/reproduce_audit.py
uv run --frozen python case_14/make_figures.py
```

### Table 3.1 · Cohort & Direct OLS Regression Metrics

| Analysis | Metric Key | N | Computed Value |
| --- | --- | --- | --- |
| Analytic sample retention | `n_analytic` / `n_raw` / `retention_pct` | 469 / 489 | 95.91% (`n_younger` = 232, `n_older` = 237) |
| H1a Age → Risk-taking (bivariate / no transport) | `h1a_age` / `h1a_no_transport_mask` | 469 | B = −0.169677 (p = 0.0001835) / B = −0.197221 (p = 2.79e-5) |
| H1a SEI-adjusted & +employment | `h1a_sei_adjusted` / `h1a_sei_employment` | 469 | B = −0.146202 (p = 0.00141, VIF = 1.12) / B = −0.143135 (p = 0.0691, VIF = 3.33) |
| H1d Numeracy3 (bivariate / SEI / full) | `h1d_numeracy3` / `h1d_numeracy3_sei` / `h1d_numeracy3_full` | 469 | B = +0.216023 (3.65e-6) / +0.149454 (0.00169) / +0.124933 (0.00258) |
| H1b Objective risk decomposition | `h1b_objrisk_total` / `h1b_embedded_age_pts` / `h1b_nonage_pts` / `h1b_comorb_age_male_adj` | 469 | Total −0.026167 (0.0188); age −0.055357 (0.000186); non-age +0.014788 (0.448); comorb −0.028724 (0.204) |
| H1c DOSPERT beta vs. standard subscales | `h1c_dospert_beta` / `dospert_likelihood_biv` / `dospert_perception_biv` | 441 / 469 | beta −0.005685 (p = 0.8636); lik +0.198767 (1.36e-20); per −0.225044 (2.88e-24) |

### Table 3.2 · Numeracy Reliability & Bootstrap Mediation Metrics (5,000 Reps, Seed 42)

| Mediation Path / Metric | Metric Key | Point Estimate (`ab`) | 95% Bootstrap CI & Significance |
| --- | --- | --- | --- |
| 11-item numeracy reliability | `numeracy_kr20` / `numeracy_std_alpha` / `numeracy_items_sig_of_11` | KR-20 = 0.6576 (std α = 0.6797) | 1 of 11 items (`numeracy3`) individually significant |
| H2c `numeracy3` (parallel w/ obj. risk) | `med_h2c_numeracy3` | −0.023593 (13.9% mediated) | [−0.045403, −0.006139], p_boot = 0.0064 (sig_95 = True) |
| H2c 11-item `numeracy_total` (*disclosed*) | `med_h2c_numeracy_total_11item` | −0.013571 | [−0.030114, +0.002631], p_boot = 0.0936 (sig_95 = False) |
| H2c `PCA1` & SEI-adjusted `numeracy3` | `med_h2c_numeracy_pca1` / `med_h2c_numeracy3_sei` | −0.009018 / −0.007852 | [−0.024331, +0.007519] / [−0.024138, +0.005431] (both NS) |
| H2a Objective risk (parallel w/ `numeracy3`) | `med_h2a_objrisk` | +0.009137 | [−0.070107, +0.090796], p_boot = 0.83 (sig_95 = False) |
| DOSPERT likelihood & perception subscales | `med_dospert_likelihood` / `med_dospert_perception` | −0.107576 (63.4%) / −0.042062 (24.8%) | [−0.152286, −0.069502] / [−0.081748, −0.004573] (both sig.) |
| Exploratory risk perception (self / others) | `med_expl_rp_self` / `med_expl_rp_others` | +0.034631 / +0.053754 | [+0.011768, +0.063889] / [+0.023537, +0.091118] (both sig.) |
