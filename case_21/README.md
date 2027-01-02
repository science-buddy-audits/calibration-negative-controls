# Effect of Targeted Behavioral Science Messages on COVID-19 Vaccination Registration Among Employees of a Large Health System

**Independent Audit Brief · `CASE_21`** — **Verdict: Headline Conclusion Holds**

*The primary randomized trial results reproduce cleanly: both behavioral emails more than doubled 3-day vaccine appointment registrations, and exact-72-hour and worst-case sensitivity checks preserve the advantage at reduced magnitude.*

- **Paper:** Santos, Goren, Chabris, & Meyer, JAMA Network Open (2021) · Negative Control (Wave 2)
- **DOI:** [10.1001/jamanetworkopen.2021.18702](https://doi.org/10.1001/jamanetworkopen.2021.18702)
- **Full Text:** [PMC8319759](https://pmc.ncbi.nlm.nih.gov/articles/PMC8319759/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_21_audit_brief.pdf](./case_21_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_21
uv run python case_21/reproduce_audit.py
uv run python case_21/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **3-day sign-ups** | `6.5% & 6.9% vs 3.2%` | 207/3,198 (A1) & 220/3,190 (B1) vs. 101/3,178 (C1); pooled risk difference +3.51 percentage points. |
| **Exact 72-hour window** | `About 1.9× as likely` | Shifting the 3-day analysis window cutoff by 15 minutes (210, 220 vs. 113) preserved the gain at reduced magnitude. |
| **Worst-case check** | `Holds at 9,723` | Worst-case counts (207 & 220 vs. 164 of 3,241/arm) preserved the advantage at reduced magnitude (still 28–37% higher odds). |

> [!TIP]
> **What did we find?**
>
> The primary 3-day appointment registration findings of this large randomized health-system trial reproduced cleanly from the original participant-level data: 207/3,198 (6.47%) in Social Norms (A1) and 220/3,190 (6.90%) in Reframing Risks (B1) versus 101/3,178 (3.18%) in Delayed Control (C1), a pooled risk difference of +3.5063 percentage points. Job-role adjustment left estimates virtually unchanged, while both an exact 72-hour analysis-window check and worst-case missing-data bounds across all 9,723 randomized employees preserved the advantage at reduced magnitude.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Early in the COVID-19 vaccine rollout, researchers tested whether a short behavioral-science email reminder could boost 3-day vaccine appointment sign-ups among eligible health-system employees:

1. **Social Norms email (A1):** Emphasized that many colleagues were already choosing to get vaccinated.
2. **Reframing Risks email (B1):** Framed the decision around protecting oneself and comparing vaccine safety against COVID-19 risk.
3. **Delayed Control (C1):** Received no email during the first 3-day window (emailed later in Phase 2).

### What was measured and how

The health system randomly assigned **9,723 unvaccinated employees** equally across the three arms (**3,241/arm**); **9,566 (98.4%)** remained in the public analytic file (**3,178** C1, **3,198** A1, **3,190** B1). The primary outcome was **appointment registration within the 3-day analysis window** (not confirmed vaccine receipt or total long-term uptake). Declining employees could also complete an optional survey (**1,229 responses**).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Risk vs. odds (and their ratios)** | **Risk** (probability) is sign-ups divided by everyone in the group (e.g., 207 / 3,198 = 6.47%). **Odds** are sign-ups divided by non-sign-ups (207 / 2,991). A **risk ratio** compares probabilities directly, whereas an **odds ratio** compares odds; when rates are low (3%–7%), odds ratios (2.11, 2.26) are close to, but slightly larger than, risk ratios (2.04, 2.17). |
| **Absolute increase (percentage points)** | The plain subtraction between two percentages—for example, going from 3.18% to 6.47% is an increase of 3.29 percentage points (and +3.51 percentage points across both emails pooled). |
| **Published cutoff vs. exact 72-hour analysis window** | Employees were not cut off from registering; rather, the study's published counting window ended at 4:40 PM (15 minutes shy of 72 full hours). Shifting that analysis window to 4:55 PM tests whether those 15 minutes change the conclusion. |
| **Worst-case missing-data bound** | A deliberately extreme stress test: assume every single missing person in the control group signed up and every single missing person in the email groups did *not*. If the emails still win, missing data cannot explain away the finding. |
| **Phase 2 crossover** | After the main 3-day window ended, 3,077 eligible delayed control employees were split into two groups (1,542 Social Norms A2 and 1,535 Reframing Risks B2) and sent the behavioral emails. |

### What our audit found

1. **Both behavioral emails more than doubled 3-day registrations.** In the published 3-day analysis window, **3.18%** (**101/3,178**) of Delayed Control (C1) registered vs. **6.47%** (**207/3,198**) in Social Norms (A1) and **6.90%** (**220/3,190**) in Reframing Risks (B1)—a pooled risk difference of **+3.51 percentage points** (+3.5063 pp). The small Phase 1 difference between B1 and A1 was consistent with chance, though non-significance does not prove equivalence.
2. **Job-role adjustment held, and the exact 72-hour analysis window preserved the gain at reduced magnitude.** Adjusting for job family left estimates virtually unchanged. Shifting the 3-day analysis window by 15 minutes to 4:55 PM yielded **210**, **220**, and **113** registrations—preserving the advantage at smaller rate ratios (~1.85 and ~1.94 vs. 2.04 and 2.17).
3. **Worst-case missing-data bounds also preserved the gain at reduced magnitude.** Across all **9,723** randomized employees (3,241/arm), imputing all 63 missing controls as registered (**164/3,241**, 5.06%) and zero missing email recipients as registered (**207/3,241**, 6.39%; **220/3,241**, 6.79%) kept both emails ahead with smaller odds ratios (1.28 and 1.37).
4. **Secondary and reporting nuances did not overturn the primary 3-day endpoint.** In Phase 2 (**1,542** A2 vs. **1,535** B2), Social Norms outperformed Reframing Risks. Cumulative tracking was slightly higher in the delayed group (366/3,178 vs. 635/6,388), for which later outreach is one possible explanation. One Discussion sentence prints 3.17% (matching the control rate) rather than +3.51 pp, and the public file has 3,178 vs. 3,179 control rows.

> [!NOTE]
> **What should I take away?**
>
> For the primary **3-day appointment registration** endpoint, both emails more than doubled sign-ups (+3.51 pp pooled), and both exact 72-hour and worst-case attrition checks preserved the advantage at reduced magnitude. This verified endpoint measures 3-day scheduling rather than confirmed vaccine receipt or cumulative uptake. Verdict: **Holds**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Santos, Goren, Chabris, & Meyer* (*JAMA Network Open*, 2021; PMC8319759; NCT04728594), a 3-arm pragmatic randomized clinical trial testing whether behavioral-science emails (Social Norms A1 vs. Reframing Risks B1 vs. Delayed Control C1) increase 3-day COVID-19 vaccine appointment registration among Geisinger health-system employees (N = 9,723 randomized; N = 9,566 in the deposited OSF analytic dataset; 98.4% retention). *Scope disclosure:* participant-level trial microdata, timestamped registration logs, and follow-up decline survey tables are publicly deposited on OSF, enabling exact offline verification.

### 1. Clinical and scientific question
Health systems needed rapid, scalable behavioral nudges to accelerate voluntary employee COVID-19 vaccine scheduling. This trial tested whether two behavioral emails increased 3-day appointment registrations (distinct from confirmed vaccine receipt) relative to a delayed-email control, and compared the two framings. Because odds ratios compare odds (sign-ups divided by non-sign-ups) whereas risk ratios compare probabilities (sign-ups divided by total group size), we report both alongside risk differences; at low 3%–7% baseline rates, odds ratios slightly exceed risk ratios.

### 2. What held up
- **Primary 3-day registration gains replicate cleanly:** Within the published 3-day analysis window (16:40 cutoff), registration rose from **3.18%** (101/3,178) in Delayed Control (C1) to **6.47%** (207/3,198; **OR = 2.11**, 95% CI 1.65–2.69, p = 1.82 × 10⁻⁹; **RR = 2.04**; **RD = +3.29 pp**) in Social Norms (A1) and **6.90%** (220/3,190; **OR = 2.26**, 95% CI 1.77–2.87, p = 3.55 × 10⁻¹¹; **RR = 2.17**; **RD = +3.72 pp**) in Reframing Risks (B1), with pooled **RD = +3.5063 pp** (p = 1.88 × 10⁻¹⁵; see Figure 1). The Phase 1 B1 vs. A1 contrast was not statistically significant (**OR = 1.07**, 95% CI 0.88–1.30, p = 0.4978), which provides no evidence of a difference without establishing equivalence.
- **Covariate balance and adjustment hold:** Job-family distribution is balanced across arms (p = 0.583), shows no treatment-by-job-family interaction (LRT p = 0.793), and adjusting for job family leaves odds ratios virtually unchanged (A1 OR = 2.11, B1 OR = 2.25).
- **Exact 72-hour analysis window and worst-case bounds preserve the advantage at reduced magnitude:** Shifting the 3-day analysis window cutoff (not a registration deadline) by 15 minutes from 16:40 to an exact 72-hour cutoff (16:55) yields **210/3,198** (A1), **220/3,190** (B1), and **113/3,178** (C1) registrations—preserving the advantage at a smaller magnitude (rate ratios ~**1.85** and ~**1.94**; A1 OR = **1.91**, p = 3.56 × 10⁻⁸; B1 OR = **2.01**, p = 1.84 × 10⁻⁹). Under Manski worst-case intention-to-treat bounds across all **9,723** randomized employees (207/3,241 A1 and 220/3,241 B1 vs. 164/3,241 C1), both arms remain statistically significant at a reduced magnitude (A1 OR = **1.28**, p = 0.025; B1 OR = **1.37**, p = 0.004).

### 3. Minor secondary and reporting qualifications (do not alter the Holds verdict)
- **Phase 2 crossover framing difference:** Among **3,077** eligible delayed controls emailed in Phase 2 (**1,542** in A2 Social Norms and **1,535** in B2 Reframing Risks), Social Norms outperformed Reframing Risks (OR = **1.40**, p = 0.0097; Phase × Framing interaction +3.05 pp, p = 0.010), and Social Norms generated more Phase 1 email clicks (17.57% vs. 11.97%).
- **Cumulative registration & minor reporting discrepancies:** Over the full cumulative tracking period, registration was **635/6,388** (9.94%) in the early-email arms versus **366/3,178** (11.52%) in the delayed arm (OR = **0.848**, p = 0.0178); later outreach to the delayed group is a possible explanation. The deposited OSF control arm has 3,178 rows vs. 3,179 reported in prose (1-person difference; 9,566 vs. 9,567 received), and one Discussion sentence prints **3.17%** (matching the control baseline rate) rather than the **+3.51 pp** pooled risk difference.

### 4. Clinical and editorial implications
For hospital leaders and behavioral-implementation teams, low-cost behavioral emails are robustly supported for accelerating short-term (3-day) appointment scheduling, though effects on cumulative longer-term uptake and confirmed dose completion cannot be assumed from the 3-day endpoint alone.

### 5. What evidence would further extend this work
Linking appointment registration to confirmed dose completion and evaluating long-term cumulative uptake across repeat reminder waves would complement the verified 3-day scheduling endpoint.

### Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations

![Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations](./figures/fig1_layer1_plain_english.png)

*In the deposited OSF RCT cohort (N=9,566), 3-day vaccine appointment registration rates more than doubled from 3.18% (101/3,178) in Delayed Control (C1) to 6.47% (207/3,198) with Social Norms (A1) and 6.90% (220/3,190) with Reframing Risks (B1), a pooled risk difference of +3.51 percentage points.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the prespecified primary 3-day appointment registration outcomes (207/3,198 and 220/3,190 vs. 101/3,178; pooled RD +3.5063 pp) reproduce directly from the deposited OSF microdata, survive job-family adjustment, and preserve their direction—at reduced magnitude—under both an exact 72-hour analysis window and worst-case Manski ITT bounds across all 9,723 randomized employees. This verdict applies specifically to the 3-day scheduling endpoint rather than confirmed vaccine receipt or cumulative full-period uptake.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_21/reproduce_audit.py` (`audit_metrics.json`) on the deposited OSF microdata (`osf_qg5m6`), separating the published 3-day analysis window, exact-72h sensitivity, and full-randomized Manski ITT bounds (see Figure 2).

### Table 2.1 · Summary of Primary Trial Outcomes, Sensitivity Bounds & Secondary Checks

| Claim / Check | Cohort / Endpoint | Audit Result | Stress Test / Framing Note | Status |
| --- | --- | --- | --- | --- |
| **Social Norms (A1) vs. Control (C1)** | OSF N = 9,566; 3-day registration | 207/3,198 (**6.47%**) vs. 101/3,178 (**3.18%**) | **OR = 2.1084** (95% CI 1.65–2.69, p = 1.82e-9); RR 2.04; RD +3.29 pp | Holds |
| **Reframing Risks (B1) vs. Control (C1)** | OSF N = 9,566; 3-day registration | 220/3,190 (**6.90%**) vs. 101/3,178 (**3.18%**) | **OR = 2.2567** (95% CI 1.77–2.87, p = 3.55e-11); RR 2.17; RD +3.72 pp | Holds |
| **Head-to-Head B1 vs. A1** | OSF N = 6,388; Phase 1 framing | **OR = 1.0703** (95% CI 0.88–1.30, p = 0.4978) | Non-significant (does not establish equivalence); JFG-adj ORs 2.11 / 2.25 | Holds |
| **Exact 72h Analysis Window** | 2021-01-18 16:55 vs. pub. 16:40 | 210 A1, 220 B1 vs. 113 C1 registrations | Advantage persists at reduced magnitude: RR ~1.85 / ~1.94; OR **1.9063** / **2.0092** | Holds |
| **Manski Worst-Case ITT Bounds** | Full N = 9,723 randomized (3,241/arm) | 207 A1 & 220 B1 vs. 164 C1 (of 3,241 each) | Advantage persists at reduced magnitude: OR **1.2801** (p = 0.0246) / **1.3663** (p = 0.0038) | Holds |
| **Secondary & Reporting Caveats** | Phase 2 (1,542 A2 / 1,535 B2); Survey (1,229) | Phase 2 A2 vs. B2 **OR = 1.3995** (p = 0.0097) | Cumulative 635/6,388 vs. 366/3,178 (OR 0.848); Control 3,178 vs. 3,179; Discussion 3.17% wording | Minor Caveat |

### 1. Cohort Accounting and Primary 3-Day Outcomes
- **Question answered:** Do the deposited OSF microdata reproduce the randomized trial's primary odds ratios, risk ratios, risk differences, and covariate balance?
- **Results:** Of 9,723 randomized employees (3,241/arm), the manuscript reports 9,567 received intervention (3,179 C1 Delay, 3,198 A1, 3,190 B1), while the deposited OSF file and author R script contain 9,566 (3,178 C1 Delay; 98.39% retention; missing 63/43/51, attrition chi-square p = 0.1397). Unadjusted Binomial GLM yields A1 OR = 2.1084 (p = 1.82 × 10⁻⁹), B1 OR = 2.2567 (p = 3.55 × 10⁻¹¹), and B1 vs. A1 OR = 1.0703 (95% CI 0.88–1.30, p = 0.4978; absence of statistical significance does not establish equivalence). HC3 Poisson relative risks (2.0367 / 2.1700) and HC3 linear-probability risk differences (+3.2947 pp / +3.7185 pp; pooled **+3.5063 pp**, p = 1.88 × 10⁻¹⁵) confirm magnitude and direction, and `Jobfamilygroup` adjustment leaves ORs virtually identical (2.1126 / 2.2509).

### 2. Exact 72-Hour Analysis Window and Manski Worst-Case ITT Stress Tests
- **Exact 72-hour analysis window:** Because the published analysis cutoff (Jan 18, 2021 at 16:40; not an employee registration deadline) ended 15 minutes before 72 full hours (16:55), we re-evaluated using timestamped registration data. Counts rise to **210/3,198** (A1), **220/3,190** (B1), and **113/3,178** (C1 Delay). Both arms retain their advantage at reduced magnitude (rate ratios ~**1.85** and ~**1.94**; Fisher exact A1 OR = 1.9063, p = 3.56 × 10⁻⁸; B1 OR = 2.0092, p = 1.84 × 10⁻⁹).
- **Manski worst-case ITT (N = 9,723):** Imputing all 63 missing Delayed Control employees as registered (**164/3,241**, 5.06%) and all 43 missing A1 and 51 missing B1 employees as non-registered (**207/3,241**, 6.39% and **220/3,241**, 6.79%) preserves the advantage at reduced magnitude (Fisher exact A1 OR = 1.2801, p = 0.0246; B1 OR = 1.3663, p = 0.0038), showing differential attrition cannot overturn the primary direction.

### 3. Secondary Crossover, Clicks, Cumulative Registration, and Decline Survey
- **Phase 2 crossover & clicks:** Among **3,077** eligible Phase 2 controls (**1,542** A2 Social Norms and **1,535** B2 Reframing Risks), Social Norms outperformed Reframing Risks (OR = 1.3995, p = 0.0097; Phase × Framing interaction +3.0495 pp, p = 0.0103), and Phase 1 email clicks were higher for A1 (17.57%) than B1 (11.97%, p = 3.15 × 10⁻¹⁰).
- **Cumulative registration & survey recoding provenance:** Cumulative full-period registration was **635/6,388** (9.94%) for early-email arms versus **366/3,178** (11.52%) for Delayed Control (OR = 0.8480, p = 0.0178); later outreach to the delayed group is a possible explanation. In the follow-up decline survey (N = 1,229), post-recoding counts reproduce (445 unknown risks; 179 pregnancy), and pre-recoding counts (**430** unknown risks; **165** pregnancy) are **inferred** by subtracting rows in those post-recoding categories that contain non-empty free-text responses (`main_16_TEXT`), alongside **239** reconciled free-text/other rows.

### Figure 2 · Analysis-Window & ITT Sensitivity Bounds Alongside Secondary Checks

![Figure 2 · Analysis-Window & ITT Sensitivity Bounds Alongside Secondary Checks](./figures/fig2_layer2_sensitivity_and_crossover.png)

*Left: Both behavioral emails remain above OR = 1.0 across the published 16:40 window, job-family adjustment, exact 72-hour 16:55 window (at reduced magnitude, OR 1.91 & 2.01), and worst-case Manski ITT bounds on all 9,723 randomized employees (OR 1.28 & 1.37). Right: Both framing rows orient Social Norms vs. Reframing Risks consistently (Phase 1 A1 vs. B1 OR 0.93 [B1 vs. A1 OR 1.07, p=0.498]; Phase 2 A2 vs. B2 OR 1.40, p=0.0097; 1,542 vs. 1,535), separated from cumulative full-period registration (Early 635/6,388 vs. Delayed 366/3,178, OR 0.85, p=0.0178).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_21/reproduce_audit.py` (`audit_metrics.json`, 73 flat keys) against the three CSV files in `data/case_21/osf_qg5m6/`.

### 1. Input Artifacts & Statistical Models
- **Manuscript:** Santos, Goren, Chabris, & Meyer, *JAMA Network Open* (2021), DOI 10.1001/jamanetworkopen.2021.18702, PMCID PMC8319759 (NCT04728594; OSF `qg5m6`).
- **Source CSVs in `osf_qg5m6/`:** De-identified employee analytic table (`20210519_OSF_Version`), timestamped registration table (`by_Date_20210519_OSF_Version`), and decline survey (`Employee_Survey_20210202_OSF.csv`).
- **Estimators & provenance:** Primary ORs via `smf.glm('reg1 ~ C(arm)', family=Binomial())`; JFG-adjusted ORs adding `C(jfg)`; RRs via HC3 Poisson GLM; RDs via HC3 OLS LPM; Manski bounds via two-sided Fisher exact test on N = 9,723 (3,241/arm); survey pre-recoding counts inferred by subtracting non-empty `main_16_TEXT` entries within post-recoding categories (`survey_unknown_pre_n = 445 - 15 = 430`, `survey_preg_pre_n = 179 - 14 = 165`).

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_21
uv run --frozen python case_21/reproduce_audit.py
uv run --frozen python case_21/make_figures.py
```

### Table 3.1 · Cohort Accounting & Primary 3-Day Registration Metrics

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Randomized vs. OSF analytic cohort | `n_randomized_manuscript` / `n_received_manuscript` / `n_osf_analytic` | 9,723 / 9,567 / 9,566 (98.39% retention) | Missing 63 C1 / 43 A1 / 51 B1 (`attrition_chi2_p` = 0.1397) |
| 3-day registration rates (16:40 analysis window) | `delay_rate_pct` / `social_norms_rate_pct` / `reframing_risks_rate_pct` | 3.1781% (101/3,178) / 6.4728% (207/3,198) / 6.8966% (220/3,190) | Pooled early RD = +3.5063 pp (p = 1.8778e-15) |
| Primary ORs (A1 vs. C1 / B1 vs. C1 / B1 vs. A1) | `pub_cutoff_or_A_vs_delay`, `pub_cutoff_or_B_vs_delay`, `pub_cutoff_or_B_vs_A` | 2.1084 (1.82e-9) / 2.2567 (3.55e-11) / 1.0703 (0.4978) | RR: 2.0367 / 2.1700; RD: +3.2947 pp / +3.7185 pp; p=0.4978 ≠ equivalence |
| Job-family balance & adjustment | `jfg_adj_or_A_vs_delay` / `jfg_adj_or_B_vs_delay` | 2.1126 (1.76e-9) / 2.2509 (4.40e-11) | Balance `jfg_balance_chi2_p` = 0.5829; interaction LRT 0.7928 |

### Table 3.2 · Timing Sensitivity, Manski ITT Bounds & Secondary Checks

| Analysis | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Exact 72-hour analysis window (16:55) | `exact72h_or_A_vs_delay` / `exact72h_or_B_vs_delay` | 1.9063 (3.56e-8) / 2.0092 (1.84e-9) | Counts: 210 A1, 220 B1, 113 C1 (RR ~1.85 / ~1.94; reduced magnitude) |
| Manski worst-case ITT (N = 9,723) | `itt_manski_or_A_vs_delay` / `itt_manski_or_B_vs_delay` | 1.2801 (p = 0.0246) / 1.3663 (p = 0.0038) | Counts: 207 A1 & 220 B1 vs. 164 C1 of 3,241/arm (reduced magnitude) |
| Phase 2 crossover & cumulative registration | `phase2_or_A2_vs_B2` / `phase_x_framing_rd_pp` / `regfull_or_early_vs_delay` | OR = 1.3995 [1.0848, 1.8055] (p = 0.0097) / +3.0495 pp / OR = 0.848 (0.0178) | `phase2_eligible_n` = 3,077 (1,542 A2, 1,535 B2); cumulative 635/6,388 vs. 366/3,178 |
| Phase 1 clicks & decline survey | `click_A1_pct` / `click_B1_pct` / `survey_unknown_post_n` | 17.57% (562) vs. 11.97% (382, p = 3.15e-10) / 445 unknown, 179 preg. | `survey_n` = 1,229; inferred pre-recoding 430 & 165; 239 reconciled free-text |
