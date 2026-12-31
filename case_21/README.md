# Effect of Targeted Behavioral Science Messages on COVID-19 Vaccination Registration Among Employees of a Large Health System

**Independent Audit Brief · `CASE_21`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Santos, Goren, Chabris, & Meyer, JAMA Network Open (2021) · Negative Control (Wave 2)
- **Published:** JAMA Network Open (2021)
- **DOI:** [10.1001/jamanetworkopen.2021.18702](https://doi.org/10.1001/jamanetworkopen.2021.18702)
- **Full Text:** [PMC8319759](https://pmc.ncbi.nlm.nih.gov/articles/PMC8319759/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_21_audit_brief.pdf](./case_21_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **3-Day Registration OR** | `OR 2.11 / 2.26` | Social Norms (207/3,198) & Reframing Risks (220/3,190) vs Control (101/3,178) |
| **Manski Worst-Case ITT** | `OR 1.28 / 1.37` | Full N=9,723 randomized bounds remain significant (p=0.0246 & p=0.0038) |
| **Phase 1 Framing Diff** | `OR 1.07 (p=0.50)` | No Phase 1 difference (B1 vs A1), though Phase 2 crossover favored A2 (OR 1.40) |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Santos, Goren, Chabris, & Meyer* (*JAMA Network Open*, 2021, `PMC8319759`), a preregistered 3-arm pragmatic randomized clinical trial (NCT04728594) testing behavioral-science emails for 3-day COVID-19 vaccine appointment registration among Geisinger health-system employees.
>
> - **Layer 1 (Plain English):** Independent replication on the deposited OSF microdata (N = 9,566) confirms that both behavioral emails more than doubled 3-day appointment registrations relative to delayed control, holding under covariate adjustment, exact 72-hour cutoffs, and worst-case intention-to-treat attrition bounds.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side separation of published cutoff, exact-72h cutoff, and Manski ITT bounds, plus cohort-accounting reconciliation (9,723 randomized vs 9,567 reported received vs 9,566 OSF) and secondary crossover/survey checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_21/reproduce_audit.py` (`audit_metrics.json`) on the deposited `osf_qg5m6` participant-level microdata.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Santos et al. (2021) randomized 9,723 health-system employees to receive either a delayed control email or one of two behavioral-science emails—Social Norms or Reframing Risks—measuring 3-day COVID-19 vaccine appointment registration (not confirmed vaccination). Independent offline replication on the deposited microdata confirms that every primary trial finding holds cleanly (see Figure 1).

Four checks on the original participant-level trial data verify the strength and boundaries of the result:

1. **Both behavioral emails more than doubled 3-day appointment registrations:** In the deposited 9,566-employee analytic dataset, 3-day registration rates rose from **3.18%** (101 of 3,178) in the Delayed Control group to **6.47%** (207 of 3,198; odds ratio 2.11) in Social Norms and **6.90%** (220 of 3,190; odds ratio 2.26) in Reframing Risks, with no significant Phase 1 difference between the two message frames (odds ratio 1.07, p = 0.50).
2. **Effects hold under job-family adjustment, exact 72-hour timing, and worst-case attrition bounds:** Adjusting for employee job family leaves both odds ratios virtually unchanged (2.11 and 2.25). Extending the registration cutoff by 15 minutes to an exact 72-hour window preserves strong gains (odds ratios 1.91 and 2.01). Even under extreme worst-case intention-to-treat imputation across all 9,723 randomized employees—assuming every missing control employee registered and every missing treated employee did not—both arms remain statistically significant (p = 0.025 and p = 0.004).
3. **Secondary crossover and reporting caveats are localized:** When delayed controls received emails in Phase 2, Social Norms outperformed Reframing Risks (odds ratio 1.40, p = 0.0097). A Discussion sentence also misquotes the 3.17% control baseline as the absolute increase (actual pooled risk difference is +3.51 percentage points), and the OSF control denominator is 3,178 rather than 3,179 in the text.
4. **Primary conclusion is unaffected:** None of these minor reporting or secondary differences alter the prespecified 3-day randomized trial conclusion.

### Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations

![Figure 1 · Plain-English Summary: Both Behavioral Emails Doubled 3-Day Registrations](./figures/fig1_layer1_plain_english.png)

*In the deposited OSF RCT cohort (N=9,566), 3-day vaccine appointment registration rates more than doubled from 3.18% (101/3,178) in Delayed Control to 6.47% (207/3,198) with Social Norms and 6.90% (220/3,190) with Reframing Risks.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because all prespecified primary 3-day appointment registration outcomes reproduce from the deposited OSF microdata and survive covariate adjustment, relative-risk and risk-difference re-estimation, exact 72-hour window sensitivity, and worst-case Manski intention-to-treat bounds on the full 9,723-employee randomized cohort.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_21/reproduce_audit.py` (`audit_metrics.json`) on the deposited OSF microdata (`osf_qg5m6`), separating published cutoff, exact-72h sensitivity, and full-randomized ITT bounds (see Figure 2).

| Claim / Check | Cohort / Endpoint | Audit Result | Stress Test / Framing Note | Status |
| --- | --- | --- | --- | --- |
| **Social Norms (A1) vs Control** | OSF N=9,566; 3-day registration | 207/3,198 (**6.47%**) vs 101/3,178 (**3.18%**) | **OR = 2.1084** (95% CI 1.65–2.69, p=1.82e-9); RR 2.04; RD +3.29 pp | Holds |
| **Reframing Risks (B1) vs Control** | OSF N=9,566; 3-day registration | 220/3,190 (**6.90%**) vs 101/3,178 (**3.18%**) | **OR = 2.2567** (95% CI 1.77–2.87, p=3.55e-11); RR 2.17; RD +3.72 pp | Holds |
| **Head-to-Head B1 vs A1** | OSF N=6,388; Phase 1 framing | **OR = 1.0703** (95% CI 0.88–1.30, p=0.4978) | Matches manuscript OR 1.07 (P = 0.50); JFG-adj ORs 2.11 / 2.25 | Holds |
| **Exact 72h Cutoff Sensitivity** | 2021-01-18 16:55 vs pub. 16:40 | 113 Delay, 210 A1, 220 B1 registrations | A1 **OR = 1.9063** (p=3.56e-8); B1 **OR = 2.0092** (p=1.84e-9) | Holds |
| **Manski Worst-Case ITT Bounds** | Full N=9,723 randomized (3,241/arm) | Retention **98.39%** (attrition chi2 p=0.1397) | A1 **OR = 1.2801** (p=0.0246); B1 **OR = 1.3663** (p=0.0038) | Holds |
| **Secondary & Reporting Caveats** | Phase 2 (n=3,077), Survey (n=1,229) | Phase 2 A2 vs B2 **OR = 1.3995** (p=0.0097) | Control 3,178 vs 3,179; Discussion 3.17% typo vs +3.51 pp pooled RD | Minor Caveat |

### Figure 2 · Cutoff & ITT Sensitivity Bounds Alongside Secondary Crossover Checks

![Figure 2 · Cutoff & ITT Sensitivity Bounds Alongside Secondary Crossover Checks](./figures/fig2_layer2_sensitivity_and_crossover.png)

*Left: Both behavioral emails remain significantly above OR = 1.0 across the published 16:40 cutoff, job-family adjustment, exact 72-hour 16:55 cutoff, and worst-case Manski ITT bounds on all 9,723 randomized employees. Right: Phase 1 showed no framing difference (OR 1.07), whereas the Phase 2 delayed crossover favored Social Norms (OR 1.40, p=0.0097).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_21/reproduce_audit.py` (`audit_metrics.json`) using `COVID_Vaccine_Employee_Data_All_DeID_20210519_OSF_Version.csv`, `COVID_Vaccine_Employee_Data_by_Date_20210519_OSF_Version.csv`, and `COVID_Vaccine_Employee_Survey_20210202_OSF.csv` in `data/case_21/osf_qg5m6/`.

### 1. Executed Metrics (`case_21/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort Accounting:** Manuscript reports N = 9,723 randomized (3,241/arm) and N = 9,567 received intervention (3,179 Delayed Control, 3,198 A1, 3,190 B1); deposited OSF dataset and author R script contain N = 9,566 (98.39% retention: 3,178 Delayed Control, 3,198 A1, 3,190 B1; missing 63/43/51, attrition chi-square `p = 0.1397`).
- **Published Cutoff (2021-01-18 16:40) 3-Day Appointment Registration:** Delayed Control = 101/3,178 (3.1781%, rounds to 3.18% vs manuscript 3.17%); Social Norms (A1) = 207/3,198 (6.4728%), unadjusted `OR = 2.1084` (95% CI 1.6533–2.6888, `p = 1.824403e-09`), JFG-adjusted `OR = 2.1126` (`p = 1.759676e-09`), HC3 Poisson `RR = 2.0367`, HC3 LPM `RD = +3.2947 pp`; Reframing Risks (B1) = 220/3,190 (6.8966%), unadjusted `OR = 2.2567` (95% CI 1.7736–2.8714, `p = 3.552196e-11`), JFG-adjusted `OR = 2.2509` (`p = 4.401577e-11`), HC3 Poisson `RR = 2.1700`, HC3 LPM `RD = +3.7185 pp`. Pooled early email vs control `RD = +3.5063 pp` (`p = 1.877821e-15`). Head-to-head B1 vs A1: `OR = 1.0703` (95% CI 0.8794–1.3027, `p = 0.4978`). Baseline `Jobfamilygroup` balance `p = 0.5829`, treatment-by-JFG LRT `p = 0.7928`.
- **Exact 72-Hour Cutoff (2021-01-18 16:55) & Manski ITT Bounds:** Exact-72h counts = 113 Delay, 210 A1 (`OR = 1.9063`, `p = 3.556366e-08`), 220 B1 (`OR = 2.0092`, `p = 1.839055e-09`). Manski worst-case ITT on N = 9,723 (all 63 missing Delay = registered, all missing treated = non-registered): A1 Fisher `OR = 1.2801` (`p = 0.0246`), B1 Fisher `OR = 1.3663` (`p = 0.0038`).
- **Secondary Crossover, Cumulative, Click & Survey Checks:** Phase 2 eligible crossover (N = 3,077) A2 vs B2 `OR = 1.3995` (95% CI 1.0848–1.8055, `p = 0.0097`); Phase × Framing HC3 LPM interaction `RD = +3.0495 pp` (`p = 0.0103`). Cumulative `regFull` Early vs Delay `OR = 0.8480` (`p = 0.0178`). Phase 1 clicks: A1 562/3,198 (17.57%) vs B1 382/3,190 (11.97%, Fisher `p = 3.14923e-10`). Decline survey (N = 1,229): post-recoding unknown risks = 445 (pre-recoding 430), pregnancy = 179 (pre-recoding 165), reconciled free-text = 239.
