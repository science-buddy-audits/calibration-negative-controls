# Wastewater Speaks: Evaluating SARS-CoV-2 Surveillance, Sampling Methods, and Seasonal Infection Trends on a University Campus

**Independent Audit Brief · `CASE_20`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Bhatia et al., Microorganisms (2025) · Code Ocean Executable Capsule
- **Published:** Microorganisms (2025)
- **DOI:** [10.3390/microorganisms13040924](https://doi.org/10.3390/microorganisms13040924)
- **Full Text:** [PMC12029416](https://pmc.ncbi.nlm.nih.gov/articles/PMC12029416/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_20_audit_brief.pdf](./case_20_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Mixed-Format Date Bug** | `48 / 148 Dates` | DD/MM/YY parsed as mdy(); chronological reversals 29 → 0; 2022 PMMoV overlap 42→60/61 |
| **Verdict Governance** | `Rev.1 INV \| FRAGILE` | Frozen Rev. 1 INVALIDATED vs Post-Exec FRAGILE (date-only raw LME p=0.705→0.715) |
| **Spring '22 vs '21 Shift** | `+2.33 log10 (214x)` | p=4.13e-28 (CFX96 vs CFX Connect); reverses prose claim; Grab/Composite holds |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> **Governance Record (Two Distinct Verdicts):** Frozen Automated Rev. 1 Verdict = **`INVALIDATED`** (preserved unchanged); Independent Post-Execution Review Endorsement = **`FRAGILE`** (after identifying an explicit auditor-side multi-change verifier error that altered five settings at once; date-only repair preserves the raw LME null, p = 0.705 → 0.715).
>
> This brief audits *Bhatia et al.* (*Microorganisms*, 2025, `PMC12029416`), a Code Ocean executable study evaluating grab vs. 24-h composite wastewater SARS-CoV-2 surveillance across 11 university dormitories (2021–2023, 148 sampling dates) against campus clinical cases.
>
> - **Layer 1 (Plain English):** Grab vs. composite sampling concordance holds cleanly, while two genuine data/reporting defects exist (48/148 mixed-format dates and a +2.33 log10 Spring 2022 vs. Spring 2021 jump reversing the paper's prose claim). Crucially, post-execution review uncovered a multi-change error in our own Rev. 1 verifier: fixing the dates alone does **not** reverse the authors' raw-scale mixed model.
> - **Layer 2 (Methodological Walkthrough):** Complete 32-row 2⁵ factorial decomposition (profiled REML finite-sample t vs. statsmodels asymptotic z), manuscript-aligned seasonal summaries (Jan–Apr Spring, May–Jul Summer), and side-by-side Rev. 1 (`INVALIDATED`) vs. Post-Execution Review (`FRAGILE`) governance.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_20/reproduce_audit.py` (`audit_metrics.json`) on `FodorLab/SARS-CoV-2_wastewater_NCAT`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Bhatia et al. (2025) compared grab and composite wastewater sampling across 11 university dormitories from 2021 to 2023 and examined relationships with clinical COVID-19 cases and seasons. Independent offline verification confirms strong sampling-method concordance alongside two genuine data/reporting issues—while also correcting an auditor-side error in our own Rev. 1 automated check (see Figure 1).

Four findings define the empirical and methodological record:

1. **Grab vs. composite sampling concordance holds:** Raw paired correlations reproduce the paper's reported values closely (Aggie Village 4 Spearman ρ² = 0.847, N = 64; Barbee Hall ρ² = 0.808, N = 76), and partial correlations controlling for the campus-wide wave remain strong (r = 0.703 and 0.658). True SARS/PMMoV ratios likewise confirm that PMMoV normalization does not improve concordance.
2. **Genuine 48/148 mixed-format date bug and month-rounding shifts:** In the primary RNA table, 48 of 148 rows (two-digit-year 2021–2022 dates) are stored as DD/MM/YY rather than MM/DD/YY, causing 29 chronological reversals under lubridate::mdy() (reduced to 0 upon repair) and dropping 2022 PMMoV date overlap from 60/61 to 42/61. Using round_date() also shifts 45.5% of observations into the next month.
3. **Date-only repair preserves the authors' raw-scale mixed-model null:** A complete 32-specification factorial audit proves that repairing dates alone keeps the authors' raw-scale 2021 dormitory LME non-significant (p = 0.705 → 0.715; Spearman ρ² rises modestly from 0.036 to 0.064). Switching RNA to log10 scale—even on the authors' unfixed dates (p = 9.0 × 10⁻⁶)—is what flips LME significance, showing that the Rev. 1 verifier confounded five simultaneous changes.
4. **Spring 2022 vs. Spring 2021 contradiction:** Coinciding with a PCR instrument change (CFX Connect in 2021 to CFX96 Touch in 2022–2023), Spring 2022 viral loads are +2.330 log10 (214x, p = 4.13 × 10⁻²⁸) higher than Spring 2021, directly contradicting the manuscript's prose claim that Spring 2021 was higher.

### Figure 1 · Plain-English Summary: Date-Only Repair Preserves Author Null; log10 Scale Drives Reversal

![Figure 1 · Plain-English Summary: Date-Only Repair Preserves Author Null; log10 Scale Drives Reversal](./figures/fig1_layer1_plain_english.png)

*Repairing the 48/148 mixed-format dates alone preserves the authors' raw-scale LME null (p = 0.705 -> 0.715). Switching RNA from raw to log10 scale—even on the authors' unfixed dates (p = 9.0e-6)—is what drives statistical significance, exposing a multi-change error in the Rev. 1 automated verifier.*

> [!WARNING]
> **Rev. 1 Automated Verdict ('Invalidated') vs. Post-Execution Review ('Fragile')**
>
> **Original Automated Rev. 1 Verdict: `INVALIDATED`** (preserved unchanged as the frozen pipeline record). **Independent Post-Execution Review:** Identified an **auditor-side multi-change implementation error** in the Rev. 1 verifier, which simultaneously altered date parsing, week binning (`round`→`floor`), weekly aggregation (`max`→`mean`), missing clinical counts (`zero_fill`→`drop_na`), and RNA scale (`raw`→`log10`), reducing N from 209 to 59. Under faithful single-factor date repair, the raw LME remains null (p = 0.715 vs. author p = 0.705). The reviewer therefore endorses **`FRAGILE`** for the genuine 48/148 date bug, Spring 2021 vs. 2022 contradiction, and across-dormitory date confounding.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_20/reproduce_audit.py` (`audit_metrics.json`) using exact profiled REML with finite-sample `nlme`-consistent degrees of freedom (`df = N - n_dorms - 1`) alongside separate `statsmodels` MixedLM comparisons (see Figure 2).

| Specification / Check | Factors Varied | N | Spearman ρ² (p) | LME p-value & Inference |
| --- | --- | --- | --- | --- |
| **Grab vs. Composite (C1, C2)** | Aggie V4 & Barbee raw / true S/P | 64 / 76 | **0.847 / 0.808** (p<1e-26) | Partial r=0.703 / 0.658; holds |
| **Author Faithful Spec** | author, round, max, zero, raw | 209 | 0.0360 (p=0.0060) | Profiled REML t=-0.380, df=197, **p=0.7046** |
| **Date-Only Repair** | repaired, round, max, zero, raw | 191 | 0.0639 (p=0.0004) | Profiled REML t=-0.366, df=179, **p=0.7147** |
| **Scale-Only Change (log10)** | author, round, max, zero, log10 | 209 | 0.0360 (p=0.0060) | Profiled REML t=+4.552, df=197, **p=9.0e-6** |
| **Rev. 1 Multi-Change (Raw / log10)** | repaired, floor, mean, drop | 59 | 0.1788 (p=0.0008) | REML t: raw p=0.191 / log10 p=0.0075; SM z: **0.264 / 0.0082** |
| **Seasonal Shift & Dorm ANOVA** | Jan–Apr Spring; date-adj. <1e12 | 274 / 921 | Sp '22−'21: **+2.330 log10** | 214x (p=4.13e-28); Dorm F=0.86→**4.83** (p=9.3e-7) |

### Figure 2 · 32-Specification Factorial Sensitivity Matrix & Manuscript-Aligned Seasonal Shift

![Figure 2 · 32-Specification Factorial Sensitivity Matrix & Manuscript-Aligned Seasonal Shift](./figures/fig2_layer2_factorial_and_seasons.png)

*Left: Across all 32 combinations of date parsing, week binning, aggregation, NA handling, and RNA scale, every raw-scale LME is null (p > 0.09) while every log10-scale LME is significant (p < 0.008). Right: On repaired dates (Jan–Apr Spring, May–Jul Summer), Spring 2022 is +2.330 log10 (214x) higher than Spring 2021, contradicting the manuscript's prose claim.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_20/reproduce_audit.py` (`audit_metrics.json`) on `RNA_copies_2021-2023.txt`, `reported-pos-tests_all_2021_byWeek.txt`, and `PMMoV_{2022,2023}_by-dorm_2024-07-08.txt`.

### 1. Executed Metrics (`case_20/reproduce_audit.py` → `audit_metrics.json`)
- **Date Integrity Audit:** `48/148` date rows repaired from `DD/MM/YY`; chronological reversals drop `29 → 0`; weekday consistency rises `138/148 → 148/148`; 2022 PMMoV overlap rises `42/61 → 60/61`; `round_date` month shifts affect `43.92%` of rows and `45.50%` of non-missing observations (`1,090` total); `15` observations exceed `1e12` copies/L.
- **Complete 32-Row `2⁵` Factorial Matrix (`profiled_reml_lme`, `df = N - 11 - 1`):** Across all 16 raw-scale specifications, `lme_p` ranges from `0.0906` to `0.7147` (all non-significant); across all 16 `log10`-scale specifications, `lme_p` ranges from `2e-6` to `0.0075` (all significant). Key rows: `author_round_max_zero_raw` (`N=209`, `rho²=0.035962`, `p=0.704570`); `repaired_round_max_zero_raw` (`N=191`, `rho²=0.063914`, `p=0.714655`); `author_round_max_zero_log10` (`N=209`, `p=0.000009`); `repaired_round_max_zero_log10` (`N=191`, `p=0.000002`).
- **Estimator Separation (`statsmodels` MixedLM REML asymptotic z):** On `repaired_floor_mean_drop` (`N=59`), raw-scale MixedLM yields `p_z = 0.264143` (`converged=False`) vs. profiled REML `p_t = 0.190978`; `log10`-scale MixedLM yields `b = 1.0490`, `p_z = 0.008172` (`converged=True`) vs. profiled REML `p_t = 0.007539`.
- **Seasonal Summaries (Manuscript Jan–Apr Spring, May–Jul Summer, Aug–Dec Fall) & Dorm ANOVA:** Mean `log10(RNA)`: 2021 Spring `4.4968` (n=91), Summer `4.2067` (n=34), Fall `4.5773` (n=219; 2021 KW `p=0.6309`); 2022 Spring `6.8273` (n=183), Summer `5.7753` (n=64), Fall `6.5630` (n=241; 2022 KW `p=8.60e-6`, Sp–Su `p=5.58e-6`, Sp–Fa `p=0.1498`); 2023 Spring `6.6530` (n=258). Spring 2022 minus Spring 2021 = `+2.3304 log10` (`214.0x`, `p=4.13e-28`). Unadjusted 1-way log10 dorm ANOVA `F=0.8614` (`p=0.5694`, N=933) vs. date-adjusted `<1e12` `F=4.8256` (`p=9.26e-7`, N=921).
