# Warning 'Don't spread' versus 'Don't be a spreader' to prevent the COVID-19 pandemic

**Independent Audit Brief · `CASE_15`** — **Verdict: Fragile / Substantially Overstated**

*The primary messaging experiment holds at the tested margins. A coding error in the public script reverses the secondary perceived-susceptibility and germ-aversion comparison.*

- **Paper:** Yonemitsu et al., Royal Society Open Science (2020) · Negative Control
- **DOI:** [10.1098/rsos.200793](https://doi.org/10.1098/rsos.200793)
- **Full Text:** [PMC7540770](https://pmc.ncbi.nlm.nih.gov/articles/PMC7540770/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_15_audit_brief.pdf](./case_15_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_15
uv run python case_15/reproduce_audit.py
uv run python case_15/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Primary experiment** | `Null holds cleanly` | Across 1,104 adults, 'Don't spread' and 'Don't be a spreader' warnings showed equivalence on self-reported intentions and behavior at ±0.50 and ±0.32. |
| **Secondary bug found** | `Direction flipped` | Six reverse-worded survey items were bypassed when averaging, flipping perceived susceptibility (infectability) from lower to higher in the during-pandemic sample. |
| **Degrees-of-freedom gap** | `df 3,177 vs. 2,684` | Reported secondary t-tests list df = 3,177 versus 2,684 from archived files (1,382 + 1,304 − 2; difference = 493); missing individuals are not established. |

> [!WARNING]
> **What did we find?**
>
> The main experiment held up cleanly at the tested margins: wording a COVID-19 warning as 'Don't be a spreader' versus 'Don't spread' versus a neutral message made no meaningful difference to people's self-reported prevention intentions or behaviors within ±0.50 and ±0.32. However, a verified coding mistake in the study's secondary comparison—bypassing six reverse-scored survey items when averaging—flipped the direction of perceived susceptibility (infectability) and understated germ aversion by more than 18-fold.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Early in the COVID-19 pandemic, public-health communicators tested whether phrasing a warning around identity (**"Don't be a spreader"**) shifted self-reported protective intentions or habits more than phrasing around action (**"Don't spread"**) or a neutral control. They also compared two separate surveys—one collected before the pandemic and one during it—on **perceived susceptibility to infection (infectability)** and **germ aversion** (not general anxiety).

### What was measured and how

In the primary randomized experiment, **1,104 Japanese adults** received "Don't spread" (**340**), "Don't be a spreader" (**355**), or control (**409**) and rated self-reported prevention intentions and behaviors. In the secondary comparison, a **pre-pandemic sample (1,382)** and a **during-pandemic sample (1,304)** completed a 15-item Perceived Vulnerability to Disease scale with two subscales—**perceived infectability** and **germ aversion**—including six reverse-worded items that must be flipped before averaging.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Equivalence test & margin** | Tests whether a group difference is small enough to fall inside a pre-set cutoff (margin). Wider margins (±0.50) are easier to pass; tighter margins (±0.17) are stricter. |
| **Planned vs. exploratory pair** | A comparison specified before seeing the data ('Don't spread' vs. control) versus extra pair comparisons checked afterward. |
| **Reverse-scored survey item** | A statement phrased in the opposite direction whose score must be flipped (e.g., 7 → 1) before averaging. |
| **Internal consistency (Cronbach's α)** | Checks whether items on a subscale move together. Bypassing reverse-coding collapses α near or below zero; high α reflects consistency, not scale validity. |
| **Degrees-of-freedom discrepancy** | Reported secondary t-tests list df = 3,177 versus 2,684 calculated from archived files (1,382 + 1,304 − 2; difference = 493); missing individuals are not established. |

### What our audit found

1. **Primary messaging experiment held at tested margins.** Across 1,104 participants, self-reported changes in intentions and behaviors did not differ significantly across the three wordings, and the planned comparison ('Don't spread' vs. control) supported equivalence at ±0.50 and ±0.32 (limited to these tested margins and self-reported outcomes).
2. **Tighter post-hoc ±0.17 margin was inconclusive.** Against the stricter ±0.17 margin raised in the discussion, the planned comparison did not clear equivalence.
3. **A verified coding mistake reversed the secondary comparison.** The public script flipped the six reverse-worded items into a corrected table, then bypassed it and averaged the *un-flipped table*, collapsing internal consistency below zero. Using the corrected table markedly improved internal consistency (without claiming scale validity), flipped perceived infectability from lower to **higher** in the during-pandemic sample, and raised germ aversion **more than 18-fold** (without establishing a causal pandemic effect).
4. **An unexplained degrees-of-freedom discrepancy remains.** Archived files give df = 2,684 (1,382 + 1,304 − 2), whereas the published secondary t-tests report df = 3,177 (difference = 493); missing individuals have not been established.

> [!NOTE]
> **What should I take away?**
>
> The primary experiment—showing equivalent self-reported COVID-19 prevention intentions and behaviors within the tested ±0.50 and ±0.32 margins—replicated cleanly. However, a verified reverse-scoring bug flipped the secondary perceived-susceptibility and germ-aversion comparison, and a 493-unit degrees-of-freedom discrepancy (df = 3,177 vs. 2,684) remains unexplained without establishing missing individuals. Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Yonemitsu et al.* (*Royal Society Open Science*, 2020; PMC7540770), a Stage 2 Registered Report testing identity- versus action-framed COVID-19 warnings on self-reported outcomes (N = 1,104 Japanese adults) alongside a preregistered secondary comparison of Perceived Vulnerability to Disease (PVD: perceived susceptibility/infectability and germ aversion) in pre-pandemic (N = 1,382) versus during-pandemic (N = 1,304) samples. *Scope disclosure:* the complete primary experiment dataset, archived pre/during PVD CSVs, and R analysis script are publicly deposited on OSF, except that the source of the degrees-of-freedom discrepancy in the manuscript's PVD t-tests (reported df = 3,177 vs. archived df = 2,684; difference = 493) is unavailable; missing individuals have not been established.

### 1. Clinical and scientific question
Public-health campaigns often debate subtle linguistic framing ('Don't be a spreader' vs. 'Don't spread'). This trial tested whether linguistic framing shifted self-reported infection-prevention intentions or behaviors beyond a preregistered ±0.50 equivalence bound, and secondarily compared Perceived Infectability (PVD-PI, perceived susceptibility) and Germ Aversion (PVD-GA) across pre-pandemic and during-pandemic samples (without establishing causal pandemic effects).

### 2. What held up
- **Primary randomized null holds across all specifications:** Neither self-reported infection-prevention intention change (F(2, 1101) = 0.725, p = 0.4848) nor behavior change (F(2, 1101) = 0.506, p = 0.6033) differed significantly across the three arms (though non-significant ANOVA alone does not establish equivalence), surviving ANCOVA, Kruskal–Wallis, linear mixed-effects, and non-ceiling subgroup checks (see Figure 1).
- **Equivalence is supported at preregistered (±0.50) and power-implied (±0.32) margins:** For self-reported outcomes, the planned spreading-versus-control equivalence test passes decisively at ±0.50 for intention (p = 1.25 × 10⁻⁸) and behavior (p = 1.00 × 10⁻⁹), and all three arm pairs pass both ±0.50 and ±0.32 (worst-of-3-pair p ≤ 0.0008). Equivalence conclusions are limited to these tested margins and self-reported outcomes.
- **Randomization and baseline balance hold:** Calendar-weighted birthday allocation chi-square (p = 0.1333; vs. naive equal-thirds p = 0.0279) and Wave 1 baseline balances (intention p = 0.650; behavior p = 0.935) show no imbalance.

### 3. What weakens the headline claim
- **Verified reverse-scoring bug reverses secondary PVD-PI and inflates PVD-GA 18.3-fold:** In the archived R analysis script, six during-pandemic PVD items were reverse-coded into a corrected table, but subscale means bypassed that table and were computed from the un-reversed table. This error produced negative Cronbach's alpha (−0.0982 and −0.0247) and reported lower Perceived Infectability in the during-pandemic sample (**d = −0.2873**). Correcting the bug markedly improves internal consistency (α = 0.8601 and 0.7686, without treating alpha as scale validation), flips Perceived Infectability to **higher** in the during-pandemic sample (**d = +0.2004**, p = 2.26 × 10⁻⁷), and increases the Germ Aversion difference 18.28-fold from **d = +0.0416** (p = 0.282) to **d = +0.7603** (p = 9.45 × 10⁻⁸¹).
- **Unexplained degrees-of-freedom discrepancy (df = 3,177 vs. 2,684):** Archived PVD tables yield df = 2,684 (1,382 + 1,304 − 2), matching the sample sizes stated in the manuscript, yet the manuscript's PVD t-tests report df = 3,177 (a difference of 493). Unavailable provenance prevents reconciling this discrepancy, and missing individuals have not been established.
- **Tighter post-hoc literature equivalence margin (±0.17) is inconclusive:** Separating comparison-pair status from equivalence-margin status shows that at the post-hoc ±0.17 margin cited in the Discussion, the planned spreading-versus-control pair is inconclusive (intention p = 0.128065, behavior p = 0.057722; worst-of-3 behavior p = 0.080148).

### 4. Clinical and editorial implications
For public-health communicators, the primary conclusion stands within tested margins: identity-based wording did not outperform action-based wording on self-reported intentions or behaviors in this cohort. For editors and readers citing the pandemic-psychology literature, the secondary PVD conclusions in the paper's Discussion—that Perceived Infectability was lower and Germ Aversion unchanged in the during-pandemic sample—are artifacts of a reverse-scoring coding bug and warrant a formal erratum.

### 5. What evidence would resolve the uncertainty
Publishing a corrected PVD analysis script and clarifying the source of the unexplained degrees-of-freedom discrepancy (reported df = 3,177 vs. archived df = 2,684; difference = 493) would fully resolve the secondary record while leaving the intact primary trial unaffected.

### Figure 1 · Plain-English Summary: Primary RCT Null Holds While Secondary PVD Reverses

![Figure 1 · Plain-English Summary: Primary RCT Null Holds While Secondary PVD Reverses](./figures/fig1_layer1_plain_english.png)

*Primary messaging null findings and preregistered TOST (±0.5) hold cleanly (N = 1,104). In the secondary pre- vs. during-COVID PVD comparison (df = 2,684), fixing the analysis.R L325–338 reverse-scoring omission flips Perceived Infectability from d = −0.287 to +0.200 and raises Germ Aversion from d = +0.042 (NS) to +0.760.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Primary Holds, Secondary Reversed**
>
> We assign **Fragile** because the primary randomized messaging null and planned ±0.50 TOST equivalence claims replicate cleanly and robustly across 1,104 participants, whereas the preregistered secondary PVD comparison and its Discussion interpretation are reversed by a verified reverse-scoring bug in the archived R script alongside an unreconciled degrees-of-freedom gap (2,684 vs. 3,177).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_15/reproduce_audit.py` (`audit_metrics.json`) on `COVID19_analysis.zip` (`dataset.csv`, `PVD_before.csv`, `PVD_after.csv`, and `analysis.R`), separating comparison-pair status from equivalence-margin status and primary RCT tests from secondary PVD checks (see Figure 2).

### Table 2.1 · Summary of Primary RCT, TOST Margin, and Secondary PVD Checks

| Claim / Check | Scope & Design | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Primary IP-Intention ANOVA** | 3-arm RCT (N = 1,104) | **F(2, 1101) = 0.7246**, p = 0.4848, ηp² = 0.00131 | ANCOVA p = 0.652; KW p = 0.619; LMM p = 0.484; non-ceiling p = 0.123 | Holds |
| **Primary IP-Behaviour ANOVA** | 3-arm RCT (N = 1,104) | **F(2, 1101) = 0.5056**, p = 0.6033, ηp² = 0.00092 | ANCOVA p = 0.488; KW p = 0.784; LMM p = 0.603; W1 α = **0.5371** | Holds |
| **Planned TOST (`spreading vs. control`)** | Planned pair; prereg. ±0.50 vs. sensitivity margins | Prereg. **±0.50**: Int \|t\|(747) = 5.633 (p = 1.25e-8), Beh \|t\|(747) = 6.073 (p = 1.00e-9) | Power **±0.32** passes (p = 7.66e-4 / 1.57e-4); lit. **±0.17** fails (p = 0.128 / 0.058) | Holds (±0.50) |
| **Post-Hoc Pairs & Worst-of-3 TOST** | Post-hoc `spdg vs. spdr` & `spdr vs. ctrl` | All 3 pairs pass **±0.50** (worst p = 1.25e-8 / 1.99e-9) & **±0.32** (worst p = 7.66e-4 / 2.72e-4) | Post-hoc lit. **±0.17** worst-of-3 p = **0.1281** (Int) / **0.0801** (Beh) | Boundary |
| **Secondary PVD-PI (L325–338)** | Pre (1,382) vs. During (1,304) | Bugged **d = −0.2873** (α = −0.098) → Fixed **d = +0.2004** (α = **0.860**) | Shift **+0.4877 d**; balanced F/R d = +0.232; female baseline p = 0.0067 | Sign flip |
| **Secondary PVD-GA (L325–338)** | Pre (1,382) vs. During (1,304) | Bugged **d = +0.0416** (p = 0.282, α = −0.025) → Fixed **d = +0.7603** (α = **0.769**) | **18.28×** ratio; female baseline d = +0.554 (p = 2.54e-26) | Bug shift |
| **PVD Degrees of Freedom Discrepancy** | Archived CSVs vs. Manuscript | Archived **df = 2,684** (1,382 + 1,304 − 2) | Manuscript reports **df = 3,177** (diff = 493); missing individuals not established | Unreconciled |

### 1. Primary Experiment Randomization, Null Findings, and Alternative Models
- **Question answered:** Do the primary null findings on infection-prevention intention and behavior hold across randomization checks, covariate adjustments, non-parametric tests, and ceiling-effect sensitivities?
- **Results:** Participants were assigned to control (n = 409), spreader (n = 355), and spreading (n = 340) arms using calendar birth-date buckets. While a naive uniform chi-square is 7.158 (p = 0.0279), accounting for unequal calendar bucket widths yields χ² = 4.030 (p = 0.1333), and Wave 1 baseline scores are balanced across arms (p = 0.650 intention, p = 0.935 behavior). Primary one-way ANOVAs reproduce cleanly (IP-intention F = 0.7246, p = 0.4848, ηp² = 0.00131; IP-behaviour F = 0.5056, p = 0.6033, ηp² = 0.00092, noting low Wave 1 behavior reliability α = 0.5371). Null results persist under baseline-adjusted ANCOVA (p = 0.652 / 0.488), Kruskal–Wallis (p = 0.619 / 0.784), linear mixed-effects (p = 0.484 / 0.603), and restricting intention to non-ceiling respondents (n = 448, p = 0.123).

### 2. Separating Comparison-Pair Status from Equivalence-Margin Status
- **Functional explanation before notation:** Two One-Sided Tests (TOST) test whether a group difference is bounded strictly inside [−Δ, +Δ]. Here, two orthogonal dimensions must be kept distinct: **(a) pair status** (only spreading vs. control was preregistered as the planned pair; spreading vs. spreader and spreader vs. control were post-hoc pairs) and **(b) margin status** (±0.50 preregistered, ±0.32 power-implied, and ±0.17 post-hoc literature sensitivity).
- **Results across all 3 pairs × 2 outcomes × 3 margins:** At both ±0.50 and ±0.32, the planned pair and both post-hoc pairs pass decisively (±0.50 worst-of-3 p = 1.25 × 10⁻⁸ intention, 1.99 × 10⁻⁹ behavior; ±0.32 worst-of-3 p = 7.66 × 10⁻⁴ intention, 2.72 × 10⁻⁴ behavior). At the tighter post-hoc ±0.17 margin, the planned spreading vs. control pair fails to reach equivalence (p = 0.1281 intention, p = 0.0577 behavior; worst-of-3 p = 0.1281 / 0.0801).

### 3. Verified Reverse-Scoring Bug in Secondary PVD Comparison (`analysis.R` L325–338)
- **Direct code evidence:** In `analysis.R`, lines 325–338 create `PVDchange.after <- PVD.after` and correctly reverse-score six items (`PVD2, PVD4, PVD5, PVD10, PVD12, PVD15`), but the immediately following aggregation sets `PVDa.sum <- PVD.after`, computing both subscale means from the un-reversed data frame.
- **Psychometric and directional impact (df = 2,684):** Bypassing the six reverse-coded items produces negative Cronbach's alpha (PI α = −0.0982, mean r = −0.0154; GA α = −0.0247, mean r = +0.0011), yielding PVD-PI d = −0.2873 (p = 1.33 × 10⁻¹³) and PVD-GA d = +0.0416 (p = 0.282). Applying `PVDchange.after` markedly improves internal consistency (PI α = 0.8601, mean r = 0.4769; GA α = 0.7686, mean r = 0.2944; note that alpha reflects internal consistency rather than scale validity), flips PVD-PI to **d = +0.2004** (p = 2.26 × 10⁻⁷, a +0.4877 d shift; confirmed on balanced forward/reverse items d = +0.2319 and female-only baseline p = 0.0067), and raises PVD-GA **18.28-fold** to **d = +0.7603** (p = 9.45 × 10⁻⁸¹; female-only baseline d = +0.5543).
- **Unexplained df discrepancy:** Archived `PVD_before.csv` (N = 1,382) and `PVD_after.csv` (N = 1,304) give df = 2,684, whereas the manuscript reports df = 3,177 (a difference of 493). Without additional provenance logs, the audit cannot explain this degrees-of-freedom discrepancy, and missing individuals have not been established.

### Figure 2 · Primary TOST (Pair Status vs. Margin Status) & Secondary PVD Reliability Evidence

![Figure 2 · Primary TOST (Pair Status vs. Margin Status) & Secondary PVD Reliability Evidence](./figures/fig2_layer2_tost_and_pvd_alpha.png)

*Left: Separates the planned comparison (spreading vs. control) from worst-of-3-pair summaries (which include post-hoc spreading vs. spreader and spreader vs. control) across preregistered ±0.50, power-implied ±0.32, and post-hoc literature ±0.17 margins. Right: Bypassing reverse-coding in PVD.after produces negative Cronbach's α (−0.098, −0.025); applying PVDchange.after markedly improves internal consistency (0.860, 0.769).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_15/reproduce_audit.py` (`audit_metrics.json`, 171 flat keys) against `osf_dc7rs/COVID19_analysis.zip` (`dataset.csv`, `PVD_before.csv`, `PVD_after.csv`, `analysis.R`).

### 1. Input Artifacts & Verification Scope
- **Manuscript:** Yonemitsu et al., *Royal Society Open Science* (2020), DOI 10.1098/rsos.200793, PMCID PMC7540770.
- **OSF archive:** `osf_dc7rs/COVID19_analysis.zip` (`dataset.csv`, `PVD_before.csv`, `PVD_after.csv`, `analysis.R`).
- **Verified code bug (`bug_confirmed_in_analysis_R = True`):** `analysis.R` L325–338 reverse-scores `PVD2, PVD4, PVD5, PVD10, PVD12, PVD15` in `PVDchange.after` but computes `PVDa.sum` from un-reversed `PVD.after`.

### 2. Statistical Specifications
- **Primary RCT (N = 1,104):** One-way ANOVA, baseline-adjusted ANCOVA, Kruskal–Wallis, linear mixed model (`smf.mixedlm`), and non-ceiling subset (n = 448).
- **TOST (`_tost_d`):** Student's t pooled-SD TOST across all 3 arm pairs (spreading vs. control [planned, df = 747], spreading vs. spreader [df = 693], spreader vs. control [df = 762]) × 3 margins (±0.50, ±0.32, ±0.17).
- **Secondary PVD (`_pvd_compare`, `_psychometrics`):** Two-sample Student's t (df = 2,684), Cohen's d, Cronbach's alpha, and mean inter-item Pearson r before and after applying `PVDchange.after`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_15
uv run --frozen python case_15/reproduce_audit.py
uv run --frozen python case_15/make_figures.py
```

### Table 3.1 · Primary RCT Cohort, Balance & ANOVA Metrics

| Check | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| RCT arm counts | `n_ip` / `n_control` / `n_spreader` / `n_spreading` | 1,104 (409 / 355 / 340) | Calendar chi-sq 4.0304 (p = 0.1333); uniform 7.1576 (p = 0.0279) |
| Wave 1 baseline balance | `w1_intention_balance_p` / `w1_behaviour_balance_p` | 0.6497 / 0.9346 | W1 Cronbach's alpha: intention 0.8860, behavior 0.5371 |
| IP-Intention primary & sensitivity | `ip_intention_f` (`ip_intention_p`) / `ip_intention_eta_p2` | F = 0.7246 (p = 0.4848), ηp² = 0.00131 | ANCOVA 0.6515, KW 0.6185, LMM 0.4838, non-ceiling (n = 448) 0.1226 |
| IP-Behaviour primary & sensitivity | `ip_behaviour_f` (`ip_behaviour_p`) / `ip_behaviour_eta_p2` | F = 0.5056 (p = 0.6033), ηp² = 0.00092 | ANCOVA 0.4877, KW 0.7841, LMM 0.6025 |

### Table 3.2 · Pair-Specific TOST Equivalence Metrics & Exact Key Mapping Across Three Margins

| Outcome & Pair (Status) | df / d | Prereg. ±0.50 / Power ±0.32 / Lit. ±0.17 (\|t\|, p) | Exact p-Value Keys (±0.50 / ±0.32 / ±0.17) |
| --- | --- | --- | --- |
| Intention: `spreading vs. control` (Planned) | 747 / +0.08660 | 5.633 (1.2547e-08) / 3.180 (7.6595e-04) / 1.136 (0.128065) | `ip_intention_tost50_spreading_vs_control_p` / `ip_intention_tost32_spreading_vs_control_p` / `ip_intention_tost17_spreading_vs_control_p` |
| Intention: `spreading vs. spreader` (Post-hoc) | 693 / +0.05344 | 5.885 (3.1014e-09) / 3.513 (2.3612e-04) / 1.536 (0.062495) | `ip_intention_tost50_spreading_vs_spreader_p` / `ip_intention_tost32_spreading_vs_spreader_p` / `ip_intention_tost17_spreading_vs_spreader_p` |
| Intention: `spreader vs. control` (Post-hoc) | 762 / +0.03684 | 6.385 (1.4890e-10) / 3.904 (5.1592e-05) / 1.836 (0.033396) | `ip_intention_tost50_spreader_vs_control_p` / `ip_intention_tost32_spreader_vs_control_p` / `ip_intention_tost17_spreader_vs_control_p` |
| Behaviour: `spreading vs. control` (Planned) | 747 / −0.05433 | 6.073 (1.0018e-09) / 3.620 (1.5731e-04) / 1.576 (0.057722) | `ip_behaviour_tost50_spreading_vs_control_p` / `ip_behaviour_tost32_spreading_vs_control_p` / `ip_behaviour_tost17_spreading_vs_control_p` |
| Behaviour: `spreading vs. spreader` (Post-hoc) | 693 / +0.01536 | 6.387 (1.5527e-10) / 4.015 (3.3010e-05) / 2.038 (0.020968) | `ip_behaviour_tost50_spreading_vs_spreader_p` / `ip_behaviour_tost32_spreading_vs_spreader_p` / `ip_behaviour_tost17_spreading_vs_spreader_p` |
| Behaviour: `spreader vs. control` (Post-hoc) | 762 / −0.06805 | 5.955 (1.9875e-09) / 3.473 (2.7155e-04) / 1.405 (0.080148) | `ip_behaviour_tost50_spreader_vs_control_p` / `ip_behaviour_tost32_spreader_vs_control_p` / `ip_behaviour_tost17_spreader_vs_control_p` |

*Each row lists |t| and TOST p-values at ±0.50, ±0.32, and ±0.17 alongside exact audit_metrics.json p-value keys; matching _t, _df, and _d keys share the same prefix.*

### Table 3.3 · Secondary PVD Reverse-Scoring Bug Audit & Degrees-of-Freedom Discrepancy

| Subscale / Check | Metric Key | Bugged (`PVD.after`) | Corrected (`PVDchange.after`) | Shift & Provenance |
| --- | --- | --- | --- | --- |
| PVD Perceived Infectability (M_before = 3.8302) | `pvd_pi_bug_m_after`, `pvd_pi_bug_d`, `pvd_pi_bug_t`, `pvd_pi_bug_p`, `pvd_pi_bug_alpha` → `pvd_pi_corr_m_after`, `pvd_pi_corr_d`, `pvd_pi_corr_t`, `pvd_pi_corr_p`, `pvd_pi_corr_alpha` | M = 3.5673, d = −0.2873, t = −7.4418 (1.33e-13), α = −0.0982 | M = 4.0635, d = +0.2004, t = +5.1904 (2.26e-07), α = 0.8601 | Shift +0.4877 d; balanced F/R d = +0.2319 (2.14e-09) |
| PVD Germ Aversion (M_before = 4.3298) | `pvd_ga_bug_m_after`, `pvd_ga_bug_d`, `pvd_ga_bug_t`, `pvd_ga_bug_p`, `pvd_ga_bug_alpha` → `pvd_ga_corr_m_after`, `pvd_ga_corr_d`, `pvd_ga_corr_t`, `pvd_ga_corr_p`, `pvd_ga_corr_alpha` | M = 4.3637, d = +0.0416, t = +1.0770 (0.2816), α = −0.0247 | M = 5.1030, d = +0.7603, t = +19.6933 (9.45e-81), α = 0.7686 | 18.28× ratio; female-only d = +0.5543 (2.54e-26) |
| PVD degrees of freedom discrepancy | `df_pvd_archived` / `df_pvd_manuscript` / `df_pvd_gap` | Archived: df = 2,684 (1,382 + 1,304 − 2) | Manuscript: df = 3,177 | Difference = 493 (unexplained; missing individuals not established) |
