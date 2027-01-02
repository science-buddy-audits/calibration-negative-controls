# Risk communication in tables versus text: a registered report randomized trial on 'fact boxes'

**Independent Audit Brief · `CASE_12`** — **Verdict: Fragile / Substantially Overstated**

*Fact-box tables clearly raise quiz scores right away (79.6% vs 69.7%) and 6 weeks later. The small 6-week memory recall difference is much less stable.*

- **Paper:** Brick, McDowell, & Freeman, Royal Society Open Science (2020) · Negative Control
- **DOI:** [10.1098/rsos.190876](https://doi.org/10.1098/rsos.190876)
- **Full Text:** [PMC7137953](https://pmc.ncbi.nlm.nih.gov/articles/PMC7137953/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_12_audit_brief.pdf](./case_12_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_12
uv run python case_12/reproduce_audit.py
uv run python case_12/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **What held up** | `79.6% vs 69.7%` | On a 12-question quiz, fact-box readers averaged ~10 percentage points higher (~1.2 more right answers) than text readers right away, and kept a similar open-book lead 6 weeks later. |
| **Data bug repaired** | `172 / 112 fixed` | Archived Text Flu item 8 recoding credited 172/552 baseline and 112/382 follow-up open-book answers of 62 (removing 4 and 5 false credits), and removed 12 false credits on recall (0 new 62s). |
| **What is fragile** | `6-week memory` | Among 1,666 returning respondents, the small 6-week memory gap depends on model type and survey weights, and the reconstructed 95% CI (0.031–0.223) is 3.21× as wide as published (0.09–0.15). |

> [!WARNING]
> **What did we find?**
>
> Structured medical tables called 'fact boxes' genuinely helped adults answer more questions right about treatment benefits and harms than ordinary prose—scoring **79.6% vs. 69.7%** (roughly 1.2 more correct answers out of 12) right away and keeping a similar open-book advantage 6 weeks later. However, the public dataset contained an item-scoring bug on one flu question that required repair first, and among the 1,666 returning respondents the separate claim that fact boxes improve unaided closed-book memory 6 weeks later is small, has a reconstructed 95% confidence interval 3.21× as wide as the published interval, and loses statistical significance under standard adjusted models and national survey weighting.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When patients decide whether to take a medicine, they often have to read dense paragraphs full of percentages and medical terms. Researchers wanted to know whether presenting the exact same numbers in a simple summary table—called a **fact box**—helps people understand and remember treatment benefits and harms better than standard written text.

To test this fairly, the researchers asked three main questions:

1. **Immediate understanding:** Do people answer more quiz questions correctly right after reading a fact box compared with standard text?
2. **Memory 6 weeks later:** Six weeks later, without looking at the material again, do returning respondents who saw a fact box remember more of the key facts?
3. **Understanding 6 weeks later:** When shown the material a second time 6 weeks later, do returning fact-box readers still understand it better?

### What was measured and how

The researchers ran a large randomized online trial with **2,305 UK adults** recruited through a national survey panel. Half of the participants (**1,177 people**) were randomly assigned to read a medical fact box, and the other half (**1,128 people**) read standard prose containing the exact same facts. Each person read about one of two everyday medical topics: antibiotics for a child's ear infection or a flu medicine.

Right after reading, everyone took a 12-question quiz measuring how well they understood the numbers (for example, scoring 79.6% vs. 69.7% means getting about 1.2 more questions right out of 12). Six weeks later, **1,666 of the original participants (72.3%)** returned—**861** from the fact-box group and **805** from the text group—to first take a closed-book memory quiz and then take a second open-book understanding quiz. Because 28% did not return, 6-week comparisons reflect **comparisons among returning respondents**, and attrition weighting is used as a sensitivity check rather than a guarantee against dropout bias.

### Key concepts and numbers, explained

A few everyday definitions will help you read the rest of this summary:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Randomized trial** | Participants are assigned to groups by chance (like flipping a coin) so the two groups start out comparable on average. |
| **Fact box** | A clean side-by-side table showing how many people benefit or experience side effects with a treatment versus without it. |
| **Quiz score gap vs. standardized effect size** | First we compare raw quiz scores (percentage points, e.g., 79.6% vs. 69.7%, or about 1.2 more questions right out of 12). Researchers also convert score gaps into a standardized ruler called an **effect size** so different quizzes can be compared. Before running the study, the authors set an effect size of 0.20 as the smallest difference they considered practically meaningful. |
| **Confidence interval** | A plausible range of values for the difference in the wider population (the full interval is wider than a one-sided 'margin of error'). A wider interval means more statistical uncertainty. |
| **Survey weighting** | Adjusting survey results so that under- or over-represented age, education, or demographic groups match the national population. |
| **Attrition sensitivity weighting** | Because 28% of people did not return 6 weeks later, up-weighting returning respondents who look similar to non-respondents tests how sensitive the 6-week comparison is to dropout. |
| **Post-assignment adjustment** | Statistically controlling for baseline quiz scores measured *after* people already received the fact box or text. Conditioning on a post-assignment score changes the statistical question being asked. |

### What our audit found

We independently re-analyzed the original public dataset from scratch. Four findings separate what is rock-solid from what is fragile:

1. **A scoring bug in the public file had to be repaired first.** One open-ended flu question had the correct numerical answer **62**. In the archived public dataset, answers from the fact-box group had already been converted to 1 (correct) or 0 (incorrect), while answers from the text group were left as raw numbers like 62—yet the scoring rule checked for 1 in both arms. Recoding Text Flu item 8 to credit 62 newly credited **172 of 552** baseline text responses and **112 of 382** 6-week open-book text responses (while removing **4** and **5** false credits for typing 1). On the 6-week closed-book memory quiz, recoding credited **0** new answers of 62 and removed **12** erroneous credits for typing 1.
2. **Fact boxes clearly raised understanding scores, both immediately and 6 weeks later.** After fixing that scoring error, fact-box readers scored **79.6%** on the 12-question baseline quiz compared with **69.7%** for text readers—a clear ~10 percentage-point advantage (about 1.2 more right answers; standardized effect size **0.39**) that held up under national survey weighting and alternative statistical checks. Six weeks later among returning respondents, when allowed to look at the material again, fact-box readers still outperformed text readers by a very similar margin (standardized effect size **0.43**), even under national survey weights and attrition sensitivity weighting.
3. **The 6-week memory gap was small and its published confidence interval was over three times too narrow.** On the closed-book memory quiz 6 weeks later among returning respondents, the average score gap between fact boxes and text was small (around 2 percentage points; standardized point estimate **0.13**). While the point estimate sits below the authors' 0.20 benchmark, our reconstructed approximate 95% confidence interval (**0.03 to 0.22**) is **3.21 times as wide** as the published interval (**0.09 to 0.15**, width 0.06) and **crosses 0.20**—meaning the data are too uncertain to conclude a practical null from the point estimate alone.
4. **Whether 6-week memory looks statistically reliable depends heavily on analytical choices.** The paper's headline memory test is closely approximated by an archived sequential (Type I) model that enters reading format before post-assignment baseline comprehension and omits topic. When evaluated with standard marginal (Type II) models on the same formula or with national survey weighting, the 6-week memory difference no longer crosses the usual threshold for statistical reliability—whereas unweighted topic-adjusted and attrition-weighted total comparisons do. That does not establish zero memory benefit, but it shows the memory claim is much less sturdy than the understanding claim.

> [!NOTE]
> **What should I take away?**
>
> Medical fact boxes genuinely help people understand treatment risks better than standard paragraphs—raising baseline quiz scores from 69.7% to 79.6% and keeping a similar open-book advantage 6 weeks later. That core finding held up across every check we ran after fixing a scoring bug.
>
> However, the separate claim that fact boxes improve closed-book memory 6 weeks later among returning respondents is small, has a reconstructed 95% confidence interval 3.21× as wide as published (crossing 0.20), and depends on model type and survey weighting. Because one co-primary claim is strong while the other is unstable, our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Brick, McDowell, & Freeman* (*Royal Society Open Science*, 2020; PMC7137953), a Stage 2 Registered Report randomized trial comparing structured medical 'fact box' tables against prose text across two clinical topics (childhood ear infection antibiotics and influenza medication) in a UK sample (baseline N = 2,305: 1,177 Fact box, 1,128 Text; 6-week follow-up among returning respondents N = 1,666: 861 Fact box, 805 Text; 72.3% retention). *Scope disclosure:* the complete trial dataset and analysis files are publicly archived, enabling end-to-end deterministic re-execution of the primary and secondary hypotheses.

### 1. Clinical and scientific question
The trial evaluated whether tabular medical fact boxes improve patient comprehension immediately (H1), closed-book factual recall at 6 weeks among returning respondents (H2), and open-book comprehension at 6 weeks among returning respondents (H3) compared with equivalent prose, while checking whether format changes treatment decisions (H5) or trust. Separating immediate/repeat comprehension from delayed unaided recall is clinically important because patient decision aids can excel at point-of-care understanding without necessarily producing durable unaided memory.

### 2. What held up
- **Immediate comprehension (H1) holds strongly after repairing an archived scoring error:** Repairing the Text Flu item 8 scoring bug (crediting **172/552** baseline Text answers of '62' while removing **4** false credits for '1') confirms that fact boxes outperform text by nearly 10 percentage points (**79.64% vs. 69.67%**, Cohen's d = **0.3921**, 95% CI [0.3096, 0.4745], p = 3.28 × 10⁻²¹). This gain persists under baseline YouGov W8 survey weighting (+9.76 percentage points, p = 1.35 × 10⁻¹⁴), binomial modeling (OR = 1.712), and non-parametric testing (see Figure 1).
- **Six-week open-book comprehension among returning respondents (H3) holds strongly:** After repairing **112/382** follow-up open-book Text '62' responses (and removing **5** false credits), returning fact-box respondents maintain a robust comprehension advantage at 6 weeks (d = **0.4252**, 95% CI [0.3280, 0.5223]; total-effect p = 3.24 × 10⁻¹⁸; adjusted ANCOVA p = 5.63 × 10⁻⁶), surviving both YouGov W8 survey weighting and inverse-probability-of-attrition weighting (IPAW) sensitivity checks.
- **Key secondary findings replicate cleanly:** Fact boxes improved engagement (H7, d = 0.253) without shifting baseline treatment decisions beyond the equivalence bound (H5 TOST passed) or altering trust (p = 0.459).

### 3. What weakens the headline claim
- **Archived OSF Flu item 8 scoring bug:** Running the archived OSF data without repair artificially inflates baseline comprehension from d = 0.3921 to d = 0.4467 and 6-week open-book comprehension from d = 0.4252 to d = 0.4704. On 6-week closed-book recall, repair credits **0** new '62' responses and removes **12** erroneous credits for response '1'. The repaired comprehension means match the paper, indicating the bug affected the archived deposit rather than the paper's comprehension means, though it still affects re-execution of the archived analysis.
- **Co-primary 6-week recall (H2) has a reconstructed approximate 95% CI 3.21× as wide as published and crossing 0.20:** Among returning respondents, the repaired total recall point estimate is d = **0.1269**, below the preregistered 0.20 benchmark, but its reconstructed approximate pooled-SD 95% CI (**0.0307–0.2231**, width 0.1924) is **3.21× as wide** as the published CI (**0.09–0.15**, width 0.06) and **crosses 0.20**—so practical unimportance cannot be concluded from the point estimate alone.
- **Recall significance depends on model specification, sum-of-squares type, post-assignment conditioning, and weighting:** The published recall test (F = 7.62, p = 0.006) is approximated by the archived interaction formula (`format * comp`, omitting topic) under sequential Type I SS on unfixed scores (F = 7.544, p = 0.0061), though the slight mismatch cannot establish the exact model used in the paper. Moreover, baseline comprehension is measured *after* assignment, so conditioning on it changes the estimand, and follow-up comparisons are restricted to returning respondents (subject to attrition limits). Under identical scoring conditions, switching from Type I to Type II SS shifts p from **0.0061 to 0.1014** (unrepaired archived), **0.0035 to 0.2902** (repaired archived), and **0.0028 to 0.1506** (repaired manuscript additive `format + topic + comp`). Separating total-effect respondent models, unweighted topic-adjusted recall gives **p = 0.01044** and attrition-weighted IPAW gives **p = 0.015305**, whereas census-matched YouGov W8 survey weighting gives **p = 0.097259** (+1.62 pp; weighted ANCOVAs yield slightly negative point estimates, p = 0.0554 and p = 0.1151).

### 4. Clinical and editorial implications
For clinicians and health communicators, **fact boxes remain well-supported for improving patient comprehension** whenever patients can consult the table during a clinical discussion or follow-up. However, clinicians should not assume that a single exposure to a fact box reliably produces substantial unaided factual recall 6 weeks later. For editors, the public archive warrants a corrected scoring routine for Flu item 8, a correction to the misreported H2 confidence interval (and minor Table 1 Text trust typo: 3.59 vs. 3.69), and clarification of the H2 ANCOVA specification.

### 5. What evidence would resolve the uncertainty
A definitive resolution of long-term recall would require a preregistered replication estimating the total recall effect (without conditioning on post-assignment comprehension) powered for small effects (d ≈ 0.10–0.15), minimizing follow-up attrition, and using census-representative weighting and harmonized scoring rules.

### Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile

![Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile](./figures/fig1_layer1_plain_english.png)

*After repairing Text Flu item 8, fact boxes strongly improve baseline comprehension (H1: 79.64% vs. 69.67%, d = 0.392, 95% CI [0.310, 0.475]) and 6-week open-book comprehension among returning respondents (H3: d = 0.425). By contrast, 6-week closed-book recall (H2: d = 0.127) has a reconstructed approximate pooled-SD 95% CI (0.031–0.223) 3.21× as wide as published (0.09–0.15) that crosses the 0.20 benchmark.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Holds' or 'Invalidated'**
>
> We assign **Fragile** because two of the three primary pillars—immediate comprehension (H1: 79.64% vs. 69.67%, d = 0.3921) and 6-week open-book comprehension among returning respondents (H3: d = 0.4252)—replicate strongly across repaired, survey-weighted, and attrition-weighted analyses. However, the co-primary 6-week closed-book recall claim (H2: d = 0.1269) has a reconstructed approximate 95% CI (0.0307–0.2231) 3.21× as wide as published (0.09–0.15) that crosses 0.20, differs between archived code and manuscript prose, and loses statistical significance under Type II ANCOVA (p = 0.151–0.290) and YouGov W8 survey weighting (p = 0.097).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are deterministically reproduced offline by `case_12/reproduce_audit.py` (`audit_metrics.json`) on the unmodified OSF archive (`osf_n3r5g/data.zip`, containing `fb3_tidy.rda`, `baseline.Rmd`, and `follow-up.Rmd`) across all 2,305 baseline participants (1,177 Fact box, 1,128 Text) and 1,666 returning follow-up respondents (861 Fact box, 805 Text; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Decomposition

| Claim / Check | Design / Specification | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Flu Item 8 Scoring Bug** | Archived `fb3_tidy.rda` Text arm | **172/552** T1 & **112/382** T2 open-book 62s credited (4 & 5 false credits removed) | Recall: **0** new 62s, **12** false '1' credits removed; H1 d **0.4467 → 0.3921** | Bug verified |
| **H1 Baseline Comp. (Repaired)** | Baseline 2-way Type II ANOVA (N = 2,305) | **79.64% vs 69.67%**, **d = 0.3921** [0.310, 0.475], F = 91.15, p = 3.28e-21 | Baseline W8 WLS **+9.76 pp** (p = 1.35e-14); GLM OR = **1.712** | Holds |
| **H3 Follow-Up Comp. (Repaired)** | Respondents (N = 1,666): Total & ANCOVA | **d = 0.4252** [0.328, 0.522]; Type II F = **20.75** (p = 5.63e-06) | W8 total **+11.02 pp**; W8 ANCOVA **+3.43 pp**; IPAW **+4.54 pp** | Holds |
| **H2 Total Effect & Approx. CI** | Respondents (N = 1,666), topic-adjusted | **d = 0.1269** [0.0307, 0.2231] (approx. pooled-SD), F = 6.57, p = **0.01044** | Published CI 0.09–0.15 (width 0.06) is **3.21× narrower**; recalc. CI crosses 0.20 | Fragile |
| **H2 Archived vs. MS ANCOVA** | Matched-scoring Type I vs. Type II (post-assign T1 cov) | Archived `format*comp`: unfixed Type I **p = 0.0061** vs Type II **0.1014**; repaired Type I **0.0035** vs Type II **0.2902** | MS `format+topic+comp`: repaired Type I **p = 0.0028** vs Type II **0.1506**; paper F = 7.62 (approx. vs 7.544) | Fragile |
| **H2 Weighted Recall (W8 / IPAW)** | HC3 WLS survey & attrition sensitivity | W8 total **+1.62 pp** (p = **0.097259**); W8 ANCOVA **−1.59 pp** (p = 0.0554) | IPAW total **+2.09 pp** (p = **0.015305**); IPAW ANCOVA **−1.20 pp** (p = 0.1151) | Fragile |

### 1. Archived OSF Scoring Bug on Flu Item 8
- **Question answered:** Does the archived OSF dataset reproduce the published means directly, or is there a data-coding discrepancy?
- **What we found:** Direct inspection of `baseline.Rmd`, `follow-up.Rmd`, and `fb3_tidy.rda` shows that on open-response Flu item 8 (correct numerical answer 62), Fact-box responses were pre-recoded to binary 1/0, whereas Text responses remained raw numeric values. Because the scoring rule checked `response == 1` for both arms, recoding Text Flu item 8 to credit 62 newly credits **172/552** baseline Text responses and **112/382** 6-week open-book Text responses while removing **4** and **5** false credits (for entering 1), respectively. On 6-week closed-book recall, recoding yields **0** newly credited 62 responses and removes **12** erroneous credits for response 1.
- **Impact of repair:** Unfixed archived data depress the Text baseline mean to 68.43% and inflate H1 to d = 0.4467 (F = 119.489, p = 3.76 × 10⁻²⁷) and H3 to d = 0.4704. Repairing Text Flu item 8 restores the published baseline means (Fact box **79.64%**, Text **69.67%**) and effect sizes (H1 d = **0.392073**, H3 d = **0.4252**).

### 2. Primary Comprehension Claims (H1 Immediate & H3 6-Week Follow-Up)
- **Question answered:** Do comprehension gains hold across alternative statistical models, survey weights, and attrition sensitivity checks?
- **H1 baseline (N = 2,305; 1,177 Fact box, 1,128 Text):** Two-way Type II ANOVA (`comp_fix_p ~ format + topic`) confirms a large comprehension advantage (79.64% vs. 69.67%, F = 91.145, p = 3.28 × 10⁻²¹; note the manuscript's reported F(2, 2302) = 113 does not match the single-df format main effect). The result holds under YouGov W8 census-matched WLS with HC3 robust standard errors (+9.76 pp, p = 1.35 × 10⁻¹⁴), a binomial GLM on item counts (OR = 1.712), and a non-parametric Mann–Whitney test (p = 4.77 × 10⁻²²).
- **H3 6-week open-book comprehension among returning respondents (N = 1,666; 861 Fact box, 805 Text):** Both the unweighted topic-adjusted comparison (d = 0.4252, 95% CI [0.3280, 0.5223], F = 77.513, p = 3.24 × 10⁻¹⁸) and the Type II ANCOVA adjusting for topic and baseline comprehension (F = 20.746, p = 5.63 × 10⁻⁶) remain strongly significant. Applying YouGov W8 survey weights (total +11.02 pp, p = 1.09 × 10⁻¹⁰; ANCOVA +3.43 pp, p = 0.0032) or inverse-probability-of-attrition weighting (IPAW ANCOVA +4.54 pp, p = 9.15 × 10⁻⁶) as an attrition sensitivity check leaves the conclusion unchanged.

### 3. Seven-Way Decomposition of Co-Primary 6-Week Recall (H2)
- **Functional explanation before notation:** When testing whether format improves 6-week recall among returning respondents while controlling for baseline comprehension, three distinct issues arise. First, in sequential (**Type I**) ANOVA, the first predictor entered into the formula absorbs variance shared with later predictors; in marginal (**Type II**) ANOVA, each predictor is evaluated *after* accounting for the other predictors—so Type I and Type II must be compared under **identical scoring conditions**. Second, because baseline comprehension was measured *after* assignment, conditioning on it changes the question from the total respondent comparison to a post-assignment-adjusted comparison. Third, because 27.7% of randomized participants did not return at 6 weeks, all follow-up contrasts are comparisons among respondents, with IPAW serving as an attrition sensitivity check.
- **What the 7-way decomposition shows:**
  1. **Unweighted topic-adjusted respondent comparison (`rec ~ format + topic`):** Repaired d = **0.1269** (reconstructed approximate pooled-SD 95% CI **0.0307–0.2231**, width 0.1924, **3.21× as wide** as the published CI **0.09–0.15** of width 0.06), F = 6.573, **p = 0.01044**. While the point estimate is below the preregistered 0.20 benchmark, the reconstructed 95% CI crosses 0.20, so practical unimportance cannot be concluded from the point estimate alone. Breaking recall into item types shows the small gain comes from multiple-choice items (d = 0.1367) while exact numeric recall is slightly negative (d = −0.0445).
  2. **Archived R-code formula (`rec ~ format * comp`, omitting topic), matched scoring pairs:** On unrepaired scores, sequential Type I SS yields **F = 7.544 (p = 0.006084)**—an approximate match to the manuscript's reported **F = 7.62 (p = 0.006)** that cannot establish the exact analysis used—whereas Type II SS on the same unrepaired scores yields **F = 2.686 (p = 0.101407)**. On repaired scores, Type I SS yields **F = 8.535 (p = 0.003531)** versus Type II SS **F = 1.119 (p = 0.29019)**.
  3. **Manuscript-described additive formula (`rec ~ format + topic + comp`), matched scoring pairs:** On unrepaired scores, Type I SS gives F = 8.005 (p = 0.004721) vs. Type II SS F = 4.678 (p = 0.030696). On repaired scores, Type I SS gives **F = 8.988 (p = 0.002758)** vs. Type II SS **F = 2.068 (p = 0.15061)**.
  4. **Pre-assignment covariate adjustment vs. survey and attrition weighting:** Adjusting only for pre-assignment covariates (numeracy and education) gives F = 9.352 (p = 0.002263). Separating total-effect weighting specifications, unweighted topic-adjusted recall is **p = 0.01044**, attrition-weighted IPAW total recall is +2.09 pp (**p = 0.015305**), and survey-weighted YouGov W8 total recall is +1.62 pp (**p = 0.097259**). Both weighted post-assignment ANCOVAs yield slightly negative point estimates (W8 −1.59 pp, p = 0.055382; IPAW −1.20 pp, p = 0.115125). Non-significance does not establish zero effect, but confirms that H2 is sensitive to modeling and weighting choices.

### 4. Secondary Outcomes and Scope Qualifications
- **Replicated secondary checks:** Engagement favored fact boxes (H7 d = 0.2526, p = 1.58 × 10⁻⁹); baseline treatment decisions met the ±0.20 equivalence criterion (H5 TOST max p = 9.1 × 10⁻⁵, equiv = True); feeling informed (H4 p = 0.090) and trust (p = 0.459, Text mean 3.5873 vs. minor Table 1 typo 3.69) showed no format difference; numeracy strongly predicted comprehension (H9 F = 145.155, p = 3.99 × 10⁻⁸⁶). At follow-up, binary treatment decision differed by +6.88 pp (p = 0.0039), none of the 6 topic-equivalence tests passed (0/6), education did not moderate comprehension (p = 0.891), and the numeracy-by-format interaction was significant under OLS (p = 0.0114) but not under a bounded Binomial GLM (p = 0.2304).

### Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity

![Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity](./figures/fig2_layer2_bug_and_h2_sensitivity.png)

*Left: Unfixed OSF data inflate H1 (d = 0.447) and H3 (d = 0.470) because 172/552 baseline and 112/382 follow-up open-book Text '62' responses were scored 0 (4 and 5 false credits removed; recall: 0 new 62s, 12 false '1' credits removed). Right: H2 recall paired under identical scoring conditions—unrepaired archived Type I vs. Type II (0.006 vs. 0.101), repaired archived Type I vs. Type II (0.004 vs. 0.290), and repaired manuscript additive Type I vs. Type II (0.003 vs. 0.151)—plus unweighted total (0.010), IPAW attrition total (0.015), YouGov W8 total (0.097), and weighted ANCOVAs.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_12/reproduce_audit.py` (`audit_metrics.json`, 98 flat keys) against the unmodified OSF archive `osf_n3r5g/data.zip` (`fb3_tidy.rda`, `baseline.Rmd`, `follow-up.Rmd`).

### 1. Input Artifacts & Cohort Construction
- **Manuscript:** Brick, McDowell, & Freeman, *Royal Society Open Science* (2020), DOI `10.1098/rsos.190876`, PMCID `PMC7137953`.
- **Source archive:** OSF project `n3r5g` (`osf_n3r5g/data.zip` containing `data/fb3_tidy.rda`, `baseline.Rmd`, `follow-up.Rmd`, and `codebook.docx`).
- **Flu item 8 repair rule:** For rows with `topic == 'Flu'`, `item == 8`, and `format == 'Text'`, `correct_fix = (response == 62)` (credits 172/552 baseline Text responses, removes 4 false credits for response 1), `correct2_fix = (compT2 == 62)` (credits 112/382 follow-up open-book Text responses, removes 5 false credits for response 1), and `recall_fix = (recall == 62)` (credits 0 new 62 responses, removes 12 erroneous credits for response 1). Participant-level percentage scores are computed over all 12 items (`sum / 12 * 100`).

### 2. Model Specifications & Weighting
- **Cohen's d & approximate 95% CI (`_cohens_d_ci`):** Pooled-SD Wald estimator `se = sqrt((n1+n0)/(n1*n0) + d^2/(2*(n1+n0)))`, `d ± 1.96 * se`.
- **ANOVA / ANCOVA:** `statsmodels.formula.api.ols` with `anova_lm(..., typ=1)` (Type I sequential) and `typ=2` (Type II marginal).
- **Survey weighting (`W8`):** `smf.wls(..., weights=W8).fit(cov_type='HC3')`.
- **Attrition sensitivity weighting (`IPAW`):** Logistic regression `retained ~ C(format) + C(topic) + comp_fix_p + C(obj_num_n) + C(edu) + age + C(gender) + engage + trust + surveytime`, clipped propensity `np.clip(ps, 0.1, 1.0)`, `ipaw = 1 / ps`, fitted via HC3 WLS.
- **Binomial GLM:** `smf.glm('k_fix + n_fail ~ C(format) + C(topic)', family=Binomial()).fit(cov_type='HC3')`.
- **TOST equivalence (`_tost_ind`):** Welch two-one-sided tests against ±0.20 pooled SD at alpha = 0.01.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_12
uv run --frozen python case_12/reproduce_audit.py
uv run --frozen python case_12/make_figures.py
```

### Table 3.1 · Cohort Accounting and Scoring-Bug Counts

| Cohort / Check | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Baseline sample (T1) | `n_t1` / `n_t1_factbox` / `n_t1_text` | 2,305 (1,177 Fact box; 1,128 Text) | Full randomized trial cohort in `fb3_tidy.rda` |
| 6-week respondents (T2) | `n_t2` / `n_t2_factbox` / `n_t2_text` | 1,666 (861 Fact box; 805 Text) | Retention `t2_retention_pct` = 72.28% (comparison among respondents) |
| Flu item 8 recoding (T1 / T2) | `flu8_t1_62_wrong` / `flu8_t2_62_wrong` | 172 / 112 | 172/552 T1 & 112/382 T2 open-book 62s credited (4 & 5 false credits removed); recall: 0 new 62s, 12 false '1' credits removed |

### Table 3.2 · Primary Comprehension Metrics (H1 Baseline & H3 6-Week Follow-Up)

| Analysis | Metric Key | Computed Value | Specification & Comparison |
| --- | --- | --- | --- |
| H1 means (repaired vs. unfixed Text) | `h1_fb_mean_fix_pct` / `h1_txt_mean_fix_pct` / `h1_txt_mean_orig_pct` | 79.64% / 69.67% / 68.43% | Repaired means match published comprehension averages |
| H1 Cohen's d (repaired vs. unfixed) | `h1_d_fix` / `h1_d_orig` | 0.392073 / 0.4467 | Repaired 95% CI 0.309627–0.474520 (unfixed 0.364–0.5294) |
| H1 Type II ANOVA (repaired vs. unfixed) | `h1_f_fix` (`h1_p_fix`) / `h1_f_orig` (`h1_p_orig`) | 91.145 (3.279e-21) / 119.489 (3.7569e-27) | Two-way `comp ~ format + topic` |
| H1 W8 WLS, Binomial GLM & Mann–Whitney | `h1_w8_beta_pp` (`h1_w8_p`) / `h1_glm_or` / `h1_mw_p` | +9.7567 pp (1.3548e-14) / OR 1.712 / p = 4.7685e-22 | Consistent across survey-weighted and non-parametric checks |
| H3 6-week comprehension d (repaired / unfixed) | `h3_d_fix` / `h3_d_orig` | 0.4252 / 0.4704 | Repaired 95% CI 0.328–0.5223; total `h3_tot_f_fix` = 77.513 (p = 3.2391e-18) |
| H3 Type II ANCOVA & weighted models | `h3_ancova_t2_f_fix` / `h3_w8_tot_beta_pp` / `h3_w8_anc_beta_pp` / `h3_ipaw_anc_beta_pp` | F = 20.746 (5.6261e-06) / +11.0195 pp / +3.4318 pp / +4.5442 pp | All p <= 0.003245 (`h3_w8_anc_p` = 0.003245, `h3_ipaw_anc_p` = 9.1516e-06) |

### Table 3.3 · Co-Primary 6-Week Recall (H2) 7-Way Sensitivity & Secondary Metrics

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| H2 Cohen's d & CI width ratio | `h2_d_fix` / `h2_ci_low_fix`–`h2_ci_high_fix` / `h2_ci_width_ratio_vs_pub` | 0.1269 [0.0307, 0.2231] / 3.21× | Approx. CI (width 0.1924, crosses 0.20) is 3.21× as wide as published 0.09–0.15 (width 0.06) |
| H2 unweighted total & pre-assign basecov | `h2_tot_f_fix` (`h2_tot_p_fix`) / `h2_basecov_f_fix` (`h2_basecov_p_fix`) | 6.573 (0.01044) / 9.352 (0.002263) | Unfixed total `h2_tot_f_orig` = 5.873 (p = 0.015483); MC8 0.1367 vs. Exact4 -0.0445 |
| H2 archived `format*comp` (Type I vs. Type II) | `h2_type1_orig_f` / `h2_arch_type2_orig_f` / `h2_type1_fix_f` / `h2_arch_type2_fix_f` | 7.544 (p=0.0061) / 2.686 (p=0.1014) / 8.535 (p=0.0035) / 1.119 (p=0.2902) | Published `h2_reported_f` = 7.62 (p = 0.006) is approximate vs. unfixed Type I 7.544 |
| H2 manuscript `format+topic+comp` (Type I vs. II) | `h2_ms_type1_orig_f` / `h2_type2_orig_f` / `h2_ms_type1_fix_f` / `h2_type2_fix_f` | 8.005 (p=0.0047) / 4.678 (p=0.0307) / 8.988 (p=0.0028) / 2.068 (p=0.1506) | Repaired Type I (0.002758) vs. Type II (0.15061) under identical scoring |
| H2 weighted sensitivities (W8 & IPAW) | `h2_w8_tot_beta_pp` / `h2_w8_anc_beta_pp` / `h2_ipaw_tot_beta_pp` / `h2_ipaw_anc_beta_pp` | +1.6185 pp (0.097259) / −1.5909 pp (0.0554) / +2.0935 pp (0.015305) / −1.2017 pp (0.1151) | Separate unweighted (0.01044), IPAW (0.015305), and W8 survey-weighted (0.097259) |
| Secondary checks (H4, H5, H7, Trust, H8, H9, mod.) | `h7_engage_d` / `h5_tost_max_p` / `h4_inform_p` / `trust_p` / `h9_num_f_fix` | 0.2526 / 9.1e-05 / 0.089965 / 0.458683 / 145.155 | H8 0/6 passed; T2 decision +6.8798 pp (p = 0.003853); num×format OLS 0.0114 vs. GLM 0.2304 |
