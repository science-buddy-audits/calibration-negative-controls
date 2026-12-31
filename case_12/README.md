# Risk communication in tables versus text: a registered report randomized trial on 'fact boxes'

**Independent Audit Brief · `CASE_12`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Brick, McDowell, & Freeman, Royal Society Open Science (2020) · Negative Control
- **Published:** Royal Society Open Science (2020)
- **DOI:** [10.1098/rsos.190876](https://doi.org/10.1098/rsos.190876)
- **Full Text:** [PMC7137953](https://pmc.ncbi.nlm.nih.gov/articles/PMC7137953/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_12_audit_brief.pdf](./case_12_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Comprehension (H1 / H3)** | `d = 0.392 / 0.425` | Repaired H1 (T1 W8) & H3 (T2 W8 + IPAW) hold strongly |
| **Flu Item 8 Scoring Bug** | `172 T1 / 112 T2` | Text responses of 62 scored 0 in archived OSF data; inflates H1 d to 0.447 |
| **6-Week Recall (H2)** | `p = 0.151 / 0.097` | MS Type II ANCOVA & W8 total non-significant; recalc. CI 3.2× wider |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Brick, McDowell, & Freeman* (*Royal Society Open Science*, 2020, `PMC7137953`), a Stage 2 Registered Report randomized trial comparing tabular 'fact boxes' against prose text (T1 N = 2,305; 6-week T2 N = 1,666) included in Wave 2 of our negative-control calibration batch.
>
> - **Layer 1 (Plain English):** Separates the strong, repaired comprehension gains—H1 baseline (survey-weighted with YouGov W8) and H3 6-week follow-up (survey- and attrition-weighted)—from an archived Flu item 8 scoring bug and the fragile co-primary 6-week recall claim (H2).
> - **Layer 2 (Methodological Walkthrough):** Presents a transparent 7-way H2 ANCOVA decomposition separating archived R code (`format * comp`), manuscript-described additive formula (`format + topic + comp`), identical-formula Type I vs. Type II SS, Flu item 8 scoring repair, unadjusted randomized total effects, and W8/IPAW weights.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_12/reproduce_audit.py` (`audit_metrics.json`) on the archived OSF trial dataset (`fb3_tidy.rda`).

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Brick, McDowell, and Freeman (2020) ran a large UK randomized trial (2,305 adults at baseline; 1,666 retained at 6-week follow-up) testing whether structured medical 'fact box' tables help people understand and remember treatment risks better than standard prose. Independent replication on the original OSF dataset confirms that fact boxes genuinely improve comprehension right away and 6 weeks later, while revealing that the co-primary 6-week memory recall claim is statistically fragile (see Figure 1).

Four findings define the boundary between what holds and what is fragile:

1. **An archived scoring bug must be repaired first:** On open-response Flu question 8 (correct answer 62), the archived OSF dataset and R Markdown scripts scored 172 Text participants at baseline and 112 at follow-up as incorrect because their raw numeric answer 62 was compared against a binary 1. Leaving this bug unfixed artificially inflates baseline comprehension from d = 0.392 to 0.447.
2. **Immediate (H1) and 6-week (H3) comprehension gains hold strongly:** Once Flu item 8 is repaired, fact boxes substantially outperform text at baseline (H1: 79.64% vs. 69.67%, d = 0.392, 95% CI [0.310, 0.475], p = 3.28 × 10⁻²¹), which holds under baseline YouGov W8 survey weighting (+9.76 pp, p = 1.35 × 10⁻¹⁴). At 6-week follow-up (H3), comprehension gains likewise hold strongly (d = 0.425, total p = 3.24 × 10⁻¹⁸; Type II ANCOVA p = 5.63 × 10⁻⁶) under both YouGov W8 survey weighting and inverse-probability-of-attrition weighting (IPAW).
3. **Co-primary 6-week recall (H2) is small and has a misreported confidence interval:** The repaired total recall difference is only d = 0.127—below the authors' preregistered 0.20 meaningful-effect threshold—and its recalculated participant-level 95% CI (pooled-SD Wald estimator: 0.031 to 0.223) is 3.2 times wider than the published 0.09 to 0.15 interval.
4. **Recall significance depends on model specification, SS ordering, post-treatment conditioning, and weighting:** The manuscript describes a two-way ANCOVA (`format + topic + T1 comprehension`, reporting F = 7.62, p = 0.006), whereas archived `follow-up.Rmd` fits `aov(comp_recall ~ format * comp)` using sequential Type I SS (approximate archived-code reconstruction F = 7.544, p = 0.0061). Because T1 comprehension is measured after format assignment, conditioning on it changes the estimand from the randomized total effect and can introduce post-treatment bias. Under Type II SS on the manuscript additive formula with repaired scores, format does not reach significance (p = 0.151), and census-matched YouGov W8 weighting yields a non-significant total recall difference (p = 0.097); nonsignificance does not establish the absence of an effect, but shows H2 is sensitive to analytical choices.

### Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile

![Figure 1 · Plain-English Summary: Comprehension Holds Strongly While 6-Week Recall Is Fragile](./figures/fig1_layer1_plain_english.png)

*After repairing the Flu item 8 scoring bug, Fact boxes strongly improve baseline (H1, d = 0.392, 95% CI [0.310, 0.475]) and 6-week comprehension (H3, d = 0.425). By contrast, 6-week recall (H2, d = 0.127) falls below the preregistered 0.20 benchmark and has a recalculated participant-level 95% CI (pooled-SD Wald: 0.031–0.223) 3.2× wider than published (0.09–0.15).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — With Clear Claim Boundaries**
>
> The verdict is **Fragile** because primary comprehension holds strongly across repaired and weighted checks (H1 under baseline W8 survey weighting; H3 under both W8 and IPAW), whereas co-primary 6-week recall (H2) suffers from a 3.2× too-narrow published CI, differs between archived R code and manuscript specification, conditions on a post-treatment covariate, and does not reach significance under Type II ANCOVA or YouGov W8 survey weighting.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All metrics below are reproduced deterministically offline by `case_12/reproduce_audit.py` (`audit_metrics.json`) on `fb3_tidy.rda` (T1 N = 2,305; T2 N = 1,666; retention 72.28%), presenting a 7-way H2 ANCOVA decomposition that separates scoring repair, formula choice, SS ordering, and weighting (see Figure 2).

| Claim / Check | Design / Specification | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Flu Item 8 Scoring Bug** | Archived `fb3_tidy.rda` Text arm | **172 T1 / 112 T2** raw `62` scored `0` | Unfixed H1 **d = 0.447** (F = 119.5) → repaired **0.392** | Bug verified |
| **H1 Baseline Comp. (Repaired)** | T1 2-way Type II ANOVA (N=2,305) | **d = 0.392** [0.310, 0.475], F = 91.14, p = 3.28e-21 | Baseline W8 WLS **+9.76 pp** (p = 1.35e-14); GLM OR = **1.712** | Holds |
| **H3 Follow-Up Comp. (Repaired)** | T2 Total ANOVA & ANCOVA (N=1,666) | **d = 0.425** [0.328, 0.522]; Type II F = **20.75** (p = 5.63e-06) | W8 total **+11.02 pp**; W8 ANCOVA **+3.43 pp**; IPAW **+4.54 pp** | Holds |
| **H2 Total Effect & Recalc. CI** | Unweighted 2-way ANOVA (no T1 cov) | **d = 0.127** [0.031, 0.223] (pooled-SD Wald), F = 6.57, p = 0.0104 | Paper CI 0.09–0.15 is **3.21× narrower**; below 0.20 SESOI | Fragile |
| **H2 Archived vs. MS ANCOVA** | Identical-formula Type I vs. Type II (post-tx T1 cov) | Archived `format*comp`: orig T1 **F=7.544** (p=0.0061) / T2 **F=2.686** (p=0.101); fix T1 **F=8.535** / T2 **F=1.120** (p=0.290) | MS `format+topic+comp`: orig T1 **F=8.005** / T2 **F=4.678** (p=0.031); fix T1 **F=8.988** / T2 **F=2.068** (p=0.151); paper F=7.62 | Fragile |
| **H2 Weighted Recall (W8 / IPAW)** | HC3 WLS survey & attrition weights | W8 total **+1.62 pp** (p = **0.0973**); W8 ANCOVA **−1.59 pp** (p = 0.0554) | IPAW total **+2.09 pp** (p = 0.0153); IPAW ANCOVA **−1.20 pp** (p = 0.1151) | Fragile |

### Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity

![Figure 2 · Flu Item 8 Scoring Bug Audit & H2 Recall Model/Weighting Sensitivity](./figures/fig2_layer2_bug_and_h2_sensitivity.png)

*Left: Unfixed OSF data inflate H1 (d = 0.447) and H3 (d = 0.470) because 172 T1 and 112 T2 Text responses of '62' were scored 0; repair restores published estimates. Right: H2 recall varies sharply across identical-formula Type I vs. Type II ANCOVA (both archived format\*comp and manuscript additive +topic+comp), unadjusted total effect (p = 0.010), YouGov W8 survey weighting (total p = 0.097; ANCOVA p = 0.055), and IPAW ANCOVA (p = 0.115).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_12/reproduce_audit.py` (`audit_metrics.json`) using `osf_n3r5g/data.zip` (`fb3_tidy.rda`, `baseline.Rmd`, `follow-up.Rmd`) in `data/case_12/`.

### 1. Executed Metrics (`case_12/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort & Flu Item 8 Bug:** T1 N = 2,305 (Fact box 1,177; Text 1,128); T2 N = 1,666 (Fact box 861; Text 805; retention 72.28%). In `fb3_tidy.rda`, `172` T1 and `112` T2 Text responses of `62` on Flu item 8 were scored `0`. Unfixed H1 Text mean = 68.43% (`d = 0.4467`, `F = 119.489`, `p = 3.7569e-27`), unfixed H3 `d = 0.4704`.
- **Repaired Primary Comprehension (H1 Baseline vs. H3 Follow-Up):** H1 (T1, N = 2,305; baseline survey weighting only): Fact box = 79.64% vs. Text = 69.67%, `d = 0.3921` (pooled-SD Wald 95% CI `0.3096–0.474520`, rounding to `0.310–0.475` at 3 decimals), Type II `F = 91.145` (`p = 3.279e-21`), W8 WLS `+9.7567 pp` (`p = 1.3548e-14`), Binomial GLM `OR = 1.7120`, Mann-Whitney `p = 4.7685e-22`. H3 (T2, N = 1,666; survey and attrition weighting): `d = 0.4252` (95% CI `0.3280–0.5223`), Total `F = 77.513` (`p = 3.2391e-18`), Type II ANCOVA `F = 20.746` (`p = 5.6261e-06`), W8 total `+11.0195 pp` (`p = 1.0893e-10`), W8 ANCOVA `+3.4318 pp` (`p = 0.003245`), IPAW ANCOVA `+4.5442 pp` (`p = 9.1516e-06`).
- **Co-Primary 6-Week Recall (H2) — 7-Way Decomposition:** (1) Reported manuscript result: `F = 7.62, p = 0.006`. (2) Archived R-code spec (`follow-up.Rmd` line 394: `rec ~ C(format) * comp`, omitting `topic`) on archived scores: Type I `F = 7.544` (`p = 0.006084`, approximate archived-code reconstruction), Type II `F = 2.686` (`p = 0.101407`). (3) Archived R-code spec on repaired scores: Type I `F = 8.535` (`p = 0.003531`), Type II `F = 1.120` (`p = 0.290190`). (4) Manuscript-described additive spec (`rec ~ C(format) + C(topic) + comp`): archived Type I `F = 8.005` (`p = 0.004721`) vs. Type II `F = 4.678` (`p = 0.030696`); repaired Type I `F = 8.988` (`p = 0.002758`) vs. Type II `F = 2.068` (`p = 0.150610`). (5) Identical-formula Type I vs. Type II contrasts isolate SS-ordering sensitivity independently of formula and scoring changes. (6) Unadjusted randomized total effect (`rec ~ C(format) + C(topic)`): repaired `d = 0.1269` (recalculated participant-level pooled-SD Wald 95% CI `0.0307–0.2231`, `3.21×` wider than published `0.09–0.15`), `F = 6.573` (`p = 0.010440`); archived `F = 5.873` (`p = 0.015483`); baseline-covariate ANOVA (`obj_num_n + edu`) `F = 9.352` (`p = 0.002263`); MC8 `d = 0.1367` vs. Exact4 `d = -0.0445`. Because T1 comprehension is post-treatment, conditioning on it changes the estimand and can introduce bias without identifying a controlled direct effect. (7) Weighted sensitivities: W8 total `+1.6185 pp` (`p = 0.097259`), W8 ANCOVA `-1.5909 pp` (`p = 0.055382`), IPAW total `+2.0935 pp` (`p = 0.015305`), IPAW ANCOVA `-1.2017 pp` (`p = 0.115125`).
- **Secondary Outcomes:** H7 engagement `d = 0.2526` (`p = 1.5799e-09`), H4 informed `p = 0.089965`, Trust `p = 0.458683` (Text mean `3.5873` vs. Table 1 typo `3.69`), H5 baseline decision TOST `max p = 9.1e-05` (`equiv = True`), T2 binary decision `+6.8798 pp` (`p = 0.003853`), H9 numeracy `F = 145.155` (`p = 3.9934e-86`), H8 topic equivalence `0/6` passed, education interaction `p = 0.8913`, numeracy interaction OLS `p = 0.0114` vs. Binomial GLM `p = 0.2304`.
