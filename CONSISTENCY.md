# Exploratory Test–Retest Consistency Analysis (`negative_controls_v1`)

Machine-readable paired record: [`consistency_audit.json`](./consistency_audit.json) (schema `2.0`)

---

## 1. Study Design, Sampling Frame & Limitations

This document reports an **exploratory, outcome-stratified blind test–retest consistency analysis** of the automated Science Buddy audit pipeline (`gemini-4-neon` Auditor & Final Synthesis + `gemini-helium` Adversarial Challenger, search disabled, `temperature=0.1`) across **10 studies** drawn from the 25-study `calibration-negative-controls` slate. This retest analysis was **not preregistered** in the original Wave 1 or Wave 2 registration records.

### Original Run 1 Sampling Frame (25-Study Slate)

| Original Run 1 `final_verdict` | Original Slate | Retested | Remaining Unretested |
| :--- | :---: | :---: | :---: |
| `holds` | 8 | 4 | 4 |
| `fragile` | 9 | 4 | 5 |
| `invalidated` | 2 | 2 | 0 |
| `unverified` | 4 | 0 | 4 |
| `underspecified_cannot_decide` | 2 | 0 | 2 |
| **Total** | **25** | **10** | **15** |

* **Selection method:** Selection was conditional on original Run 1 `final_verdict`. Both originally `invalidated` studies (`2/2`) were included; 4 of 9 `fragile` studies and 4 of 8 `holds` studies were selected; all 6 originally non-substantive outcomes (`4 unverified`, `2 underspecified_cannot_decide`) were excluded. Selection within the `holds` and `fragile` strata was **not documented as randomized**. Nine of the ten paired studies are from Wave 2 (`case_12`–`case_25`); one (`case_06`) is from Wave 1.
* **Limitations:** This exploratory test–retest analysis evaluates ten studies selected by their original substantive verdicts from a 25-study calibration slate. It includes both originally invalidated cases and excludes six originally non-substantive outcomes. Agreement estimates describe this selected sample and are subject to substantial small-sample uncertainty. They do not establish population-wide repeatability, scientific accuracy, sensitivity, specificity, false-positive rates, or ground-truth correctness. Abstention stability and recovery were not evaluated. Both substantive disagreements moved toward `fragile`. A separate end-to-end disagreement arose during numerical certification. The paired executions used matching data manifests and prompt-template hashes, although one pair (`case_06`) had differing source-snapshot hashes and `corpus/paper.md` hashes were not independently stamped in the historical verdict metadata.

---

## 2. Agreement Endpoints, Contingency Matrices & Illustrative Uncertainty

The **primary endpoint** is exact end-to-end `final_verdict` agreement (after all deterministic certification and quarantine gates). **Pre-quarantine Stage 4b model-verdict agreement** (`stage4b_model_verdict`) is reported separately as a **secondary diagnostic endpoint** isolating LLM adjudication prior to deterministic quarantine; it is **not** a corrected end-to-end agreement rate. Note that for `case_06` Run 2, the emitted JSON records `final_verdict = unverified`, `scientific_verdict = unverified`, and `stage4b_model_verdict = holds`; therefore agreement on the literal `scientific_verdict` field is **7/10**, matching `final_verdict`.

All 95% confidence intervals below are **illustrative two-sided Wilson score binomial intervals**; because the sample was selected conditionally on Run 1 outcomes, these intervals do not provide design-valid population coverage. Cohen's κ is sensitive to the selected marginal distributions, and quadratic-weighted κ discounts adjacent disagreement under the explicit ordinal mapping `holds = 0`, `fragile = 1`, `invalidated = 2` (squared ordinal distance normalized by the maximum squared distance of 4; `unverified` and `underspecified_cannot_decide` are never assigned an ordinal rank).

### Headline Agreement Summary (`N = 10`)

| Endpoint / Statistic | Count | Proportion | Illustrative 95% Wilson CI | Cohen's κ |
| :--- | :---: | :---: | :---: | :---: |
| **Primary: Exact end-to-end `final_verdict` agreement** | **7 / 10** | 70.0% | 39.7% – 89.2% | Unweighted κ = `0.5455` |
| **Literal `scientific_verdict` field agreement** | **7 / 10** | 70.0% | 39.7% – 89.2% | Unweighted κ = `0.5455` |
| **Secondary diagnostic: Pre-quarantine Stage 4b model-verdict agreement** | **8 / 10** | 80.0% | 49.0% – 94.3% | Unweighted κ = `0.6774` · Quadratic-weighted κ = `0.7826` |
| **Extreme reversals (`holds` ↔ `invalidated`), all pairs** | **0 / 10** | 0.0% | 0.0% – 27.8% | — |
| **Extreme reversals, eligible pairs (Run 1 ∈ `{holds, invalidated}`)** | **0 / 6** | 0.0% | 0.0% – 39.0% | — |

### Stratum-Specific Retention Rates

| Run 1 Stratum | `n` | Final Verdict Retention (Illustrative 95% Wilson CI) | Pre-Quarantine Stage 4b Retention (Illustrative 95% Wilson CI) |
| :--- | :---: | :---: | :---: |
| `fragile` | 4 | **4 / 4** (100.0%; 51.0% – 100.0%) | **4 / 4** (100.0%; 51.0% – 100.0%) |
| `invalidated` | 2 | **1 / 2** (50.0%; 9.5% – 90.5%) | **1 / 2** (50.0%; 9.5% – 90.5%) |
| `holds` | 4 | **2 / 4** (50.0%; 15.0% – 85.0%) | **3 / 4** (75.0%; 30.1% – 95.4%) |

### Contingency Matrices

**End-to-End `final_verdict` Contingency Matrix (`N = 10`):**

| Run 1 \ Run 2 | `holds` | `fragile` | `invalidated` | `unverified` | Run 1 Total |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`holds`** | 2 | 1 | 0 | 1 | 4 |
| **`fragile`** | 0 | 4 | 0 | 0 | 4 |
| **`invalidated`** | 0 | 1 | 1 | 0 | 2 |
| **Run 2 Total** | **2** | **6** | **1** | **1** | **10** |

**Pre-Quarantine Stage 4b Model-Verdict Contingency Matrix (`N = 10`):**

| Run 1 \ Run 2 | `holds` | `fragile` | `invalidated` | Run 1 Total |
| :--- | :---: | :---: | :---: | :---: |
| **`holds`** | 3 | 1 | 0 | 4 |
| **`fragile`** | 0 | 4 | 0 | 4 |
| **`invalidated`** | 0 | 1 | 1 | 2 |
| **Run 2 Total** | **3** | **6** | **1** | **10** |

### Post-Hoc Sensitivity Diagnostic: 9 Source-Snapshot-Matched Pairs

Because `case_06` executed under different historical source snapshots between Run 1 (`a4961d97...`) and Run 2 (`6c9af641...`), restricting post-hoc to the **9 source-snapshot-matched pairs** (excluding `case_06`) yields:
* Exact `final_verdict` agreement: **7 / 9 (77.8%)**, unweighted κ = `0.6327`.
* Pre-quarantine Stage 4b agreement: **7 / 9 (77.8%)**, unweighted κ = `0.6327`, quadratic-weighted κ = `0.7429`.
* Extreme reversals: **0 / 9** (`0 / 5` eligible).

---

## 3. Side-by-Side 10-Case Comparison & Token Costs

Costs below are **estimated LLM API token costs only** (Vertex AI Global: `gemini-4-neon` \$3.00/1M uncached input, \$0.15/1M cached read, \$15.00/1M output+thoughts; `gemini-helium` \$1.50/1M uncached input, \$0.075/1M cached read, \$7.50/1M output+thoughts), aggregated from unrounded per-case figures and rounded to two decimal places for display. Infrastructure, storage, and human-review costs are excluded.

| Case | Study | Wave | Run 1 Verdict | Run 2 Final | Run 2 Stage 4b | Source Match | Discrepancy Mechanisms | Run 1 Cost | Run 2 Cost |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: |
| `case_12` | Brick et al., *R Soc Open Sci* (2020) | 2 | `fragile` | `fragile` | `fragile` | Yes | — | \$2.06 | \$2.63 |
| `case_14` | Wolfe et al., *R Soc Open Sci* (2021) | 2 | `fragile` | `fragile` | `fragile` | Yes | — | \$2.84 | \$2.36 |
| `case_15` | Yonemitsu et al., *R Soc Open Sci* (2020) | 2 | `fragile` | `fragile` | `fragile` | Yes | — | \$2.12 | \$2.24 |
| `case_17` | Sinha et al., *Cancer Res* (2022) | 2 | `fragile` | `fragile` | `fragile` | Yes | — | \$1.94 | \$2.52 |
| `case_13` | Willis et al., *Brain Commun* (2024) | 2 | `invalidated` | `invalidated` | `invalidated` | Yes | — | \$3.04 | \$2.89 |
| `case_20` | Bhatia et al., *Microorganisms* (2025) | 2 | `invalidated` | `fragile` | `fragile` | Yes | Analytical specification, claim weighting, adjudication scope | \$2.11 | \$2.62 |
| `case_06` | Vujkovic-Cvijin et al., *Nature* (2020) | 1 | `holds` | `unverified` | `holds` | **No** | Narrative unit parsing, software snapshot difference | \$2.45 | \$3.31 |
| `case_18` | Beale et al., *GigaScience* (2021) | 2 | `holds` | `fragile` | `fragile` | Yes | Adjudication scope, analytical specification, discovery, claim weighting | \$1.99 | \$2.39 |
| `case_21` | Santos et al., *JAMA Netw Open* (2021) | 2 | `holds` | `holds` | `holds` | Yes | — | \$1.43 | \$1.79 |
| `case_25` | Torta et al., *Nat Commun* (2024) | 2 | `holds` | `holds` | `holds` | Yes | — | \$2.51 | \$2.90 |
| **Total / Mean** | | | | **7/10 exact** | **8/10 Stage 4b** | **9/10** | | **\$22.49** (mean **\$2.25**) | **\$25.66** (mean **\$2.57**) |

*(Overall 20-execution mean LLM token cost: **\$2.41** per run; exact unrounded totals: Run 1 = \$22.48926495, Run 2 = \$25.658967075. Full execution UUIDs, Cloud Run execution IDs, and SHA-256 digests are recorded in [`consistency_audit.json`](./consistency_audit.json).)*

---

## 4. Detailed Discrepancy & Verdict-Matching Notes

Note that **verdict agreement is distinct from finding-level agreement**: two executions can reach the same verdict while inspecting slightly different auxiliary checks, or reach adjacent verdicts while detecting overlapping defects.

### Matching Cases (7 / 10)

* **`case_12` (`fragile` → `fragile`):** Both runs reproduced `H1` (`d = 0.392`) and `H3` (`d = 0.425`) after correcting the asymmetric Flu item-8 scoring bug in `fb3_tidy.rda`, and both flagged `H2` (6-week recall) for its ~3× too-narrow published CI (`[0.09, 0.15]` vs. participant-level `[0.031, 0.223]`), Type I vs. Type II ANCOVA sensitivity (`p = 0.006` vs. `0.1506`), and non-significant YouGov W8 weighting (`p = 0.0973`). Run 2 additionally flagged a statistically significant T2 treatment-decision difference (`+6.88 pp`, `p = 0.0039`).
* **`case_14` (`fragile` → `fragile`):** Both runs reproduced the `N = 469` regressions (`H1a` `B = -0.1697`) and flagged `H2c` single-item numeracy mediation (`numeracy3`, failing on the 11-item total and PCA PC1), `H1c` DOSPERT scoring sensitivity (`dospert_beta` null vs. health/safety likelihood mean `p = 1.36e-20`), and `H1b` embedded age points.
* **`case_15` (`fragile` → `fragile`):** Both runs reproduced the primary experimental null/equivalence findings (`IP-intention F(2,1101) = 0.7246`, `IP-behaviour F(2,1101) = 0.5056`) and identified the reverse-coding omission in `analysis.R` line 333 (`PVD.after` vs. `PVDchange.after`), flipping Perceived Infectability (`d = +0.2004`, `p = 2.26e-07`), boosting Germ Aversion (`d = +0.7603`), and noting the `df = 3177` vs. `2684` discrepancy.
* **`case_17` (`fragile` → `fragile`):** Both runs reproduced MSKCC (`N = 2,277`) M1 OS Spearman `rho = +0.6052` and 2-feature LOOCV `rho = +0.7637`, caught the NSCLC `LUAD+LUAD` script typo, and flagged `0/31` ecological BH-FDR `< 0.10`, nested LOOCV collapse (`rho = -0.1978` / `-0.1703`), TCGA PanImmune attenuation, and Top-20% / continuous TMB sensitivity. Run 2 additionally tested pooled stratified Cox (`0/33` `p < 0.05`), tumor-purity adjustment, and PAAD leave-out.
* **`case_13` (`invalidated` → `invalidated`):** Both runs reproduced the preregistered null regressions (`H1 p = 0.3190`, `H2 p = 0.3586`, `H3 p = 0.1873`) and behavioral gains (`NDR p = 4.59e-05`, net HVF `p = 0.0200`), and invalidated the sole positive neuroimaging conclusion (distal `dLGN-hMT+` FA/NDI/ODI training gains and untreated MD/ISOVF degeneration) due to node-level pseudoreplication.
* **`case_21` (`holds` → `holds`):** Both runs reproduced the `N = 9,566` RCT odds ratios (`OR = 2.1084`, `OR = 2.2567`) and worst-case Manski ITT bounds (`N = 9,723`).
* **`case_25` (`holds` → `holds`):** Both runs reproduced all 39-workbook (`34` unique labs) SRM 1950 consensus concentrations, inter-lab CVs (`8.33%–13.69%`), and SOP vs. OTHER equivalence.

### Discrepant Cases (3 / 10)

* **`case_06` (`holds` → `unverified`; Stage 4b = `holds` · Mechanisms: `narrative_unit_parsing`, `software_snapshot_difference`):**
  * Both runs reproduced core American Gut Project confounder-matching reductions (`14/18`–`15/18` diseases), T2D attenuation, and full-core (`N = 4,324`) alcohol/BMQ partial RDA, and both adjudicated `holds` in Stage 4b.
  * Run 2 was quarantined to `unverified` by `[CONTRADICTION QUARANTINE]` because the narrative cited partial `R² = 0.414%` (and `0.178%`, `0.257%`, `0.240%`) while the parser stripped `%` and compared bare `0.414` against executed fractional `prda_err_r2 = 0.004137` (`0.004137 × 100 = 0.4137%`, which rounds to `0.414%`).
  * **Provenance note:** `case_06` is the only pair whose `source_snapshot_sha256` differed (`a4961d97...` on Dec 26 vs. `6c9af641...` on Dec 31); `data_manifest_sha256` and `prompt_template_hashes` matched. Because both historical builds cannot be assumed identical in every detail, we do not claim that the source difference caused the quarantine.
  * **Separately versioned post-hoc counterfactual replay:** After implementing decimal-safe, unit-aware percentage normalization and `partR2` key classification, an offline zero-LLM replay of all 20 paired executions (`consistency_gate_replay_v2.json`, kept strictly separate from historical observations) confirmed that `case_06` Run 2's percentage assertions clear with zero remaining contradictions and restore `holds`, with no other paired execution changing. This post-hoc diagnostic does **not** replace the historical `7/10` end-to-end rate.

* **`case_18` (`holds` → `fragile` · Mechanisms: `adjudication_scope_variance`, `analytical_specification_variance`, `discovery_variance`, `claim_weighting_variance`):**
  * Independent verification on the `survey_data.2020-12-24_13.49.16.txt` matrix confirms: `2,179` total datasets; `2,078` with `Mapped > 30M` (of which `1,042`, `50.14%`, have `MEND / Total_reads < 50%`); `2,083` with `Total_reads > 31M` (of which `261`, `12.53%`, have `MEND <= 15.5M`); and `382` expression-runtime datasets (`dbGaP 101 bp: 308`, `dbGaP 100 bp: 37`, `SRA 101 bp: 19`, `EGA 101 bp: 18`; `0` datasets from SRA/EGA at `100 bp`, contradicting the *Computing requirements for MEND pipeline* results section).
  * **Corrected comparison:** Run 1 **already** identified the `261/2,083 = 12.53%` vs. `1,042/2,078 = 50.14%` reporting switch, the stronger association of non-exonic reads with `genes_with_at_least_1_count`, and an age-group metadata discrepancy — and explicitly judged the gene-detection proxy insufficient to overturn the descriptive survey. Run 2 additionally identified the `382`-dataset runtime-provenance mismatch and ran a different cohort-fixed-effects proxy regression (`log10(NonExonic)` `R² = 0.6804` vs. `log10(MEND)` `R² = 0.5734`).
  * Both executions identified the ENCODE reporting discrepancy and limitations of the expressed-gene detection proxy; the verdict changed because the executions assigned different scientific weight to these findings alongside incremental discovery and specification differences. Importantly, `genes_with_at_least_1_count` is only a coarse detection proxy and does **not** directly measure quantitative expression accuracy, reproducibility, or differential-expression performance, nor does it independently falsify the descriptive survey findings.

* **`case_20` (`invalidated` → `fragile` · Mechanisms: `analytical_specification_variance`, `claim_weighting_variance`, `adjudication_scope_variance`):**
  * Both runs detected substantial overlapping data-quality concerns, including `48/148` misparsed `DD/MM/YY` date strings, anomalous RNA concentrations, and major inter-year scale discontinuities, but used **different outlier thresholds, scale estimators, and inferential specifications**:

  | Finding / Check | Run 1 Specification & Estimate | Run 2 Specification & Estimate |
  | :--- | :--- | :--- |
  | Misparsed date rows | `48 / 148` | `48 / 148` |
  | Extreme RNA observations | `15` rows `> 1e12` | `27` rows `>= 1e10` |
  | Overall 2022 vs. 2021 scale shift | `+2.039 log10` (`109.5×`, geometric-mean/log10 shift) | `152.3×` (median ratio) |
  | Spring 2022 vs. 2021 scale shift | `+2.330 log10` (`214.0×`, log10 shift) | `197.0×` (median ratio) |
  | Grab vs. Composite association | Squared Spearman `rho² = 0.8466` (Aggie V4), `0.8079` (Barbee) | Squared Spearman `0.8466` (Aggie V4, median G/C `0.66×`), `0.8079` (Barbee, median G/C `1.79×`) |
  | Dormitory comparison | Date-adjusted `log10 ~ factor(date) + dorm` (`F = 4.67`, `p = 1.73e-06`, significant) | Unadjusted Spring Kruskal-Wallis (`H = 7.08`, `p = 0.852`, null retained) |

  * High squared Spearman correlation (`0.8466`, `0.8079`) establishes rank association between Grab and Composite sampling, **not** equivalence or interchangeability (Run 2 itself observed systematic Grab/Composite ratio offsets of `0.66×` and `1.79×`). The `invalidated` → `fragile` transition reflects both analytical specification variance and differing claim-weighting across surviving associations versus overturned inter-year, seasonal, clinical, normalization, and dormitory inferences.
