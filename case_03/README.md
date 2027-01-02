# Multivariable association discovery in population-scale meta-omics studies

**Independent Audit Brief · `CASE_03`** — **Verdict: Fragile / Substantially Overstated**

*Core software advantages held up, but four specific claims about error rates, a highlighted species, and result stability did not.*

- **Paper:** Mallick et al., PLOS Computational Biology (2021) · Negative Control
- **DOI:** [10.1371/journal.pcbi.1009442](https://doi.org/10.1371/journal.pcbi.1009442)
- **Full Text:** [PMC8714082](https://pmc.ncbi.nlm.nih.gov/articles/PMC8714082/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_03_audit_brief.pdf](./case_03_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_03
uv run python case_03/reproduce_audit.py
uv run python case_03/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Simulation error** | `34/48 settings` | Exceeded the 5% false-discovery target in 34 of 48 multivariable repeat-visit settings, though still beating rival tools. |
| **Named species** | `Opposite direction` | A highlighted gut bacterium reported as increased in flare-ups actually decreased in every model checked. |
| **Diagnosis hits** | `40 down to 9` | Changing how multiple comparisons are adjusted cut bowel-disease diagnosis discoveries by more than three-quarters. |

> [!WARNING]
> **What did we find?**
>
> The MaAsLin 2 software genuinely outperformed rival tools on repeated-visit microbiome data and reproduced classic inflammatory bowel disease patterns. However, four concrete claims did not hold up: default false-discovery rates still exceeded the 5% target in most longitudinal simulations, a highlighted bacterial finding pointed in the opposite direction, one validation shuffle test was uninformative, and disease discovery counts shifted sharply under standard modeling alternatives.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Scientists studying the human gut often link bacteria to diseases, diets, or medications while tracking the same volunteers over many months. Because repeated stool samples from one person naturally resemble each other, ordinary statistical tools can report too many false alarms. Mallick and colleagues built **MaAsLin 2** to handle repeated patient visits and multiple traits at once, evaluating it on simulated microbiome datasets and an inflammatory bowel disease study. We applied independent checks without assuming in advance whether each claim would pass.

### What was measured and how

We checked two public datasets from the authors' own files:

- **Simulated benchmark tables:** Three repeated-visit simulation grids (48 to 60 scenarios each) comparing MaAsLin 2 against competing tools on false-discovery rates.
- **Real-world bowel disease study:** **1,576 stool samples** from **124 people** (averaging ~13 visits each) across **5 medical centers**, tracking **87 bacterial species** alongside diagnosis, flare-ups, antibiotics, and age.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Repeated-visit (mixed) model** | A statistical method that recognizes when multiple stool samples come from the same person, rather than treating every sample as an independent stranger. |
| **False discovery rate** | Among all bacterial links a tool flags as "real," the share that are actually false alarms. Scientists typically aim to keep this at or below 5%. |
| **Direction of effect (sign)** | Whether a bacterium becomes more abundant (positive / increase) or less abundant (negative / decrease) during a disease flare-up. |
| **Multiple-comparison adjustment** | When you test hundreds of bacteria and traits at once, random luck creates false hits. Adjusting for multiple tests raises the bar—and combining all traits into one giant pool versus adjusting each trait separately can change how many hits survive. |
| **Label-shuffle test** | A sanity check that randomly scrambles patient labels to erase real biology. A trustworthy tool should produce very few false alarms on scrambled data—as long as the scrambling respects repeated visits from the same person. |
| **Overlap score (0% to 100%)** | How closely two different versions of an analysis agree on the final list of flagged bacteria. 100% means the exact same list; 0% means no overlap. |

### What our audit found

1. **Core strengths genuinely held up.** MaAsLin 2 had far fewer false discoveries than competing tools in repeated-visit simulations, held false alarms at **3.7%** (**22 of 600** tests, versus **313 of 600** or **52%** for a simpler tool without repeated-visit tracking) in a targeted whole-person label-shuffle check, and reproduced known gut-bacteria shifts during flare-ups.
2. **Default settings still exceeded the 5% false-discovery goal in most simulations.** Even while beating competitors, the default setting exceeded 5% in **34 of 48 multivariable repeated-visit settings** (**70.8%**, averaging **8.0%**, up to **25%**) and **45 of 60** (**75%**) to **48 of 60** (**80%**) single-variable settings (averaging **13% to 18%**).
3. **A highlighted bacterial discovery pointed in the opposite direction.** The paper singled out *Bacteroides ovatus* as significantly *increased* during flare-ups, yet in every model we ran—and in the authors' own saved reference output—it **decreased** during flare-ups and appeared in far fewer flare-up samples.
4. **Disease-linked bacteria counts changed sharply under reasonable alternatives.** MaAsLin 2 pools all traits into one multiple-comparison adjustment; adjusting diagnosis separately cut flagged species from **40 down to 9** (and from **22 down to 6** when hospital site was modeled directly), while an alternative scaling dropped diagnosis-plus-flare-up overlap to **42%**.

> [!NOTE]
> **What should I take away?**
>
> MaAsLin 2 is a useful tool that clearly improves on older methods for repeated-visit microbiome studies, and its well-known bowel-disease findings held up.
>
> However, users should not assume its default setting strictly holds false discoveries below 5% in repeated-visit data, and four specific claims in the paper—including the direction of a highlighted bacterial finding—did not hold up under independent verification.
>
> Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Mallick et al.* (*PLOS Computational Biology*, 2021), which introduced MaAsLin 2, one of the most widely used multivariable association tools in microbiome research. The study was audited directly against the authors' public package outputs and supplementary longitudinal simulation tables. *Scope disclosure:* all public inflammatory bowel disease taxonomy and metadata tables, reference R outputs, and the three supplementary longitudinal simulation grids were available and audited offline.

### 1. Clinical and scientific question
Population-scale meta-omics studies frequently combine repeated longitudinal sampling across multiple recruitment sites with correlated host covariates (diagnosis, dysbiosis, antibiotics, age). Mallick et al. claimed that MaAsLin 2's default log-transformed linear mixed model controls false discoveries at nominal 0.05 levels while preserving power, and demonstrated its utility by discovering both canonical and novel inflammatory bowel disease associations in a cohort of 1,576 samples from 124 subjects across 5 clinical sites.

### 2. What held up
- **Clear comparative advantage over zero-inflated and compound-Poisson rivals:** Across all three author-supplied longitudinal simulation grids, MaAsLin 2's default model substantially outperforms zero-inflated beta and compound-Poisson rivals in false discovery rate (in the multivariable grid: mean FDR 0.080 across 48 default-model settings vs. 0.556 across 25 zero-inflated beta settings and 0.628 across 40 compound-Poisson settings; Welch p = 1.04 × 10⁻⁸ comparing the default model against zero-inflated beta only, with unequal grid coverage; see Figure 1).
- **Subject-block shuffle check favors mixed-effects modeling:** When time-invariant diagnosis labels are permuted at the subject level across the 124 subjects (where median within-subject correlation is high, intraclass correlation 0.651, design effect 8.63), the random-intercept mixed model yields **22/600** (**3.7%**) nominal rejections whereas naive ordinary least squares without subject random effects inflates to **313/600** (**52.2%**). Because this check spans 15 species × 20 permutations × 2 diagnosis contrasts, it supports a limited comparative check rather than a general calibration guarantee.
- **Canonical dysbiosis associations and R parity:** Our nested site-plus-subject mixed-model implementation reproduces the authors' R reference output coefficients at Pearson **r = 0.999986** (207 matched contrasts) and cleanly recovers canonical Crohn's dysbiosis shifts (*Faecalibacterium prausnitzii* depleted, β = −5.431; *Escherichia coli* enriched, β = +2.361).

### 3. What weakens the headline claim
- **Default longitudinal FDR systematically exceeds 0.05:** In the authors' multivariable longitudinal benchmark (48 settings), the default model exceeds the nominal 0.05 target in **34 of 48 settings** (**70.8%**, mean **0.080**, one-sided p = 0.00024, reaching **0.238** at 200 subjects and large effect size). In the two univariate longitudinal grids (60 settings each), mean FDR reaches **0.180** (**45 of 60** settings > 0.05; max 0.580) and **0.132** (**48 of 60** > 0.05; max 0.408). By contrast, centered log-ratio scaling stays below 0.05 mean FDR across all three grids (0.044–0.050).
- **Inverted sign on the highlighted *Bacteroides ovatus* finding:** The manuscript highlights a significant *increase* in *B. ovatus* in ulcerative colitis and Crohn's disease dysbiosis. In fact, *B. ovatus* is **strongly negative** in every model tested—default nested site-plus-subject mixed model (Crohn's β = −2.885, q = 8.0 × 10⁻¹⁷; ulcerative colitis β = −1.811, q = 1.9 × 10⁻⁴), centered log-ratio mixed model (−1.203 and −0.756), subject-only mixed model (−2.885 and −1.811), and the authors' own R reference output (−0.0228 and −0.0399)—matching raw prevalence drops from 91% to 46% in Crohn's dysbiosis and from 91% to 57% in ulcerative colitis dysbiosis.
- **Non-diagnostic unrestricted row-permutation check:** The paper's supplementary permutation check scrambles metadata rows freely across samples, which destroys within-subject correlation so thoroughly that even naive regression passes at 4.5% false-positive rate. Only subject-block permutation diagnoses repeated-measures inflation.
- **Sharp discovery sensitivity to pooled multiple-testing adjustment and normalization:** Because MaAsLin 2 pools all covariates into one Benjamini–Hochberg family, switching to diagnosis-only adjustment cuts default diagnosis hits from **40 to 9** (and from **22 to 6** when modeling recruitment site as a fixed effect with collection order). Switching from default total-sum log scaling to centered log-ratio scaling yields a diagnosis-plus-dysbiosis feature–term Jaccard overlap of only **0.424** (see Figure 2).

### 4. Clinical and editorial implications
For biomedical researchers using MaAsLin 2, the tool remains a practical improvement over naive regression or unstable zero-inflated models, but users should be aware that its default setting does not strictly hold FDR ≤ 0.05 in longitudinal settings and that pooled multiple-testing adjustment across heterogeneous covariates can inflate diagnosis hit counts. For editors, the *B. ovatus* sign reversal warrants a published erratum or correction.

### 5. What evidence would resolve the uncertainty
Publishing a formal correction for the *B. ovatus* direction of effect, documenting the pooled vs. per-covariate multiple-testing behavior explicitly for users, and clarifying that compositional centered log-ratio scaling (rather than default total-sum log scaling) achieved < 0.05 mean FDR in longitudinal simulation grids would resolve the four identified fragilities.

### Figure 1 · Plain-English Summary: MaAsLin 2 Beats Rival Tools Yet Exceeds the 0.05 Target

![Figure 1 · Plain-English Summary: MaAsLin 2 Beats Rival Tools Yet Exceeds the 0.05 Target](./figures/fig1_layer1_plain_english.png)

*MaAsLin 2's default longitudinal model has much lower false discovery rate (0.080 across 48 multivariable settings) than zero-inflated beta (0.556 across 25 settings) and compound-Poisson rivals (0.628 across 40 settings), yet still exceeds the nominal 0.05 target in 34 of 48 multivariable settings (70.8%) and 45–48 of 60 univariate settings (mean 0.132–0.180).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because MaAsLin 2's core mixed-effects advantages over rival longitudinal models and naive regression—along with canonical bowel-disease dysbiosis associations—genuinely hold on the original data, while four specific quantitative claims (nominal 0.05 longitudinal FDR control, the *B. ovatus* increase, row-permutation diagnosticity, and discovery stability) do not survive direct verification.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_03/reproduce_audit.py` (`audit_metrics.json`) directly on `biobakery/Maaslin2` and the authors' published SparseDOSSA longitudinal simulation tables (see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Analyses

| Check / Benchmark | Published Claim | Reconstructed Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Canonical HMP2 Dysbiosis** | *F. prausnitzii* ↓, *E. coli* ↑ | *F. prausnitzii* β = −5.431; *E. coli* +2.361 | Matches R `expected_results_run1` (r = 0.999986) | Holds |
| **SparseDOSSA `s010` Multivariable** | Controls FDR at 0.05 | `LM.TSS.LOG` mean **0.0800** (34/48 > 0.05; max 0.2534) | `ZIB` (**0.5564**, 25 cells) & `CPLM` (**0.6276**, 40 cells); `LM.CLR` **0.0473** | Fragile |
| **SparseDOSSA `s008` / `s009` Univariate** | Slight univariate inflation | Mean **0.1798 / 0.1318** (45/60 & 48/60 > 0.05; max 0.5796) | `ZIB` 0.3368 / 0.2457; `LM.CLR` **0.0498 / 0.0438** | Fragile |
| ***B. ovatus* in UC/CD Dysbiosis** | Significant **increase** | M1 **−2.885 (CD) / −1.811 (UC)**; CLR **−1.203 / −0.756** | Author R `expected_results_run1`: **−0.0228 / −0.0399** | Sign flip |
| **HMP2 Multiverse & Pooled BH** | Robust HMP2 discoveries | M1 diagnosis hits: **40 pooled → 9 unpooled** | Site FE: **22 → 6** (Jaccard 0.842); CLR **37 → 11** (Jaccard **0.424**) | Sensitive |
| **Subject-Block Permutations** | Type I error calibrated | LMM **22/600 (0.0367)** vs. naive OLS **313/600 (0.5217)** | Unrestricted row-perm passes naive OLS at **0.0450** (limited check) | Mixed |

### 1. Longitudinal SparseDOSSA Simulation Grids (`s008`, `s009`, `s010`)
- **Question answered:** Does MaAsLin 2's default longitudinal model (`LM.TSS.LOG`) control empirical FDR at the nominal 0.05 threshold across the authors' own published simulation grids?
- **What we checked and found:** Parsing the three BioC JSON supplementary tables (`s008` univariate-1 with 60 `LM.TSS.LOG` cells, `s009` univariate-2 with 60 cells, `s010` multivariable with 48 `LM.TSS.LOG` cells) confirms two simultaneous truths. First, `LM.TSS.LOG` strongly outperforms zero-inflated beta (`ZIB`) and compound-Poisson (`CPLM`) models in `s010`: mean FDR is 0.0800 across 48 default-model cells vs. 0.5564 across 25 `ZIB` cells and 0.6276 across 40 `CPLM` cells (Welch p = 1.039 × 10⁻⁸ compares `LM.TSS.LOG` against `ZIB` only, with unequal grid coverage across methods). Second, `LM.TSS.LOG` systematically exceeds the nominal 0.05 target: **34 of 48** (**70.8%**) `s010` cells exceed 0.05 (one-sided p = 0.00024; reaching **0.2385** at `nSubjects = 200, effectSize = 10`), and **45 of 60** (**75.0%**) to **48 of 60** (**80.0%**) of `s008`–`s009` cells exceed 0.05 (mean **0.1798** and **0.1318**; max **0.5796** and **0.4076**). Notably, `LM.CLR` controls mean FDR below 0.05 across all three grids (0.0498, 0.0438, 0.0473), indicating that the inflation arises from compositional total-sum scaling (`TSS+LOG`) rather than linear mixed modeling itself.

### 2. R Parity Verification and the *Bacteroides ovatus* Sign Reversal
- **Question answered:** Does our nested site+subject REML implementation faithfully match the authors' R package output, and what is the true direction of *Bacteroides ovatus* in IBD dysbiosis?
- **Method and result:** In HMP2 (N = 1,576 complete-case samples across 124 subjects and 5 sites), every subject is strictly nested within a single recruitment site (max = 1 site/subject). Re-running the package's `TSS+AST` test specification with nested site+subject random intercepts matches the authors' shipped `expected_results_run1.tsv` across all 207 matched contrasts at Pearson **r = 0.999986**. In that exact reference file, *B. ovatus* has negative coefficients for both CD dysbiosis (−0.0228) and UC dysbiosis (−0.0399). Under default `TSS+LOG` (`M1`), *B. ovatus* is strongly depleted in CD dysbiosis (**β = −2.8847**, p = 7.95 × 10⁻¹⁹) and UC dysbiosis (**β = −1.8112**, p = 1.71 × 10⁻⁵), and remains negative under `CLR` (−1.2033 / −0.7558) and subject-only LMM (−2.8847 / −1.8112). Raw prevalence confirms the direction: *B. ovatus* drops from **90.8%** in non-dysbiotic CD to **45.5%** in dysbiotic CD, and from **90.7%** to **56.9%** in UC. The manuscript prose stating an increase is inverted.

### 3. Pooled Benjamini–Hochberg Adjustment and HMP2 Multiverse Sensitivity
- **Question answered:** How stable are the HMP2 inflammatory bowel disease discoveries across alternative multiple-testing scopes, random-effect structures, and normalizations?
- **Functional mechanism:** At `fit.R` line 334, MaAsLin 2 applies `p.adjust(paras$pval, method = correction)` once across all fixed-effect coefficients pooled together (605 finite tests in `M1`). Because strongly significant dysbiosis contrasts populate the top of the pooled p-value ranking, they pull down the BH-adjusted q-values of weaker diagnosis contrasts. Separating BH adjustment to diagnosis contrasts alone (174 tests) cuts `M1` diagnosis hits (q ≤ 0.25) from **40 down to 9**. Modeling recruitment site as a fixed effect and adding collection index (`M6`) drops pooled diagnosis hits from **40 to 22** (unpooled **6**, diagnosis+dysbiosis feature–term Jaccard vs. M1 = **0.8418**). Omitting the site random intercept (`M1_subjonly`) raises pooled diagnosis hits to **51** (unpooled **28**, Jaccard = **0.9063**), while global pseudocount (`M8`) yields **39** pooled / **10** unpooled hits (Jaccard = **0.9176**). Switching normalization from `TSS+LOG` to `CLR` (`M11`) yields **37** pooled / **11** unpooled diagnosis hits and substantially reshuffles the discovered diagnosis+dysbiosis feature–term pairs (Jaccard = **0.4239**). Collapsing to 124 subject-level means (`SubjMean_OLS_N124`) yields **0** diagnosis hits.

### 4. Exact-REML ICC and Permutation Negative Controls
- **Question answered:** How strong is within-subject clustering in HMP2, and which permutation schemes actually test repeated-measures calibration?
- **Result:** Across the 87 filtered species in 124 subjects (mean **12.71** visits/subject), median intraclass correlation is **0.6513** (range 0.0636–0.8858), yielding a design effect of **8.63**. Across 600 dependent diagnosis tests per scheme (15 prevalence-stratified species × 20 permutations × 2 diagnosis contrasts): (1) **unrestricted row permutation** (matching paper Fig. S13) destroys repeated-measures structure so both RI-LMM (0.0500) and naive OLS (0.0450) appear calibrated; (2) **subject-block permutation** (preserving subject clustering for time-invariant diagnosis) cleanly separates RI-LMM (**22/600**, **0.0367**) from severely inflated naive OLS (**313/600**, **0.5217**); and (3) **within-subject permutation** (shuffling time-varying dysbiosis/antibiotics within subjects) leaves real diagnosis effects intact (0.1667 LMM, 0.6717 OLS). Because the permutation check evaluates 15 species × 20 draws × 2 contrasts, it serves as a targeted comparative check rather than a general calibration guarantee.

### Figure 2 · B. ovatus Sign Reversal & HMP2 Diagnosis Discovery Sensitivity

![Figure 2 · B. ovatus Sign Reversal & HMP2 Diagnosis Discovery Sensitivity](./figures/fig2_layer2_bovatus_and_multiverse.png)

*Left: B. ovatus (described in text as increased in UC/CD dysbiosis) is negative across every model including the authors' own R expected_results_run1. Right: Under the nested site+subject LMM, HMP2 diagnosis hits drop sharply from pooled to unpooled BH across M1 (40 → 9), M6 site fixed effects (22 → 6), M8 global pseudocount (39 → 10), and M11 CLR normalization (37 → 11).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_03/reproduce_audit.py` against `data/case_03/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (232 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Mallick et al., *PLOS Computational Biology* (2021), DOI `10.1371/journal.pcbi.1009442`, PMCID `PMC8714082`.
- **Deposited code & data:** `biobakery/Maaslin2` (`inst/extdata/HMP2_metadata.tsv`, `HMP2_taxonomy.tsv`, `tests/testthat/expected_results_run1.tsv`, `R/fit.R`) and supplementary BioC JSON tables `8_pcbi.1009442.s008.xlsx.bioc.json`, `9_pcbi.1009442.s009.xlsx.bioc.json`, and `10_pcbi.1009442.s010.xlsx.bioc.json`.

### 2. Model Specifications & Fit Diagnostics
- **Nested REML LMM (`_fit_lmm`):** `statsmodels.formula.api.mixedlm` with `groups=site`, `re_formula='1'`, `vc_formula={'subject': '0 + C(subject)'}` (`k_re=1, k_vc=1`), deterministic optimizer fallback `lbfgs → powell → nm`. For each feature, the loop ranks candidate fits by `(converged and n_bad_p == 0, -n_bad_p, converged)` and retains the best fit—so a nonconverged fit can still be retained when no optimizer converges cleanly—and excludes rows with missing/nonfinite p-values from the Benjamini–Hochberg family denominator (`qval = NaN`, matching R `p.adjust`). All metrics and figures are reconciled to the deterministic single-threaded active environment (Python 3.11.11, NumPy 2.4.6, SciPy 1.16.0, statsmodels 0.15.0; no isolated library cause assumed for prior-environment differences).
- **Per-specification diagnostics (87 filtered species, prevalence > 10%):** `M1` converged 86/87 (1 nonconverged, 11 Powell fallbacks, 29 boundary/singular, 4 missing-p rows excluded from pooled BH denom 605); `M1_subjonly` converged 87/87 (0 fallbacks, 0 missing-p, denom 609); `M4` converged 87/87 (6 Powell fallbacks, 36 boundary/singular, 9 missing-p rows, pooled denom 339 / diag denom 170); `M6` converged 87/87 (0 fallbacks, 0 missing-p, denom 1,044); `M8` converged 87/87 (9 Powell fallbacks, 34 boundary/singular, 6 missing-p rows, denom 603); `M11` (`CLR`) converged 86/87 (1 nonconverged, 8 Powell fallbacks, 43 boundary/singular, 4 missing-p rows, denom 605); `R1` (`TSS+AST`, unstandardized) converged 86/87 (7 Powell fallbacks, 12 missing-p rows, denom 597).
- **Permutation RNG (`np.random.default_rng(123)`):** Exact-REML vectorized RI-LMM across 15 prevalence-stratified species × 20 permutations × 2 diagnosis contrasts (600 dependent tests per scheme; a targeted comparative check, not a general calibration guarantee).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_03
uv run --frozen python case_03/reproduce_audit.py
uv run --frozen python case_03/make_figures.py
```

### Table 3.1 · Cohort & Benchmark Accounting

| Dataset / Grid | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| SparseDOSSA `s008` / `s009` / `s010` | `supplements/*.bioc.json` | 60 / 60 / 48 `LM.TSS.LOG` cells | Longitudinal FDR & sensitivity audit |
| HMP2 IBDMDB complete cases | `HMP2_metadata.tsv`, `HMP2_taxonomy.tsv` | 1,576 samples; 124 people; 5 sites; 87 species | R parity, *B. ovatus* check, multiverse & BH |
| HMP2 subject-level means | Aggregated HMP2 | 124 unique people (mean 12.71 visits/person) | Cross-sectional OLS sensitivity (`SubjMean_OLS`) |
| HMP2 permutation controls | Synthetic shuffles (`default_rng(123)`) | 600 diagnosis tests per scheme (3 schemes) | RI-LMM vs. naive OLS Type I error calibration |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| `s010` multivariable `LM.TSS.LOG` FDR | `sim_s010_multiv_lmt_fdr_mean` | 0.080039 | 70.83% > 0.05 (p = 0.000240); max 0.253427; `n200_e10` = 0.238470 |
| `s010` comparators (`ZIB` / `CPLM` / `LM.CLR`) | `sim_s010_multiv_zib_fdr_mean` | 0.556410 | ZIB (25 cells) vs. `LM.TSS.LOG` (48 cells) Welch p = 1.039e-08; `CPLM` = 0.627571 (40 cells); `LM.CLR` = 0.047293 |
| `s008` / `s009` univariate `LM.TSS.LOG` FDR | `sim_s008_univ1_lmt_fdr_mean` / `sim_s009_univ2_lmt_fdr_mean` | 0.179750 / 0.131771 | 75.0% / 80.0% > 0.05; max 0.579577 / 0.407610 |
| R `expected_results_run1` parity | `r1_coef_r` | 0.999986 | N = 207 matched contrasts; *B. ovatus* `bov_r1_cd` = −0.022754, `bov_r1_uc` = −0.039862 |
| *B. ovatus* M1 CD / UC dysbiosis | `hmp2_bovatus_m1_cd_beta` / `hmp2_bovatus_m1_uc_beta` | −2.884685 / −1.811181 | CD p = 7.95e-19, UC p = 1.71e-05; CLR −1.203257 / −0.755819 |
| Canonical *F. prausnitzii* / *E. coli* CD | `hmp2_fprau_dysb_cd_beta` / `hmp2_ecoli_dysb_cd_beta` | −5.431357 / +2.361263 | Both replicate cleanly (p = 3.02e-80 and 2.44e-08) |
| M1 diagnosis hits (pooled → unpooled BH) | `mv_m1_diag_pool_q25` / `mv_m1_diag_unp_q25` | 40 → 9 | Pooled denom 605 vs. diagnosis denom 174; `M1_subjonly` 51 → 28 |
| M6 (site FE), M8 (global PC) & M11 (CLR) | `mv_m6_diag_pool_q25` / `mv_m11_jaccard_vs_m1` | 22 / 0.423868 | M6 unpooled = 6 (Jaccard 0.841808); M8 = 39 pooled / 10 unpooled (Jaccard 0.917582); M11 = 37 pooled / 11 unpooled (all q≤0.25 = 238, denom 605) |
| HMP2 median ICC & design effect | `med_icc` / `deff` | 0.651340 / 8.626985 | Range 0.063586–0.885820 across 87 species (mean 12.71 visits/subject) |
| Subject-block permutation FPR (LMM vs. OLS) | `perm_subject_block_lmm_diag_fpr` / `perm_subject_block_ols_diag_fpr` | 0.036667 / 0.521667 | 600 tests; unrestricted row-perm LMM 0.050000 vs. OLS 0.045000 |
