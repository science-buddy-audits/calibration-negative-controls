# Analysis of compositions of microbiomes with bias correction

**Independent Audit Brief · `CASE_05`** — **Verdict: Headline Conclusion Holds**

*Core bias-reduction, false-discovery control, and archived runtime speed claims for the bias-corrected microbiome composition method (ANCOM-BC) replicated across archived benchmarks and a fresh Python reimplementation, with an expected 62.4% FDR boundary failure at 60% unidirectional shifts.*

- **Paper:** Lin & Peddada, Nature Communications (2020) · Negative Control
- **DOI:** [10.1038/s41467-020-17041-7](https://doi.org/10.1038/s41467-020-17041-7)
- **Full Text:** [PMC7360769](https://pmc.ncbi.nlm.nih.gov/articles/PMC7360769/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_05_audit_brief.pdf](./case_05_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_05
uv run python case_05/reproduce_audit.py
uv run python case_05/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Bias reduction** | `Over 1,000x lower` | Overall residual variance across 60 samples dropped from 0.178 under standard scaling to 0.00013. |
| **False discoveries** | `0.5% to 5.0%` | Stayed at or below 5% across 600 Poisson-Gamma and 600 soil runs while rivals hit 23% to 46%. |
| **Archived speed** | `414x faster` | Authors' archived 1,000-microbe timings report 0.51 min vs. 210.7 min for ANCOM (not re-timed locally). |

> [!TIP]
> **What did we find?**
>
> The primary methodological claims for Lin & Peddada's bias-corrected microbiome composition method (ANCOM-BC) held up under archived-benchmark verification and 40 fresh from-scratch Python stress-test runs. The method sharply reduced sampling-fraction residual variance, kept false discoveries at or below 5% with high detection power across 600 Poisson-Gamma and 600 soil runs while competing tools inflated, and showed a 414-fold speedup in the authors' archived runtime table, while breaking down as expected (62.4% false-discovery rate) when 60% of microbes shifted in the same direction.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When scientists sequence gut bacteria from stool, the machine reads only a tiny, unknown fraction of total bacteria. If that sampling fraction differs across groups, simple percentage comparisons can make unchanged bacteria look shrunken and trigger false alarms. Lin and Peddada developed a bias-corrected microbiome composition method (**ANCOM-BC**, *Analysis of Compositions of Microbiomes with Bias Correction*) to estimate and subtract that hidden distortion before testing group differences.

### What was measured and how

We checked both the authors' archived benchmark tables and our independent from-scratch Python reimplementation:

- **Bias-reduction & archived simulations:** **60** normalization samples, **600** Poisson-Gamma simulation runs, and **600** real soil-template runs comparing ANCOM-BC against rival tools.
- **Fresh stress tests, archived speed & gut data:** **40** fresh synthetic runs (4 scenarios × 10 runs, 300 microbes, 60 samples); the authors' **archived** 1,000-microbe timing table (not re-timed locally); and Global Gut data covering **213 mixed-age Malawi/Venezuela records** (including **74 aged two or younger** overlapping the **124-infant** US/Malawi/Venezuela analysis).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Sampling fraction** | The tiny, unknown share of a person's actual gut microbes that gets captured in a sequencing run. Differences in this fraction across groups distort simple percentages. |
| **False discovery rate (FDR)** | Among all microbes a tool flags as different between groups, the percentage that are actually false alarms. Researchers generally aim for 5% or lower. |
| **Detection power** | Among all microbes that truly differ between groups, the percentage the tool successfully catches. |
| **Independent reimplementation** | Rewriting the mathematical recipe from scratch in a separate computer program and testing it on fresh data to confirm the method works as claimed, not just in the authors' saved files. |
| **Majority-unchanged assumption** | To tell real bacterial changes apart from a global sampling shift, the method assumes that more than half of the microbes are not all moving in the exact same direction at once. |

### What our audit found

1. **Sampling-fraction distortion was sharply reduced.** Across **60** normalization samples, ANCOM-BC cut overall residual variance to **0.00013** (group-mean gap **0.0035**) vs. **0.178** (gap **0.837**) under percentage scaling—over a thousand-fold variance reduction.
2. **False discoveries stayed ≤ 5% while rivals inflated.** Across **600** Poisson-Gamma runs, ANCOM-BC held false discoveries to **0.5%** (strict cutoff, **81%** power) and **5.0%** (standard cutoff, **85%** power), vs. **23%–46%** for rivals. Across **600** soil runs, it held **0.5%** (**85%** power) vs. **28%** for a rival.
3. **Our 40 fresh Python runs held up until the 60% boundary.** False discoveries stayed below **0.5%** at baseline and with correlated microbes, and **2.6%** when **40%** of microbes rose together—jumping to **62.4%** only at an extreme **60%** upward shift.
4. **Archived speed and gut checks replicated with caveats.** Archived timings confirmed a **414-fold speedup** at 1,000 microbes (0.51 min vs. 210.7 min; not re-timed locally). In Global Gut (**213 mixed-age Malawi/Venezuela records**, including **74 aged two or younger** also in the **124-infant** analysis), five shuffled-label runs with simplified normalization dropped separation from **11.5% to 0.4%** (limited reassurance, not ruling out leakage). Headline infant phylum shifts replicated; one secondary *Bacteroidetes*/*Firmicutes* ratio weakened after adjusting for age, sex, sequencing depth, and a sequencing-run indicator (84 twin flags were counted only, not adjusted).

> [!NOTE]
> **What should I take away?**
>
> ANCOM-BC sharply reduces sampling-fraction distortion, keeps false discoveries ≤ 5% across 600 Poisson-Gamma and 600 soil runs, and shows a 414-fold speedup in archived timings whenever fewer than half of microbes shift in one direction; at 60% all-up shifts, false discoveries rise to **62.4%**. Verdict: **Holds**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Lin & Peddada* (*Nature Communications*, 2020, PMC7360769), which introduced a bias-corrected microbiome composition method—**ANCOM-BC** (*Analysis of Compositions of Microbiomes with Bias Correction*)—for differential abundance testing of count data. We verified the authors' archived benchmark outputs offline and built an independent from-scratch Python reimplementation of the expectation–maximization (EM) bias estimator. *Scope disclosure:* archived normalization (N = 60), simulation (600 Poisson-Gamma + 600 soil runs), runtime, and Global Gut files were audited offline; the 414× speedup comes strictly from archived timings rather than a fresh local timing benchmark.

### 1. Clinical and scientific question
Sequencing-based microbiome studies observe only an unknown sample-specific fraction of absolute microbial load. When average sampling fractions differ across clinical groups, standard relative-abundance normalizations (such as total-sum scaling, TSS) induce systematic compositional bias and severe false-discovery inflation. Lin & Peddada proposed an explicit bias-estimation step via an EM mixture model to recover unbiased log-fold changes with nominal false-discovery rate (FDR) control and scalable runtime.

### 2. What held up
- **Sampling-fraction bias reduction (Fig. 3, N = 60 samples):** Across the 60-sample large-variability normalization benchmark, ANCOM-BC reduces overall residual variance to **0.000128** (group-mean separation **0.0035**) versus **0.178208** (group-mean separation **0.8372**) for standard TSS.
- **FDR control and high power across archived simulations (600 Poisson-Gamma + 600 soil runs):** Across **600** Poisson-Gamma large-variability runs, ANCOM-BC achieves mean FDR **0.0053** (power **80.5%**) under Bonferroni and **0.0496** (power **85.3%**) under matched Benjamini–Hochberg, whereas edgeR reaches **0.2263** and ZIG reaches **0.4602** (see Figure 1). Across **600** real-template Global Patterns soil runs, ANCOM-BC maintains FDR **0.0051** (power **85.1%**) versus **0.2750** for DESeq2.
- **Independent Python reimplementation (40 fresh runs):** A standalone Python reimplementation (m = 300 taxa, n = 30/group, 4 scenarios × 10 replicates = 40 runs) confirms tight FDR control at baseline 15% DA (**0.0043**), under inter-taxon equicorrelation ρ = 0.5 (**0.0022**), and under 40% unidirectional all-up shifts (**0.0265**).
- **Archived 414× CPU speedup and Global Gut checks:** The authors' archived 1,000-taxa CPU timing table reports **0.509 min** for ANCOM-BC versus **210.745 min** for original ANCOM (**414.1×** faster; archived timings only). In Global Gut (**213 mixed-age Malawi/Venezuela records**, including **74 aged two or younger** overlapping the 124-infant analysis), five shuffled-label runs with simplified normalization drop log-shifted NMDS separation from **0.1149** to **0.0039**, providing limited reassurance rather than ruling out supervised leakage. Infant Malawi–US phylum log-fold changes (n = 97) correlate with archived results at **r = 0.982**, and a separate library-normalized log-abundance regression for *Verrucomicrobia* adjusting for country, log-age, and sex (HC3 SEs, no family clustering) confirms depletion (**β = −3.615**, p = 9.15 × 10⁻⁸).

### 3. Bounded caveats and expected operating boundaries
- **Majority-null identifiability boundary (62.4% FDR):** Pushing unidirectional all-up differential abundance to **60%** of taxa causes empirical FDR to spike to **0.6240** (62.4%) in our fresh stress test—an expected mathematical boundary whenever >50% of taxa shift in the same direction.
- **Secondary infant *Bacteroidetes*/*Firmicutes* ratio (n = 124 infants, 84 twin flags counted only):** Within the three-country infant stratum (n = 124, overlapping 74 records from the 213-record Malawi/Venezuela set, with strong cross-country age imbalance, Kruskal–Wallis p = 4.48 × 10⁻⁵), HC3 OLS ratio regressions adjusting for **log-age, sex, log library size, and a modal-run indicator** (without family/twin clustering; 84 twin flags are counted only, not adjusted) attenuate the secondary B/F ratio contrasts (Venezuela–US +1.583 → −0.329, p = 0.574; Malawi–US +1.168 → +0.694, p = 0.243). Family/twin dependence remains unresolved.

### 4. Clinical and editorial implications
For microbiome researchers and editors, ANCOM-BC is a well-calibrated, computationally efficient default for differential abundance analysis whenever fewer than half of tested taxa shift unidirectionally. Users should still adjust observational models for host covariates and family/cluster dependence.

### 5. What additional evidence would extend the evaluation
Fresh local runtime benchmarking across modern R/Bioconductor versions and evaluation of longitudinal mixed-effects extensions (ANCOM-BC2) lie outside the scope of this 2020 paper.

### Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Across 600 Poisson-Gamma and 600 Soil Runs

![Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Across 600 Poisson-Gamma and 600 Soil Runs](./figures/fig1_layer1_plain_english.png)

*Across 600 archived Poisson-Gamma runs and 600 archived Global Patterns soil runs (600 each; plotted on the full 0–1 probability scale), ANCOM-BC keeps mean FDR at 0.005–0.050 (80.5%–85.3% power), whereas edgeR (0.226), DESeq2 (0.275), and ZIG (0.460) inflate false discoveries well above the 0.05 target.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the primary methodological claims—substantial sampling-fraction variance reduction (N = 60), ≤5% FDR control with >80% power across 600 Poisson-Gamma and 600 soil runs, and a 414× archived CPU speedup—replicate alongside 40 fresh Python stress-test runs, with the expected breakdown (**62.4% FDR**) confined to the 60% unidirectional-shift boundary.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_05/reproduce_audit.py` (`audit_metrics.json`) using `FrederickHuangLin/ANCOM-BC-Code-Archive` plus our standalone Python `ancom_bc_py` reimplementation (see Figure 2).

### Table 2.1 · Summary of Archived Benchmarks and Independent Stress Tests

| Benchmark / Stress Test | Design & Denominator | ANCOM-BC Result | Comparator / Control | Status |
| --- | --- | --- | --- | --- |
| **Sampling-Fraction Bias (Fig. 3)** | 60 normalization samples (archived) | Overall resid. var **0.000128** (group-mean gap **0.0035**) | TSS overall var **0.178208** (group-mean gap **0.8372**) | Holds |
| **Poisson-Gamma Sim (Fig. 4)** | 600 archived runs (large variability) | Bonf FDR **0.0053** (pwr **0.805**); BH **0.0496** (**0.853**) | `edgeR` FDR **0.2263**; `ZIG` **0.4602** | Holds |
| **Global Patterns Soil Sim** | 600 archived real-template runs | FDR **0.0051** (power **0.8507**) | `DESeq2` FDR **0.2750** | Holds |
| **1,000-Taxa CPU Runtime** | Archived timing table only | **0.509 min** (archived) | ANCOM **210.745 min** (**414.1×** faster, archived) | Holds |
| **Fresh Python Stress Tests** | 40 runs (4 scenarios × 10 reps; m = 300, N = 60) | Base **0.0043**; ρ = 0.5 **0.0022**; Asym 40% **0.0265** | Asym 60% boundary: FDR **0.6240** (62.4%, expected) | Holds |
| **Global Gut NMDS & Infants** | 213 mixed-age MA/VEN (74 age ≤ 2); 124 infants (84 twin flags) | LFC r = 0.9820; *Verrucomicrobia* β = −3.615, p = 9.15 × 10⁻⁸ | 5 shuffled-label runs: **0.1149** vs. **0.0039** (limited reassurance) | Holds (bounded) |

### 1. Sampling-Fraction Bias and Archived Simulation Benchmarks
- **Question answered:** Does ANCOM-BC sharply reduce group-level sampling-fraction distortion and maintain ≤ 5% FDR across the authors' archived normalization, Poisson-Gamma, and soil-template benchmarks?
- **Method and result:** Recomputing directly from `norm_large.csv` (**60 normalization samples**) confirms that ANCOM-BC reduces overall sample residual variance across all 60 observations by >1,300-fold relative to TSS (**0.000128** vs. **0.178208**) and shrinks the absolute group-mean separation (**0.0035** vs. **0.8372**). Across **600** archived large-variability Poisson-Gamma runs, ANCOM-BC holds mean empirical FDR to **0.0053** under Bonferroni (power 0.8052) and **0.0496** under matched BH (power 0.8532), whereas `edgeR` inflates to **0.2263** and `ZIG` to **0.4602**. On **600** archived Global Patterns soil-template runs, ANCOM-BC yields FDR **0.0051** (power 0.8507) versus **0.2750** for `DESeq2`. The authors' archived runtime table (`run_time_sum.csv`, not freshly benchmarked locally) reports **0.5089 min** at 1,000 taxa versus **210.745 min** for ANCOM (**414.1×** speedup).

### 2. Independent From-Scratch Python Stress Tests (40 Fresh Runs)
- **Question answered:** Does the ANCOM-BC EM bias-correction algorithm maintain FDR control outside the authors' R codebase under correlated taxa and unidirectional asymmetric shifts?
- **Method and result:** We implemented the full ANCOM-BC iterative log-linear + 3-component Gaussian mixture EM bias estimator in standalone Python (`ancom_bc_py`) and ran **40 fresh synthetic runs** across 4 regimes (m = 300 taxa, n₁ = n₂ = 30, true log sampling-fraction shift 1.5, 10 replicates each, Bonferroni α = 0.05): (1) **Baseline 15% balanced DA** (`seed=101`): FDR **0.0043**; (2) **Equicorrelated taxa ρ = 0.5** (`seed=102`): FDR **0.0022**; (3) **40% unidirectional all-up DA** (`seed=103`): FDR **0.0265**; and (4) **60% unidirectional all-up DA** (`seed=104`): FDR **0.6240** (62.4%). The first three regimes confirm tight calibration under correlation and strong asymmetry, while the 60% regime empirically maps the expected identifiability breakdown when the majority of taxa shift in one direction.

### 3. Global Gut NMDS Shuffled-Label Check and Distinct Infant Regression Models
- **Question answered:** How does simplified normalization behave under shuffled country labels, and how do the two separate infant regression specifications behave under covariate adjustment?
- **NMDS shuffled-label check (213 mixed-age Malawi/Venezuela records):** Archived scaled NMDS between-to-total sum of squares (BSS/TSS) is **0.2972** for ANCOM-BC vs. **0.2019** for TSS. Notably, these **213 mixed-age Malawi/Venezuela records include 74 aged two or younger** overlapping the 124-infant analysis. Using simplified log-shift normalization (`_fast_abc_norm`) and 5 shuffled-label permutations on Bray–Curtis NMDS, real labels yield BSS/TSS = **0.1149** versus **0.0039** under shuffled labels. Because this check uses only 5 permutations and simplified normalization, it provides **limited reassurance** against supervised label leakage rather than ruling leakage out.
- **Infant phylum DA & separate *Verrucomicrobia* model (n = 97 MA vs. US, age ≤ 2):** Re-running `ancom_bc_py` on Malawi vs. US infants matches archived phylum log-fold changes at **r = 0.9820**. In a **separate HC3 OLS regression** of library-normalized log abundance (`log(count + 1) - log(library size)`) on **country, log-age, and sex** (without a modal-run indicator and without family/twin clustering), *Verrucomicrobia* remains strongly depleted in Malawi (**β = −3.615**, p = 9.15 × 10⁻⁸).
- **Secondary infant B/F ratio regressions (n = 124 across US/MA/VEN; 84 twin flags counted only):** The 124-infant stratum exhibits strong cross-country age imbalance (Kruskal–Wallis p = 4.48 × 10⁻⁵) and US age-to-B/F correlation (Spearman ρ = 0.656). The **84 twin flags are counted only and are not adjusted in the regression**; family/twin dependence remains unresolved. Separate pairwise HC3 OLS regressions of `log(B/F)` adjusting for **log-age (`log(age + 0.05)`), sex, log library size, and a modal-run indicator** attenuate both contrasts (VEN–US: +1.583 → −0.329, p = 0.574, n = 77; MA–US: +1.168 → +0.694, p = 0.243, n = 97).

### Figure 2 · 40 Fresh Python Stress-Test Runs & Fig. 3 Overall Residual Variance (N = 60)

![Figure 2 · 40 Fresh Python Stress-Test Runs & Fig. 3 Overall Residual Variance (N = 60)](./figures/fig2_layer2_stress_and_bias.png)

*Left: 40 fresh Python reimplementation runs (4 scenarios × 10 runs, plotted on the 0–1 scale) confirm low FDR under nominal, correlated (ρ=0.5), and 40% all-up shifts, with an expected 62.4% (0.6240) FDR breakdown at 60% all-up shift. Right: Overall sample residual variance across all 60 observations in Fig. 3 drops from 0.178208 (TSS) to 0.000128 (ANCOM-BC), distinct from the group-mean separation gap (0.837224 vs. 0.003483).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_05/reproduce_audit.py` against `data/case_05/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (41 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Lin & Peddada, *Nature Communications* (2020), DOI `10.1038/s41467-020-17041-7`, PMCID `PMC7360769`.
- **Deposited archive:** `FrederickHuangLin/ANCOM-BC-Code-Archive` (`data/sim_norm/norm_large.csv` [60 samples], `data/sim_poi_gam/large/*.csv` [600 runs], `data/sim_soil/*.csv` [600 runs], `data/sim_additional/run_time_sum.csv` [archived timings only], and `data/global_gut/*`).

### 2. Model Specifications & Seeds
- **Standalone EM estimator (`ancom_bc_py`):** Filters taxa (`zero_cut=0.90` or 0.95) and samples (`lib_cut=1000` or 10), detects structural zeros, alternates sample-offset `d` and group-mean `mu` estimation (`tol=1e-5`, `max_iter=100`), estimates inter-group sampling-fraction bias via 3-component Gaussian mixture EM (`pi0=0.75, pi1=0.125, pi2=0.125`), and computes Wald tests with Bonferroni or BH adjustment.
- **Fresh synthetic stress tests (`seeds 101–104`, 40 total runs):** 4 scenarios × 10 replicates each (`m = 300`, `n1 = 30`, `n2 = 30`, `sf_shift = 1.5`, `prop_da = 0.15/0.40/0.60`, `asym_up = 0.5/1.0`, `rho = 0.0/0.5`).
- **NMDS shuffled-label check (n = 213 mixed-age MA/VEN, including 74 aged ≤ 2):** Simplified log-shift normalization (`_fast_abc_norm`) + non-metric MDS (`MDS(metric=False, random_state=42)` real; `default_rng(7)` 5 permutations); provides limited reassurance only.
- **Separate *Verrucomicrobia* OLS (n = 97 MA/US infants):** `log(Verrucomicrobia + 1) - log(lib_size) ~ is_ma + log(age + 0.05) + is_fem`, HC3 heteroskedasticity-robust SEs, no modal-run indicator, no family/twin clustering.
- **Pairwise B/F ratio OLS (n = 77 VEN/US; n = 97 MA/US within n = 124 infants):** `log(B/F) ~ is_g1 + log(age + 0.05) + is_fem + log(lib_size) + modal_run`, HC3 SEs; 84 twin flags are counted only, not adjusted, leaving family/twin dependence unresolved.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_05
uv run --frozen python case_05/reproduce_audit.py
uv run --frozen python case_05/make_figures.py
```

### Table 3.1 · Cohort & Benchmark Accounting

| Benchmark / Dataset | Source | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| Normalization benchmark (Fig. 3) | `sim_norm/norm_large.csv` | 60 samples (archived) | Overall residual variance & group-mean gap |
| Poisson-Gamma & Soil sims | `sim_poi_gam/large/`, `sim_soil/` | 600 Poisson-Gamma + 600 soil runs | Archived FDR & power verification |
| 1,000-taxa CPU runtime | `sim_additional/run_time_sum.csv` | Archived timing summary (not re-timed) | Archived ANCOM-BC vs. ANCOM speedup |
| Fresh Python stress tests | Synthetic (`seeds 101–104`) | 40 runs (4 × 10 reps; m = 300, N = 60) | Independent reimplementation & 60% boundary |
| Global Gut NMDS & Infants | `data/global_gut/*` | 213 mixed-age MA/VEN (74 age ≤ 2); 124 infants (84 twin flags counted only) | 5-perm shuffled-label check & separate HC3 OLS models |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| Fig. 3 overall residual variance (ANCOM-BC vs. TSS) | `norm_large_var_ancombc` / `norm_large_var_tss` | 0.000128 / 0.178208 | Distinct from group-mean gap 0.003483 vs. 0.837224 (N = 60) |
| Poisson-Gamma FDR (Bonf / BH) | `sim_large_bonf_fdr` / `sim_large_bh_fdr` | 0.005324 / 0.049595 | 600 runs; power 0.8052 / 0.8532 vs. `edgeR` 0.2263, `ZIG` 0.4602 |
| Global Patterns soil FDR (ANCOM-BC vs. DESeq2) | `sim_soil_ancombc_fdr` / `sim_soil_deseq2_fdr` | 0.005089 / 0.275037 | 600 runs; ANCOM-BC power `sim_soil_ancombc_pwr` = 0.850741 |
| Archived 1,000-taxa CPU runtime & speedup | `runtime_1000_ancombc_min` / `runtime_1000_speedup_ratio` | 0.5089 min / 414.12× | Archived only; ANCOM `runtime_1000_ancom_min` = 210.7450 min |
| 40 fresh Python runs (Base / ρ=0.5 / 40% / 60%) | `stress_base_fdr` / `stress_rho05_fdr` / `stress_asym40_fdr` / `stress_asym60_fdr` | 0.0043 / 0.0022 / 0.0265 / 0.6240 | Holds through 40% all-up DA; expected 62.4% breakdown at 60% |
| Global Gut NMDS real vs. 5-perm shuffled | `nmds_logshift_real_ancombc` / `nmds_logshift_null_perm_ancombc` | 0.114886 / 0.003943 | 213 mixed-age MA/VEN (74 age ≤ 2); archived BSS/TSS 0.2972 vs. 0.2019; limited reassurance |
| Infant phylum LFC corr & *Verrucomicrobia* | `gg_infants_phylum_lfc_corr` / `gg_infants_verruco_adj_b` | 0.981954 / −3.614873 | Lib-norm + age/sex HC3 OLS p = 9.15e-08; separate B/F HC3 OLS (+log_lib, modal_run, no twin adj) p = 0.574 / 0.243 |
