# Host variables confound gut microbiota studies of human disease

**Independent Audit Brief · `CASE_06`** — **Verdict: Headline Conclusion Holds**

*Matching patients and healthy volunteers on everyday host traits produced smaller apparent gut-bacteria differences in 15 of 18 testable conditions.*

- **Paper:** Vujkovic-Cvijin et al., Nature (2020) · Negative Control
- **DOI:** [10.1038/s41586-020-2881-9](https://doi.org/10.1038/s41586-020-2881-9)
- **Full Text:** [PMC7677204](https://pmc.ncbi.nlm.nih.gov/articles/PMC7677204/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Smaller differences** | `15 of 18 (83%)` | Matching cases and controls on everyday host traits shrank apparent gut-bacteria differences under each of three methods. |
| **Published table match** | `Similar rankings` | Conditions showing larger differences in the original study also tended to show larger differences in our independent analysis. |
| **Diabetes vs. bowel disease** | `Shrank vs. held` | Type 2 diabetes signal weakened sharply after matching, whereas inflammatory bowel disease remained strong. |

> [!TIP]
> **What did we find?**
>
> The core conclusions of this large-scale American Gut Project study held up under independent reanalysis. Accounting for everyday personal traits—such as age, body weight, sex, diet, alcohol intake, and bowel habits—produced smaller apparent differences in gut bacteria across 15 of 18 testable conditions under each of three matching methods.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Many studies report that people with conditions like type 2 diabetes, depression, or migraines have different gut bacteria than healthy volunteers. However, people with those illnesses also tend to differ in age, body weight, diet, alcohol use, and bowel habits.

Vujkovic-Cvijin and colleagues tested a practical question: if you pair each sick person with a healthy volunteer who has similar age, sex, body weight, diet, alcohol habits, and bowel habits, how many reported gut-bacteria differences shrink? This study was audited as an expected-robust negative control.

### What was measured and how

We independently reanalyzed the public American Gut Project dataset:

- **4,324 core participants** (USA, UK, Canada) with complete records on **11 host traits** (age, sex, BMI, alcohol, bowel habits, six diet items) plus location; this core pool excludes diabetes and inflammatory bowel disease.
- **18 testable conditions** (of 19 in the paper; celiac disease was omitted): 15 from the 4,324 core pool, plus separate eligibility pools for **type 2 diabetes** (120 matched/draw), **inflammatory bowel disease** (326 matched/draw), and **autism** (includes participants under age 20).
- **Additional checks** on alcohol (adjusted across 4,324 core records; unadjusted in the US), US lab-processing order, and full-pool adjustments (**2,943** for depression; **4,237** for thyroid).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Confounder (background factor)** | An everyday trait—like age, body weight, or alcohol use—that differs between sick and healthy groups and affects gut bacteria, making an unrelated factor look like a disease signature. |
| **Case–control matching** | Pairing each person with a condition to a healthy volunteer who looks similar on background traits so comparisons are less skewed by lifestyle differences. |
| **Community difference score** | A single number measuring how strongly overall gut-bacteria communities differ between people with a condition and healthy volunteers. A smaller score after matching means background traits accounted for part of the original gap. |
| **Gut diversity** | A measure of how many different kinds of bacteria live in a person's gut and how evenly balanced they are. |
| **Sequencing batch proxy** | The sample-processing ID number assigned during lab sequencing, used as an indirect stand-in for when or how stool samples were processed. |

### What our audit found

Rebuilding the matching rules and statistical checks from the public files confirmed four findings:

1. **Smaller apparent gut-bacteria differences in 15 of 18 conditions (83%).** Relative to geographic location alone, adding host traits lowered the community difference score in **15 of 18 conditions** (paper: 13 of 19) under each of three rules—adaptive selected traits, uniform 11-trait matching, and covariance-adjusted matching on selected traits.
2. **Similar rankings to published tables.** Conditions with larger gut-bacteria differences in the original study also tended to show larger differences in our independent reanalysis, both before and after matching.
3. **Type 2 diabetes weakened sharply while inflammatory bowel disease stayed strong.** Matching lowered type 2 diabetes from **1.79 to 1.37** (120 matched/draw), and recounting the paper's supplementary table confirmed flagged bacteria dropped from 5 to 0. Inflammatory bowel disease kept a strong matched score (**1.77**, 326 matched/draw), showing matching does not erase every signal—though matching on measured traits alone cannot prove causation.
4. **Alcohol and batch proxies tracked gut-bacteria patterns.** Adjusting for all 11 host traits, country, and the sequencing batch proxy across the 4,324 core records confirmed an alcohol–diversity link; separate unadjusted US comparisons also showed clear alcohol and batch-proxy differences.

> [!NOTE]
> **What should I take away?**
>
> This study's central lesson is solid and reproducible: everyday personal habits like alcohol intake, body weight, age, and bowel habits strongly shape gut bacteria and can inflate apparent disease signals when researchers compare unmatched groups.
>
> Our verdict is **Holds**. Smaller apparent gut-bacteria differences in 15 of 18 conditions under three matching methods, the contrast between type 2 diabetes and inflammatory bowel disease, and the alcohol and batch-proxy patterns all replicated cleanly.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Vujkovic-Cvijin et al.* (*Nature*, 2020, PMC7677204), which used American Gut Project records to show that host lifestyle and physiological traits systematically confound microbiome–disease comparisons. Evaluated as a negative control, the study was audited directly against the authors' publicly deposited dataset and supplementary tables. *Scope disclosure:* 18 of the paper's 19 conditions were present in the public metadata (celiac disease was omitted from the public release); the 4,324-participant core pool excludes diabetes and inflammatory bowel disease, which—along with autism—use separate eligibility rules.

### 1. Clinical and scientific question
Observational microbiome case–control studies frequently report disease-associated microbial signatures without accounting for imbalances in age, BMI, sex, diet, alcohol intake, or stool consistency. Vujkovic-Cvijin et al. tested whether pairing cases and controls on these host confounders shrinks apparent disease effect sizes compared with matching on geographic location alone, and whether some signals (such as inflammatory bowel disease) remain large while others (such as type 2 diabetes) weaken substantially.

### 2. What held up
- **Smaller apparent differences in 15 of 18 testable conditions (83.3%) under each of three methods:** Relative to a geographic location-only baseline across 25 draws per condition, the authors' adaptive Q-weighted matching on selected traits lowers vegan Canberra PERMANOVA F-statistics in **15 of 18 conditions (83.3%)**, consistent with the paper's 13 of 19. Switching to **uniform 11-trait Euclidean matching** (**15/18**) or **covariance-adjusted Mahalanobis matching on selected traits** (**15/18**) yields the same count of attenuated conditions (see Figure 1).
- **Similar effect-size rankings against the published rankings:** Across all 18 testable conditions, independently computed location-only and matched F-statistics track the published 18-condition effect-size rankings closely (Pearson **r = 0.895** before and **r = 0.894** after matching; see Figure 2).
- **Type 2 diabetes attenuation vs. persistent IBD signal:** Compared with the location-only baseline, host-trait matching lowers Type 2 diabetes Canberra F from **1.792 to 1.374** (N = 120 per draw; median matched-analysis permutation **p = 0.006** across draws—testing the matched group difference, not a direct test of the drop). Recounting BH-FDR across the 709 ASVs in the published per-taxon Type 2 diabetes regression results confirms **5** unadjusted, **2** covariate-adjusted, and **0** confounder-matched significant ASVs (q < 0.05), while an independent single-draw ordinary regression check with country indicators yields 0 / 0 / 0. Meanwhile, IBD retains a strong matched difference (**F = 1.773**, p = 0.002, N = 326 per draw).
- **Adjusted diversity analysis and unadjusted US comparisons:** In multivariable regression across the 4,324-participant core pool adjusting for all 11 host traits, country, and sequencing accession number as a batch proxy, alcohol frequency remains positively associated with Shannon diversity (**β = +0.0324**, p = 1.52 × 10⁻⁵). Separately, unadjusted USA-only beta-diversity comparisons show clear differences for daily vs. never alcohol (F = 1.835, p = 0.002, N = 400) and for the sequencing accession batch proxy (F = 3.478, p = 0.0033, N = 1,000).

### 3. Bounded methodological nuances
- **Condition-specific full-pool denominators without 1:1 downsampling:** In full-core Aitchison CLR marginal PERMANOVA adjusting for all 11 traits, geography, country, and sequencing accession proxy, Thyroid Disorder (**N = 4,237** with non-missing status) attenuates sharply (adjusted/unadjusted F ratio **0.461**, p = 0.005), whereas Depression (**N = 2,943** with non-missing status) shows minimal attenuation (**0.918**, p = 0.010). Downsampling and distance metric choice can therefore shift individual condition rankings even while the broader confounding conclusion holds.
- **Observational scope:** Matching on 11 measured traits reduces measured confounding but cannot conclusively separate biological causation from unmeasured confounders. Single-variable alcohol matching accounts for most of the matched T2D F reduction (SV = 0.890), whereas leave-one-out importance for bowel movement quality in migraine (0.095) and ASD (0.000) is small because correlated covariates compensate when one variable is dropped.

### 4. Clinical and editorial implications
For clinicians, editors, and microbiome researchers, these findings reinforce a core design standard: unadjusted case–control microbiome differences—especially for metabolic and lifestyle-linked conditions such as type 2 diabetes—should not be interpreted as disease-specific biology without careful control for BMI, age, sex, alcohol intake, diet, and stool consistency.

### 5. What additional evidence would extend the evaluation
Public release of the omitted celiac disease indicator would allow verification of the 19th condition, though 18 of 19 conditions and all primary conclusions are already verified.

### Figure 1 · Matching Shrank Apparent Differences in 15 of 18 Conditions

![Figure 1 · Matching Shrank Apparent Differences in 15 of 18 Conditions](./figures/fig1_layer1_plain_english.png)

*Across 18 testable conditions in the American Gut Project (15 drawn from the 4,324-person core pool; type 2 diabetes, inflammatory bowel disease, and autism use separate eligibility rules), each of three matching methods produced a smaller gut-bacteria community difference statistic than the geographic location-only baseline in 15 of 18 conditions (83.3%; paper benchmark: 13 of 19).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign **Holds** because the core host-confounding pattern replicates on the public American Gut Project data: smaller apparent gut-bacteria differences in 15 of 18 conditions under each of three matching methods, similar rankings to the published effect-size benchmarks (r = 0.895 before / 0.894 after matching), sharp T2D attenuation alongside a persistent IBD signal, and consistent adjusted alcohol and unadjusted US batch-proxy checks.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed benchmarks below are reproduced offline by `case_06/reproduce_audit.py` (`audit_metrics.json`) directly on the public `ivanvujkc/AGP_confounders` dataset and supplementary tables (see Figure 2). Denominators vary by analysis because the 4,324-participant core pool excludes diabetes and IBD, while autism and full-core marginal checks use their own eligibility masks.

### Table 2.1 · Summary of Core Replication Checks and Matching Sensitivities

| Check / Model | Design & Denominator | Reconstructed Audit Result | Sensitivity / Benchmark | Status |
| --- | --- | --- | --- | --- |
| **18-Condition Adaptive Matching** | 15 core (N = 4,324) + T2D/IBD/ASD pools | **15 / 18 (83.3%)** smaller F | Paper: 13/19; Table S4B Pearson r = 0.895 (loc) / 0.894 (mat) | Holds |
| **Alternative Matching Schemes** | 18 conditions vs. location-only baseline | Uniform 11-trait **15 / 18 (83.3%)** | Mahalanobis (selected traits) **15 / 18 (83.3%)** | Holds |
| **T2D vs. IBD Canberra PERMANOVA** | 1:1 matched (N = 120 T2D; N = 326 IBD) | T2D F 1.792 → 1.374 (matched p = 0.006) | IBD persists: matched F = 1.773 (p = 0.002) | Holds |
| **Adjusted Diversity & US Checks** | Core OLS (N = 4,324); Unadj. US (400 / 1,000) | Adj. Shannon β = +0.0324 (p = 1.52 × 10⁻⁵) | Unadj. US Alc F = 1.835; Batch proxy F = 3.478 | Holds |
| **T2D ASVs & Full-Core Aitchison** | 709 ASVs; Dep N = 2,943; Thy N = 4,237 | Table S5 recount: **5 / 2 / 0** (alt. OLS: 0/0/0) | Marginal F-ratio: Thyroid **0.461** vs. Depression **0.918** | Holds |

### 1. 18-Condition Confounder Matching and Sensitivity to Matching Rule
- **Question answered:** Does the paper's 13/19 attenuation pattern depend on its specific adaptive Q-weighted matching heuristic, or do smaller apparent gut-bacteria differences also appear under uniform 11-trait and covariance-adjusted Mahalanobis matching?
- **Cohorts and methods:** Fifteen standard conditions are evaluated within the complete-case core pool (**N = 4,324** from USA, UK, and Canada; age 20–80, BMI 12.5–40, no recent antibiotics, no IBD, no diabetes, and complete data on all 11 host traits plus longitude/latitude). **Diabetes Type II** (no BMI <= 40 cap, excludes IBD; 120 matched per draw), **IBD** (excludes diabetes; 326 matched per draw), and **ASD** (includes age < 20, excludes IBD/diabetes) use separate eligibility pools. For each of the 18 conditions in `metadat.csv`, we generated 25 1:1 draws (capped at 300 cases/draw) comparing a **geographic location-only baseline** against (a) **adaptive Q-weighted matching on selected traits**, (b) **uniform 11-trait Euclidean matching**, and (c) **Mahalanobis matching on selected traits** using vegan-normalized Canberra PERMANOVA (499 permutations).
- **Result:** Each of the three matching methods produced a smaller community-difference F-statistic than the location-only baseline in **15 of 18 conditions (83.3%)** (paper benchmark: 13/19; we report the count per method without assuming identical 15-condition subsets). Independently computed F-statistics closely track published Supplementary Table 4B rankings (**r = 0.8949** before and **r = 0.8944** after matching).

### 2. Type 2 Diabetes Attenuation vs. Persistent IBD Signal & ASV Checks
- **Question answered:** Does confounder matching weaken the Type 2 diabetes signal while leaving IBD strong, and how do published-table ASV counts compare with an independent single-draw regression check?
- **Method and result:** For Type 2 diabetes (**N = 120** per draw), host-trait matching lowers vegan Canberra PERMANOVA F from **1.7922** (location-only baseline) to **1.3737**; the reported **p = 0.006** is the median matched-analysis permutation p-value across the 25 draws (testing case vs. control separation after matching, not a direct hypothesis test of the drop from 1.792 to 1.374). Single-variable alcohol matching accounts for **89.0%** (`t2d_alc_sv` = 0.8903) of the matched F-reduction. By contrast, IBD (**N = 326** per draw) retains a strong matched effect (**F = 1.7732**, p = 0.002).
- **Published-table recount vs. independent alternative OLS check:** Recounting BH-FDR (q < 0.05) across the 709 ASVs in published Supplementary Table 5 reproduces **5** unadjusted, **2** covariate-adjusted, and **0** confounder-matched significant ASVs. Separately, our independent single-draw bacterial-feature check (`ind_lmm_q05_unadj`, `ind_lmm_q05_adj`, `ind_lmm_q05_matched`) fits **ordinary least-squares (OLS) regression with country indicators** on arcsine-square-root-transformed abundances from a single draw (not a mixed-effects replication of the authors' LMM) and finds **0 / 0 / 0** ASVs at q < 0.05.

### 3. Adjusted Diversity, Unadjusted US Comparisons & Condition-Specific Marginal PERMANOVA
- **Adjusted diversity analysis (N = 4,324 core pool):** Multivariable OLS of Shannon diversity on all 11 host traits, country indicators, and numeric sequencing accession number (`err_num`, used as a sequencing batch proxy) confirms a positive alcohol association (**β = +0.03236**, p = 1.52 × 10⁻⁵).
- **Unadjusted USA-only beta-diversity checks:** Separately from the adjusted core model, unadjusted USA comparisons show strong Canberra PERMANOVA separation for daily vs. never alcohol consumers (**F = 1.8353**, p = 0.002, N = 400: 200 per group) and for a median split of the numeric sequencing accession batch proxy (**F = 3.4778**, p = 0.0033, N = 1,000).
- **Condition-specific full-core compositional sensitivity:** To evaluate multivariable adjustment without 1:1 downsampling, we computed Aitchison CLR Euclidean distances on the core pool and ran marginal PERMANOVA (199 permutations) adjusting for all 11 host traits, geography, country, and the sequencing accession batch proxy. Using condition-specific complete-outcome subsets, **Thyroid Disorder (N = 4,237)** attenuated substantially (adjusted / unadjusted F ratio **0.4607**, p = 0.005), while **Depression (N = 2,943)** retained most of its unadjusted F (**0.9182**, p = 0.010).

### Figure 2 · T2D vs. IBD PERMANOVA, Table S4B Concordance & Marginal Ratios

![Figure 2 · T2D vs. IBD PERMANOVA, Table S4B Concordance & Marginal Ratios](./figures/fig2_layer2_t2d_ibd_and_corr.png)

*Left: Matching lowers Type 2 diabetes Canberra F from 1.79 (location-only baseline) to 1.37 (N=120/draw; median matched-analysis permutation p=0.006, not a direct test of the drop), while IBD (matched F=1.77, p=0.002, N=326/draw) and unadjusted USA daily vs. never alcohol (F=1.84, p=0.002, N=400) remain large. Right: Independently computed F-statistics track published Table S4B rankings (Pearson r=0.895 before and 0.894 after matching across 18 conditions), and full-core Aitchison marginal F-ratios use condition-specific denominators (Depression N=2,943; Thyroid Disorder N=4,237).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed audit metrics below are deterministically produced offline by `uv run --frozen python case_06/reproduce_audit.py` against `data/case_06/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (35 flat metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Vujkovic-Cvijin et al., *Nature* (2020), DOI `10.1038/s41586-020-2881-9`, PMCID `PMC7677204`.
- **Deposited code & data:** `ivanvujkc/AGP_confounders` (`metadat.csv`, `merged2_s50_otus_mc01p.csv`) and BioC JSON supplementary tables for `SuppTable4.xlsx` (Table S4B) and `SuppTable5.xlsx` (Table S5).

### 2. Model Specifications & Seeds
- **Distance matrices:** Vegan-normalized Canberra distance (dividing pairwise Canberra sum by shared non-zero taxon count) and Aitchison CLR Euclidean distance (`pseudocount = 0.5`).
- **Matching & PERMANOVA (`np.random.default_rng(123)`):** 25 1:1 matching draws per condition (`cap = 300`, random selection among `top_k = 5` nearest available controls) comparing location-only baseline against adaptive Q-weighted (selected traits), uniform 11-trait Euclidean, and Mahalanobis (selected traits); 499 PERMANOVA permutations for 18-condition and USA alcohol tests, 299 for USA accession batch proxy, and 199 for full-core Aitchison marginal PERMANOVA.
- **Bacterial-feature checks:** Published Table S5 BH-FDR recount (`st5_q05_unadj`, `st5_q05_adj`, `st5_q05_matched`; 709 ASVs) vs. independent single-draw OLS with country indicators (`ind_lmm_q05_unadj`, `ind_lmm_q05_adj`, `ind_lmm_q05_matched`; arcsine-sqrt abundances; not a mixed-effects model).
- **11 host matching variables:** `sex`, `age_years`, `bmi`, `alcohol_frequency`, `vegetable_frequency`, `milk_cheese_frequency`, `meat_eggs_frequency`, `bowel_movement_quality`, `whole_grain_frequency`, `salted_snacks_frequency`, `sugary_sweets_frequency` plus `longitude`, `latitude`, and numeric sequencing accession batch proxy `err_num`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_06
uv run --frozen python case_06/reproduce_audit.py
uv run --frozen python case_06/make_figures.py
```

### Table 3.1 · Cohort Accounting and Condition-Specific Eligibility

| Cohort / Subset | Source | Unit & Count | Eligibility & Role in Audit |
| --- | --- | --- | --- |
| AGP complete-case core | `metadat.csv` | 4,324 people (USA/UK/Canada) | Excludes IBD & diabetes; age 20–80, BMI 12.5–40; 15 conditions & Shannon OLS |
| T2D / IBD / ASD pools | `metadat.csv` | 120 (T2D) / 326 (IBD) per draw; ASD modified | Separate eligibility rules (T2D omits BMI cap; ASD omits age >= 20) |
| USA unadjusted subsets | `metadat.csv` | 400 (alcohol) / 1,000 (batch proxy) | Unadjusted within-USA Canberra PERMANOVA checks |
| Supp. Table 5 ASVs | `SuppTable5` | 709 ASVs | Published-table BH-FDR recount (5 / 2 / 0); separate from single-draw OLS (0 / 0 / 0) |
| Full-core CLR marginal | `metadat.csv` | 2,943 (Depression) / 4,237 (Thyroid) | Condition-specific non-missing outcome subsets within core pool |

### Table 3.2 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Notes |
| --- | --- | --- | --- |
| 18-condition smaller F (Q / Uniform / Maha) | `frac_red_q` / `frac_red_u` / `frac_red_m` | 0.833333 / 0.833333 / 0.833333 | 15/18 smaller F under each scheme (`n_red_q = n_red_u = n_red_m = 15`) |
| Table S4B correlation (Loc-only / Matched) | `r_fu` / `r_fm` | 0.894896 / 0.894352 | Pearson r across 18 conditions vs. published Table S4B rankings |
| Type 2 Diabetes Canberra F (`Fu → Fm`) | `t2d_fu` / `t2d_fm` | 1.792211 → 1.373707 | Median matched-analysis perm. `t2d_pm` = 0.006 (N = 120); `t2d_alc_sv` = 0.890312 |
| IBD matched Canberra F | `ibd_fm` / `ibd_pm` | 1.773241 / 0.002 | Persists strongly after host-trait matching (N = 326 per draw) |
| Adj. Shannon OLS & Unadj. US PERMANOVA | `alc_shannon_beta` / `usa_alc4_f` | +0.032360 / 1.835300 | Adj. Shannon p = 1.52e-05 (N = 4,324); Unadj. US alc p = 0.002; batch proxy `usa_err_f` = 3.4778 |
| T2D BH q < 0.05 ASVs (Table S5 vs. OLS) | `st5_q05_unadj`, `st5_q05_adj`, `st5_q05_matched` / `ind_lmm_q05_unadj`, `ind_lmm_q05_adj`, `ind_lmm_q05_matched` | 5 / 2 / 0 vs. 0 / 0 / 0 | 709 published ASVs vs. independent single-draw OLS with country indicators |
| Aitchison marginal F-ratio & denominators | `dep_marg_ratio` / `thy_marg_ratio` | 0.918203 / 0.460726 | `depression_marginal_n` = 2,943 (p = 0.010); `thyroid_marginal_n` = 4,237 (p = 0.005) |
