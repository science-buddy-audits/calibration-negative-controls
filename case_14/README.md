# Age differences in COVID-19 risk-taking, and the relationship with risk attitude and numerical ability

**Independent Audit Brief · `CASE_14`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Wolfe, Sirota, & Clarke, Royal Society Open Science (2021) · Stage 2 Registered Report
- **Published:** Royal Society Open Science (2021)
- **DOI:** [10.1098/rsos.201445](https://doi.org/10.1098/rsos.201445)
- **Full Text:** [PMC8479338](https://pmc.ncbi.nlm.nih.gov/articles/PMC8479338/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_14_audit_brief.pdf](./case_14_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_14
uv run python case_14/reproduce_audit.py
uv run python case_14/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Numeracy Item Base Rate** | `1 / 11 Items Sig.` | Only numeracy3 mediates (ab=-0.0236); 11-item KR-20=0.658, total ab=-0.0136 (NS) |
| **Author Disclosure Status** | `Disclosed Null` | Manuscript already reported 11-item numeracy non-mediation; materiality review case |
| **DOSPERT Subscale Med.** | `63.4% via DOSPERT` | Health/safety likelihood ab=-0.1076 & perception ab=-0.0421 vs null dospert_beta |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Wolfe, Sirota, & Clarke* (*Royal Society Open Science*, 2021, `PMC8479338`), a Stage 2 Registered Report examining age differences (younger 18–35 vs. older ≥65 UK adults, N = 469) in COVID-19 risk-taking, objective risk, DOSPERT risk attitude, and numerical ability.
>
> - **Layer 1 (Plain English):** Every published regression and mediation estimate reproduces cleanly on the original dataset. The direct age and numeracy effects are robust, while mechanistic mediation claims depend strongly on measurement operationalization—including an 11-item numeracy null that the authors already disclosed transparently in the paper.
> - **Layer 2 (Methodological Walkthrough):** Complete reproduction of H1a–H1d, H2a/H2c, item-by-item numeracy mediation (1/11 significant), SEI adjustment, DOSPERT subscale mediation, and objective-risk decomposition, alongside the post-execution materiality calibration review.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact deterministic OLS and seeded 5,000-rep bootstrap outputs from `case_14/reproduce_audit.py` (`audit_metrics.json`) on OSF `u6exb`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Wolfe et al. (2021) tested why older UK adults (≥65 years, n = 237) took fewer COVID-19 health risks than younger adults (18–35 years, n = 232) in a Stage 2 Registered Report (N = 469 analytic sample from 489 raw responses). All published statistical results reproduce directly, but how the mechanisms are measured changes the interpretation substantially (see Figure 1).

Four findings clarify both the empirical robustness and the calibration nuance of this study:

1. **Core direct effects reproduce and hold under adjustment:** Older adults reported significantly lower COVID-19 risk-taking (H1a: B = -0.170, p = 0.00018), persisting after adjusting for numeracy, sex, education, and income (B = -0.146, p = 0.0014). Higher single-item numeracy predicted greater risk-taking (H1d: B = +0.216, p = 3.65 × 10⁻⁶; fully adjusted B = +0.125, p = 0.0026), opposite to the authors' initial prediction.
2. **Single-item numeracy mediation is fragile—and the authors already disclosed the 11-item null:** Because the 11-item numeracy battery had reliability KR-20 = 0.658 (just below the preregistered 0.70 threshold), the authors substituted single-item numeracy3, which mediates 13.9% of the age difference (ab = -0.0236, 95% CI [-0.0454, -0.0061]). Only 1 of 11 items individually mediates, and the full 11-item score (ab = -0.0136, CI [-0.0301, +0.0026]), PCA1 (ab = -0.0090), and SEI-adjusted numeracy3 (ab = -0.0079) are non-significant. Crucially, the authors already reported the 11-item non-mediation in the manuscript.
3. **Risk-attitude null depends on the per-person slope metric:** While per-person dospert_beta is null (H1c: B = -0.0057, p = 0.864, N = 441), standard DOSPERT health/safety likelihood and perception subscales strongly predict COVID-19 risk-taking and mediate 63.4% (ab = -0.1076) and 24.8% (ab = -0.0421) of the age gap.
4. **Bivariate objective risk reflects embedded age points:** Objective risk's bivariate link (H1b: B = -0.0262, p = 0.019) is driven by its embedded age points (B = -0.0554, p = 0.00019), whereas non-age points (B = +0.0148, p = 0.448) and age/sex-adjusted comorbidities (B = -0.0287, p = 0.204) are null.

### Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations

![Figure 1 · Plain-English Summary: Mediation Sensitivity Across Numeracy & DOSPERT Operationalizations](./figures/fig1_layer1_plain_english.png)

*Single-item numeracy3 mediates 13.9% of the age effect (ab = -0.0236), whereas the full 11-item numeracy score (ab = -0.0136, already disclosed by the authors in the manuscript), PCA1 (ab = -0.0090), and SEI-adjusted numeracy3 (ab = -0.0079) cross zero. Standard DOSPERT health/safety subscales mediate 24.8% (perception) and 63.4% (likelihood) of the age difference.*

> [!WARNING]
> **Critical Calibration Note: Disclosed Measurement Limitation vs. Undisclosed Error**
>
> **Original Automated Rev. 1 Verdict: `FRAGILE`** (preserved unchanged). **Independent Post-Execution Materiality Review:** This is a critical calibration case—**not** an undisclosed author error. Because the authors followed their preregistered reliability cutoff and **explicitly disclosed** that the full 11-item numeracy score did not mediate the age effect, `HOLDS` with a disclosed measurement limitation is also plausible alongside `FRAGILE`. Note also that author R code uses unseeded `psych::mediate(n.iter=500)` (so bootstrap CIs vary slightly), whereas OLS point estimates are fully deterministic.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_14/reproduce_audit.py` (`audit_metrics.json`) using exact OLS and seeded 5,000-rep percentile bootstraps on OSF `u6exb` (see Figure 2).

| Claim / Check | Specification (N=469) | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **H1a: Age → Risk-Taking** | OLS binary age group | **B = -0.1697** (t=-3.77, p=1.83e-4) | SEI-adj B=-0.1462 (p=0.0014, VIF=1.12) | Holds |
| **H1d: Numeracy3 → Risk-Taking** | OLS single-item numeracy3 | **B = +0.2160** (t=4.69, p=3.65e-6) | Full-adj B=+0.1249 (p=0.0026) | Holds |
| **H2c: Numeracy Mediation** | Parallel med. (with obj. risk) | numeracy3 **ab = -0.0236** [-0.045, -0.006] (13.9%) | 11-item **ab = -0.0136** (NS, *disclosed*); SEI -0.0079 (NS); 1/11 sig. | Disclosed Limit / Fragile |
| **H1c: DOSPERT Risk Attitude** | Per-person slope (N=441) | dospert_beta **B = -0.0057** (p=0.864) | Standard subscales mediate **63.4%** (lik) & **24.8%** (per) | Metric-Specific |
| **H1b / H2a: Objective Risk** | Total score & parallel med. | B = -0.0262 (p=0.019); med ab = +0.0091 (NS) | Age pts B=-0.0554 (p=1.9e-4) vs Non-age B=+0.0148 (p=0.448) | Age-Driven |
| **Exploratory Risk Perception** | Self & others mediation | Self ab=+0.0346; Others ab=+0.0538 | Both 95% CIs exclude zero | Holds |

### Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition

![Figure 2 · Item-Level Numeracy Mediation (1/11 Significant) & Direct-Effect Decomposition](./figures/fig2_layer2_items_and_decomposition.png)

*Left: Across all 11 objective numeracy items (KR-20 = 0.658), only numeracy3 shows a significant 95% bootstrap indirect effect. Right: Direct effects of older age (H1a) and higher numeracy3 (H1d) remain robust under covariate adjustment, while H1b objective-risk prediction is carried by embedded age points rather than non-age points.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_14/reproduce_audit.py` (`audit_metrics.json`) using `youngeradults.csv`, `olderadults.csv`, and `data_analysis.csv` from OSF `u6exb`.

### 1. Executed Metrics (`case_14/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort Verification:** 489 raw responses filtered to 469 analytic participants (232 younger 18–35, 237 older ≥65; 95.91% retention), matching `data_analysis.csv` exactly.
- **Deterministic OLS Direct Effects:** H1a `B = -0.169677` (`t = -3.771`, `p = 0.0001835`); excl. transport mask `B = -0.197221` (`p = 2.79e-5`); SEI-adjusted `B = -0.146202` (`p = 0.00141`, `VIF = 1.12`); +employment `B = -0.143135` (`p = 0.0691`, `VIF = 3.33`). H1d `numeracy3` `B = +0.216023` (`p = 3.65e-6`), SEI-adjusted `B = +0.149454` (`p = 0.00169`), full-adjusted `B = +0.124933` (`p = 0.00258`).
- **Numeracy Reliability & Mediation (Seeded 5,000-Rep Bootstrap vs. Author Unseeded `n.iter=500`):** 11-item `KR-20 = 0.6576`, standardized `alpha = 0.6797`. Parallel mediation: `numeracy3` `ab = -0.023593` (`[-0.045403, -0.006139]`, `13.9%` mediated); 11-item `numeracy_total` `ab = -0.013571` (`[-0.030114, +0.002631]`, *already disclosed in manuscript*); `PCA1` `ab = -0.009018` (`[-0.024331, +0.007519]`); SEI-adjusted `numeracy3` `ab = -0.007852` (`[-0.024138, +0.005431]`, `age -> numeracy3 p = 0.2428`, `age*education p = 0.0383`); only `1/11` items (`numeracy3`) reaches 95% CI significance.
- **DOSPERT & Objective Risk Sensitivity:** `dospert_beta` (N = 441) `B = -0.005685` (`p = 0.8636`) vs. DOSPERT likelihood (`B_biv = +0.1988`, `p = 1.36e-20`, `ab = -0.107576`, `63.4%`) and perception (`B_biv = -0.2250`, `p = 2.88e-24`, `ab = -0.042062`, `24.8%`). H1b total `B = -0.026167` (`p = 0.0188`), embedded age points `B = -0.055357` (`p = 0.000186`), non-age points `B = +0.014788` (`p = 0.4482`), age/sex-adjusted comorbidities `B = -0.028724` (`p = 0.2040`).
