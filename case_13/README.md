# Rehabilitating homonymous visual field deficits: white matter markers of recovery—stage 2 registered report

**Independent Audit Brief · `CASE_13`** — **Recommendation: Retraction / Major Correction**

*Within-person vision test improvements and the study's three planned brain-scan checks reproduce, but its follow-up nerve-pathway model treats 26 closely overlapping scan points as if each gave fresh information.*

- **Paper:** Willis et al., Brain Communications (2024) · Stage 2 Registered Report
- **DOI:** [10.1093/braincomms/fcae323](https://doi.org/10.1093/braincomms/fcae323)
- **Full Text:** [PMC11487913](https://pmc.ncbi.nlm.nih.gov/articles/PMC11487913/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_13_audit_brief.pdf](./case_13_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_13
uv run python case_13/reproduce_audit.py
uv run python case_13/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Within-person vision change** | `42.7 pt drop` | Motion-vision scores improved across 18 stroke survivors and net visual-field area rose across 16; all three planned brain-scan checks reproduced. |
| **Model uncertainty gap** | `3.1x to 4.1x wider` | Person-level uncertainty across 5 brain-scan measures was 3 to 4 times wider than the follow-up model assumed from 26 overlapping spots. |
| **Sensitivity check** | `3 of 16 drive signal` | Whole-group hemisphere and label-shuffle checks stayed positive across all 16 scanned patients, but excluding 3 high-shift scans erased the average gain. |

> [!CAUTION]
> **What did we find?**
>
> Over six months of home motion exercises, stroke survivors' vision test scores improved, and the study's three planned checks asking whether full-pathway brain scans predicted or tracked those vision changes all reproduced without finding a link. However, the study's follow-up scan analysis treated 26 closely spaced points along the same nerve bundle as if each point provided fresh, independent information—even though neighboring spot leftovers repeat almost the same reading, making the result look 3 to 4 times more certain than person-by-person tests support. Our frozen automated verdict is Invalidated, while an independent post-execution scientific review separately notes Fragile because whole-group hemisphere and label-shuffle checks still survive across all 16 scanned participants before sensitivity exclusions of three high-shift scans.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

After a stroke damages the visual brain, many people lose sight on one side. Researchers asked two questions: do stroke survivors' vision scores improve over six months of daily home motion exercises, and do white-matter brain scans predict or track those within-person changes?

### What was measured and how

The team followed **18 stroke survivors** on motion-vision testing before and after six months of home exercises. Within that cohort, **16** had complete visual-field maps and **16** had complete before-and-after brain scans of the outer nerve pathway, overlapping in **14 shared participants** who had both; **8** also had extra scans during an earlier untrained waiting period. They traced a visual nerve bundle on the stroke-damaged side, measured five tissue properties at **26 neighboring outer spots**, locked in three planned full-pathway tests before seeing the data, and ran an **exploratory** analysis on those 26 spots.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **White-matter pathway** | Bundles of nerve fibers that act like communication cables connecting different parts of the brain. |
| **Preregistered vs. exploratory analysis** | Preregistered tests are planned and locked in before looking at the data. Exploratory analyses are follow-up checks run afterward to look for new patterns and require extra caution. |
| **Neighboring measurements (autocorrelation)** | Measurements taken right next to each other along the same nerve cable almost always move up and down together—just like temperature readings taken one inch apart along the same metal bar. |
| **Person-level paired test** | Computing one overall before-versus-after change score for each person so that 16 people are counted as 16 independent people, not 416 separate data points. |
| **Hemisphere comparison** | Comparing brain-scan changes on the stroke-damaged side against changes on the undamaged side in the same person to help cancel out whole-brain scan drift. |
| **Label-shuffle test** | A computer check that tries every possible way to randomly flip before-and-after labels across the 16 participants (65,536 combinations) to see how unusual the real pattern is without relying on bell-curve assumptions. |
| **Coordinate shift** | How much the recorded 3D position of a person's traced nerve pathway moved in the scan table between the pre-training and post-training visits. |

### What our audit found

1. **Within-person vision improvements and all three planned brain checks reproduced.** Motion thresholds improved by **42.71 percentage points** (18 people) alongside net visual-field gains of **+23.66 square degrees** (16 people)—within-person changes without a randomized control group to prove training caused them. All three planned brain-scan checks (16, 14, and 16 people) reproduced without finding a link (which in 14–16 people does not prove zero relationship).
2. **The follow-up model counted 26 overlapping spots too optimistically.** Adjacent spot-level leftovers (residuals) correlated at **0.93 to 0.97**, meaning nearby spots largely repeated each other. Person-level paired tests had **3.05 to 4.10 times wider** uncertainty across all five measures, and none reached significance alone.
3. **Whole-group hemisphere and label-shuffle checks still passed across all 16 scanned people.** Comparing the damaged versus undamaged side and checking all 65,536 participant sign flips across the 26 outer spots for the main measure both cleared the usual threshold.
4. **Sensitivity analysis shows three high-shift scans carried most of the remaining signal.** Excluding three participants with large visit-to-visit shifts (12.4–22.4 supplied coordinate units) reduced average change near zero; without alignment metadata, neither millimeters nor motion artifacts are established.

> [!NOTE]
> **What should I take away?**
>
> Within-person vision scores improved over six months, and all three planned brain-scan checks reproduced. However, the follow-up nerve-pathway claim treats 26 overlapping spots as fresh independent points and is sensitive to excluding three high-shift scans. The frozen automated verdict is **Invalidated** (independent post-execution review separately notes **Fragile** because whole-group hemisphere and label-shuffle checks survive at 16 people).

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Willis et al.* (*Brain Communications*, 2024; PMC11487913), a Stage 2 Registered Report examining within-person visual changes over 6 months of home motion training in chronic post-stroke homonymous hemianopia (N = 18 motion-testing cohort; N = 16 visual-field cohort; N = 16 complete trained distal tractometry cohort, overlapping in **14 shared participants** with the visual-field cohort; N = 8 untrained waiting-period scan control) and whether diffusion MRI white-matter metrics predict or track recovery. *Dual verdict record:* **Frozen Rev. 1 Automated Verdict: INVALIDATED** (preserved unchanged as the automated pipeline record). **Independent Post-Execution Scientific Review Endorsement: FRAGILE** on the exploratory distal neuroimaging claim, because within-person behavioral improvements replicate, the reported nonsignificant H1–H3 regressions reproduce, and participant-level full-cohort difference-in-differences and exact permutation tests survive at N = 16.

### 1. Clinical and scientific question
Clinically, the study asks two distinct questions: (a) how much do visual motion perception and Humphrey visual field area change within stroke survivors over 6 months of home-based motion training, and (b) do diffusion MRI white-matter tractometry metrics along the ipsilesional dLGN–hMT+ pathway predict or change with those vision improvements? In a Stage 2 Registered Report, separating the preregistered primary hypotheses (H1–H3) from the post-hoc exploratory distal-tract analysis is essential.

### 2. What held up
- **Within-person behavioral improvements replicate cleanly:** Motion direction-range thresholds improved strongly (N = 18, mean NDR change = **−42.7117 percentage points**, paired p = 4.59 × 10⁻⁵) alongside net Humphrey Visual Field area improvement (N = 16, **+23.6631 deg²**, p = 0.0200; 14 of these 16 also appear in the N = 16 trained distal-scan cohort). Because this behavioral comparison is single-arm pre/post, it establishes within-person change without isolating a causal training effect.
- **All three preregistered white-matter regressions reproduce directly:** H1 (full-tract FA change vs. NDR recovery, N = 16, two-sided p = 0.3190), H2 (V1 FA change vs. HVF area, N = 14, two-sided p = 0.3586), and H3 (baseline FA vs. NDR recovery, N = 16, two-sided p = 0.1873; positive one-sided p = 0.0936) reproduce their reported nonsignificant results (noting that nonsignificance in N = 14–16 does not establish the absence of an association).
- **Participant-level hemisphere contrast and exact FA permutation survive at N = 16:** Full-cohort blind-versus-sighted hemisphere difference-in-differences (DiD = **+0.0285**, p = 0.0166) and exact enumeration of all 65,536 participant sign-flip patterns across the **26 distal FA nodes only** (max-stat FWER p = 0.032745; cluster-mass p = 0.028198) remain below 0.05 (see Figure 1).

### 3. What weakens the headline claim
- **Within-scan residual autocorrelation undermines the exploratory distal mixed model:** The exploratory distal-tract claim (FA and NDI rise and ODI falls across 26 contiguous nodes between visits) uses a random-intercept linear mixed model that accounts for a participant baseline offset while assuming conditional independence of node-level residuals. Because adjacent node **residuals** exhibit median lag-1 autocorrelation of **r = 0.933–0.966** across all five diffusion metrics, empirically observed participant-level paired-difference standard errors are **3.05x to 4.10x larger** than the mixed-model standard errors, and participant-level paired t-tests are non-significant for all five metrics (FA p = 0.0806, NDI p = 0.3175, ODI p = 0.2193, MD p = 0.6490, ISOVF p = 0.9454).
- **Sensitivity to three participants with large inter-visit coordinate shifts:** Three of the 16 participants (R013, R017, R023) show large inter-visit tract-centroid shifts (**22.365, 13.456, and 12.379** supplied CSV coordinate units) that correlate strongly with measured FA change (r = +0.903, R² = 0.816). As a sensitivity analysis, excluding those three participants (N = 13) reduces mean distal FA change from +0.0190 to **+0.0039** (paired p = 0.5105; DiD p = 0.0844); neither physical millimeter equivalence nor motion-artifact causality can be established from the supplied coordinates. The same pattern appears in the untrained control period (V1→V2, N = 8), where apparent MD and ISOVF mixed-model shifts disappear under paired testing and are driven by a single subject (R012, 28.547 coordinate units).

### 4. Clinical and editorial implications
For clinicians, the within-person vision test improvements over the six-month training period replicate cleanly in this cohort (while requiring controlled designs to isolate causal training effects), whereas white-matter tractometry cannot yet be treated as an established biomarker of post-stroke visual recovery. For neuroimaging editors and reviewers, this case highlights why multi-node tractometry must model spatial autocorrelation or use participant-level permutation/cluster inference rather than assuming conditionally independent node residuals.

### 5. What evidence would resolve the uncertainty
Resolving the exploratory neuroimaging uncertainty requires: (1) releasing cross-visit registration and voxel-to-millimeter metadata to verify whether the 12.379–22.365 coordinate-unit shifts in R013, R017, and R023 reflect physical tract misalignment or benign coordinate conventions, and (2) an independent prospective replication using spatially valid participant-level permutation or autoregressive mixed models.

### Figure 1 · Plain-English Summary: Exploratory Distal FA Inference Across Statistical Methods

![Figure 1 · Plain-English Summary: Exploratory Distal FA Inference Across Statistical Methods](./figures/fig1_layer1_plain_english.png)

*Assuming conditionally independent residuals across 26 contiguous tract nodes given a subject random intercept yields p = 5.68e-10, whereas a participant-level paired t-test is non-significant (p = 0.0806). Full-cohort blind-vs-sighted DiD (p = 0.0166) and exact 65,536-pattern FA sign-flip permutations (26 distal FA nodes only: max-stat FWER p = 0.032745, cluster-mass p = 0.028198) remain below 0.05 at N = 16; a sensitivity exclusion of 3 participants with >=10 supplied coordinate-unit shifts yields N = 13, paired p = 0.5105.*

> [!WARNING]
> **Distinct Verdict Records: Frozen Rev. 1 ('Invalidated') vs. Post-Execution Review ('Fragile')**
>
> **Frozen Rev. 1 Automated Verdict: INVALIDATED** (preserved unchanged as the automated pipeline record). **Independent Post-Execution Scientific Review: FRAGILE** (endorsed separately for the exploratory neuroimaging claim). While extreme node residual autocorrelation (r = 0.93–0.97) and 3.05x–4.10x paired-to-LMM SE ratios invalidate the reported exploratory LMM p-values, the distal analysis is explicitly exploratory, behavioral gains and preregistered H1–H3 results replicate, and full-cohort DiD (p = 0.0166) and exact 65,536-pattern FA permutations (FWER p = 0.0327) survive at N = 16.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_13/reproduce_audit.py` (`audit_metrics.json`) on the unmodified OSF `36eug` CSV tables (`all_behaviour_Feb24.csv`, `change_all.csv`, `change_all_distal.csv`, `hMT_distal_data_alltime.csv`, and `combined_df.csv`; see Figure 2).

### Table 2.1 · Summary of Behavioral, Registered, Exploratory, and Sensitivity Checks

| Claim / Check | Design / Scope | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **Behavioral Gains (C1, C2)** | Paired t (N = 18 NDR; N = 16 HVF) | Mean NDR change = −42.7 pp (p = 4.59e-5); Net HVF +23.7 deg² (p = 0.020) | HVF~NDR p = 0.036 (excl. R011 p = 0.107) | Replicates |
| **Pre-Registered OLS (H1–H3)** | Full-tract FA vs. recovery | H1 p = 0.3190 (N = 16); H2 p = 0.3586 (N = 14); H3 p₂s = 0.1873 (p₁s = 0.0936) | Distal FA vs. NDR OLS p = 0.289 (N = 16); null ≠ proof of absence | Reproduces |
| **Exploratory Distal LMM vs. Paired t** | V2→V3, 26 nodes, 5 metrics (N = 16) | LMM FA p = 5.68e-10 → Paired p = 0.0806 (NDI 0.317, ODI 0.219) | Empirical SE ratio 3.05x–4.10x; lag-1 AC r = 0.93–0.97 | Fragile |
| **Exact 65,536-Perm & Full DiD** | N = 16, 26 distal FA nodes only | DiD +0.0285 (p = 0.0166); FWER p = 0.0327; Cluster p = 0.0282 | Scoped to 26 FA nodes (not multi-metric) | Survives (N = 16) |
| **Centroid Shift Sensitivity** | Supplied CSV coord. units (N = 16) | r = +0.903 (R² = 0.816, p = 1.66e-6); Top 3: 22.4, 13.5, 12.4 | All 16 LOO DiD p <= 0.031; <10 units (N = 13) FA p = 0.511 | Sensitive |
| **Untrained Period (V1→V2)** | Distal MD & ISOVF (N = 8) | MD LMM p = 0.008 → Paired p = 0.625; ISOVF 0.012 → 0.443 | Excl. R012 (28.5 units, N = 7): MD −0.0139 (p = 0.105) | Fragile |

### 1. Claim Hierarchy: Behavioral Gains and Preregistered OLS Regressions (H1–H3)
- **Question answered:** Do the primary behavioral outcomes and preregistered brain–behavior regressions reproduce on the unmodified OSF tables?
- **Results:** In the MRI behavioral cohort (N = 18, excluding R016 and R021 per protocol), motion direction-range thresholds fell by **42.71 percentage points** (t = 5.420, p = 4.59 × 10⁻⁵), and in N = 16 with HVF data, gross HVF area improved by +28.31 deg² (p = 0.0046) and net HVF area by +23.66 deg² (p = 0.0200). The HVF-vs-NDR correlation (r = −0.527, p = 0.036) attenuates when excluding R011 (N = 15, p = 0.107). All three preregistered regressions reproduce directly: H1 (r = −0.266, p = 0.319), H2 (r = −0.266, p = 0.359), and H3 (r = +0.347, two-sided p = 0.187, one-sided positive p = 0.094), as does distal FA vs. NDR (r = −0.283, p = 0.289).

### 2. Within-Scan Residual Autocorrelation Across 26 Contiguous Nodes
- **Functional explanation before notation:** Diffusion tractometry samples a single curved bundle of nerve fibers at 26 closely spaced points (nodes 60–85). Because adjacent nodes overlap in underlying tissue and spatial smoothing, their measurements move nearly in lockstep within each scan. A random-intercept mixed model (`metric ~ tp + nodeID + (1 | subjectID)`) accounts for an overall participant baseline shift, but still treats the 26 node-level residuals within a visit as conditionally independent—effectively multiplying the sample size by up to 26.
- **Quantitative audit across all 5 diffusion metrics (N = 16, V2→V3):** Residual lag-1 autocorrelation is **0.933 to 0.966** across FA, NDI, ODI, MD, and ISOVF. Comparing the random-intercept LMM standard error against the empirically observed participant-level paired-difference standard error yields ratios of **3.05x to 4.10x** (FA 3.309x, NDI 3.145x, ODI 3.791x, MD 4.102x, ISOVF 3.046x). While these ratios reflect differing modeling assumptions rather than establishing exact true sampling variance, every participant-level paired t-test (and Wilcoxon signed-rank test) is non-significant: FA p = 0.0806 (vs. LMM 5.68 × 10⁻¹⁰), NDI p = 0.3175 (vs. 0.0011), ODI p = 0.2193 (vs. 1.17 × 10⁻⁶), MD p = 0.6490, ISOVF p = 0.9454.

### 3. Participant-Level Permutation and Hemisphere Difference-in-Differences (N = 16)
- **Question answered:** Does any exploratory FA signal survive spatially valid, participant-level inference without relying on node independence?
- **Results:** Two participant-level checks survive at N = 16: (1) blind-versus-sighted hemisphere Difference-in-Differences (DiD = +0.0285, t = 2.697, p = 0.0166), and (2) an exact enumeration of all 2¹⁶ = 65,536 participant-level sign flips across the 26 distal ipsilesional FA nodes (obs max |t| = 3.213, exact FWER p = 0.0327; cluster-mass threshold t = 2.131, observed cluster mass 17.097, exact cluster-mass p = 0.0282). Scope boundary: this exact permutation family is scoped to the 26 FA nodes alone and does not adjust for testing across all five diffusion metrics.

### 4. Coordinate-Unit Centroid Displacement and Untrained Control Period (V1→V2)
- **Sensitivity analysis:** Computing the Euclidean shift of each participant's distal tract centroid in the supplied `(x_coords, y_coords, z_coords)` columns reveals a strong correlation between visit-to-visit shift and distal FA change (r = +0.903, R² = 0.816, p = 1.66 × 10⁻⁶). Three participants exceed 10 coordinate units (R013 = 22.37, R017 = 13.46, R023 = 12.38). While all 16 single-subject leave-one-out DiD p-values remain <= 0.0307, excluding those three participants (disp < 10, N = 13) reduces mean FA change to +0.0039 (LMM p = 0.157, paired p = 0.511, DiD p = 0.084).
- **Untrained waiting period (V1→V2, N = 8):** Random-intercept LMMs flag MD (p = 0.0080) and ISOVF (p = 0.0118) during the untrained period, but paired t-tests are null (p = 0.625 and 0.443), and both correlate strongly with coordinate shift (r = 0.970 and 0.947), driven by R012 (28.55 coordinate units). *Scope qualification:* physical millimeter equivalence and causal artifact attribution cannot be established from the supplied CSV coordinates without cross-visit registration metadata.

### Figure 2 · Empirical SE Ratios Across 5 Diffusion Metrics & Centroid Displacement Sensitivity

![Figure 2 · Empirical SE Ratios Across 5 Diffusion Metrics & Centroid Displacement Sensitivity](./figures/fig2_layer2_pseudoreplication_and_displacement.png)

*Left: Across all 5 diffusion metrics (FA, NDI, ODI, MD, ISOVF), high within-scan lag-1 residual autocorrelation (r = 0.93–0.97) coincides with empirically observed participant-level paired-test SEs that are 3.05x–4.10x larger than the random-intercept LMM SEs. Right: Euclidean centroid shift in supplied CSV coordinate units strongly correlates with participant distal FA change (r = +0.903), with three subjects (R013, R017, R023) exceeding 10 coordinate units.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_13/reproduce_audit.py` (`audit_metrics.json`) against the unmodified OSF `36eug` CSV tables.

### 1. Input Artifacts & Cohort Filtering
- **Manuscript:** Willis et al., *Brain Communications* (2024), DOI `10.1093/braincomms/fcae323`, PMCID `PMC11487913`.
- **OSF `36eug` input files:** `all_behaviour_Feb24.csv`, `change_all.csv`, `change_all_distal.csv`, `hMT_distal_data_alltime.csv`, `combined_df.csv`.
- **Cohort exclusions:** Behavioral MRI cohort (N = 18) excludes `R016` and `R021`; HVF subset (N = 16) excludes `R002` and `R014`; distal trained tractometry (N = 16) intersects subjects with both `Pre-Training` and `Post-Training` scans (overlapping in **14 shared participants** with the N = 16 HVF subset); untrained waiting-period control (N = 8) intersects `Pre-Baseline` and `Pre-Training`.

### 2. Statistical Model Specifications
- **Paper random-intercept LMM (`_fit_paper_lmm`):** `smf.mixedlm(f'{metric} ~ tp + nodeID', df, groups=df['subjectID']).fit(reml=True)`. Lag-1 residual autocorrelation computed as median within-(subject, timepoint) Pearson r across consecutive sorted nodes.
- **Participant-level paired & non-parametric tests:** One-sample t-test and Wilcoxon signed-rank test on subject-level mean change across the 26 common distal nodes (nodes 60–85).
- **Exact sign-flip permutation (2^16 = 65,536):** Exhaustive bitmask enumeration of all participant sign vectors across the 16 × 26 blind-hemisphere FA change matrix; two-sided max |t| FWER and contiguous cluster-mass above t_crit = t_{0.975, 15} = 2.13145.
- **Centroid displacement:** Euclidean norm of per-subject mean `(x_coords, y_coords, z_coords)` shift between visits in supplied CSV units (registration metadata not publicly provided).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_13
uv run --frozen python case_13/reproduce_audit.py
uv run --frozen python case_13/make_figures.py
```

### Table 3.1 · Behavioral Gains & Preregistered OLS Regressions (H1–H3)

| Analysis | Metric Key | N | Computed Value |
| --- | --- | --- | --- |
| Motion NDR change (V2→V3) | `c1_ndr_mean_diff` / `c1_ndr_paired_t` / `c1_ndr_paired_p` | 18 | −42.7117 pp (t = 5.4204, p = 4.5920e-05) |
| HVF gross & net area change | `c2_hvf_mean_improve` / `c2_hvf_net_mean` (`c2_hvf_net_p`) | 16 | +28.3094 deg² (p = 0.004581); net +23.6631 (p = 0.020021) |
| Registered H1 (full-tract FA → NDR) | `registered_h1_ols` | 16 | r = −0.266177, R² = 0.07085, p = 0.319022 |
| Registered H2 (V1 FA → HVF) | `registered_h2_ols` | 14 | r = −0.265667, R² = 0.070579, p = 0.358614 |
| Registered H3 (baseline FA → NDR) | `registered_h3_ols` | 16 | r = +0.347466, R² = 0.120732, p₂s = 0.187282 (p₁s = 0.093641) |
| Distal FA → NDR OLS | `distal_fa_ndr_ols` | 16 | r = −0.282662, R² = 0.079898, p = 0.288799 |

### Table 3.2 · Exploratory Distal Tractometry Across All 5 Diffusion Metrics (V2→V3, N = 16, 26 Nodes)

| Metric | Mean Change | LMM SE / p | Paired SE / p (Wilcoxon p) | SE Ratio / Resid Lag-1 AC |
| --- | --- | --- | --- | --- |
| `fa` | +0.019008 | 0.003066 / 5.68e-10 | 0.010146 / 0.080618 (0.116669) | 3.309x / 0.9480 |
| `ndi` | +0.008731 | 0.002684 / 0.001144 | 0.008443 / 0.317493 (0.781952) | 3.145x / 0.9626 |
| `odi` | −0.016205 | 0.003334 / 1.17e-06 | 0.012640 / 0.219315 (0.322510) | 3.791x / 0.9334 |
| `md` | −0.008102 | 0.004253 / 0.056748 | 0.017444 / 0.648970 (0.899933) | 4.102x / 0.9656 |
| `isovf` | +0.000382 | 0.001801 / 0.831985 | 0.005485 / 0.945387 (1.000000) | 3.046x / 0.9522 |

### Table 3.3 · Participant-Level Permutation, DiD, Displacement & Untrained Control Metrics

| Check | Metric Key | Computed Value | Scope & Interpretation |
| --- | --- | --- | --- |
| Full-cohort blind vs. sighted DiD | `full_cohort_did_fa` | mean +0.028486, t = 2.69702, p = 0.016557 | N = 16; all 16 LOO DiD p in 0.007173–0.030662 |
| Exact 65,536-pattern FA sign-flip perm. | `exact_sign_permutation_fa_26nodes` | max \|t\| = 3.21341 (FWER p = 0.032745); cluster mass 17.097 (p = 0.028198) | Scoped to 26 distal FA nodes only |
| Centroid shift vs. FA change | `displacement_sensitivity_coord_units` | r = +0.90312, R² = 0.815631, p = 1.6566e-06 | Top 3: `R013` (22.365), `R017` (13.456), `R023` (12.379) |
| Shift < 10 coord. units subset | `displacement_sensitivity_coord_units.lt10_n_kept` / `displacement_sensitivity_coord_units.lt10_mean_fa_change` / `displacement_sensitivity_coord_units.lt10_fa_paired_p` / `displacement_sensitivity_coord_units.lt10_did_paired_p` | N = 13, mean +0.003881, LMM p = 0.157062, paired p = 0.510527, DiD p = 0.084377 | Registration metadata unavailable to verify mm scale |
| Untrained V1→V2 control (N = 8) | `untrained_v1_v2_distal.metrics.md` / `untrained_v1_v2_distal.metrics.isovf` | MD LMM p = 0.007963 → paired 0.624794 (r_disp = 0.9697); ISOVF 0.011807 → 0.442634 | Excl. `R012` (28.547 units, N = 7): MD mean −0.013886 (p = 0.104459) |
