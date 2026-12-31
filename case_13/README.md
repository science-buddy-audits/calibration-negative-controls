# Rehabilitating homonymous visual field deficits: white matter markers of recovery—stage 2 registered report

**Independent Audit Brief · `CASE_13`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Willis et al., Brain Communications (2024) · Stage 2 Registered Report
- **Published:** Brain Communications (2024)
- **DOI:** [10.1093/braincomms/fcae323](https://doi.org/10.1093/braincomms/fcae323)
- **Full Text:** [PMC11487913](https://pmc.ncbi.nlm.nih.gov/articles/PMC11487913/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_13_audit_brief.pdf](./case_13_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Dual Verdict Record** | `Rev.1 INV \| PE FRAG` | Frozen Rev. 1 automated: INVALIDATED; Independent Post-Execution Review endorses FRAGILE (distinct records) |
| **Behavior & Reg. H1–H3** | `Beh. & H1–H3 Repr.` | Mean NDR change -42.7 pp (p=4.59e-5); H1 p=0.3190, H2 p=0.3586, H3 p=0.1873 (1s 0.0936) |
| **Distal FA & SE Ratios** | `DiD p = 0.0166` | SE ratios 3.05x–4.10x (lag-1 AC 0.93–0.97); 65,536-perm FWER p=0.0327; <10-unit N=13 p=0.5105 |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide & Dual Verdict Record**
>
> This brief audits *Willis et al.* (*Brain Communications*, 2024, `PMC11487913`), a Stage 2 Registered Report investigating diffusion MRI white-matter tractometry biomarkers of visual-field recovery in chronic post-stroke homonymous hemianopia (N = 18 MRI behavioral, N = 16 distal tractometry cohort).
>
> - **Dual Verdict Record (Distinct Records):** **Frozen Rev. 1 Automated Verdict: `INVALIDATED`** (preserved unchanged as the frozen automated pipeline record). **Independent Post-Execution Scientific Review Endorsement: `FRAGILE`** on the exploratory distal neuroimaging claim, because behavioral gains replicate, the reported nonsignificant H1–H3 regressions reproduce, and participant-level full-cohort DiD (`p = 0.0166`) and exact 65,536-pattern FA sign-flip permutations (`FWER p = 0.0327`) remain below 0.05 at N = 16.
> - **Layer 1 (Plain English):** Behavioral training gains replicate, and the reported nonsignificant H1–H3 regressions reproduce (nonsignificance does not establish the absence of an association). The exploratory distal tract random-intercept LMM assumes conditional independence of 26 adjacent node residuals despite lag-1 autocorrelation of 0.93–0.97, yielding substantially smaller SEs than participant-level paired tests.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side breakdown across all 5 diffusion metrics, empirical paired-to-LMM SE ratios (3.05x–4.10x), exact 65,536-pattern permutations, full-cohort DiD, and coordinate-unit displacement sensitivity.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_13/reproduce_audit.py` (`audit_metrics.json`) on the unmodified OSF `36eug` CSV tables.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Willis et al. (2024) conducted a Stage 2 Registered Report testing whether 6 months of visual motion training improves sight after stroke and whether diffusion MRI white-matter metrics predict or track recovery. Independent offline replication separates what replicates cleanly from where the exploratory imaging statistics are sensitive to modeling assumptions (see Figure 1).

Four core findings emerge from the deterministic re-analysis of the original OSF dataset:

1. **Behavioral gains replicate, and the reported nonsignificant H1–H3 regressions reproduce:** Stroke survivors improved substantially in motion discrimination (N = 18, mean NDR change = -42.7 percentage points, paired p = 4.59 × 10⁻⁵) and net Humphrey Visual Field area (N = 16, p = 0.020). All three pre-registered white-matter regressions reproduce their reported nonsignificant results directly—H1 (N = 16, p = 0.3190), H2 (N = 14, p = 0.3586), and H3 (N = 16, two-sided p = 0.1873; positive one-sided p = 0.0936)—noting that nonsignificance in a small sample does not prove the absence of an association.
2. **Exploratory distal LMM relies on conditional residual independence across 26 correlated nodes:** The paper's positive exploratory neuroimaging claim—that training increases FA and NDI and lowers ODI along 26 distal nodes of the ipsilesional dLGN–hMT+ tract—fits a random-intercept mixed model. Rather than assuming complete independence of all observations, this model accounts for a subject-level intercept shift while assuming conditional independence of node-level residuals within each scan. Because adjacent node residuals remain strongly autocorrelated (median lag-1 r = 0.93–0.97 across the 5 metrics), empirically observed participant-level paired-difference SEs are 3.05x to 4.10x larger than the LMM SEs (reflecting different modeling assumptions rather than establishing exact true sampling uncertainty), and participant-level paired t-tests are non-significant across all five diffusion metrics (FA p = 0.0806, NDI p = 0.3175, ODI p = 0.2193, MD p = 0.6490, ISOVF p = 0.9454).
3. **Participant-level permutation and hemisphere contrast still survive at N = 16:** Full-cohort blind-versus-sighted difference-in-differences (DiD = +0.0285, p = 0.0166) and an exact enumeration of all 65,536 participant sign-flip permutations across the 26 distal FA nodes (FWER p = 0.0327; cluster-mass p = 0.0282) remain below 0.05.
4. **Sensitivity to large coordinate-unit shifts:** Three participants (R013, R017, R023) show large inter-visit centroid shifts in supplied CSV coordinate units (12.4 to 22.4 units), correlating strongly with FA change (r = +0.903). Excluding these three (N = 13) attenuates mean FA change to +0.0039 (paired p = 0.5105, DiD p = 0.0844), though physical millimeter scale and causal artifact attribution cannot be established without cross-visit registration metadata.

### Figure 1 · Plain-English Summary: Exploratory Distal FA Inference Across Statistical Methods

![Figure 1 · Plain-English Summary: Exploratory Distal FA Inference Across Statistical Methods](./figures/fig1_layer1_plain_english.png)

*Assuming conditionally independent residuals across 26 contiguous tract nodes given a subject random intercept yields p = 5.68e-10, whereas a participant-level paired t-test is non-significant (p = 0.0806). However, full-cohort blind-vs-sighted DiD (p = 0.0166) and exact 65,536-pattern FA sign-flip permutations (FWER p = 0.0327, cluster-mass p = 0.0282) remain nominally significant at N = 16 before excluding large coordinate-unit shifts (N = 13, p = 0.5105).*

> [!WARNING]
> **Distinct Verdict Records: Frozen Rev. 1 ('INVALIDATED') vs. Post-Execution Review ('FRAGILE')**
>
> **Frozen Rev. 1 Automated Verdict: `INVALIDATED`** (preserved unchanged as the automated pipeline record). **Independent Post-Execution Scientific Review: `FRAGILE`** (endorsed separately for the exploratory neuroimaging claim). While within-scan residual autocorrelation (r = 0.93–0.97) and 3.05x–4.10x paired-to-LMM SE ratios make the exploratory distal LMM fragile, the distal analysis is explicitly exploratory, behavioral gains replicate, the reported nonsignificant H1–H3 regressions reproduce, and full-cohort DiD (p = 0.0166) and exact 65,536-pattern FA sign-flip permutations (FWER p = 0.0327) survive at N = 16.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_13/reproduce_audit.py` (`audit_metrics.json`) on the unmodified OSF `36eug` tables (see Figure 2).

| Claim / Check | Design / Scope | Audit Result | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **Behavioral Gains (C1, C2)** | Paired t (N=18 NDR; N=16 HVF) | Mean NDR change = -42.7 percentage points (p=4.59e-5); Net HVF +23.7 deg² (p=0.020) | HVF~NDR p=0.036 (excl. R011 p=0.107) | Replicates |
| **Pre-Registered OLS (H1–H3)** | Full-tract FA vs. recovery | H1 p=0.3190 (N=16); H2 p=0.3586 (N=14); H3 p₂s=0.1873 (p₁s=0.0936) | Distal FA vs. NDR OLS p=0.289 (N=16); null ≠ proof of absence | Reproduces |
| **Exploratory Distal LMM vs. Paired t** | V2→V3, 26 nodes, 5 metrics (N=16) | LMM FA p=5.68e-10 → Paired p=0.0806 (NDI 0.317, ODI 0.219) | Empirical SE ratio 3.05x–4.10x; lag-1 AC r=0.93–0.97 | Fragile |
| **Exact 65,536-Perm & Full DiD** | N=16, 26 distal FA nodes only | DiD +0.0285 (p=0.0166); FWER p=0.0327; Cluster p=0.0282 | Scoped to 26 FA nodes (not multi-metric) | Survives (N=16) |
| **Centroid Shift Sensitivity** | Supplied CSV coord. units (N=16) | r = +0.903 (R²=0.816, p=1.66e-6); Top 3: 22.4, 13.5, 12.4 | All 16 LOO DiD p ≤ 0.031; <10 units (N=13) FA p=0.511 | Sensitive |
| **Untrained Period (V1→V2)** | Distal MD & ISOVF (N=8) | MD LMM p=0.008 → Paired p=0.625; ISOVF 0.012 → 0.443 | Excl. R012 (28.5 units, N=7): MD -0.0139 (p=0.105) | Fragile |

### Figure 2 · Empirical SE Ratios Across 5 Diffusion Metrics & Centroid Displacement Sensitivity

![Figure 2 · Empirical SE Ratios Across 5 Diffusion Metrics & Centroid Displacement Sensitivity](./figures/fig2_layer2_pseudoreplication_and_displacement.png)

*Left: Across all 5 diffusion metrics (FA, NDI, ODI, MD, ISOVF), high within-scan lag-1 residual autocorrelation (r = 0.93–0.97) coincides with empirically observed participant-level paired-test SEs that are 3.05x–4.10x larger than the random-intercept LMM SEs. Right: Euclidean centroid shift in supplied CSV coordinate units strongly correlates with participant distal FA change (r = +0.903), with three subjects (R013, R017, R023) exceeding 10 coordinate units.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_13/reproduce_audit.py` (`audit_metrics.json`) using `all_behaviour_Feb24.csv`, `change_all.csv`, `change_all_distal.csv`, `hMT_distal_data_alltime.csv`, and `combined_df.csv` from OSF `36eug`.

### 1. Executed Metrics (`case_13/reproduce_audit.py` → `audit_metrics.json`)
- **Primary Registered OLS (Executable):** H1 (`change_fa_hMT` → `change_motion_improve_ndr_pos`, N = 16): `r = -0.2662`, `R² = 0.0709`, `p = 0.319022`; H2 (`change_fa_v1` → `area_improve_hvf`, N = 14): `r = -0.2657`, `R² = 0.0706`, `p = 0.358614`; H3 (`baseline_fa_hMT` → `change_motion_improve_ndr_pos`, N = 16): `r = +0.3475`, `R² = 0.1207`, two-sided `p = 0.187282` (matching printed `p = 0.19`), positive one-sided `p = 0.093641`. Mean NDR change = `-42.7117` percentage points (`t = 5.4204`, `p = 4.59e-5`, N = 18).
- **All 5 Exploratory Distal Diffusion Metrics (V2→V3, N = 16, 26 nodes):** Random-intercept LMM assumes conditional independence of node residuals; empirically observed participant-level paired-test SEs are 3.05x–4.10x larger alongside residual lag-1 autocorrelation of `0.93–0.97`: FA mean `+0.019008` (LMM `p = 5.68e-10`, resid lag-1 AC `0.9480`, SE ratio `3.309x`, paired `p = 0.080618`, Wilcoxon `p = 0.1167`); NDI `+0.008731` (LMM `p = 0.00114`, AC `0.9626`, SE ratio `3.145x`, paired `p = 0.317493`); ODI `-0.016205` (LMM `p = 1.17e-6`, AC `0.9334`, SE ratio `3.791x`, paired `p = 0.219315`); MD `-0.008102` (AC `0.9656`, SE ratio `4.102x`, paired `p = 0.648970`); ISOVF `+0.000382` (AC `0.9522`, SE ratio `3.046x`, paired `p = 0.945387`).
- **Exact 2¹⁶ = 65,536 Sign-Flip Enumeration (26 Distal FA Nodes Only):** Observed `max |t| = 3.21341`, exact FWER `p = 0.032745`; cluster threshold `t = 2.13145`, observed max cluster mass `17.097`, exact cluster-mass `p = 0.028198`. Full-cohort blind-vs-sighted DiD = `+0.028486` (`t = 2.69702`, `p = 0.016557`).
- **Coordinate-Unit Displacement Sensitivity:** Euclidean shifts in supplied `(x_coords, y_coords, z_coords)` columns yield top-3 shifts `R013 = 22.365`, `R017 = 13.456`, `R023 = 12.379` (`r = +0.90312`, `R² = 0.81563`, `p = 1.66e-6`). Leave-one-out DiD stays `p <= 0.0307` across all 16 single-subject drops; threshold `<10` coord. units (N = 13) gives mean FA `+0.003881`, LMM `p = 0.1571`, paired `p = 0.5105`, DiD `p = 0.0844`. Physical millimeter equivalence and causal artifact attribution require unprovided registration metadata.
