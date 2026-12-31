# Warning 'Don't spread' versus 'Don't be a spreader' to prevent the COVID-19 pandemic

**Independent Audit Brief · `CASE_15`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Yonemitsu et al., Royal Society Open Science (2020) · Negative Control
- **Published:** Royal Society Open Science (2020)
- **DOI:** [10.1098/rsos.200793](https://doi.org/10.1098/rsos.200793)
- **Full Text:** [PMC7540770](https://pmc.ncbi.nlm.nih.gov/articles/PMC7540770/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_15_audit_brief.pdf](./case_15_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Primary RCT & TOST (±0.5)** | `F = 0.72 / 0.51` | Planned spreading vs. control TOST ±0.50 (p ≤ 1.3e-8) holds cleanly |
| **PVD-PI Sign Reversal** | `d = −0.29 → +0.20` | analysis.R L325–338 omits reverse-scoring; α flips −0.098 → +0.860 |
| **PVD-GA & df Provenance** | `d = +0.04 → +0.76` | 18.3× shift after fix (α −0.025 → 0.769); archived df=2,684 vs 3,177 |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Yonemitsu et al.* (*Royal Society Open Science*, 2020, `PMC7540770`), a Stage 2 Registered Report testing COVID-19 infection-prevention messaging (N = 1,104) alongside a pre- vs. during-pandemic Perceived Vulnerability to Disease (PVD) comparison (`N_before = 1,382`, `N_after = 1,304`) in Wave 2 of our negative-control calibration batch.
>
> - **Layer 1 (Plain English):** Preserves the clean replication of the primary randomized messaging null and planned equivalence tests while explaining the verified secondary PVD reverse-scoring bug and the unreconciled `df` provenance gap.
> - **Layer 2 (Methodological Walkthrough):** Explicitly separates comparison-pair status (planned `spreading vs. control` vs. post-hoc `spreading vs. spreader` and `spreader vs. control`) from equivalence-margin status (`±0.50` preregistered, `±0.32` power-implied, `±0.17` post-hoc literature), alongside bugged vs. corrected PVD subscales.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_15/reproduce_audit.py` (`audit_metrics.json`) on the archived OSF release (`COVID19_analysis.zip`).

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Yonemitsu et al. (2020) tested whether framing COVID-19 prevention messages around personal identity ('Don't be a spreader') versus action ('Don't spread') or a control message changed infection-prevention intentions or behaviors in 1,104 Japanese adults, and also compared Perceived Vulnerability to Disease (PVD) before versus during the pandemic. Independent replication confirms that the primary experiment holds cleanly, while uncovering a reverse-scoring code error that flips the secondary PVD conclusion (see Figure 1).

Four checks clearly separate the intact primary experiment from the flawed secondary analysis:

1. **Primary messaging null and planned equivalence hold cleanly:** Across the 1,104 randomized participants, neither infection-prevention intention (F = 0.725, p = 0.485) nor behavior (F = 0.506, p = 0.603) differed across message arms. The planned `spreading vs. control` TOST equivalence test at the preregistered ±0.50 bound passes strongly for both intention (`|t|(747) = 5.633`, p = 1.25 × 10⁻⁸) and behavior (`|t|(747) = 6.073`, p = 1.00 × 10⁻⁹), and survives ANCOVA, Kruskal-Wallis, mixed-effects, and non-ceiling checks.
2. **Comparison-pair status and equivalence-margin status must be separated:** Only `spreading vs. control` was planned; `spreading vs. spreader` and `spreader vs. control` were post-hoc comparisons. Across margins, both the planned pair and the two post-hoc pairs pass at the preregistered ±0.50 bound and the power-implied ±0.32 sensitivity margin (worst-of-3-pair p ≤ 0.0008), whereas at the tighter post-hoc ±0.17 literature sensitivity margin cited in the Discussion, the planned pair does not pass (intention p = 0.128, behavior p = 0.058; worst-of-3-pair p = 0.128 / 0.080).
3. **A verified coding bug in `analysis.R` (lines 325–338) reverses the secondary PVD finding:** The authors correctly reverse-coded six during-pandemic PVD items into a new table (`PVDchange.after`), but then accidentally computed subscale means from the un-reversed table (`PVD.after`). That bug produced negative internal reliability (Cronbach's α = −0.098 and −0.025) and made Perceived Infectability appear lower during COVID-19 (d = −0.287). Fixing it flips Perceived Infectability to higher during COVID-19 (d = +0.200, α = 0.860) and increases Germ Aversion from a non-significant d = +0.042 to a large d = +0.760 (α = 0.769).
4. **An unreconciled sample-size provenance gap remains:** Although the manuscript and archived CSVs both report 1,382 pre-pandemic and 1,304 during-pandemic PVD respondents (df = 2,684), the paper's PVD t-tests report df = 3,177—493 observations higher than the archived files. Unavailable provenance prevents reconciling this discrepancy.

### Figure 1 · Plain-English Summary: Primary RCT Null Holds While Secondary PVD Reverses

![Figure 1 · Plain-English Summary: Primary RCT Null Holds While Secondary PVD Reverses](./figures/fig1_layer1_plain_english.png)

*Primary messaging null findings and preregistered TOST (±0.5) hold cleanly (N = 1,104). In the secondary pre- vs. during-COVID PVD comparison (df = 2,684), fixing the analysis.R L325–338 reverse-scoring omission flips Perceived Infectability from d = −0.287 to +0.200 and raises Germ Aversion from d = +0.042 (NS) to +0.760.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Primary Holds, Secondary Reversed**
>
> The verdict is **Fragile** because the primary experimental null findings and planned `spreading vs. control` TOST ±0.50 equivalence claims reproduce cleanly and robustly, whereas the preregistered secondary PVD comparison and its Discussion interpretation are reversed by a verified coding error in `analysis.R` (lines 325–338) alongside an unreconciled `df = 2,684` vs. `3,177` provenance discrepancy.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_15/reproduce_audit.py` (`audit_metrics.json`) on `COVID19_analysis.zip` (`dataset.csv`, `PVD_before.csv`, `PVD_after.csv`, and `analysis.R`), separating comparison-pair status from equivalence-margin status and primary RCT tests from secondary PVD checks (see Figure 2).

| Claim / Check | Scope & Design | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Primary IP-Intention ANOVA** | 3-arm RCT (N=1,104) | **F(2,1101) = 0.7246**, p = 0.4848, ηp² = 0.00131 | ANCOVA p=0.652; KW p=0.619; LMM p=0.484; non-ceiling p=0.123 | Holds |
| **Primary IP-Behaviour ANOVA** | 3-arm RCT (N=1,104) | **F(2,1101) = 0.5056**, p = 0.6033, ηp² = 0.00092 | ANCOVA p=0.488; KW p=0.784; LMM p=0.603; W1 α = **0.5371** | Holds |
| **Planned TOST (`spreading vs. control`)** | Planned pair; prereg. ±0.50 vs. sensitivity margins | Prereg. **±0.50**: Int \|t\|(747)=5.633 (p=1.25e-8), Beh \|t\|(747)=6.073 (p=1.00e-9) | Power **±0.32** passes (p=7.66e-4 / 1.57e-4); lit. **±0.17** fails (p=0.128 / 0.058) | Holds (±0.50) |
| **Post-Hoc Pairs & Worst-of-3 TOST** | Post-hoc `spdg vs. spdr` & `spdr vs. ctrl` | All 3 pairs pass **±0.50** (worst p=1.25e-8 / 1.99e-9) & **±0.32** (worst p=7.66e-4 / 2.72e-4) | Post-hoc lit. **±0.17** worst-of-3 p = **0.1281** (Int) / **0.0801** (Beh) | Boundary |
| **Secondary PVD-PI (L325–338)** | Pre (1,382) vs. During (1,304) | Bugged **d = −0.2873** (α = −0.098) → Fixed **d = +0.2004** (α = **0.860**) | Shift **+0.4877 d**; balanced F/R d=+0.232; female baseline p=0.0067 | Sign flip |
| **Secondary PVD-GA (L325–338)** | Pre (1,382) vs. During (1,304) | Bugged **d = +0.0416** (p = 0.282, α = −0.025) → Fixed **d = +0.7603** (α = **0.769**) | **18.28×** ratio; female baseline d = +0.554 (p = 2.54e-26) | Bug shift |
| **PVD Degrees of Freedom Gap** | Archived CSVs vs. Manuscript | Archived **df = 2,684** (1,382 + 1,304 − 2) | Manuscript reports **df = 3,177** (+493 obs); unavailable provenance prevents reconciliation | Unreconciled |

### Figure 2 · Primary TOST (Pair Status vs. Margin Status) & Secondary PVD Reliability Proof

![Figure 2 · Primary TOST (Pair Status vs. Margin Status) & Secondary PVD Reliability Proof](./figures/fig2_layer2_tost_and_pvd_alpha.png)

*Left: Separates the planned comparison (spreading vs. control) from worst-of-3-pair summaries (which include post-hoc spreading vs. spreader and spreader vs. control) across preregistered ±0.50, power-implied ±0.32, and post-hoc literature ±0.17 margins. Right: Un-reversed PVD.after produces negative Cronbach's α (−0.098, −0.025); applying PVDchange.after restores valid reliability (0.860, 0.769).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_15/reproduce_audit.py` (`audit_metrics.json`) using `osf_dc7rs/COVID19_analysis.zip` in `data/case_15/`.

### 1. Executed Metrics (`case_15/reproduce_audit.py` → `audit_metrics.json`)
- **Primary RCT Randomization & Balance (N = 1,104):** `control = 409`, `spreader = 355`, `spreading = 340`; birthday-calendar chi-square = `4.0304` (`p = 0.1333`; naive uniform `chi2 = 7.1576`, `p = 0.0279`); Wave 1 baseline balance `p = 0.6497` (IP-intention) and `p = 0.9346` (IP-behaviour).
- **Primary Outcomes & Pair-Specific TOST (All 3 Pairs × 2 Outcomes × 3 Margins):** IP-intention `F(2, 1101) = 0.7246` (`p = 0.4848`, `eta_p2 = 0.00131`, W1 `alpha = 0.8860`, ANCOVA `p = 0.6515`, KW `p = 0.6185`, LMM `p = 0.4838`, non-ceiling `n = 448` `p = 0.1226`). Planned `spreading vs. control` (`df = 747`, `diff = +0.05345`, `d = +0.08660`): preregistered `±0.50` `|t| = 5.633` (`p = 1.2547e-08`), power-implied `±0.32` `|t| = 3.180` (`p = 7.6595e-04`), post-hoc lit. `±0.17` `|t| = 1.136` (`p = 0.128070`). Post-hoc `spreading vs. spreader` (`df = 693`, `d = +0.05344`): `±0.50` `|t| = 5.885` (`p = 3.1014e-09`), `±0.32` `p = 2.3612e-04`, `±0.17` `p = 0.062495`. Post-hoc `spreader vs. control` (`df = 762`, `d = +0.03684`): `±0.50` `|t| = 6.385` (`p = 1.4890e-10`), `±0.32` `p = 5.1592e-05`, `±0.17` `p = 0.033396`. IP-behaviour `F(2, 1101) = 0.5056` (`p = 0.6033`, `eta_p2 = 0.00092`, W1 `alpha = 0.5371`, ANCOVA `p = 0.4877`, KW `p = 0.7841`, LMM `p = 0.6025`). Planned `spreading vs. control` (`df = 747`, `diff = -0.03502`, `d = -0.05433`): `±0.50` `|t| = 6.073` (`p = 1.0018e-09`), `±0.32` `|t| = 3.620` (`p = 1.5731e-04`), `±0.17` `|t| = 1.576` (`p = 0.057722`). Post-hoc `spreading vs. spreader` (`df = 693`, `d = +0.01536`): `±0.50` `|t| = 6.387` (`p = 1.5527e-10`), `±0.32` `p = 3.3010e-05`, `±0.17` `p = 0.020968`. Post-hoc `spreader vs. control` (`df = 762`, `d = -0.06805`): `±0.50` `|t| = 5.955` (`p = 1.9875e-09`), `±0.32` `p = 2.7155e-04`, `±0.17` `p = 0.080148`.
- **Secondary PVD Coding Bug (`analysis.R` L325–338, `df = 2,684` vs. Manuscript `df = 3,177`):** `PVDchange.after <- PVD.after` reverse-codes 6 items (`PVD2, PVD4, PVD5, PVD10, PVD12, PVD15`), but `PVDa.sum <- PVD.after` computes means from un-reversed `PVD.after`. Perceived Infectability (`M_before = 3.8302`): bugged `M_after = 3.5673`, `d = -0.2873`, `t(2684) = -7.4418`, `p = 1.33e-13`, `alpha = -0.0982`, `mean_r = -0.0154` → corrected `M_after = 4.0635`, `d = +0.2004`, `t(2684) = +5.1904`, `p = 2.2556e-07`, `alpha = 0.8601`, `mean_r = 0.4769` (shift `+0.4877 d`; balanced F/R `d = +0.2319`, `p = 2.1415e-09`; forward-only diff `+0.0123`, `p = 0.8006` vs. reverse-only `+0.5281`, `p = 2.8711e-25`; female-only baseline `p = 0.006705`). Germ Aversion (`M_before = 4.3298`): bugged `M_after = 4.3637`, `d = +0.0416`, `t(2684) = +1.0770`, `p = 0.2816`, `alpha = -0.0247`, `mean_r = 0.0011` → corrected `M_after = 5.1030`, `d = +0.7603`, `t(2684) = +19.6933`, `p = 9.4506e-81`, `alpha = 0.7686`, `mean_r = 0.2944` (`18.28×` ratio; female-only baseline `d = +0.5543`, `p = 2.5413e-26`). Archived `df = 2,684` (`1,382 + 1,304 - 2`) leaves a `493`-observation discrepancy versus manuscript `df = 3,177`; unavailable provenance prevents reconciling the source of this gap.
