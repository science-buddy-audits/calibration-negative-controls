# Constructing melanopic light exposure profiles from sparse daily-route measurements

**Independent Audit Brief · `CASE_16`** — **Verdict: Fragile / Substantially Overstated**

*Among mixed indoor/outdoor rules, the big-picture conclusion holds: grouping rules mainly change the spread of daily light doses, not typical centers. A coding bug shifts two scenario medians by over 3,200 lux-hours (lx·h).*

- **Paper:** Tabandeh, Veitch, & Spitschan, npj Biological Timing and Sleep (2026) · Negative Control
- **DOI:** [10.1038/s44323-026-00108-x](https://doi.org/10.1038/s44323-026-00108-x)
- **Full Text:** [PMC13675208](https://pmc.ncbi.nlm.nih.gov/articles/PMC13675208/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_16_audit_brief.pdf](./case_16_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_16
uv run python case_16/reproduce_audit.py
uv run python case_16/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **What held up** | `1.86x wider spread` | Among mixed indoor/outdoor rules, looser grouping widened the central 95% daily dose span 1.86× while keeping simulated medians near the 3-day observed mean. |
| **Coding bug found** | `34x home inflation` | Two bright car-commute illuminance readings (lx) were misfiled as 'Home', inflating morning home brightness 34-fold and shifting two daily dose medians (lx·h). |
| **Unmentioned context** | `26 of 63 smoky` | Over 40% of the 3-day Ottawa measurements carried wildfire-smoke flags in the data files that were not discussed in the paper. |

> [!WARNING]
> **What did we find?**
>
> Among mixed indoor/outdoor rules, the study's broad conceptual takeaway held up: how researchers group sparse daily light readings changes the central 95% spread of simulated daily light doses (lx·h) far more than the typical middle value (unlike pure outdoor-only or indoor-only boundary rules). However, a verified coding mistake misfiled two bright car-commute brightness readings (lx) into the 'Home' category, inflating morning home brightness 34-fold, shifting two scenario daily dose medians upward by over 3,200 lux-hours (lx·h), and adding an artificial half-hour above the 1,000-lux brightness threshold.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Daylight sets the human body clock, affecting sleep and alertness. Because measuring every minute of a day's light exposure with lab-grade tools is hard, researchers collect spot readings along a daily routine and stitch them into thousands of simulated full days. This study tested whether different rules for matching spot readings to half-hour blocks change daily light estimates.

### What was measured and how

The team collected **63 calibrated readings** (**45 indoor**, **18 outdoor**) across **3 days** in Ottawa, Canada, over **22 half-hour slots**. They measured **melanopic illuminance**—instantaneous circadian brightness in **lux (lx)**—and summed it across the day into **daily light dose** in **lux-hours (lx·h)**. From those 63 readings, they simulated **100,000 days** for each of **6 grouping rules**—4 mixed indoor/outdoor rules (unrestricted, broad setting, activity block, exact half-hour slot) plus 2 extreme rules (all-outdoor, all-indoor)—tracking daily dose (lx·h) and hours above 250, 1,000, and 10,000 lx.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Illuminance (lx) vs. dose (lx·h)** | **Illuminance (lx)** is instantaneous circadian brightness at one moment; **daily light dose (lx·h)** multiplies brightness by duration across the full day. |
| **Resampled day profile** | A simulated full day built by randomly drawing one real reading from the allowed pool for each half-hour slot, repeated 100,000 times per rule. |
| **Mean, median & 95% span** | The **observed mean** is the 3-day average dose (44,508.55 lx·h); each rule's **simulated median** is its typical middle day; the **central 95% span** is the gap from 2.5th to 97.5th percentile. |
| **Time above threshold** | How many hours of a simulated day stayed brighter than a cutoff (e.g., 1,000 lx for strong daytime alerting light). |
| **Pool misclassification** | Filing a reading into the wrong activity bucket—here, placing bright daytime car-commute readings inside the dim 'Home' bucket. |

### What our audit found

We ran **800,000 newly generated simulated days**—6 independent 100,000-day original-rule runs plus 2 corrected 100,000-day runs via successive random draws (not replaying identical days)—and audited the raw logs:

1. **The main qualitative idea held up for mixed indoor/outdoor rules.** Across the 4 mixed rules, looser grouping widened the central 95% **spread** far more than it shifted typical **medians** (unlike extreme outdoor-only ~119,891 and indoor-only ~16,558 lx·h rules): unrestricted mixing had a **1.86× wider** central 95% span than exact-slot matching, independent simulation medians closely matched published Table 2 medians, and the 3-day observed mean (44,508.55 lx·h) matched the paper (44,508 lx·h).
2. **A verified coding bug misfiled two bright car-commute readings as 'Home.'** Filing every indoor non-office reading into 'Home' put two bright car readings (7,474.6 and 6,155.2 lx) into Home pools—inflating morning Home mean brightness **34-fold** (51.05 to 1,742.01 lx) and overall Home mean **24-fold** (38.95 to 942.41 lx).
3. **Fixing that bug lowered two daily dose medians and erased an extra half-hour of bright light.** Moving both car rows to Commute cut the broad-context median dose by **3,503.2 lx·h** and activity-block median by **3,277.9 lx·h**, dropping median time above 1,000 lx from **5.5 h to 5.0 h**.
4. **Key 3-day context was omitted.** **26 of 63** (41.3%) readings carried wildfire-smoke flags never discussed in the text (descriptive, not causal), office brightness swung **56.46-fold** across the 3 days, and metadata had only 2 in-car rows across 737 records rather than 3.

> [!NOTE]
> **What should I take away?**
>
> Among mixed indoor/outdoor rules, the big-picture lesson holds: grouping rules mainly change the uncertainty span of simulated daily doses (lx·h), not the typical median. However, a verified coding bug misfiling two bright car readings (lx) as 'Home' distorted two scenario medians by over 3,200 lx·h and added an artificial half-hour above 1,000 lx. Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Tabandeh, Veitch, & Spitschan* (*npj Biological Timing and Sleep*, 2026; PMC13675208), a CODECHECK-certified circadian photobiology study (Certificate 2026-025) constructing 100,000 resampled daily melanopic equivalent daylight illuminance (MEDI, in lx) profiles per rule across 6 slot-assignment rules (22 half-hour slots; integrated daily dose in lx·h; 250, 1,000, and 10,000 lx thresholds) from 63 empirical spectroradiometric measurements collected over 3 observed days in Ottawa, Canada. Our audit generates **800,000** independent simulated profiles (**6** original-rule runs + **2** corrected-rule runs of 100,000 successive RNG draws each, rather than replaying identical simulated profiles). *Scope disclosure:* the complete CODECHECK repository, metadata CSV (737 rows), trajectory workbook, and rooftop radiometer logs are publicly available and reproduced offline.

### 1. Clinical and scientific question
Circadian light modeling increasingly relies on sparse environmental sampling to estimate instantaneous melanopic illuminance (lx), integrated daily melanopic dose (lx·h), and time above illuminance threshold (TAT). This study asked how strongly six slot-assignment rules—four mixed indoor/outdoor rules plus outdoor-only and indoor-only boundary rules—alter daily dose medians, central 95% spans, and TAT metrics.

### 2. What held up
- **Spread-versus-center thesis holds cleanly across mixed indoor/outdoor rules:** Across the four mixed rules, looser pooling primarily widens central 95% dose spread rather than shifting simulated medians (whereas outdoor-only and indoor-only boundary rules intentionally shift medians to ~119.9k and ~16.6k lx·h): the central 95% dose span is **1.8623× wider** under unrestricted pooling (55,466.4 lx·h) than under exact-slot matching (29,783.7 lx·h), closely matching the paper's 1.8693× ratio, while the 3-day observed mean dose closely reproduces the published mean (**44,508.55 vs. 44,508 lx·h**; see Figure 1).
- **Independent simulation medians closely match published Table 2 medians across all six rules:** Published Table 2 vs. independent audit simulation medians (lx·h) are Unrestricted 45,559 vs. 45,483.9, Outdoor-only 119,995 vs. 119,890.9, Indoor-only 16,536 vs. 16,557.7, Exact-slot 44,257 vs. 44,367.1, Broad-context 48,337 vs. 48,444.1, and Activity-block 47,188 vs. 47,176.7.

### 3. What weakens the headline claim
- **Verified car-commute pool bug inflates Home illuminance pools 24–34×:** In the authors' analysis pipeline, classifying every indoor non-office row as Home assigns two bright Indoor (car) commute readings (**7,474.6** and **6,155.2 lx**) into Morning Home and Broad Home pools. This deterministic coding error inflates the Morning Home mean illuminance **34.12-fold** (51.05 to 1,742.01 lx) and the Broad Home mean illuminance **24.20-fold** (38.95 to 942.41 lx).
- **Bug correction shifts two scenario daily dose medians by >3,200 lx·h and removes an extra 0.5 h above 1,000 lx:** Reassigning the two car rows to Commute lowers broad-context simulated median dose by **3,503.2 lx·h** (48,444.1 to 44,940.9 lx·h) and activity-block simulated median dose by **3,277.9 lx·h** (47,176.7 to 43,898.8 lx·h), returning both rules' median TAT > 1,000 lx from **5.5 h to 5.0 h**. This undermines the specific published commute-weight explanation for why those two mixed scenarios had elevated medians.
- **Metadata provenance gaps and 3-day environmental confounding:** Across all 737 metadata rows, only **2** (not 3) Indoor (car) rows exist (mean 6,814.9 vs. hardcoded 6,813.4 lx), and the Excel workbook includes an unmatched 1,184.9 lx value and places 6,155.2 lx in Day 19's 09:00 outdoor slot. In addition, **26 of 63 (41.3%)** trajectory rows carry a 'wildfire smoke' note in staged metadata absent from manuscript discussion (associated with a descriptive, potentially confounded −35.51% lower outdoor MEDI), and office mean illuminance varies **56.46-fold** across the 3 days (96.48 to 5,447.40 lx).

### 4. Clinical and editorial implications
For circadian researchers and lighting-standards committees, the qualitative methodological lesson—that assignment granularity governs dispersion among mixed indoor/outdoor rules—is sound, but the specific published broad-context and activity-block scenario tables (and their 5.5 h TAT > 1,000 lx values) should not be cited without applying the car-pool classification correction. For CODECHECK and journal editors, this case demonstrates that computational reproducibility (re-running code to get the same numbers) is necessary but distinct from semantic code verification.

### 5. What evidence would resolve the uncertainty
Publishing a corrected context-pool classification and updated Table 2, reconciling the 2-versus-3 in-car metadata count, and disclosing the wildfire-smoke conditions and 3-day office illumination variance would fully resolve the audit's findings.

### Figure 1 · Plain-English Summary: Mixed-Rule Spread Holds While Car-Pool Bug Shifts Medians

![Figure 1 · Plain-English Summary: Mixed-Rule Spread Holds While Car-Pool Bug Shifts Medians](./figures/fig1_layer1_plain_english.png)

*Independent simulation medians and central 95% daily dose spans (lx·h; 100,000 profiles/rule across 6 original + 2 corrected runs = 800,000 successive RNG draws, not replayed profiles) for the four mixed indoor/outdoor rules (excluding outdoor-only 119,890.9 and indoor-only 16,557.7 lx·h). Independent medians closely match published Table 2 (45,483.9 vs. 45,559; 44,367.1 vs. 44,257; 48,444.1 vs. 48,337; 47,176.7 vs. 47,188 lx·h), and the 1.8623× unrestricted-vs-exact span ratio holds. Fixing Cell 34 car-commute leakage reduces broad-context (−3,503.2 lx·h) and activity-block (−3,277.9 lx·h) medians near the 44,508.55 lx·h 3-day observed mean and lowers median TAT > 1,000 lx from 5.5 h to 5.0 h.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Qualitative Thesis Intact, Scenario Tables Shifted**
>
> We assign **Fragile** because the paper's headline qualitative conclusion—that mixed indoor/outdoor assignment rules primarily alter central 95% dose spread rather than simulated medians—holds and sharpens after bug correction, whereas two of the six quantitative scenario medians, the 5.5 h TAT > 1,000 lx figures, and the published commute-weight explanation for those elevated medians are artifacts of the verified car-commute pool misclassification.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_16/reproduce_audit.py` (`audit_metrics.json`) using `metadata_jeti_scenes.csv` (63 Ottawa trajectory rows over 3 days), `tailored_trajectory_sequences.xlsx`, and rooftop radiometer logs (see Figure 2).

### Table 2.1 · Summary of Resampling Reproduction, Car-Pool Bug Fix, and Confounding Audit

| Claim / Check | Scope & Design | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Observed Days & Spread Ratio** | 63 obs / 3 days; 100k resampled | Mean **44,508.6 lx·h**; 95% span ratio **1.8623** | Matches paper (**44,508**; **1.8693**); 1/22 exact-slot singleton | Holds |
| **Cell 34 Car-Pool Leakage** | 2 `Indoor (car)` rows → Home | MH mean **51.05 → 1,742.01 lx (34.1×)**; H **24.2×** | Car obs = **7,474.6** & **6,155.2 lx**; deterministic code bug | Bug verified |
| **Broad-Context Scenario Shift** | 100k profiles (Author vs. Fixed) | Median **48,444 → 44,941 lx·h (−3,503)** | TAT > 1,000 lx drops **5.5 h → 5.0 h**; undermines commute-weight claim | Fragile |
| **Activity-Block Scenario Shift** | 100k profiles (Author vs. Fixed) | Median **47,177 → 43,899 lx·h (−3,278)** | TAT > 1,000 lx drops **5.5 h → 5.0 h**; mixed meds 43.9k–45.5k | Fragile |
| **Table 3 & Metadata Provenance** | Excel workbook & 737-row CSV | Combined Δ **28,600.2 → 28,595.7 lx·h** after fix | Only **2/737** car rows (mean 6,814.9 vs. 6,813.4); unmatched 1,184.9 | Minor shift |
| **Wildfire Smoke & Office Ratio** | 3 observed Ottawa days | **26/63 (41.3%)** metadata smoke flag (absent from text) | Descriptive assoc. −35.5% out MEDI; office **56.46×**; Jun14 diff 0.838 | Confounded |

### 1. Empirical Base and Table 2 Independent Simulation Comparison
- **Question answered:** Do the 63 empirical Ottawa spectroradiometric measurements reproduce the observed 3-day mean dose and closely match all six 100,000-profile Table 2 resampling rules under independent Monte Carlo draws?
- **Results:** Filtering `metadata_jeti_scenes.csv` to `Ottawa-CA` `Trajectory` records on June 14, 16, and 19, 2023 yields 63 instantaneous illuminance measurements (lx; 45 indoor, 18 outdoor) across 22 half-hour slots (08:00–18:30, including 1 singleton exact-slot bin). The 3-day **observed mean daily dose** is **44,508.55 lx·h** (published: 44,508 lx·h). Running **6** original-rule simulations of 100,000 profiles each plus **2** corrected-rule simulations of 100,000 profiles each (**800,000** generated profiles total via successive `default_rng(42)` draws—not replayed identical profiles) yields independent simulation medians that closely agree with published Table 2 medians (lx·h): Unrestricted 45,483.9 vs. published 45,559 (95% span 55,466.4), Exact-slot 44,367.1 vs. published 44,257 (95% span 29,783.7; span ratio **1.8623** vs. paper 1.8693), Outdoor-only 119,890.9 vs. published 119,995, Indoor-only 16,557.7 vs. published 16,536, Broad-context 48,444.1 vs. published 48,337, and Activity-block 47,176.7 vs. published 47,188. Similar-center conclusions apply strictly to the four mixed indoor/outdoor rules, not the outdoor-only or indoor-only boundary rules.

### 2. Cell 34 Car-to-Home Pool Misclassification (Deterministic Code Bug)
- **Functional explanation before notation:** To build activity-block and broad-context pools, `trajectory.ipynb` Cell 34 assigns morning indoor rows that do not contain the word `'office'` to Morning Home (`MH`) and general Home (`H`). Because two morning commute illuminance readings labeled `Indoor (car)` (7,474.6 lx and 6,155.2 lx) are indoor and non-office, they leak directly into the dim Home pools—a deterministic coding error unrelated to Monte Carlo sampling noise.
- **Impact of repair:** Removing the two car rows from Home reduces the `MH` pool mean illuminance from 1,742.01 lx to 51.05 lx (34.12× inflation) and the `H` pool mean illuminance from 942.41 lx to 38.95 lx (24.20× inflation). Reassigning them to Commute shifts Broad-context simulated median daily dose from 48,444.1 to 44,940.9 lx·h (**−3,503.2 lx·h**) and Activity-block simulated median daily dose from 47,176.7 to 43,898.8 lx·h (**−3,277.9 lx·h**), while dropping median TAT > 1,000 lx from **5.5 h to 5.0 h** in both rules. Once fixed, all four mixed indoor/outdoor simulated medians sit tightly between 43,898.8 and 45,483.9 lx·h (near the 44,508.55 lx·h observed mean).

### 3. Table 3 Workbook Provenance and 3-Day Environmental Confounding
- **Provenance checks:** Only 2 of 737 rows in `metadata_jeti_scenes.csv` are `Indoor (car)` (mean 6,814.9 lx vs. hardcoded 6,813.4 lx and Methods statement of 3). The workbook also includes an unmatched 1,184.9 lx value and places 6,155.2 lx into Day 19's 09:00 outdoor slot. Fixing these workbook anomalies has only a tiny numerical effect on Table 3's combined median dose delta (28,600.2 → 28,595.7 lx·h; commute 5,517.2 → 5,512.45 lx·h; lunch unchanged at 14,093.6 lx·h).
- **3-day environmental confounding:** Staged metadata carry `'wildfire smoke'` flags on 26/63 (41.3%) measurements—absent from manuscript discussion—coinciding with a descriptive, potentially confounded −35.51% outdoor MEDI difference (not a causal estimate; June 14 rooftop mean 22,554.8 lx, diffuse fraction 0.838 vs. June 16 43,760.2 lx, 0.571 and June 19 44,860.1 lx, 0.549). Separately, office mean illuminance varies **56.46-fold** across the three observed days (277.44, 96.48, and 5,447.40 lx), underscoring the narrow 3-day empirical base.

### Figure 2 · Cell 34 Home-Pool Illuminance Inflation & 3-Day Environmental Confounding

![Figure 2 · Cell 34 Home-Pool Illuminance Inflation & 3-Day Environmental Confounding](./figures/fig2_layer2_car_bug_and_confounding.png)

*Left: Misassigning two Indoor (car) illuminance observations (7,474.6 & 6,155.2 lx) into Home inflates Morning Home mean illuminance 34.12× (51.05 to 1,742.01 lx) and Broad Home mean illuminance 24.20× (38.95 to 942.41 lx). Right: Across the 3 observed Ottawa days, office mean illuminance (MEDI) varies 56.46× and 26/63 observations carry 'wildfire smoke' flags in staged metadata absent from manuscript discussion (a descriptive, potentially confounded −35.51% outdoor MEDI difference, not a causal estimate).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically produced offline by `case_16/reproduce_audit.py` (`audit_metrics.json`, 109 flat keys) against the archived CODECHECK repository `TabandehEtAl_npjBiolTimingSleep_2026`.

### 1. Input Artifacts & Resampling Specification
- **Manuscript:** Tabandeh, Veitch, & Spitschan, *npj Biological Timing and Sleep* (2026), DOI 10.1038/s44323-026-00108-x, PMCID PMC13675208 (CODECHECK Certificate 2026-025).
- **Input files:** `data/metadata_jeti_scenes.csv` (737 total rows; 63 Ottawa Trajectory instantaneous illuminance rows in lx on June 14, 16, and 19, 2023), `tailored_trajectory_sequences.xlsx`, and rooftop radiometer logs.
- **Resampling algorithm (`_run_rule`):** Executes **6** original-rule simulations of 100,000 profiles each plus **2** corrected-rule simulations of 100,000 profiles each (**800,000** generated profiles total) using successive draws from a single `np.random.default_rng(42)` instance (no replay of identical simulated profiles). Each profile spans 22 half-hour slots (dt = 0.5 h, 08:00–18:30), integrating instantaneous illuminance (lx) into daily dose (lx·h) and computing expected dose (`exp_lxh`), median (`med_lxh`), **2.5th percentile** (`p25_lxh` — note: `p25` denotes the **2.5th percentile**, not the 25th percentile), **97.5th percentile** (`p975_lxh`), central 95% span (`span95_lxh = p975 - p25`), and median TAT above 250, 1,000, and 10,000 lx (`tat250_h`, `tat1000_h`, `tat10000_h`).

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_16
uv run --frozen python case_16/reproduce_audit.py
uv run --frozen python case_16/make_figures.py
```

### Table 3.1 · Independent Simulation Scenarios vs. Published Table 2 Medians (8 × 100,000 Profiles; p25 = 2.5th Percentile)

| Assignment Rule (Pub. Table 2 Med.) | Exact `audit_metrics.json` Keys (`p25` = 2.5th pct.) | Expected & Median [2.5%, 97.5%] (lx·h) | 95% Span (lx·h) & TAT >250 / >1k / >10k lx (h) |
| --- | --- | --- | --- |
| Unrestricted (Pub. 45,559) | `orig_unrestricted_exp_lxh`, `orig_unrestricted_med_lxh`, `orig_unrestricted_p25_lxh`, `orig_unrestricted_p975_lxh`, `orig_unrestricted_span95_lxh`, `orig_unrestricted_tat250_h`, `orig_unrestricted_tat1000_h`, `orig_unrestricted_tat10000_h` | Exp 46,628.0; Med 45,483.9 [22,057.7, 77,524.1] | 55,466.4; TAT 6.5 / 5.0 / 2.0 |
| Exact-slot (Pub. 44,257) | `orig_exact_slot_exp_lxh`, `orig_exact_slot_med_lxh`, `orig_exact_slot_p25_lxh`, `orig_exact_slot_p975_lxh`, `orig_exact_slot_span95_lxh`, `orig_exact_slot_tat250_h`, `orig_exact_slot_tat1000_h`, `orig_exact_slot_tat10000_h` | Exp 44,804.9; Med 44,367.1 [30,700.8, 60,484.6] | 29,783.7; TAT 6.5 / 5.0 / 2.0 |
| Outdoor-only (Pub. 119,995) | `orig_outdoor_only_exp_lxh`, `orig_outdoor_only_med_lxh`, `orig_outdoor_only_p25_lxh`, `orig_outdoor_only_p975_lxh`, `orig_outdoor_only_span95_lxh`, `orig_outdoor_only_tat250_h`, `orig_outdoor_only_tat1000_h`, `orig_outdoor_only_tat10000_h` | Exp 120,963.5; Med 119,890.9 [91,521.7, 155,713.9] | 64,192.2; TAT 11.0 / 11.0 / 6.5 |
| Indoor-only (Pub. 16,536) | `orig_indoor_only_exp_lxh`, `orig_indoor_only_med_lxh`, `orig_indoor_only_p25_lxh`, `orig_indoor_only_p975_lxh`, `orig_indoor_only_span95_lxh`, `orig_indoor_only_tat250_h`, `orig_indoor_only_tat1000_h`, `orig_indoor_only_tat10000_h` | Exp 16,893.8; Med 16,557.7 [6,214.4, 29,454.8] | 23,240.4; TAT 4.5 / 3.0 / 0.0 |
| Broad-context — Author (Pub. 48,337) | `orig_broad_context_exp_lxh`, `orig_broad_context_med_lxh`, `orig_broad_context_p25_lxh`, `orig_broad_context_p975_lxh`, `orig_broad_context_span95_lxh`, `orig_broad_context_tat250_h`, `orig_broad_context_tat1000_h`, `orig_broad_context_tat10000_h` | Exp 49,335.6; Med 48,444.1 [30,199.9, 73,159.6] | 42,959.6; TAT 6.5 / 5.5 / 2.0 |
| Broad-context — Fixed (car in Commute) | `fix_broad_context_exp_lxh`, `fix_broad_context_med_lxh`, `fix_broad_context_p25_lxh`, `fix_broad_context_p975_lxh`, `fix_broad_context_span95_lxh`, `fix_broad_context_tat250_h`, `fix_broad_context_tat1000_h`, `fix_broad_context_tat10000_h` | Exp 46,074.9; Med 44,940.9 [28,041.2, 69,287.9] | 41,246.7; TAT 6.5 / 5.0 / 2.0 |
| Activity-block — Author (Pub. 47,188) | `orig_activity_block_exp_lxh`, `orig_activity_block_med_lxh`, `orig_activity_block_p25_lxh`, `orig_activity_block_p975_lxh`, `orig_activity_block_span95_lxh`, `orig_activity_block_tat250_h`, `orig_activity_block_tat1000_h`, `orig_activity_block_tat10000_h` | Exp 48,317.4; Med 47,176.7 [30,473.0, 71,349.7] | 40,876.7; TAT 6.5 / 5.5 / 2.0 |
| Activity-block — Fixed (car in MC) | `fix_activity_block_exp_lxh`, `fix_activity_block_med_lxh`, `fix_activity_block_p25_lxh`, `fix_activity_block_p975_lxh`, `fix_activity_block_span95_lxh`, `fix_activity_block_tat250_h`, `fix_activity_block_tat1000_h`, `fix_activity_block_tat10000_h` | Exp 45,148.8; Med 43,898.8 [27,627.2, 68,285.1] | 40,657.9; TAT 6.5 / 5.0 / 2.0 |

### Table 3.2 · Cell 34 Bug Inflation, Workbook Provenance & 3-Day Confounding Metrics

| Check | Metric Key | Computed Value | Notes |
| --- | --- | --- | --- |
| Observed 3-day mean dose & span ratio | `t1_mean_observed_dose_lxh` / `span95_ratio_unrestricted_vs_exact` | 44,508.55 lx·h / 1.8623 | `n_obs_total = 63` (45 indoor, 18 outdoor); `singleton_exact_slot_bins = 1` |
| Cell 34 Home-pool inflation | `mh_fix_mean_lx` → `mh_orig_mean_lx` / `h_fix_mean_lx` → `h_orig_mean_lx` | 51.05 → 1,742.01 lx (34.12×) / 38.95 → 942.41 lx (24.20×) | Driven by `car_obs_val1_lx = 7474.6` & `car_obs_val2_lx = 6155.2` |
| Scenario median shifts (Broad / Activity) | `broad_context_delta_med_lxh` / `activity_block_delta_med_lxh` | 3,503.2 lx·h / 3,277.9 lx·h | Both drop median TAT > 1,000 lx from 5.5 h to 5.0 h |
| Metadata & Table 3 provenance | `n_car_rows_in_metadata` / `t3_orig_comb_med_lxh` → `t3_fix_comb_med_lxh` | 2 of 737 rows / 28,600.2 → 28,595.7 lx·h | `car_mean_2_lx` = 6,814.9 vs. 6,813.4; `has_unmatched_1184_9_lx = True` |
| Wildfire smoke & office day variation | `wildfire_smoke_obs_n` (`wildfire_smoke_outdoor_medi_pct_diff`) / `office_day_confounding_ratio` | 26/63 (41.3%, −35.51% desc.) / 56.46× | Office MEDI: 277.44, 96.48, 5,447.40 lx; Jun14 rooftop diff frac 0.838 |
