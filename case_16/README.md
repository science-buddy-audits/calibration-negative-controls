# Constructing melanopic light exposure profiles from sparse daily-route measurements

**Independent Audit Brief · `CASE_16`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Tabandeh, Veitch, & Spitschan, npj Biological Timing and Sleep (2026) · Negative Control
- **Published:** npj Biological Timing and Sleep (2026)
- **DOI:** [10.1038/s44323-026-00108-x](https://doi.org/10.1038/s44323-026-00108-x)
- **Full Text:** [PMC13675208](https://pmc.ncbi.nlm.nih.gov/articles/PMC13675208/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_16_audit_brief.pdf](./case_16_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
| **Spread-vs-Center Thesis** | `1.86× Span Ratio` | Unrestricted vs. exact-slot 95% span holds; 3-day mean = 44,508.6 lx·h |
| **Cell 34 Car-Pool Bug** | `−3,503 / −3,278` | Broad-context & activity-block median shift (lx·h); MH mean 34.1× inflated |
| **3-Day Confounding** | `26/63 Smoke; 56.5×` | Metadata smoke flags absent from text (−35.5% desc. assoc.); 56.5× office ratio |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Tabandeh, Veitch, & Spitschan* (*npj Biological Timing and Sleep*, 2026, `PMC13675208`), a CODECHECK-certified circadian photobiology study (Certificate 2026-025) constructing 100,000 resampled daily light-exposure scenarios per rule from 63 calibrated spectroradiometric measurements over 3 observed days in Ottawa, Canada.
>
> - **Layer 1 (Plain English):** Clarifies that the broad spread-vs-center conclusion stays intact while quantitative scenario medians shift once a verified car-commute pool misclassification is fixed.
> - **Layer 2 (Methodological Walkthrough):** Separates the Cell 34 `Indoor (car)` pool error (`7,474.6` & `6,155.2 lx`) from sampling uncertainty, audits Table 3 workbook provenance, and quantifies staged-metadata wildfire smoke flags (absent from manuscript discussion) and day-office confounding.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_16/reproduce_audit.py` (`audit_metrics.json`) on the archived CODECHECK repository.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Tabandeh, Veitch, and Spitschan (2026) evaluated how six slot-assignment rules shape simulated daily melanopic light exposure (across 22 half-hour slots and thresholds of 250, 1,000, and 10,000 lx) by resampling 100,000 synthetic day profiles per rule from 63 empirical calibrated measurements collected over 3 observed days in Ottawa, Canada. Independent execution reproduces all published tables and confirms the broad spread-vs-center conclusion, while uncovering a pool-classification bug and environmental confounders that alter specific quantitative scenario estimates (see Figure 1).

Four findings clarify what stays intact and what shifts:

1. **The broad spread-vs-center thesis holds:** Across the 100,000 resampled scenarios, changing the assignment rule alters distribution spread far more than central tendency—the central 95% dose span is 1.86 times wider under unrestricted pooling (55,466 lx·h) than under exact-slot matching (29,784 lx·h), and the 3-day observed mean dose closely reproduces the published value (44,508.6 vs. 44,508 lx·h).
2. **A verified code bug misclassifies two bright car-commute readings into Home pools:** In `trajectory.ipynb` Cell 34, every indoor non-office row is assigned to Home, sending two bright `Indoor (car)` commute measurements (7,474.6 and 6,155.2 lx) into Morning Home and Broad Home pools. That inflates the Morning Home mean 34.1-fold (51.05 to 1,742.01 lx) and Broad Home mean 24.2-fold (38.95 to 942.41 lx)—a deterministic coding error distinct from Monte Carlo sampling uncertainty.
3. **Fixing the bug removes the elevated scenario medians and extra 0.5 h above 1,000 lx:** Reassigning those two car rows to Commute drops broad-context median dose by 3,503 lx·h (48,444 to 44,941 lx·h) and activity-block median dose by 3,278 lx·h (47,177 to 43,899 lx·h), returning both rules' median time above 1,000 lx from 5.5 h to 5.0 h and undermining the specific published commute-weight explanation for the elevated broad-context and activity-block medians.
4. **Provenance and 3-day environmental confounding warrant caution:** Metadata contain only 2 (not 3) in-car rows across all 737 records, 26 of 63 observations carry a 'wildfire smoke' note in staged metadata that is absent from manuscript discussion (showing a descriptive, potentially confounded 35.5% lower outdoor MEDI rather than a causal estimate), and office mean MEDI varies 56.5-fold across the 3 observed days.

### Figure 1 · Plain-English Summary: Spread-vs-Center Holds While Car-Pool Bug Shifts Medians

![Figure 1 · Plain-English Summary: Spread-vs-Center Holds While Car-Pool Bug Shifts Medians](./figures/fig1_layer1_plain_english.png)

*Across 100,000 resampled profiles built from 63 measurements over 3 Ottawa days, the 1.86× spread ratio (unrestricted vs. exact-slot) holds. Fixing the Cell 34 car-commute leakage drops broad-context (−3,503 lx·h) and activity-block (−3,278 lx·h) medians back near the 44.5k observed mean and returns TAT > 1,000 lx to 5.0 h.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Qualitative Thesis Intact, Scenario Numbers Shift**
>
> The verdict is **Fragile** because the paper's headline qualitative conclusion—that assignment rules primarily change spread rather than central tendency—survives and actually sharpens after bug correction, whereas the specific quantitative scenario medians, the 5.5 h TAT > 1,000 lx figures, and the specific published commute-weight explanation for elevated broad-context and activity-block medians are artifacts of the Cell 34 car-commute misclassification.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_16/reproduce_audit.py` (`audit_metrics.json`) using `metadata_jeti_scenes.csv` (63 Ottawa trajectory rows over 3 days), `tailored_trajectory_sequences.xlsx`, and rooftop radiometer logs (see Figure 2).

| Claim / Check | Scope & Design | Audit Result | Comparator / Sensitivity | Status |
| --- | --- | --- | --- | --- |
| **Observed Days & Spread Ratio** | 63 obs / 3 days; 100k resampled | Mean **44,508.6 lx·h**; 95% span ratio **1.8623** | Matches paper (**44,508**; **1.8693**); 1/22 exact-slot singleton | Holds |
| **Cell 34 Car-Pool Leakage** | 2 `Indoor (car)` rows → Home | MH mean **51.05 → 1,742.01 lx (34.1×)**; H **24.2×** | Car obs = **7,474.6** & **6,155.2 lx**; deterministic code bug | Bug verified |
| **Broad-Context Scenario Shift** | 100k profiles (Author vs. Fixed) | Median **48,444 → 44,941 lx·h (−3,503)** | TAT > 1,000 lx drops **5.5 h → 5.0 h**; undermines commute-weight claim | Fragile |
| **Activity-Block Scenario Shift** | 100k profiles (Author vs. Fixed) | Median **47,177 → 43,899 lx·h (−3,278)** | TAT > 1,000 lx drops **5.5 h → 5.0 h**; mixed meds 43.9k–45.5k | Fragile |
| **Table 3 & Metadata Provenance** | Excel workbook & 737-row CSV | Combined Δ **28,600.2 → 28,595.7 lx·h** after fix | Only **2/737** car rows (mean 6,814.9 vs 6,813.4); unmatched 1,184.9 | Minor shift |
| **Wildfire Smoke & Office Ratio** | 3 observed Ottawa days | **26/63 (41.3%)** metadata smoke flag (absent from text) | Descriptive assoc. −35.5% out MEDI; office **56.46×**; Jun14 diff 0.838 | Confounded |

### Figure 2 · Cell 34 Home-Pool Inflation & 3-Day Environmental Confounding

![Figure 2 · Cell 34 Home-Pool Inflation & 3-Day Environmental Confounding](./figures/fig2_layer2_car_bug_and_confounding.png)

*Left: Misassigning two Indoor (car) observations (7,474.6 & 6,155.2 lx) into Home inflates Morning Home mean 34.1× (51.05 to 1,742.01 lx) and Broad Home mean 24.2× (38.95 to 942.41 lx). Right: Across the 3 observed Ottawa days, office mean MEDI varies 56.5× and 26/63 observations carry 'wildfire smoke' flags in staged metadata absent from manuscript discussion (a descriptive, potentially confounded −35.5% outdoor MEDI difference, not a causal estimate).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_16/reproduce_audit.py` (`audit_metrics.json`) using `TabandehEtAl_npjBiolTimingSleep_2026` in `data/case_16/`.

### 1. Executed Metrics (`case_16/reproduce_audit.py` → `audit_metrics.json`)
- **Empirical Base & Resampling Structure:** `63` calibrated measurements (`45` indoor, `18` outdoor) over `3` observed days in Ottawa, Canada (`2023-06-14`, `2023-06-16`, `2023-06-19`), `22` half-hour schedule slots (`08:00–18:30`), `6` assignment rules, `100,000` resampled simulated profiles per rule (`default_rng(42)`), thresholds `250 / 1,000 / 10,000 lx`. Observed 3-day mean dose = `44,508.55 lx·h` (paper: `44,508`). Exact-slot matching includes `1` singleton bin out of `22`.
- **Table 2 Reproduction (Author Code) vs. Car-Pool Fix:** Unrestricted median `45,483.9` [`22,057.7–77,524.1`], span `55,466.4`, TAT `6.5 / 5.0 / 2.0 h`; Outdoor-only `119,890.9` [`91,521.7–155,713.9`], TAT `11.0 / 11.0 / 6.5 h`; Indoor-only `16,557.7` [`6,214.4–29,454.8`], TAT `4.5 / 3.0 / 0.0 h`; Exact-slot `44,367.1` [`30,700.8–60,484.6`], span `29,783.7`, TAT `6.5 / 5.0 / 2.0 h` (span ratio = `1.8623` vs. paper `1.8693`). Cell 34 misassigns `Indoor (car)` rows (`7,474.6` & `6,155.2 lx`) into `MH`/`H`, inflating `MH` mean `51.05 → 1,742.01 lx` (`34.12×`) and `H` mean `38.95 → 942.41 lx` (`24.20×`). Under car-pool repair, Broad-context shifts from `48,444.1` [`30,199.9–73,159.6`], TAT `6.5 / 5.5 / 2.0 h` to `44,940.9` [`28,041.2–69,287.9`], TAT `6.5 / 5.0 / 2.0 h` (`-3,503.2 lx·h`); Activity-block shifts from `47,176.7` [`30,473.0–71,349.7`], TAT `6.5 / 5.5 / 2.0 h` to `43,898.8` [`27,627.2–68,285.1`], TAT `6.5 / 5.0 / 2.0 h` (`-3,277.9 lx·h`).
- **Table 3 Provenance & Environmental Confounding:** Only `2/737` `Indoor (car)` rows exist in `metadata_jeti_scenes.csv` (mean `6,814.9 lx` vs. hardcoded `6,813.4 lx` and Methods claim of 3); workbook contains unmatched `1,184.9 lx` and places `6,155.2 lx` in Day 19's 09:00 outdoor slot. Fixing provenance shifts Table 3 combined median Δ dose from `28,600.2` to `28,595.7 lx·h` (commute `5,517.2 → 5,512.45`, lunch `14,093.6`). Staged metadata contain `wildfire smoke` flags on `26/63` (`41.3%`) rows that are absent from manuscript discussion, with a descriptive, potentially confounded outdoor MEDI difference of `-35.51%` (not a causal estimate; June 14 rooftop mean `22,554.8 lx`, diffuse fraction `0.838` vs. June 16 `43,760.2 lx`, `0.571` and June 19 `44,860.1 lx`, `0.549`). Office mean MEDI varies `56.46×` across days (`277.44`, `96.48`, `5,447.40 lx`).
