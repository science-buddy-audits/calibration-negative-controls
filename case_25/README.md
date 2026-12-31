# Concordant inter-laboratory derived concentrations of ceramides in human plasma reference materials via authentic standards

**Independent Audit Brief · `CASE_25`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Torta et al., Nature Communications (2024) · Negative Control (Wave 2)
- **Published:** Nature Communications (2024)
- **DOI:** [10.1038/s41467-024-52087-x](https://doi.org/10.1038/s41467-024-52087-x)
- **Full Text:** [PMC11449902](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449902/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_25_audit_brief.pdf](./case_25_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_25
uv run python case_25/reproduce_audit.py
uv run python case_25/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **SRM 1950 Inter-Lab CV** | `8.3% – 13.7% CV` | All 4 ceramides <14% across 29–34 retained workbooks (27–30 unique labs post-filter) |
| **Non-Authentic IS Impact** | `11.3% → 58.3% CV` | Normalizing Cer 24:0 to non-authentic D7-Cer 16:0 inflates CV 5.16-fold (n=34) |
| **SRM 1950 Recalibration** | `2.1x – 6.2x Drop` | Mean CV fold-reduction: DB 6.23x, hTAG 2.66x, YAA 2.12x (survives LOO) |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Torta et al.* (*Nature Communications*, 2024, `PMC11449902`), a 34-laboratory International Lipidomics Society targeted LC-MS/MS ring trial quantifying four clinical biomarker ceramides in NIST human plasma reference materials.
>
> - **Layer 1 (Plain English):** Independent recomputation from all 39 raw Excel workbooks confirms that authentic stable-isotope standards keep inter-laboratory CVs below 14%, non-authentic normalization inflates CV more than 5-fold, and SRM 1950 recalibration dramatically harmonizes cross-lab measurements.
> - **Layer 2 (Methodological Walkthrough):** Exact workbook-level vs unique-lab CVs (34 unique labs pre-filter; 27–30 post-filter), intra-lab CV discrepancy disclosure, calibration stoichiometry (no statistically detectable vendor differences), SOP vs OTHER mean concordance, lab-clustered outlier inference, and matched paired fold changes.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_25/reproduce_audit.py` (`audit_metrics.json`) directly from the 39 raw Excel workbooks in `ils-ceramide-ring-trial`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Torta et al. (2024) coordinated 34 international mass-spectrometry laboratories (contributing 39 active workbooks before analyte-specific filtering: 23 following a standard operating procedure and 16 using in-house methods) to measure four clinical plasma ceramides across four NIST reference materials. Independent offline recomputation from the raw laboratory spreadsheets confirms that every primary metrological conclusion holds (see Figure 1).

Four checks directly on the 39 raw workbooks verify the paper's core findings alongside two honest secondary qualifications:

1. **Authentic standards keep inter-laboratory error below 14%:** Multi-point calibration with authentic isotope-labeled internal standards reproduces all four NIST SRM 1950 consensus concentrations within 1.4% of Table 2, with inter-laboratory CVs of **8.3% to 13.7%** across retained workbooks (and 8.3% to 13.6% when deduplicated to unique retained laboratories: 30 for Cer 16:0, 28 for Cer 18:0, 30 for Cer 24:0, and 27 for Cer 24:1). By contrast, normalizing Cer 24:0 to a non-authentic standard inflates inter-laboratory CV 5.16-fold from **11.3% to 58.3%**.
2. **Standard stoichiometry and harmonization claims replicate cleanly:** Single-point vs multi-point offsets for Cer 16:0 (K = 1.36) and Cer 18:0 (K = 0.66) show no statistically detectable vendor differences (Kruskal–Wallis p >= 0.10), SOP and in-house methods show no significant mean differences across all 16 matrix-analyte pairs (minimum Welch p = 0.073), and recalibrating against shared SRM 1950 reduces inter-laboratory CVs by **6.23x** (diabetic plasma), **2.66x** (high-triglyceride), and **2.12x** (young African American), holding under leave-one-out rescaling.
3. **Matched paired biological differences replicate with one nuance:** High-triglyceride plasma is strongly elevated (up to 1.55x) and young African American plasma is strongly reduced (0.58x to 0.68x). However, matched paired tests also reveal modest but consistent shifts in diabetic plasma for Cer 16:0 (0.89x) and Cer 18:0 (1.15x).
4. **Intra-lab CV and lab-clustered outlier nuances are disclosed:** Recomputed median intra-lab CVs are slightly higher than Table 2 for Cer 16:0 (4.8% vs 4.2%) and Cer 18:0 (5.2% vs 4.2%). Raw Tukey outlier rates are higher for in-house methods (27.3% vs 9.8%), but clustering inference at the 34-laboratory level attenuates significance (p = 0.149 clustered logistic vs p = 0.022 workbook rank test).

### Figure 1 · Plain-English Summary: Authentic Standards Keep Inter-Lab CV Below 14%

![Figure 1 · Plain-English Summary: Authentic Standards Keep Inter-Lab CV Below 14%](./figures/fig1_layer1_plain_english.png)

*Across 39 active workbooks (representing 34 unique laboratories before analyte-specific Tukey filtering; 29–34 retained workbooks and 27–30 unique laboratories per analyte: Cer 16:0: 30, Cer 18:0: 28, Cer 24:0: 30, Cer 24:1: 27), authentic isotope-labeled internal standards yield 8.3%–13.7% inter-laboratory CV in NIST SRM 1950 (dashed line = 14%), whereas normalizing Cer 24:0 with non-authentic D7-Cer 16:0 inflates CV 5.16-fold to 58.3%.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because all primary metrological claims—SRM 1950 consensus accuracy and <14% inter-lab CVs, single- vs multi-point stoichiometry with no statistically detectable vendor differences, SOP vs OTHER mean concordance, 5.16x CV inflation under non-authentic internal standards, and 2.1x–6.2x SRM 1950 recalibration gains—reproduce directly from all 39 raw laboratory workbooks.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_25/reproduce_audit.py` (`audit_metrics.json`) directly from the 39 raw Excel workbooks (34 unique laboratories before analyte-specific filtering; see Figure 2).

| Claim / Check | Cohort / Design | Audit Result | Stress Test / Qualification | Status |
| --- | --- | --- | --- | --- |
| **SRM 1950 Consensus & Inter-CV** | 39 wb (34 labs pre-filter; 27–30 post) | Means **0.2456 / 0.0835 / 2.4461 / 0.8569 uM** | Inter-CV **13.7% / 11.6% / 11.3% / 8.3%** (uniq-lab 8.3%–13.6%) | Holds |
| **Calibration Stoichiometry (K)** | WLS 1/x² across vendors | Cer 16:0 **K=1.361**, Cer 18:0 **K=0.657** | Cer 24:0 1.043, Cer 24:1 0.964; no det. vendor diff (KW **p >= 0.099**) | Holds |
| **SOP vs OTHER & Non-Auth IS** | 16 cells; Cer 24:0 w/ D7-Cer 16:0 | Min Welch **p = 0.0725** (flt) / 0.1586 (unf) | Non-auth IS inflates Cer 24:0 CV **11.3% → 58.3%** (**5.16x**) | Holds |
| **SRM 1950 Recalibration (LOO)** | DB, hTAG, YAA (N=39 workbooks) | Mean CV drop: DB **6.23x**, hTAG **2.66x**, YAA **2.12x** | LOO max CVs: DB **5.7%**, hTAG **14.8%**, YAA **25.0%** | Holds |
| **Intra-Lab CV & Outlier Rate** | 34-lab clustered vs cell-level | Intra-CV Cer16 **4.8%** (vs 4.2%), Cer18 **5.2%** (vs 4.2%) | OTHER 27.3% vs SOP 9.8%; **lab-clustered p = 0.149** (wb MWU 0.022) | Minor Caveat |
| **Matched Paired Fold Changes** | hTAG, YAA, DB vs SRM 1950 | hTAG Cer24:0 **1.55x**; YAA Cer16:0 **0.60x** (p<1e-25) | DB Cer16 **0.89x** (p=2.28e-19), Cer18 **1.15x** (p=1.07e-17) | Minor Caveat |

### Figure 2 · SRM 1950 Recalibration & Matched Paired Biological Fold Changes

![Figure 2 · SRM 1950 Recalibration & Matched Paired Biological Fold Changes](./figures/fig2_layer2_recal_and_foldchange.png)

*Left: Rescaling RM 8231 materials by shared SRM 1950 cuts inter-lab CVs 6.23x (DB), 2.66x (hTAG), and 2.12x (YAA). Right: Matched paired intersections confirm strong hTAG elevation (up to 1.55x) and YAA depletion (0.60x), plus modest but consistent DB shifts for Cer 16:0 (0.89x) and Cer 18:0 (1.15x).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_25/reproduce_audit.py` (`audit_metrics.json`) using all 39 Excel workbooks (`23` SOP, `16` OTHER) and definitions in `data/case_25/ils-ceramide-ring-trial/`.

### 1. Executed Metrics (`case_25/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort & SRM 1950 Multi-Point Consensus (1/x² WLS, Tukey 1.5×IQR):** 39 active workbooks (23 SOP, 16 OTHER) representing 34 unique laboratories before analyte-specific filtering. Cer 16:0 mean = `0.2456 uM` (paper `0.2438`), inter-lab CV = `13.69%` (unique-lab `13.62%`), intra-lab CV = `4.81%` (vs manuscript `4.2%`), `n = 34` workbooks (`30` unique labs); Cer 18:0 mean = `0.0835 uM` (`0.0835`), inter-CV = `11.63%` (unique `11.94%`), intra-CV = `5.22%` (vs `4.2%`), `n = 31` (`28` unique labs); Cer 24:0 mean = `2.4461 uM` (`2.4116`), inter-CV = `11.29%` (unique `10.86%`), intra-CV = `3.71%` (`3.7%`), `n = 34` (`30` unique labs); Cer 24:1 mean = `0.8569 uM` (`0.8554`), inter-CV = `8.33%` (unique `8.35%`), intra-CV = `4.00%` (`3.7%`), `n = 29` (`27` unique labs).
- **Stoichiometry, SOP vs OTHER & Non-Authentic IS:** Calibration stoichiometry `K = Slope * ISConc`: Cer 16:0 `1.3612` (`SP/MP = 1.4061`, vendor KW `p = 0.8919`), Cer 18:0 `0.6574` (`SP/MP = 0.6558`, `p = 0.2553`), Cer 24:0 `1.0426` (`p = 0.0988`), Cer 24:1 `0.9637` (`p = 0.2994`). SOP vs OTHER Welch t-tests across all 16 cells: min filtered `p = 0.0725`, min unfiltered `p = 0.1586`. Non-authentic `D7-Cer16:0` on Cer 24:0 (`n = 34`): mean = `3.1502 uM`, CV = `58.28%` (`5.16x` authentic CV).
- **Recalibration & Matched Paired Fold Changes:** SRM 1950 recalibration mean CV fold-reduction (all / filtered range / max LOO CV): DB `6.23x` (`2.08x–3.65x`, LOO max `5.69%`), hTAG `2.66x` (`1.48x–2.41x`, LOO max `14.79%`), YAA `2.12x` (`1.76x–2.25x`, LOO max `25.01%`). Matched-intersection paired fold changes (ratio of matched means / geometric mean): hTAG Cer 24:0 = `1.5472` (`1.5450`, `n = 34, p = 7.6246e-26`), YAA Cer 16:0 = `0.6026` (`0.5988`, `n = 32, p = 2.8828e-29`), DB Cer 16:0 = `0.8891` (`0.8873`, `n = 33, p = 2.2816e-19`), DB Cer 18:0 = `1.1475` (`1.1483`, `n = 31, p = 1.0663e-17`), DB Cer 24:1 = `1.0019` (`p = 0.8422`).
- **Lab-Clustered Outlier Inference:** Cell-level Tukey outlier rates: OTHER `27.34%` (70/256) vs SOP `9.78%` (36/368; ratio `2.80x`; FIA `66.67%`). Clustering on `LabNum` (34 labs): clustered logistic `OR = 3.471` (`p = 0.1487`), clustered LPM diff = `+17.56 pp` (`p = 0.1537`), workbook-level Mann-Whitney U `p = 0.0216`.
