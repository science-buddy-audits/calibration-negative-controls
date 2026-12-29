# Analysis of compositions of microbiomes with bias correction

**Independent Audit Brief · `CASE_05`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Lin & Peddada, Nature Communications (2020) · Negative Control
- **Published:** Nature Communications (2020)
- **DOI:** [10.1038/s41467-020-17041-7](https://doi.org/10.1038/s41467-020-17041-7)
- **Full Text:** [PMC7360769](https://pmc.ncbi.nlm.nih.gov/articles/PMC7360769/)
- **Audit Date:** 2026-12-28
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
| **Sampling-Fraction Bias** | `0.00013 vs. 0.178` | Fig. 3 residual variance: ANCOM-BC (sep 0.0035) vs. TSS (sep 0.837) |
| **Poisson-Gamma FDR (N=600)** | `0.005 / 0.050` | Bonferroni (pwr 80.5%) & BH (pwr 85.3%) vs. edgeR 0.226 & ZIG 0.460 |
| **1,000-Taxa CPU Speedup** | `414× Faster` | 0.51 min vs. 210.74 min for ANCOM; fresh Python stress tests hold to 40% DA |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Lin & Peddada* (*Nature Communications*, 2020, `PMC7360769`, `ANCOM-BC`), included in our preregistered negative-control calibration batch. Both archived benchmarks and an independent Python reimplementation confirm every core methodological claim.
>
> - **Layer 1 (Plain English):** Summarizes how ANCOM-BC removes sampling-fraction bias, controls false discoveries at or below 5% with >80% power, and runs 414× faster than ANCOM.
> - **Layer 2 (Methodological Walkthrough):** Archived simulation tables, fresh Python stress tests (correlated and asymmetric shifts), and Global Gut infant sensitivity checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_05/reproduce_audit.py` (`audit_metrics.json`) on `FrederickHuangLin/ANCOM-BC-Code-Archive`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Lin & Peddada (2020) introduced ANCOM-BC to fix a fundamental problem in microbiome sequencing: differences in unknown sampling fractions across groups create false differential-abundance signals under standard normalizations. Auditing the authors' public archive and reimplementing the estimator from scratch in Python confirms all core claims (see Figure 1).

Four independent checks confirm that ANCOM-BC's core methodological claims hold:

1. **Sampling-fraction bias is virtually eliminated:** In the large-variability normalization benchmark (N = 60), ANCOM-BC reduces residual variance to **0.00013** (between-group separation 0.0035) compared with **0.17821** (separation 0.8372) for standard total-sum scaling (TSS).
2. **False discovery rate stays at or below 5% while competitors inflate:** Across 600 Poisson-Gamma simulations, ANCOM-BC achieves mean FDR **0.0053** (power 80.5%) under Bonferroni and **0.0496** (power 85.3%) under matched BH, whereas edgeR reaches 0.226 and ZIG reaches 0.460. Real-template Global Patterns soil simulations reproduce FDR **0.0051** (power 85.1%) versus 0.275 for DESeq2.
3. **Fresh Python reimplementation holds under correlation and 40% asymmetric shifts:** Reimplementing ANCOM-BC in Python (300 taxa, 30/group) confirms low FDR under nominal 20% DA (0.0043, power 100%), correlated taxa (ρ = 0.5, FDR 0.0022), and asymmetric 40% all-up shifts (FDR 0.0265). Only an extreme 60% all-up shift triggers an expected boundary breakdown (FDR 0.624).
4. **Massive runtime speedup and secondary infant-gut caveats:** Archived CPU benchmarks confirm **414× faster** runtime at 1,000 taxa (0.51 min vs. 210.7 min for ANCOM). In the illustrative Global Gut infant analysis, headline phylum shifts (*Verrucomicrobia*, p = 9.2 × 10⁻⁸) remain strongly significant, while the secondary *Bacteroidetes*/*Firmicutes* ratio attenuates after adjusting for age and twin clustering.

### Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Where Competitors Inflate

![Figure 1 · Plain-English Summary: ANCOM-BC Controls FDR Where Competitors Inflate](./figures/fig1_layer1_plain_english.png)

*Across 600 Poisson-Gamma and Global Patterns simulations, ANCOM-BC keeps mean FDR at 0.005–0.050 (80.5%–85.3% power), whereas edgeR (0.226) and ZIG (0.460) inflate false discoveries 4.5×–9.2× above target.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because every primary methodological, simulation, and runtime claim of ANCOM-BC reproduces from the authors' archive and survives independent Python reimplementation and stress testing (with only minor, expected boundary/secondary caveats documented transparently).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All metrics below are reproduced offline by `case_05/reproduce_audit.py` (`audit_metrics.json`) on `FrederickHuangLin/ANCOM-BC-Code-Archive` plus independent Python synthetic simulations (see Figure 2).

| Benchmark / Stress Test | Design | ANCOM-BC Result | Comparator / Control | Status |
| --- | --- | --- | --- | --- |
| **Sampling-Fraction Bias (Fig. 3)** | Large-variability norm (N=60) | Resid. var **0.00013** (sep 0.0035) | TSS var **0.17821** (sep 0.8372) | Holds |
| **Poisson-Gamma Sim (Fig. 4)** | N=600 runs (large variability) | Bonf FDR **0.0053** (pwr 0.805); BH **0.0496** (0.853) | edgeR FDR **0.2263**; ZIG **0.4602** | Holds |
| **Global Patterns Soil Sim** | N=600 real-template runs | FDR **0.0051** (power **0.8507**) | DESeq2 FDR **0.2750** | Holds |
| **1,000-Taxa CPU Runtime** | Archived benchmark | **0.509 min** | ANCOM **210.74 min** (**414.1×** faster) | Holds |
| **Fresh Python Stress Tests** | m=300, n=30/grp (independent) | Base **0.0043**; ρ=0.5 **0.0022**; Asym 40% **0.0265** | Extreme Asym 60% boundary: FDR 0.624 (minor) | Holds |
| **Global Gut Infants (Fig. 5–6)** | NMDS BSS/TSS (n=213); MA-US (n=97) | LFC r = **0.982**; *Verrucomicrobia* p=**9.2×10⁻⁸** | Log-shifted BSS 0.115 vs. null 0.004 | Holds |

### Figure 2 · Fresh Python Stress Tests & Sampling-Fraction Bias Removal

![Figure 2 · Fresh Python Stress Tests & Sampling-Fraction Bias Removal](./figures/fig2_layer2_stress_and_bias.png)

*Left: Fresh Python reimplementation confirms low FDR under nominal, correlated (ρ=0.5), and 40% asymmetric shifts, with an expected boundary failure only at extreme 60% all-up shift. Right: ANCOM-BC eliminates sampling-fraction residual variance (0.00013 vs. TSS 0.17821).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_05/reproduce_audit.py` (`audit_metrics.json`) using `FrederickHuangLin/ANCOM-BC-Code-Archive` in `data/case_05/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_05/reproduce_audit.py` → `audit_metrics.json`)
- **Fig. 3 Normalization (N = 60):** `norm_large_var_ancombc` = 0.000128 (`sep` = 0.003483) vs. `norm_large_var_tss` = 0.178208 (`sep` = 0.8372).
- **Fig. 4 & Supp. Fig. 5 Simulations (N = 600):** Poisson-Gamma ANCOM-BC Bonferroni FDR = 0.005324 (power 0.8052), BH FDR = 0.049595 (power 0.8532) vs. edgeR FDR = 0.226287, ZIG FDR = 0.460191; Global Patterns soil ANCOM-BC FDR = 0.005089 (power 0.8507) vs. DESeq2 0.2750.
- **Runtime & Independent Python Stress Tests (m = 300, n = 30/grp):** 1,000-taxa CPU runtime ANCOM-BC = 0.5089 min vs. ANCOM = 210.745 min (414.1×); Fresh Python reimplementation FDR: base 20% DA = 0.004348 (power 1.000), correlated ρ = 0.5 = 0.002174 (power 1.000), asymmetric 40% all-up = 0.026496, extreme 60% all-up boundary = 0.624021.
- **Global Gut Illustration (Fig. 5–6):** Archived scaled NMDS BSS/TSS ANCOM-BC = 0.2972 vs. TSS = 0.2019 (log-shifted real 0.1149 vs. null permutation 0.0039); Fig. 6a MA-US phylum LFC correlation = 0.9820, *Verrucomicrobia* adjusted β = −3.615 (p = 9.15 × 10⁻⁸).
