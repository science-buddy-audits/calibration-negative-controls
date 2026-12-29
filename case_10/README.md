# Major data analysis errors invalidate cancer microbiome findings

**Independent Audit Brief · `CASE_10`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Gihawi et al., mBio (2023) · Negative Control
- **Published:** mBio (2023)
- **DOI:** [10.1128/mbio.01607-23](https://doi.org/10.1128/mbio.01607-23)
- **Full Text:** [PMC10653788](https://pmc.ncbi.nlm.nih.gov/articles/PMC10653788/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_10_audit_brief.pdf](./case_10_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_10
uv run python case_10/reproduce_audit.py
uv run python case_10/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Table 2 ≥10× Inflation** | `98.5% / 92.9% / 97.9%` | Exact integer match on BLCA, HNSC & BRCA (DB-verified 1,353 genera: 98.84%) |
| **All-Zero Voom-SNM AUROC** | `0.821 – 0.882` | Strictly all-zero V24 (N=13,508) & V34 (N=12,862) matrices across 32 cancers |
| **All-Zero KICH Marker** | `AUROC = 0.995` | Thiorhodospira in KICH WGS (N=84, 0 raw reads); pre-SNM voom0 = 1.000 |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Gihawi et al.* (*mBio*, 2023, `PMC10653788`), the landmark critique of Poore et al. (2020), included in our preregistered negative-control calibration batch to test the critique itself under the exact same blind audit harness.
>
> - **Layer 1 (Plain English):** Reproduces Gihawi et al.'s Table 2 raw-count inflation to the exact integer across all three cancers (92.9%–98.5%) and confirms that strictly all-zero submatrices of Poore's Voom-SNM matrix classify 32 cancers at median AUROC 0.821–0.882.
> - **Layer 2 (Methodological Walkthrough):** Exact Table 2 kingdom and KrakenUniq-database-restricted breakdowns plus SVD and patient-grouped 3-fold CV on strictly all-zero Voom-SNM submatrices.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_10/reproduce_audit.py` (`audit_metrics.json`) on `yge15/Cancer_Microbiome_Reanalyzed` and Poore's TCGA Kraken matrices.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

To close the loop with our Poore et al. (2020) audit cluster, we included Gihawi et al. (2023)—the *mBio* paper that exposed human-read contamination and Voom-SNM normalization leakage in Poore et al.—as a blind negative control. Auditing Gihawi et al.'s public tables directly against Poore's original raw and Voom-SNM matrices confirms both core claims (see Figure 1).

Four independent checks confirm that Gihawi et al.'s empirical findings hold:

1. **Table 2 raw-count inflation reproduces to the exact integer:** Comparing Poore's raw Kraken counts (≥10 reads) against Gihawi et al.'s KrakenUniq reanalysis reproduces every Table 2 inflation rate exactly: **98.54%** in bladder cancer (36,714 / 37,258 pairs ≥10× higher), **92.94%** in head-and-neck cancer (106,544 / 114,640), and **97.92%** in breast cancer (81,736 / 83,476).
2. **Inflation is not an artifact of database mismatch or single kingdoms:** Restricting strictly to the 1,353 Poore genera verified present in the KrakenUniq database yields **98.84%** ≥10× inflation in BLCA. Across Bacteria (92.5%–98.5%), Viruses (98.5%–99.8%), and Archaea (99.9%–100.0%), the inflation is universal.
3. **Strictly all-zero Voom-SNM submatrices still classify 32 cancer types:** Taking 24 genera (`V24`, N = 13,508 primary tumors) or 34 genera (`V34`, N = 12,862) that have **zero raw reads** in Poore's Voom-SNM Full matrix still achieves median one-vs-rest AUROC **0.821** (`V24`), **0.862** (`V34`), and **0.882** (`PC2–24`) under patient-grouped 3-fold cross-validation—and **0.767** even within a single sequencing center (UNC RNA-Seq, N = 8,347).
4. **All-zero single-genus artifacts replicate:** *Thiorhodospira* in kidney chromophobe WGS (N = 84, zero raw reads) achieves **AUROC = 0.995** on Voom-SNM (1.000 on pre-SNM voom-zero values), directly confirming Gihawi et al.'s mechanism.

### Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation

![Figure 1 · Plain-English Summary: Exact Reproduction of Poore ≥10× Read Inflation](./figures/fig1_layer1_plain_english.png)

*Gihawi et al.'s Table 2 raw-count inflation reproduces to the exact integer across BLCA (98.54%), BRCA (97.92%), and HNSC (92.94%), and persists at 98.84% when restricted to the 1,353 genera verified present in the KrakenUniq database.*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because both core empirical claims of Gihawi et al. (2023)—Table 2 ≥10× raw-count inflation across BLCA/HNSC/BRCA (reproduced to the exact integer and surviving KrakenUniq-DB restriction) and Voom-SNM normalization leakage into strictly all-zero matrices (median AUROC 0.821–0.882 across 32 cancers)—are verified directly on the original datasets.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_10/reproduce_audit.py` (`audit_metrics.json`) using `yge15/Cancer_Microbiome_Reanalyzed` and Poore's TCGA Kraken raw & Voom-SNM Full matrices (see Figure 2).

| Claim / Test | Cohort / Scope | Audit Result | Stress Test / Control | Status |
| --- | --- | --- | --- | --- |
| **Table 2 BLCA Inflation** | N=156, 37,258 pairs ≥10 | **36,714 / 37,258 (98.54%)** ≥10× (p=1.2×10⁻²⁷) | KrakenUniq-DB verified 1,353 genera: **98.84%** | Holds |
| **Table 2 HNSC Inflation** | N=334, 114,640 pairs ≥10 | **106,544 / 114,640 (92.94%)** ≥10× (p=8.4×10⁻⁵⁷) | ≥100-read pairs: **95.35%**; Archaea **99.9%** | Holds |
| **Table 2 BRCA Inflation** | N=238, 83,476 pairs ≥10 | **81,736 / 83,476 (97.92%)** ≥10× (p=4.3×10⁻⁴¹) | ≥100-read pairs: **99.26%**; Viruses **99.7%** | Holds |
| **All-Zero Voom-SNM (V24/V34)** | 32 cancers (V24 N=13,508; V34 N=12,862) | Patient 3-CV med AUROC **0.821** (V24) / **0.862** (V34) | PC2–24 **0.882**; single-batch UNC **0.767** (N=8,347) | Holds |
| **Thiorhodospira KICH All-Zero** | KICH WGS (N=84: 46 PT, 38 STN) | Voom-SNM **AUROC = 0.9949** | Pre-SNM voom0 **AUROC = 1.0000** (p=4.2×10⁻¹⁵) | Holds |

### Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Classification Verification

![Figure 2 · Kingdom-Wide Inflation & All-Zero Voom-SNM Classification Verification](./figures/fig2_layer2_kingdoms_and_zeros.png)

*Left: ≥10× inflation persists across Bacteria (92.5%–98.5%), Viruses (98.5%–99.8%), and Archaea (99.9%–100.0%). Right: Strictly all-zero submatrices of Poore's Voom-SNM Full matrix yield median AUROC 0.821–0.882 across 32 cancers (and 0.995 for Thiorhodospira in KICH).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_10/reproduce_audit.py` (`audit_metrics.json`) using `yge15/Cancer_Microbiome_Reanalyzed` and Poore TCGA Kraken matrices in `data/case_10/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_10/reproduce_audit.py` → `audit_metrics.json`)
- **Poore Raw Matrix & DB Overlap:** Shape 17,625 × 1,993 (60.00% exact zeros); 1,353 / 1,993 (67.9%) genera verified in `Suppl_data_file_2_kdb20200816_allgenera.txt`.
- **Table 2 Exact Integer Reproduction (pairs ≥10 reads):** BLCA 36,714 / 37,258 = 98.54% (within 50%: 90 = 0.24%, Wilcoxon p = 1.19 × 10⁻²⁷); HNSC 106,544 / 114,640 = 92.94% (within 50%: 1,190 = 1.04%, p = 8.37 × 10⁻⁵⁷); BRCA 81,736 / 83,476 = 97.92% (within 50%: 172 = 0.21%, p = 4.27 × 10⁻⁴¹); BLCA restricted to 1,353 DB-verified genera: 98.84% (47,031 pairs).
- **All-Zero Voom-SNM SVD & Patient-Grouped 3-Fold CV (N = 13,508 PT):** `V24` PC2–24 R²(6 batch factors) = 0.9997; within single-batch UNC RNA-Seq (N = 8,347) R²(TSS) = 0.9040, R²(voom0+TSS+FFPE) = 0.9997. Median OVR AUROC: `M1_V24` = 0.8211 (N = 13,508), `M2_V34` = 0.8619 (N = 12,862), `M3_V24_PC2to24` = 0.8818, `M4_Voom0_1D` = 0.5946, `M5_SingleBatch_UNC_V24` = 0.7666. `Thiorhodospira` KICH WGS (N = 84): pre-SNM voom0 AUROC = 1.0000 (p = 4.16 × 10⁻¹⁵), Voom-SNM = 0.9949.
