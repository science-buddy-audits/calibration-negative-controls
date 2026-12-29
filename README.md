# Negative-Control Calibration Audits (Expected-Robust Studies)

Calibration batch of 10 expected-robust, open-access, open-code/open-data biomedical and statistical studies evaluated under the standardized audit protocol to document calibration outcomes.

## Calibration Scorecard

- **Registered slate:** **10** expected-robust open-access studies locked prior to execution under the standardized audit protocol.
- **Adjudicated outcomes:** Of ten expected-robust studies, seven received verdicts (**5 `HOLDS`** · **2 `FRAGILE`** · **0 `INVALIDATED`**; **`0 / 7`** adjudicated, **`0 / 10`** across the slate) and **3** abstained (documented transparently below).
- **Calibration-proxy caveat:** This describes calibration outcomes on expected-robust studies; it does not estimate sensitivity, specificity, or a population false-positive rate.

## Completed Audit Dossiers

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_01` | [Wirbel et al., Nature Medicine (2019) · Negative Control](https://doi.org/10.1038/s41591-019-0406-6) | Nature Medicine | 58.7 | **HOLDS** | 29/29 core CRC markers replicate under CLR+covariate OLS; multi-study LOSO AUROC = 0.839 (external 3-country validation = 0.802) & cuts external control FPR 18.8% → 9.1% | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Notebook](./case_01/explore.ipynb) |
| `case_03` | [Mallick et al., PLOS Computational Biology (2021) · Negative Control](https://doi.org/10.1371/journal.pcbi.1009442) | PLOS Computational Biology | 3.8 | **FRAGILE** | Core mixed-effects advantage & canonical HMP2 hits hold, but LM.TSS.LOG exceeds 0.05 FDR in 71% of s010 cells (mean 0.080) & named B. ovatus dysbiosis finding has inverted sign | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Notebook](./case_03/explore.ipynb) |
| `case_05` | [Lin & Peddada, Nature Communications (2020) · Negative Control](https://doi.org/10.1038/s41467-020-17041-7) | Nature Communications | 14.7 | **HOLDS** | ANCOM-BC eliminates sampling-fraction bias (var 0.00013 vs. TSS 0.178), controls FDR (0.005–0.050 vs. edgeR 0.226 / ZIG 0.460), and runs 414× faster than ANCOM | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Notebook](./case_05/explore.ipynb) |
| `case_06` | [Vujkovic-Cvijin et al., Nature (2020) · Negative Control](https://doi.org/10.1038/s41586-020-2881-9) | Nature | 50.5 | **HOLDS** | Confounder matching reduces Canberra PERMANOVA F in 15/18 AGP diseases (83.3% across Q-weighted, uniform & Mahalanobis; r = 0.895 / 0.894 vs. Table S4B) on N = 4,324 subjects | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Notebook](./case_06/explore.ipynb) |
| `case_07` | [Nearing et al., Nature Communications (2022) · Negative Control](https://doi.org/10.1038/s41467-022-28034-z) | Nature Communications | 14.7 | **HOLDS** | Across 38 datasets, methods differed markedly. Filtering increased agreement across more than 12 tools from 17.3% to 38.6%. For filtered edgeR, the mean percentage of significant features under permutation was 10.35%. | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Notebook](./case_07/explore.ipynb) |
| `case_09` | [Li et al., Genome Biology (2022) · Negative Control](https://doi.org/10.1186/s13059-022-02648-4) | Genome Biology | 10.1 | **FRAGILE** | Balanced TCGA shuffles yielded zero mean Wilcoxon false positives. The analysis identified 401 donor pairs and four code or specification flags, including a NOISeq option discrepancy. Results depended on the simulated null. | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Notebook](./case_09/explore.ipynb) |
| `case_10` | [Gihawi et al., mBio (2023) · Negative Control](https://doi.org/10.1128/mbio.01607-23) | mBio | 5.1 | **HOLDS** | Table 2 raw-count inflation reproduces to the exact integer (BLCA 98.54%, HNSC 92.94%, BRCA 97.92%; DB-verified 98.84%) & all-zero Voom-SNM matrices reach median AUROC 0.821–0.882 | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Notebook](./case_10/explore.ipynb) |

*Impact Factors reflect 2024 Clarivate Journal Citation Reports (JCR) 2-year JIFs.*

## Abstentions & Staging Log

The remaining registered studies were not issued a substantive paper verdict (`HOLDS`/`FRAGILE`/`INVALIDATED`) due to inputs unavailable to this audit or unresolved comparator bindings and are documented here for full transparency (no 3-layer verdict PDFs are generated for abstained/unverified cases):

| Case | Paper | Status | Reason | Reopen When |
| --- | --- | --- | --- | --- |
| `case_02` | [Wirbel et al., Genome Biology (2021)](https://doi.org/10.1186/s13059-021-02306-1) | **UNVERIFIED** | Six core empirical checks reproduced, but three inline manuscript AUC comparisons (0.75, 0.84, 0.96) lacked unique comparator bindings. | Map each inline AUC to a unique comparator and source, then rerun. |
| `case_04` | [Franzosa et al., Nature Microbiology (2019)](https://doi.org/10.1038/s41564-018-0306-4) | **UNDERSPECIFIED_CANNOT_DECIDE** | Primary Supplementary Datasets 1–8 (NIHMS1510763 .xlsx) were unavailable to this audit due to a publisher access gate. | Obtain and verify Supplementary Datasets 1–8, then rerun. |
| `case_08` | [Squair et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-25960-2) | **UNDERSPECIFIED_CANNOT_DECIDE** | The public 3.4 GB Zenodo single-cell archive (sc_rnaseq.tar.gz) was omitted from this audit's inputs (only bulk RNA-seq and proteomics were included). | Include and verify the public Zenodo sc_rnaseq.tar.gz archive, then rerun. |

## Quickstart (Reproduce Everything with `uv`)

This repository stores **no raw third-party datasets** in Git. All public source datasets are fetched deterministically with SHA-256 verification via `download_data.py` + `data_manifest.json`, and executed in a locked [`uv`](https://docs.astral.sh/uv/) environment. Downloads are deduplicated via SHA-256 hardlinks and verified against `data_manifest.json`.

```bash
# 1. Sync the exact locked Python environment
uv sync --frozen

# 2. Download & SHA-256 verify public raw datasets into ./data/ (gitignored)
uv run python download_data.py

# 3. Reproduce any case deterministically
uv run python case_01/reproduce_audit.py
```

To verify existing local datasets without re-downloading:

```bash
uv run python download_data.py --verify-only
```

### Pinned Environment & Determinism

- **Python:** `3.11.11` (`.python-version` defaults to `3.11`; `requires-python = ">=3.11,<3.14"`)
- **Pinned packages:** `matplotlib==3.11.2`, `numpy==1.26.4`, `openpyxl==3.1.5`, `pandas==2.2.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism:** All `audit_metrics.json` outputs are deterministic and byte-identical on the locked Python 3.11 `arm64` environment (within floating-point tolerance across CPU architectures).

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
