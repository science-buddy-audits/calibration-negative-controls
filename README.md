# Negative-Control Calibration Audits (Expected-Robust Studies)

Calibration batch of 10 expected-robust, open-access, open-code/open-data biomedical and statistical studies evaluated under the standardized audit protocol to document calibration outcomes.

## Calibration Scorecard

- **Registered studies:** **10** open-access studies locked prior to execution under the standardized audit protocol ([Methodology](./METHODOLOGY.md) · [Original Registration](./PREREGISTRATION.md) · [Revision History](./REVISION_HISTORY.md)).
- **Substantive coverage:** **7 / 10** (`70%`) substantively adjudicated · **3** abstained / unverified (documented transparently below).
- **Observed invalidations:** **`0 / 7`** among substantively adjudicated studies (**`0 / 10`** across the registered slate).
- **Outcome breakdown:** **5 `HOLDS`** · **2 `FRAGILE`** · **0 `INVALIDATED`** · **3 Abstained / Unverified**.
- **Calibration-proxy caveat:** Expected-robust study selection is a calibration proxy; the observed invalidation proportion does not establish a population false-positive rate, independently validated ground truth, or perfect specificity.

## Substantive Audit Dossiers

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_01` | [Wirbel et al., Nature Medicine (2019) · Negative Control](https://doi.org/10.1038/s41591-019-0406-6) | Nature Medicine | 58.7 | **HOLDS** | 29/29 core CRC markers replicate under CLR+covariate OLS; multi-study LOSO AUROC = 0.839 (external 3-country validation = 0.802) & cuts external control FPR 18.8% → 9.1% | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Evidence](./case_01/evidence.json) · [Intermediates](./case_01/intermediate_results.json) · [Claims](./case_01/claims_metadata.json) · [Analysis](./case_01/analysis.ipynb) · [Explore](./case_01/explore.ipynb) |
| `case_03` | [Mallick et al., PLOS Computational Biology (2021) · Negative Control](https://doi.org/10.1371/journal.pcbi.1009442) | PLOS Computational Biology | 3.8 | **FRAGILE** | Core mixed-effects advantage & canonical HMP2 hits hold, but LM.TSS.LOG exceeds 0.05 FDR in 71% of s010 cells (mean 0.080) & named B. ovatus dysbiosis finding has inverted sign | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Evidence](./case_03/evidence.json) · [Intermediates](./case_03/intermediate_results.json) · [Claims](./case_03/claims_metadata.json) · [Analysis](./case_03/analysis.ipynb) · [Explore](./case_03/explore.ipynb) |
| `case_05` | [Lin & Peddada, Nature Communications (2020) · Negative Control](https://doi.org/10.1038/s41467-020-17041-7) | Nature Communications | 14.7 | **HOLDS** | ANCOM-BC eliminates sampling-fraction bias (var 0.00013 vs. TSS 0.178), controls FDR (0.005–0.050 vs. edgeR 0.226 / ZIG 0.460), and runs 414× faster than ANCOM | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Evidence](./case_05/evidence.json) · [Intermediates](./case_05/intermediate_results.json) · [Claims](./case_05/claims_metadata.json) · [Analysis](./case_05/analysis.ipynb) · [Explore](./case_05/explore.ipynb) |
| `case_06` | [Vujkovic-Cvijin et al., Nature (2020) · Negative Control](https://doi.org/10.1038/s41586-020-2881-9) | Nature | 50.5 | **HOLDS** | Confounder matching reduces Canberra PERMANOVA F in 15/18 AGP diseases (83.3% across Q-weighted, uniform & Mahalanobis; r = 0.895 / 0.894 vs. Table S4B) on N = 4,324 subjects | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Evidence](./case_06/evidence.json) · [Intermediates](./case_06/intermediate_results.json) · [Claims](./case_06/claims_metadata.json) · [Analysis](./case_06/analysis.ipynb) · [Explore](./case_06/explore.ipynb) |
| `case_07` | [Nearing et al., Nature Communications (2022) · Negative Control](https://doi.org/10.1038/s41467-022-28034-z) | Nature Communications | 14.7 | **HOLDS** | Core thesis holds across 38 datasets (9,405 samples; limma 40.5% vs. ANCOM-II 0.83%; >12-tool overlap 17.3%→38.6%; ALDEx2 1.353x consistency), with C4 qualified as Fragile: Fig. 4 measures mean % ASVs significant rather than formal complete-null empirical FDR (filtered ANCOM-II 0.0292% vs. 25.125%, 201/800 runs; ALDEx2 0.0040% vs. 0.750%, 6/800; edgeR 10.35% vs. 98.625%, 789/800) | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Evidence](./case_07/evidence.json) · [Intermediates](./case_07/intermediate_results.json) · [Claims](./case_07/claims_metadata.json) · [Analysis](./case_07/analysis.ipynb) · [Explore](./case_07/explore.ipynb) |
| `case_09` | [Li et al., Genome Biology (2022) · Negative Control](https://doi.org/10.1186/s13059-022-02648-4) | Genome Biology | 10.1 | **FRAGILE** | Wilcoxon controls FDR under balanced TCGA shuffles (0.0 FP) and exchangeable NB nulls (0.0% family FDR), but 1 confirmed TCGA NOISeq -s=l discrepancy, 100% unmodeled donor pairing (401 pairs), unstaged GSE91061/GTEx, and 73.1%–100.0% equal-mean estimand sensitivity make broad comparative conclusions fragile | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Evidence](./case_09/evidence.json) · [Intermediates](./case_09/intermediate_results.json) · [Claims](./case_09/claims_metadata.json) · [Analysis](./case_09/analysis.ipynb) · [Explore](./case_09/explore.ipynb) |
| `case_10` | [Gihawi et al., mBio (2023) · Negative Control](https://doi.org/10.1128/mbio.01607-23) | mBio | 5.1 | **HOLDS** | Table 2 raw-count inflation reproduces to the exact integer (BLCA 98.54%, HNSC 92.94%, BRCA 97.92%; DB-verified 98.84%) & all-zero Voom-SNM matrices reach median AUROC 0.821–0.882 | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Evidence](./case_10/evidence.json) · [Intermediates](./case_10/intermediate_results.json) · [Claims](./case_10/claims_metadata.json) · [Analysis](./case_10/analysis.ipynb) · [Explore](./case_10/explore.ipynb) |

*Impact Factors reflect 2024 Clarivate Journal Citation Reports (JCR) 2-year JIFs.*

## Abstentions & Staging Log

The remaining registered studies were not issued a substantive paper verdict (`HOLDS`/`FRAGILE`/`INVALIDATED`) due to inputs unavailable to this audit or unresolved comparator bindings and are documented here for full transparency (no 3-layer verdict PDFs are generated for abstained/unverified cases):

| Case | Paper | Status | Reason | Reopen When |
| --- | --- | --- | --- | --- |
| `case_02` | [Wirbel et al., Genome Biology (2021)](https://doi.org/10.1186/s13059-021-02306-1) | **UNVERIFIED** | Six core empirical checks reproduced, but three inline manuscript AUC comparisons (0.75, 0.84, 0.96) lacked unique comparator bindings. | Map each inline AUC to a unique comparator and source, then rerun. |
| `case_04` | [Franzosa et al., Nature Microbiology (2019)](https://doi.org/10.1038/s41564-018-0306-4) | **UNDERSPECIFIED_CANNOT_DECIDE** | Primary Supplementary Datasets 1–8 (NIHMS1510763 .xlsx) were unavailable to this audit due to a publisher access gate. | Obtain and verify Supplementary Datasets 1–8, then rerun. |
| `case_08` | [Squair et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-25960-2) | **UNDERSPECIFIED_CANNOT_DECIDE** | The public 3.4 GB Zenodo single-cell archive (sc_rnaseq.tar.gz) was omitted from this audit's inputs (only bulk RNA-seq and proteomics were included). | Include and verify the public Zenodo sc_rnaseq.tar.gz archive, then rerun. |

## Quickstart (Verify & Reproduce with `uv`)

**Prerequisites:** [`git`](https://git-scm.com/), [`uv`](https://docs.astral.sh/uv/), and Python `3.11` (`.python-version` selects `3.11`; tested on `3.11.11` and `3.11.12`). This repository stores **no raw third-party datasets** in Git. Downloads are deduplicated via SHA-256 hardlinks and verified against `data_manifest.json` (single-case downloads range from ~5 MB to ~200 MB; already-verified files are preserved so interrupted downloads resume cleanly on re-run).

### 1. Offline Static Verification (Fastest — No Raw Data Download Required)

Validates lockfile consistency, recursive public schemas, claim-to-metric bindings, figure manifests, and PDF/notebook hygiene in seconds:

```bash
uv lock --check
uv sync --frozen
uv run --frozen python verify_publication.py
```

### 2. Single-Case Online Reproduction (Downloads Upstream Data + Isolated Replay)

Requires internet access to fetch SHA-256 verified upstream datasets into `./data/` (gitignored), then executes `reproduce_audit.py`, notebooks, and `make_figures.py` inside a temporary isolated copy (leaving your tracked checkout untouched):

```bash
uv run --frozen python download_data.py --case case_01
uv run --frozen python verify_publication.py --case case_01 --with-data
```

To fetch all cases, resume an interrupted download, verify local checksums without re-downloading, or regenerate a case script directly in-place:

```bash
# Download all cases (or resume after transient HTTP/network errors)
uv run --frozen python download_data.py

# Verify existing local datasets against SHA-256 manifest without re-downloading
uv run --frozen python download_data.py --verify-only

# Optional: execute a case script directly (regenerates tracked JSON outputs in-place)
uv run --frozen python case_01/reproduce_audit.py
```

### Pinned Environment & Determinism

- **Python:** `3.11` (`.python-version` specifies `3.11`; `requires-python = ">=3.11,<3.14"`; verified on Python `3.11.11` and `3.11.12` on macOS `arm64`).
- **Pinned packages:** `matplotlib==3.11.2`, `numpy==1.26.4`, `openpyxl==3.1.5`, `pandas==2.2.0`, `pillow==11.2.1`, `pypdf==6.1.1`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism & tolerances:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on the reference Python 3.11 `arm64` environment (or when `--strict-tol` is passed) and `cross_platform_abs_tol` (`1e-4`) across other CPU/BLAS architectures, with exact equality on integer counts.

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
