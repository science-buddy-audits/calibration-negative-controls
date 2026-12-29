# Calibration Negative-Control Methodology & Governance (`negative_controls_v1`)

This document specifies the scientific methodology, study selection rules, analytical taxonomy, verdict and abstention criteria, numerical tolerances, and amendment governance for the **`calibration-negative-controls`** repository.

- **Pre-Execution Calibration Registration:** [`PREREGISTRATION.md`](./PREREGISTRATION.md) (10 high-rigor, open-access, open-code/open-data biomedical and statistical studies selected as expected-robust studies to document calibration outcomes under the standardized audit protocol).
- **Amendments & Revision Log:** [`REVISION_HISTORY.md`](./REVISION_HISTORY.md).

---

## 1. Purpose of the Calibration Batch

To verify that our computational audit methodology does not reflexively flag sound studies as invalid, we assembled a 10-study calibration slate of well-regarded, open-code, open-data methodological and translational studies spanning microbiome classification, compositional differential abundance, host-variable confounder matching, single-cell and bulk RNA-seq FDR calibration, and independent reanalysis.

- **Substantive coverage:** `7 / 10` (`70%`) registered studies substantively adjudicated; `3 / 10` abstained or unverified (`case_02`: `UNVERIFIED` due to ambiguous comparator bindings; `case_04`: `UNDERSPECIFIED_CANNOT_DECIDE` due to unstaged primary matrices; `case_08`: `UNDERSPECIFIED_CANNOT_DECIDE` due to omitted scRNA-seq inputs).
- **Observed invalidations:** `0 / 7` among substantively adjudicated studies (`0 / 10` across the registered slate). Expected-robust study selection is a calibration proxy; the observed invalidation proportion does not establish a population false-positive rate, independently validated ground truth, or perfect specificity.
- **Substantive outcomes:** `5 HOLDS` (`case_01`, `case_05`, `case_06`, `case_07`, `case_10`), `2 FRAGILE` (`case_03`, `case_09`), `0 INVALIDATED`, and `3` abstained/unverified (`case_02`, `case_04`, `case_08`).

---

## 2. Analytical Taxonomy & Verdict Criteria

Every claim, sensitivity challenge, and counterevidence check in `evidence.json` and `claims_metadata.json` is tagged by `analysis_type` and `execution_mode`:

- `original_model_reexecution` / `original_model_refit`: Re-executes the authors' primary pipeline on staged public matrices.
- `saved_prediction_rescoring`: Recomputes performance metrics from author-deposited prediction tables.
- `alternative_specification`: Stress-tests sensitivity to plausible methodological choices (e.g., alternative normalizations, permutation nulls, covariate adjustments, or hold-out splits).
- `published_summary_recalculation`: Recomputes summary statistics directly from published supplementary tables.
- `simulation`: Evaluates synthetic or null-permutation controls under the same pipeline.

Verdicts follow the same four-category scale used across all audit clusters:
- **`HOLDS`**: Primary empirical claims reproduce from staged public artifacts and remain directionally robust under stress tests.
- **`FRAGILE`**: Headline computations reproduce, but substantive conclusions depend materially on specific modeling assumptions, normalization choices, or untested calibration conditions.
- **`INVALIDATED`**: A core headline validation claim is directly refuted by verified methodological invalidity.
- **`UNDERSPECIFIED_CANNOT_DECIDE` / `UNVERIFIED`**: Primary inputs were missing from the v1.0 staged pack or comparator bindings were ambiguous; no substantive paper verdict is issued.

---

## 3. Data Access, Tolerances & Privacy Boundaries

1. **No raw third-party datasets in Git:** `download_data.py` fetches every public upstream artifact with strict SHA-256 verification against `data_manifest.json`, with bounded retries and exponential backoff on transient HTTP/network errors.
2. **Numerical tolerances & portability limits:**
   - **Reference environment (`uv sync --frozen`, macOS `arm64`, Python 3.11) or `--strict-tol`:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on regenerated JSON metrics and intermediates.
   - **Other CPU/BLAS architectures:** `verify_publication.py --with-data` enforces `cross_platform_abs_tol` (`1e-4`) on regenerated JSON scalars, with exact equality on integer counts. Note that notebook stdout text and decoded figure RGBA pixels are compared exactly against checked-in reference outputs, so font/rendering or BLAS formatting differences on non-reference platforms may still surface during full `--with-data` replay.
3. **Strict recursive allowlists:** Public exports contain only aggregate statistics, provenance, executed notebooks, and 300-DPI figures verified by `verify_publication.py` and GitHub Actions CI. No patient-level records, credentials, or internal orchestration files are published.
