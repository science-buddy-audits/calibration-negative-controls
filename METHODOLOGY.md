# Calibration Negative-Control Methodology & Governance (`negative_controls_v1`)

This document specifies the scientific methodology, study selection and eligibility gates, analytical taxonomy, verdict and abstention criteria, calibration reporting endpoints, numerical tolerances, and amendment governance for the **`calibration-negative-controls`** repository.

- **Pre-Execution Calibration Registration:** [`PREREGISTRATION.md`](./PREREGISTRATION.md) (Wave 1 `case_01`–`case_10` historical registration and Wave 2 `case_11`–`case_25` prospective rule-based expansion).
- **Amendments & Revision Log:** [`REVISION_HISTORY.md`](./REVISION_HISTORY.md).

---

## 1. Purpose of the Calibration Batch & Wave 1 Historical Baseline

To evaluate whether our computational audit methodology reflexively flags sound empirical studies as invalid, we maintain a calibration repository of expected-robust, open-access, open-code, and open-data biomedical, clinical, epidemiological, physiological, and behavioral/health studies evaluated under the exact same blind audit protocol, comparator-binding safeguards, and verdict criteria applied to all other audit clusters.

### Wave 1 Historical Outcomes (`case_01`–`case_10`, Released `2026-12-26`, Updated `2026-12-28`)
- **Registered studies:** `10`
- **Substantively adjudicated:** `7 / 10` (`70%` substantive coverage)
- **Substantive verdict distribution:** `5 HOLDS` (`case_01`, `case_05`, `case_06`, `case_07`, `case_10`), `2 FRAGILE` (`case_03`, `case_09`), `0 INVALIDATED`
- **Primary Wave 1 invalidation proportion:** `0 / 7` among substantively adjudicated studies (`0%`)
- **Descriptive secondary (`FRAGILE + INVALIDATED`) proportion:** `2 / 7` among substantively adjudicated studies (`28.6%`)
- **Abstained / unverified (reported separately; never counted as successful negatives):** `3 / 10` (`case_02`: `UNVERIFIED` due to ambiguous inline manuscript comparator bindings; `case_04`: `UNDERSPECIFIED_CANNOT_DECIDE` due to publisher-gated Supplementary Datasets 1–8 unavailable to the audit; `case_08`: `UNDERSPECIFIED_CANNOT_DECIDE` due to an omitted public single-cell archive).

---

## 2. Prespecified Calibration Reporting Endpoints

- **Primary calibration endpoint:** The prespecified adverse scientific outcome is `INVALIDATED`. We report its count and proportion among studies receiving a substantive verdict of `HOLDS`, `FRAGILE`, or `INVALIDATED`.
- **Coverage endpoint:** We report the number and proportion of all registered studies receiving a substantive verdict. `UNDERSPECIFIED_CANNOT_DECIDE` and `UNVERIFIED` are reported separately, together with their documented causes and minimum reopening requirements. Infrastructure or execution failures are reported separately when applicable.
- **Secondary outcomes:** We report the distribution of verdicts by wave, study-selection stratum, analytical family, and evidence execution mode. We additionally report `FRAGILE + INVALIDATED` as a descriptive secondary endpoint while preserving `INVALIDATED` as the primary calibration endpoint.
- **Scope & denominator commitment:** These expected-robust studies are a selected calibration sample. Their outcomes do not establish sensitivity, specificity, a population false-positive rate, or independently verified ground truth. Every publicly registered study remains in the registered denominator regardless of subsequent execution, certification, or data-access outcomes.

---

## 3. Pre-Execution Eligibility & Readiness Governance (Wave 2 Protocol v2.0+)

Prior to public registration of Wave 2 (`case_11`–`case_25`), candidates retrieved from deterministic, frozen Europe PMC and CODECHECK registry frames are screened top-down (`citedByCount DESC`, tie-broken by numeric `PMCID ASC`) across six prospective gates:

1. **Gate A (Bibliographic & Editorial Eligibility):** Peer-reviewed open-access empirical publication in Europe PMC with full-text JATS XML `<body>`, verified zero Crossref `update-to` / `updated-by` retraction, expression-of-concern, or erratum/correction notices (publisher `new_version` metadata updates without retraction/EoC/erratum are non-disqualifying), verified external vetting credential where required, and zero overlap with previously published audit dossiers.
2. **Gate B (Author & Cohort Independence):** No newly registered Wave 2 study may share a senior, last or corresponding author with another Wave 2 study or a previously registered Wave 1 study. Historical within-Wave-1 overlaps (`case_01` and `case_02`: Georg Zeller; `case_03` and `case_04`: Curtis Huttenhower) are preserved and disclosed as limitations of the combined calibration sample. Shared auxiliary public reference resources (such as TCGA reference panels) are distinguished from materially shared primary analytical populations.
3. **Gate C (Primary Artifact Completeness):** Public, unauthenticated-HTTP-retrievable primary datasets and author analysis scripts matching published cohort size, endpoints, exposures, covariates, and full observation windows (excluding demo/toy subsets, partial-wave releases, controlled-access gaps, and forbidden raw-sequencing/imaging formats).
4. **Gate D (Execution-Environment Compatibility):** Primary headline statistical or machine-learning estimators must be faithfully executable in the frozen Python 3.11 scientific runtime without requiring unavailable native R, Bioconductor, MATLAB, Stan/JAGS, or GPU deep-learning toolchains. Compatibility is verified strictly via author-code inspection, schema validation, and non-study synthetic fixtures—never by computing actual paper outcomes or provisional verdicts during candidate selection.
5. **Gate E (Comparator Readiness):** Converted manuscript text must preserve structured JATS tables (table numbers, headers, row labels, units, and footnotes) and provide unambiguous documentary bindings for load-bearing primary claims without introducing private hints or answer keys.
6. **Gate F (Deterministic Ranking & Post-Lock Immutability):** Every candidate screened up to each stratum's quota-filling rank is permanently logged with standardized reason codes. Once publicly locked, no study may be replaced based on audit outcome, abstention, quarantine, or unexpected scientific findings.

---

## 4. Analytical Taxonomy, Permitted Evidence Scope & Verdict Criteria

Every claim, sensitivity challenge, and counterevidence check in `evidence.json` and `claims_metadata.json` is tagged by `analysis_type` and `execution_mode`:

- **`original_model_reexecution`**: Re-executes the authors' primary statistical or machine-learning pipeline directly on unmodified upstream primary data. Supports full primary-claim reproduction and refutation assessments.
- **`original_model_refit`**: Independently refits the authors' specified primary estimator (e.g., OLS, ANOVA, Cox proportional hazards, logistic regression, or regularized classifiers) in Python 3.11 from unmodified upstream primary data and author code specifications. Supports full primary-claim reproduction and refutation assessments when estimator equivalence is verified.
- **`saved_prediction_rescoring`**: Recomputes discrimination, calibration, or summary metrics from author-deposited instance-level predictions without re-training the upstream models. Permitted only where explicitly scoped and never represented as complete original-model training.
- **`alternative_specification`**: Stress-tests sensitivity to plausible methodological choices (e.g., alternative normalizations, permutation nulls, covariate adjustments, or hold-out splits). Supports robustness and fragility evaluation alongside primary reproduction.
- **`published_summary_recalculation`**: Recomputes summary statistics directly from published or deposited summary tables. Supports secondary or summary-level checks and is distinguished from primary participant-level re-execution.
- **`simulation`**: Evaluates synthetic, null-permutation, or seeded Monte Carlo controls under the same pipeline.

Verdicts follow the standardized five-status classification across all audit clusters:
- **`HOLDS`**: Primary empirical claims reproduce from public artifacts and remain directionally robust under prespecified sensitivity checks.
- **`FRAGILE`**: Headline computations reproduce, but substantive conclusions depend materially on specific modeling assumptions, normalization choices, or untested calibration conditions.
- **`INVALIDATED`**: A core headline validation claim is directly refuted by verified methodological invalidity.
- **`UNDERSPECIFIED_CANNOT_DECIDE`**: Required primary inputs, covariates, or specifications are unavailable to the audit; no substantive paper verdict is issued, and minimum reopening requirements are documented.
- **`UNVERIFIED`**: Computational evidence failed certification or comparator-binding verification (e.g., ambiguous inline manuscript comparators); no substantive paper verdict is issued, and minimum reopening requirements are documented.

---

## 5. Data Access, Replay Tolerances vs. Estimator Equivalence & Privacy Boundaries

1. **No raw third-party datasets in Git:** `download_data.py` fetches every public upstream artifact with strict SHA-256 verification against `data_manifest.json`, with bounded retries and exponential backoff on transient HTTP/network errors.
2. **Deterministic replay tolerances vs. statistical estimator equivalence:**
   - **Deterministic dossier replay (`verify_publication.py --with-data`):** Enforces `locked_env_abs_tol` (`1e-6`) on regenerated JSON scalar metrics in the reference environment (`uv sync --frozen`, macOS `arm64`, Python 3.11) or when `--strict-tol` is passed, and `cross_platform_abs_tol` (`1e-4`) across other CPU/BLAS architectures, with exact equality on integer counts. Notebook stdout text and decoded figure RGBA pixels are compared exactly against checked-in reference outputs.
   - **Statistical estimator equivalence (distinct from replay tolerance):** Replay tolerances verify numerical determinism of a single audited script; they do not establish that two mathematically different statistical estimators (for example, Bayesian marginal likelihoods versus BIC approximations, or frequentist mixed-effects maximum likelihood versus variational/Bayesian approximations) are equivalent. Cross-runtime implementations must match the authors' actual estimand and estimator family rather than substituting an incompatible approximation.
3. **Strict recursive allowlists:** Public exports contain only aggregate statistics, provenance, executed notebooks, and 300-DPI figures verified by `verify_publication.py` and GitHub Actions CI. No patient-level records, credentials, or internal orchestration files are published.
