# Calibration Batch Pre-Execution Registration (`calibration-negative-controls`)

This document preserves the pre-execution study registration records for **Wave 1** (`case_01`–`case_10`) and **Wave 2** (`case_11`–`case_25`) of the **`calibration-negative-controls`** repository. Post-execution amendments and release notes are recorded separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) and are never retroactively folded into pre-execution registration tables.

---

## Part I — Wave 1 Pre-Execution Registration (`case_01`–`case_10`, Locked `2026-12-26`)

*(Historical note: Wave 1 registration records were locked internally prior to Rev. 1 execution and public release. Wave 1's historical registration limitation is preserved here verbatim; Wave 2 below will be publicly committed to GitHub prior to any Wave 2 audit execution.)*

### 1. Wave 1 Selection Criteria
- Open-access, peer-reviewed biomedical or statistical methods papers (2019–2023) with public code repositories and public data deposits (GitHub, Zenodo, or open supplementary tables).
- Selected as **expected-robust** methodological benchmarks and high-rigor translational studies to document calibration outcomes under the standardized audit protocol.

### 2. Registered 10-Study Wave 1 Calibration Slate

| Case | Citation | DOI | PMCID | Domain |
| --- | --- | --- | --- | --- |
| `case_01` | Wirbel et al., Nature Medicine (2019) | `10.1038/s41591-019-0406-6` | `PMC7984229` | Microbiome clinical classifier (8-cohort LOSO) |
| `case_02` | Wirbel et al., Genome Biology (2021) | `10.1186/s13059-021-02306-1` | `PMC8008609` | Microbiome ML toolbox & cross-disease specificity |
| `case_03` | Mallick et al., PLOS Computational Biology (2021) | `10.1371/journal.pcbi.1009442` | `PMC8714082` | Multivariable meta-omics association modeling (MaAsLin 2) |
| `case_04` | Franzosa et al., Nature Microbiology (2019) | `10.1038/s41564-018-0306-4` | `PMC6342642` | Multi-omic IBD classifier (PRISM + external Dutch validation) |
| `case_05` | Lin & Peddada, Nature Communications (2020) | `10.1038/s41467-020-17041-7` | `PMC7360769` | Compositional differential abundance with bias correction (ANCOM-BC) |
| `case_06` | Vujkovic-Cvijin et al., Nature (2020) | `10.1038/s41586-020-2881-9` | `PMC7677204` | Large-cohort confounder matching (American Gut Project) |
| `case_07` | Nearing et al., Nature Communications (2022) | `10.1038/s41467-022-28034-z` | `PMC8763921` | Statistical method benchmark (38 datasets) |
| `case_08` | Squair et al., Nature Communications (2021) | `10.1038/s41467-021-25960-2` | `PMC8479118` | Single-cell RNA-seq statistical benchmark |
| `case_09` | Li et al., Genome Biology (2022) | `10.1186/s13059-022-02648-4` | `PMC8922736` | Population bulk RNA-seq FDR calibration |
| `case_10` | Gihawi et al., mBio (2023) | `10.1128/mbio.01607-23` | `PMC10653788` | Cancer microbiome re-analysis (blind check of Poore critique) |

---

## Part II — Wave 2 Pre-Execution Registration (`case_11`–`case_25`)

> **STATUS: LOCKED — PUBLICLY PREREGISTERED PRIOR TO WAVE 2 EXECUTION (15/15 STAGE 0 PASS; INDEPENDENT PRE-EXECUTION REVIEW: GO).**  
> **Public Registration Commit:** *Immutable Git commit in `science-buddy-audits/calibration-negative-controls` recorded prior to any Wave 2 Cloud Run execution.*

### 1. Registration Chronology & Governance

- **`2026-12-30T20:15:00Z` — Internal Draft v0 Candidate Proposal:** An initial 15-study Wave 2 candidate proposal was assembled locally. Raw search-response JSON snapshots were not archived for Draft v0, and the Draft v0 slate was never publicly registered or executed.
- **`2026-12-30` — First Independent Pre-Execution Feasibility Review (`NO-GO`):** An independent pre-execution review inspected all 15 Draft v0 manuscripts, repositories, and primary files and identified runtime estimator incompatibilities (R/MATLAB/Bioconductor/`lavaan`/`BayesFactor`/un-deposited `mice`), senior-author and dataset overlap across four light-exposure studies, a partial-year CoMix deposit, flattened JATS tables, and unconditional manifest readiness declarations. All Draft v0 candidate dispositions are preserved in the curation archive.
- **`2026-12-30T21:08:08Z` — Prospective Protocol v2.0 Freeze:** Revised eligibility gates (Gates A–F), senior-author and cohort independence rules, deterministic ranking (`citedByCount DESC`, tie-broken by numeric `PMCID ASC`), Python 3.11 estimator compatibility checks (code inspection and non-study synthetic fixtures only), JATS table-preservation validation, and five-family `W2-C` analytical stratification were frozen prior to running fresh discovery queries.
- **`2026-12-30T21:11:14Z` to `2026-12-30T23:44:30Z` — Fresh Discovery & Protocol v2.1 Query Execution (Consolidated Amendment Record `2026-12-30T23:55:00Z`):** Fresh Europe PMC and CODECHECK registry queries were executed with verbatim raw API JSON snapshots and SHA-256 hashes archived (reconciled page-level timestamps include `W2-C3_v2_1` page 2 at `22:51:10Z`, page 3 at `23:02:15Z`, and page 4 at `23:44:30Z`; consolidated amendment documentation was recorded at `23:55:00Z`). Historical Draft v0 citation counts were not reconstructed or invented. Narrow Protocol v2.1 query amendments were recorded after `W2-C1` v2.0 exhausted all 22 hits (`NOT "protocol"` in full-text inadvertently excluded CONSORT-compliant trials; narrowed to `NOT TITLE:"protocol"`) and after `W2-C2`–`W2-C4` v2.0 exhausted without eligible Python-3.11 candidates (broadened repository hosting to allow any stable public deposit: GitHub, Zenodo, OSF, Dryad, or Figshare). `W2-A`, `W2-B1`, `W2-B2`, and `W2-C5` required zero query amendments. The complete sanitized 767-row public screening ledger and exact query specifications with archived snapshot SHA-256 hashes are embedded in the Appendix below.
- **Second Independent Pre-Execution Review & Targeted Remediation Pass:** A second independent review verified all manifest hashes, XML hashes, 35 structured JATS tables, 25 query snapshot hashes, and all 737 initial ledger ranks, and directed targeted remediation of candidate metadata/cohort descriptions, `case_13` privacy remediation, Stage 0 script-schema validation, synthetic fixtures, registration chronology/wording, and production image digest capture. Because privacy-stripping `PMC11705512` (Rank `#57`) triggered a `reconstructed_derived` readiness-gate block that prevented full `HOLDS`/`INVALIDATED` verdicts, `PMC11705512` was excluded (`privacy_pii_incompatible_with_unmodified_upstream_gate`) and deterministically replaced using archived `W2-A` pages 1–2 plus a supplemental `W2-A_page3_epmc_raw.json` snapshot (`2026-12-31T03:51:13Z`, `sha256=5733cc79bad4c88372891056accde717ec413a59265bff58d5d377bd19a34851`) to resolve `citedByCount=10` ties strictly by numeric `PMCID ASC` (`30` additional `W2-A` rows `#75`–`#104`, total `767` screened rows) by Rank `#104` `PMC11487913` (Willis et al., *Brain Communications* 2024; 6 zero-PII unmodified OSF CSVs + pinned GitHub Rmd).
- **Production Runtime Digest Frozen & Pending Immutable Public Registration Commit:** The deployed production Cloud Run worker image digest is verified and recorded (`us-central1-docker.pkg.dev/matts-nlp-jobs/science-buddy/worker@sha256:1212e2a60483dafe0d285510f74f1ae2894937c014c7566d29c6bd40e184df4d`; `4 vCPU`, `16Gi` RAM, job `science-buddy-case-runner`). Following final independent release-readiness sign-off, this document will be committed and pushed to `science-buddy-audits/calibration-negative-controls` with an immutable public Git commit hash and timestamp **prior** to executing any Wave 2 computational audit.

### 2. External Vetting Credentials & Scope Distinctions

External vetting credentials document distinct forms of pre-publication or post-publication artifact review and do **not** independently establish scientific correctness or population ground truth:
- **Stage 2 Registered Report (`W2-A`):** Prospective peer review and Stage 1 in-principle acceptance of research design, sample size, and primary analysis plan prior to outcome analysis.
- **CODECHECK Certificate (`W2-B1`):** Independent execution of a specific computational workflow by a human CODECHECKer with a numbered certificate in the official CODECHECK registry (`https://codecheck.org.uk/register/register.json`).
- **Code Ocean Executable Capsule (`W2-B2`):** Availability of an archived, versioned computational environment (DOI `10.24433/CO.*` or capsule URL); actual verification scope is confirmed directly via inspection of the companion public repository and primary datasets.
- **Public Peer-Reviewed Clinical, Epidemiological & Molecular Deposit (`W2-C1`–`W2-C5`):** Verified open-access primary participant/sample matrices and public author analysis scripts across five prespecified analytical families.

### 3. Prospective Eligibility Gates (Gates A–F)

1. **Gate A (Bibliographic & Editorial):** Open-access peer-reviewed empirical biomedical, clinical, epidemiological, physiological, neuroscientific, or behavioral/health study in Europe PMC with full-text JATS XML `<body>`; uniform zero Crossref `update-to` / `updated-by` retraction, expression-of-concern, or erratum/correction notices at cutoff (clarification appended during targeted remediation: Crossref `new_version` publisher metadata updates without an accompanying retraction, expression of concern, or substantive erratum are treated as non-disqualifying version updates; this clarification does not alter any historical Wave 2 eligibility decision or rank); verified external credential where required; zero overlap with previously published audit dossiers. Prior screened exclusions from other clusters are logged distinctly and re-evaluated on their merits.
2. **Gate B (Independence):** No newly registered Wave 2 study may share a senior, last or corresponding author with another Wave 2 study or a previously registered Wave 1 study. Historical within-Wave-1 overlaps (`case_01` and `case_02`: Georg Zeller; `case_03` and `case_04`: Curtis Huttenhower) are preserved and disclosed as limitations of the combined calibration sample. Similarly, no newly registered Wave 2 study may share a materially overlapping primary analytical cohort or measurement collection with another registered study (shared auxiliary public reference resources such as TCGA reference panels are distinguished from materially shared primary analytical populations).
3. **Gate C (Primary Artifact Completeness):** Public, stable, unauthenticated-HTTP-retrievable primary datasets AND public author analysis scripts (clarification appended during targeted remediation: all 15 Wave 2 studies supply public author analysis scripts; Wave 1's historical protocol did not retroactively exclude script-free deposits) matching published cohort N, endpoints, exposures, covariates, and full observation windows (no partial-wave deposits, no toy/demo substitutes for validation cohorts, no controlled-access DUA gaps, 0 Git LFS pointer stubs, 0 forbidden raw-sequencing/imaging binaries, `<= 1.0 GiB` compressed deposit, `<= 2.5 GiB` expanded working set).
4. **Gate D (Python 3.11 Runtime Compatibility):** Primary headline statistical/ML estimators must be faithfully executable in the frozen Python 3.11 scientific runtime (`numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `lifelines`, `pydeseq2`, `xgboost`, `lightgbm`) without native R, `rpy2`, Bioconductor S4 methods, MATLAB, Stan/JAGS, `lavaan`, `BayesFactor`, or un-deposited stochastic `mice` imputations. Compatibility is verified exclusively via author-code inspection and controlled non-study synthetic fixtures—never by computing paper outcomes or provisional verdicts.
5. **Gate E (Comparator Readiness):** Converted manuscript text preserves structured JATS tables (table numbers, headers, row labels, units, and footnotes) and provides unambiguous documentary bindings for load-bearing primary claims.
6. **Gate F (Deterministic Ranking & Post-Lock Immutability):** Candidates are screened top-down (`citedByCount DESC`, tie-broken by numeric `PMCID ASC`) across stratum precedence (`W2-A` -> `W2-B1` -> `W2-B2` -> `W2-C1`..`W2-C5`). Once publicly locked, no study may be replaced based on audit outcome, abstention, quarantine, or unexpected scientific findings.

### 4. Prespecified Calibration Reporting Criteria

- **Primary calibration endpoint.** The prespecified adverse scientific outcome is `INVALIDATED`. We report its count and proportion among studies receiving a substantive verdict of `HOLDS`, `FRAGILE`, or `INVALIDATED`.
- **Coverage endpoint.** We report the number and proportion of all registered studies receiving a substantive verdict. `UNDERSPECIFIED_CANNOT_DECIDE` and `UNVERIFIED` are reported separately, together with their documented causes and minimum reopening requirements. Infrastructure failures are reported separately when applicable.
- **Secondary outcomes.** We report the distribution of verdicts by wave, study-selection stratum, analytical family, and evidence execution mode, and additionally report `FRAGILE + INVALIDATED` as a descriptive secondary endpoint while preserving `INVALIDATED` as primary.
- **Calibration-proxy & denominator commitment.** These expected-robust studies are a selected calibration sample. Their outcomes do not establish sensitivity, specificity, a population false-positive rate, or independently verified ground truth. Every publicly registered study remains in the registered denominator regardless of subsequent execution, certification, or data-access outcomes.

### 5. Proposed 15-Study Wave 2 Calibration Slate (`case_11`–`case_25`)

| Case | Stratum & Rank | Citation | DOI | PMCID | External Credential & Scope | Domain / Primary Estimator |
| --- | --- | --- | --- | --- | --- | --- |
| `case_11` | `W2-A` (#9, cited=54) | Riello et al., Royal Society Open Science (2020) | `10.1098/rsos.200880` | `PMC7540798` | [Stage 2 Registered Report](https://osf.io/4fpqa) | Occupational mental health & psychiatric epidemiology in nursing/care-home workers during COVID-19 (N=1,071 across 33 participating facilities; one-stage cluster design df=32) (`direct_python_port_of_author_script`) |
| `case_12` | `W2-A` (#13, cited=43) | Brick, McDowell, & Freeman, Royal Society Open Science (2020) | `10.1098/rsos.190876` | `PMC7137953` | [Stage 2 Registered Report](https://osf.io/zwbp9) | Randomized clinical/public-health risk-communication trial comparing tabular Fact Boxes vs prose text across influenza vaccination and ear-infection antibiotics scenarios (UK representative sample, T1 N=2,305; 1-month follow-up T2 N=1,666; pre-rendered HTML files inside `data.zip` flagged as derived outputs, not primary evidence) (`direct_python_port_of_author_script`) |
| `case_13` | `W2-A` (#104, cited=10) | Willis et al., Brain Communications (2024) | `10.1093/braincomms/fcae323` | `PMC11487913` | [Stage 2 Registered Report](https://osf.io/36eug) | Clinical stroke neurorehabilitation & diffusion MRI white-matter tractometry biomarkers of visual-field recovery in chronic post-stroke homonymous hemianopia (N=20 behavioral, N=18 MRI diffusion, N=16 distal dLGN-hMT+; 6 zero-PII unmodified OSF CSVs + pinned GitHub Rmd using paired/one-sample t-tests, OLS `lm`, and single-level random-intercept `lmer` with `emmeans`) (`direct_python_port_of_author_script`) |
| `case_14` | `W2-A` (#60, cited=17) | Wolfe, Sirota, & Clarke, Royal Society Open Science (2021) | `10.1098/rsos.201445` | `PMC8479338` | [Stage 2 Registered Report](https://doi.org/10.17605/OSF.IO/3NV56) | Public-health behavioral decision-making & age differences (younger 18-35 vs older >=65 UK adults, N=469) in COVID-19 health risk-taking, risk perception, risk attitude, and objective numeracy (deterministic OLS/t-tests/correlations; unseeded `n.iter=500` mediation bootstrap CIs stochastic) (`direct_python_port_of_author_script`) |
| `case_15` | `W2-A` (#74, cited=14) | Yonemitsu et al., Royal Society Open Science (2020) | `10.1098/rsos.200793` | `PMC7540770` | [Stage 2 Registered Report](https://doi.org/10.17605/OSF.IO/KZ5Y4) | Randomized public-health infection-prevention messaging experiment (N=1,104 participants submitted for primary statistical analysis; pooled-variance TOST equivalence bounds Cohen's d ±0.5) & pre- vs during-pandemic perceived vulnerability to disease (PVD) cross-sectional comparison (N=1,382 pre-COVID vs N=1,304 during-COVID) (`direct_python_port_of_author_script`) |
| `case_16` | `W2-B1` (#11, cited=0) | Tabandeh, Veitch, & Spitschan, npj Biological Timing and Sleep (2026) | `10.1038/s44323-026-00108-x` | `PMC13675208` | [CODECHECK Certificate 2026-025](https://codecheck.org.uk/register/certs/2026-025/) | Circadian photobiology & melanopic EDI profile simulation from 63 eligible calibrated spectroradiometric measurements across 3 Ottawa measurement days (22 half-hour slots, 6 assignment rules, 100,000 generated profiles/rule, thresholds 250/1,000/10,000 lx; no simultaneous wearable validation; repository also includes broader 737-row metadata and 118,582-row contextual reference dataset) (`hybrid_native_python_and_direct_port`) |
| `case_17` | `W2-B2` (#65, cited=40) | Sinha et al., Cancer Research (2022) | `10.1158/0008-5472.CAN-21-2542` | `PMC9177633` | [Code Ocean Executable Capsule](https://codeocean.com/capsule/7166680) | Pan-cancer immuno-oncology & biomarker stratification across MSK-IMPACT immune-checkpoint-inhibitor clinical cohorts (N=2,277 patients across 14 cancer types) integrated with auxiliary TCGA PanImmune tumor microenvironment reference profiles (11,080 tumors across 33 cancer types) (`direct_python_port_of_author_script`) |
| `case_18` | `W2-B2` (#164, cited=11) | Beale et al., GigaScience (2021) | `10.1093/gigascience/giab011` | `PMC7955155` | [Code Ocean Executable Capsule](https://doi.org/10.24433/CO.4587123.v1) | Bulk tumor RNA-sequencing quality-control survey across 2,179 public bulk paired-end polyA-selected RNA-seq datasets spanning 48 tumor cohorts and 5 repositories (`direct_python_port_of_author_script`) |
| `case_19` | `W2-B2` (#178, cited=9) | Geady et al., Scientific Reports (2025) | `10.1038/s41598-025-12451-3` | `PMC12311145` | [Code Ocean Executable Capsule](https://codeocean.com/capsule/8750010) | Clinical radiomics, ctDNA liquid biopsy, and survival prognosis in multi-metastatic soft tissue sarcoma (SARC021 source tables: N=621 baseline/survival, 594 RECIST, 562 radiomics-all, 135 radiomics-lung, 98 ctDNA-lms; verified analytical cohorts: N=397 multi-metastatic, N=85 volumetric lung, N=53 pre-cycle-3 ctDNA; `statannotations` used in plotting only) (`native_python_author_pipeline`) |
| `case_20` | `W2-B2` (#230, cited=5) | Bhatia et al., Microorganisms (2025) | `10.3390/microorganisms13040924` | `PMC12029416` | [Code Ocean Executable Capsule](https://doi.org/10.24433/CO.8844928.v1) | Infectious-disease wastewater epidemiology & campus clinical surveillance comparing grab vs 24-h autosampler composite RT-ddPCR SARS-CoV-2 N1 and PMMoV fecal-indicator concentrations across 11 university dormitory sites (2021-2023, 148 sampling dates) against campus and NC state clinical cases (noting `nlme::lme` REML finite-sample df/t vs `MixedLM` z-inference) (`direct_python_port_of_author_script`) |
| `case_21` | `W2-C1_v2_1` (#57, cited=37) | Santos, Goren, Chabris, & Meyer, JAMA Network Open (2021) | `10.1001/jamanetworkopen.2021.18702` | `PMC8319759` | [ClinicalTrials.gov Preregistered Pragmatic RCT (NCT04728594) with Complete De-identified IPD & R Syntax on OSF](https://osf.io/qg5m6) | Pragmatic 3-arm parallel-group randomized clinical trial of behavioral-science email interventions for COVID-19 vaccine registration (Geisinger, NCT04728594: N=9,723 randomized [3,241/arm]; N=9,567 reported receiving intervention [3,179/3,198/3,190]; N=9,566 deposited & corroborated by R script [3,178/3,198/3,190] with unresolved 1-person Delayed Control discrepancy; primary logistic models `reg1 ~ email1Cat` across all 3 arms and active arms only) (`direct_python_port_of_author_script`) |
| `case_22` | `W2-C2_v2_1` (#4, cited=377) | Karlinsky & Kobak, eLife (2021) | `10.7554/eLife.69336` | `PMC8331176` | [Frozen Manuscript Release Snapshot in Public GitHub Repository (dkobak/excess-mortality/tree/main/elife2021)](https://github.com/dkobak/excess-mortality/tree/3a2acb1b5d6e09435f3f354a1a726a1ffd30471a/elife2021) | Global mortality & infectious-disease epidemiology across 103 countries and territories in the World Mortality Dataset (2015-2021 weekly, monthly, and quarterly all-cause mortality registration cohorts linked with WHO/OWID COVID-19 deaths and UN WPP2019 / World Bank population denominators) (`native_python_author_pipeline`) |
| `case_23` | `W2-C3_v2_1` (#190, cited=18) | Park et al., Nature Medicine (2026) | `10.1038/s41591-026-04299-5` | `PMC13190252` | [Zenodo-Archived Clinical Trial Survival & Genomic Analysis Repository (10.5281/zenodo.18643676)](https://doi.org/10.5281/zenodo.18643676) | Clinical oncology time-to-event survival trial (Phase 2 POLAR trial, NCT04666740) evaluating pembrolizumab plus olaparib maintenance across three biomarker-defined metastatic pancreatic adenocarcinoma cohorts (N=63 treated patients: Cohort A canonical BRCA1/2 or PALB2 HRD n=33, Cohort B non-core HRD n=15, Cohort C platinum-sensitive HRP n=15; WES n=35, MSK-ACCESS ctDNA n=30, multiplex IF n=49) (`direct_python_port_of_author_script`) |
| `case_24` | `W2-C4_v2_1` (#10, cited=218) | Al-Zaiti et al., Nature Medicine (2023) | `10.1038/s41591-023-02396-3` | `PMC10353937` | [Multi-Center External Validation Diagnostic ML Repository with Complete Derivation & Validation Cohorts](https://github.com/zeineb-bouzid/sharing-github-nature-medicine) | Emergency cardiovascular medicine & clinical prediction-model derivation and external validation for 12-lead ECG diagnosis of acute coronary occlusion myocardial infarction (OMI) across prospective multi-site chest-pain cohorts (Derivation cohort N=4,026 patients; External validation cohort N=3,287 patients; total N=7,313, 73 quantitative morphological ECG features) (`native_python_author_pipeline`) |
| `case_25` | `W2-C5_v2_0` (#44, cited=30) | Torta et al., Nature Communications (2024) | `10.1038/s41467-024-52087-x` | `PMC11449902` | [International Lipidomics Society 34-Laboratory Ring-Trial Pipeline & Raw LC-MS/MS Workbook Archive (Zenodo 10.5281/zenodo.10081970)](https://doi.org/10.5281/zenodo.10081970) | Translational clinical lipidomics & quantitative targeted LC-MS/MS mass-spectrometry ring trial across 34 international laboratories (46 staged workbooks in `data/reports/`; 39 active datasets — 23 Standard + 16 Preferred — selected by `R/definitions.R` after 6 documented exclusions) measuring four circulating clinical biomarker ceramides in human plasma reference materials (`direct_python_port_of_author_script`) |

### 6. Ranked Screening Ledger Summary (767 Screened Candidates)

Every candidate screened top-down up to each subframe's quota-filling rank is preserved in the machine-readable screening ledger (`767` total rows: `15` included, `752` excluded; complete 767-row ledger embedded in the Appendix below).

| Subframe | Screened Rows | Included | Excluded | Selected Case(s) |
| --- | ---: | ---: | ---: | --- |
| `W2-A` | 104 | 5 | 99 | `case_11`, `case_12`, `case_13`, `case_14`, `case_15` |
| `W2-B1` | 12 | 1 | 11 | `case_16` |
| `W2-B2` | 230 | 4 | 226 | `case_17`, `case_18`, `case_19`, `case_20` |
| `W2-C1_v2_0` | 22 | 0 | 22 | — (frame exhausted) |
| `W2-C1_v2_1` | 57 | 1 | 56 | `case_21` |
| `W2-C2_v2_0` | 23 | 0 | 23 | — (frame exhausted) |
| `W2-C2_v2_1` | 4 | 1 | 3 | `case_22` |
| `W2-C3_v2_0` | 42 | 0 | 42 | — (frame exhausted) |
| `W2-C3_v2_1` | 190 | 1 | 189 | `case_23` |
| `W2-C4_v2_0` | 29 | 0 | 29 | — (frame exhausted) |
| `W2-C4_v2_1` | 10 | 1 | 9 | `case_24` |
| `W2-C5_v2_0` | 44 | 1 | 43 | `case_25` |

#### Top Exclusion Reason Codes Across All 752 Exclusions (767 Screening Rows; 732 Distinct PMCIDs)

| Primary Exclusion Reason Code | Count |
| --- | ---: |
| `controlled_access_primary_data_upon_request_or_restricted` | 67 |
| `crossref_post_publication_update_present` | 38 |
| `missing_primary_analytical_data_in_public_repositories` | 38 |
| `controlled_or_restricted_primary_data_deposit` | 37 |
| `controlled_access_primary_data_ega` | 37 |
| `not_empirical_stage2_registered_report` | 26 |
| `exceeds_pack_storage_size_cap` | 26 |
| `missing_jats_xml_fulltext_body` | 25 |
| `out_of_scope_non_biomedical_domain` | 24 |
| `controlled_access_primary_data_gsa_human` | 21 |
| `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` | 19 |
| `missing_primary_analytical_dataset` | 16 |
| `exceeds_artifact_size_ceiling` | 14 |
| `crossref_correction_or_update_present` | 13 |
| `forbidden_binary_data_formats` | 13 |
| `not_randomized_controlled_trial_design` | 12 |
| `missing_author_analysis_scripts` | 11 |
| `unsupported_primary_estimator_gpu_deep_learning` | 11 |
| `controlled_access_restricted_zenodo_record` | 11 |
| `forbidden_raw_binary_data_format` | 11 |

#### Disposition of Historical Draft v0 Candidates & Reconciled Governance Entries

- **Draft v0 retention (`1/15`):** `PMC13675208` (Tabandeh et al., CODECHECK `2026-025`) retained as `case_16` (sole representative of the Spitschan senior-author group).
- **Draft v0 replacements (`14/15`):** `PMC9352791` (MATLAB `fmincon`), `PMC11095461` (MATLAB acoustic/meta-analysis + incomplete recordings), `PMC11295891` (`BayesFactor` + Spitschan overlap), `PMC11557234` (`lavaan` CFA + missing upstream data), `PMC9832295` (un-deposited R `mice` imputations), `PMC10719384` (ordinal WLSMV `lavaan` + IRT + Spitschan overlap), `PMC7988010` (incomplete upstream alignment/phylogeny pipeline), `PMC7131989` (missing `Execute_Algorithms.ipynb` + multi-container Java/R learners), `PMC13486849` (missing external SCENES archives + cohort/author overlap), `PMC8887739` (CoMix UK full-year Zenodo omits England `area` filter, group contacts, WPP2019 weights, and covariates + `mgcv::gam` NB spline), `PMC9810159` (missing statistical analysis scripts; app source code only), `PMC12375041` (bespoke R genomic pipeline), `PMC8916958` (demo-only `.rda` lacking validation cohorts + Bioconductor), and `PMC12218154` (`ADTnormPy` requires native R via `rpy2`).
- **Specific taxonomy reconciliations:** `PMC10695830` logged as `previously_screened_exclusion_missing_matrices` (distinct from `prior_published_audit_overlap`); `PMC9694029` logged as `unsupported_primary_estimator_bioconductor_s4_bam_sv` (runtime incompatibility, not repository host); `PMC7089769` and `PMC7180056` separate `missing_empirical_primary_data_theoretical_simulation` from MATLAB estimator codes; `PMC10692090` and `PMC8916958` apply identical demo-only exclusion standards.

---

## Appendix — Complete Sanitized Wave 2 Query Specifications & 767-Row Screening Ledger

### A.1 Archived Query Snapshot SHA-256 Hashes (`26` Snapshots)

<details>
<summary>Expand archived query snapshot hashes (26 snapshots)</summary>

| Snapshot | Frame | Retrieved UTC | SHA-256 |
| --- | --- | --- | --- |
| `W2-A_page3_epmc_raw.json` | `W2-A` | `2026-12-31T03:51:13Z` | `5733cc79bad4c88372891056accde717ec413a59265bff58d5d377bd19a34851` |

</details>

### A.2 Exact Protocol v2.1 Query Amendments

<details>
<summary>Expand exact v2.1 query strings</summary>

- **`W2-C1_v2_1`** (`W2-C1`): Scoped the protocol exclusion from full-text `NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom" OR "protocol")` to title-level `NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom") NOT TITLE:"protocol"`, preserving all journals, date window, OA/EPMC flags, and repository terms unchanged.
  - Query: `(JOURNAL:"PLOS Medicine" OR JOURNAL:"BMC Medicine" OR JOURNAL:"Nature Medicine" OR JOURNAL:"eLife" OR JOURNAL:"Nature Communications" OR JOURNAL:"JAMA Network Open") AND (TITLE:"randomized" OR TITLE:"randomised" OR TITLE:"trial") AND ("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org") AND OPEN_ACCESS:Y AND IN_EPMC:Y AND FIRST_PDATE:[2021-01-01 TO 2026-12-31] NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom") NOT TITLE:"protocol" NOT PUB_TYPE:"Review" NOT PUB_TYPE:"Editorial" NOT PUB_TYPE:"Retracted Publication" NOT PUB_TYPE:"Published Erratum"`
- **`W2-C2_v2_1`** (`W2-C2`): Per Section 6.4 repository-hosting broadening rule, relaxed simultaneous conjunctive `("github.com") AND ("zenodo.org" OR "osf.io" OR "figshare.com")` to disjunctive `("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com")`, preserving all journals, title epidemiology terms, date window, and OA/EPMC flags unchanged.
  - Query: `(JOURNAL:"PLOS Medicine" OR JOURNAL:"BMC Medicine" OR JOURNAL:"Nature Medicine" OR JOURNAL:"Nature Communications" OR JOURNAL:"eLife") AND (TITLE:"cohort" OR TITLE:"epidemiolog" OR TITLE:"survey" OR TITLE:"incidence" OR TITLE:"mortality") AND ("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com") AND OPEN_ACCESS:Y AND IN_EPMC:Y AND FIRST_PDATE:[2021-01-01 TO 2026-12-31] NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom") NOT PUB_TYPE:"Review" NOT PUB_TYPE:"Editorial" NOT PUB_TYPE:"Retracted Publication" NOT PUB_TYPE:"Published Erratum"`
- **`W2-C3_v2_1`** (`W2-C3`): Applied the exact same Section 6.4 repository-hosting broadening from conjunctive `("github.com") AND ("zenodo.org" OR "figshare.com")` to disjunctive `("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com")`, preserving all journals, survival/Cox/KM terms, date window, and OA/EPMC flags unchanged.
  - Query: `(JOURNAL:"Nature Medicine" OR JOURNAL:"PLOS Medicine" OR JOURNAL:"BMC Medicine" OR JOURNAL:"Genome Medicine" OR JOURNAL:"eLife" OR JOURNAL:"Cell Reports Medicine") AND ("Cox proportional" OR "Kaplan-Meier" OR "hazard ratio") AND ("overall survival" OR "progression-free survival" OR "time-to-event") AND ("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com") AND OPEN_ACCESS:Y AND IN_EPMC:Y AND FIRST_PDATE:[2021-01-01 TO 2026-12-31] NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom") NOT PUB_TYPE:"Review" NOT PUB_TYPE:"Editorial" NOT PUB_TYPE:"Retracted Publication" NOT PUB_TYPE:"Published Erratum"`
- **`W2-C4_v2_1`** (`W2-C4`): Applied the exact same Section 6.4 repository-hosting broadening from conjunctive `("github.com") AND ("zenodo.org" OR "osf.io" OR "figshare.com")` to disjunctive `("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com")`, preserving all journals, ROC/AUC/calibration/validation terms, date window, and OA/EPMC flags unchanged.
  - Query: `(JOURNAL:"PLOS Medicine" OR JOURNAL:"BMC Medicine" OR JOURNAL:"Nature Medicine" OR JOURNAL:"Genome Medicine" OR JOURNAL:"eLife") AND ("AUROC" OR "AUC" OR "ROC" OR "calibration") AND ("external validation" OR "validation cohort" OR "diagnostic") AND ("github.com" OR "zenodo.org" OR "osf.io" OR "datadryad.org" OR "figshare.com") AND OPEN_ACCESS:Y AND IN_EPMC:Y AND FIRST_PDATE:[2021-01-01 TO 2026-12-31] NOT ("microbiome" OR "microbiota" OR "16S" OR "metagenom" OR "histopathology" OR "whole-slide") NOT PUB_TYPE:"Review" NOT PUB_TYPE:"Editorial" NOT PUB_TYPE:"Retracted Publication" NOT PUB_TYPE:"Published Erratum"`

</details>

### A.3 Complete Sanitized Screening Ledger (`767` Rows: `15` Included, `752` Excluded)

<details>
<summary>Expand all 767 screened candidates</summary>

| Subframe | Rank | Cited | PMCID | DOI | Retrieved UTC | Decision | Primary Reason Code |
| --- | ---: | ---: | --- | --- | --- | --- | --- |
| `W2-A` | 1 | 330 | `PMC8518748` | `10.1111/brv.12721` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 2 | 176 | `PMC8651289` | `10.7554/elife.67995` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 3 | 77 | `PMC10202797` | `10.1038/s41562-023-01538-4` | `2026-12-30T21:11:24Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-A` | 4 | 73 | `PMC7245135` | `10.1073/pnas.1917168117` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 5 | 70 | `PMC8074580` | `10.1098/rsos.200589` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_brms_and_lavaan` |
| `W2-A` | 6 | 65 | `PMC7614239` | `10.1038/s41562-022-01482-9` | `2026-12-30T21:11:24Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 7 | 62 | `PMC9905987` | `10.1098/rsos.220346` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 8 | 58 | `PMC7089559` | `10.1371/journal.pgen.1008270` | `2026-12-30T21:11:24Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-A` | 9 | 54 | `PMC7540798` | `10.1098/rsos.200880` | `2026-12-30T21:11:24Z` | `included` | `eligible_selected_w2a` |
| `W2-A` | 10 | 54 | `PMC9352791` | `10.1038/s41467-022-31918-9` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_matlab_fmincon` |
| `W2-A` | 11 | 47 | `PMC12185317` | `10.1038/s41562-025-02134-4` | `2026-12-30T21:11:24Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 12 | 46 | `PMC10071700` | `10.1186/s12915-022-01485-y` | `2026-12-30T21:11:24Z` | `excluded` | `out_of_domain_ecology_evolution_meta_research` |
| `W2-A` | 13 | 43 | `PMC7137953` | `10.1098/rsos.190876` | `2026-12-30T21:11:24Z` | `included` | `eligible_selected_w2a` |
| `W2-A` | 14 | 43 | `PMC11804095` | `10.1186/s12915-024-02101-x` | `2026-12-30T21:11:24Z` | `excluded` | `out_of_domain_ecology_evolution_meta_research` |
| `W2-A` | 15 | 41 | `PMC9043696` | `10.1098/rsos.211114` | `2026-12-30T21:11:24Z` | `excluded` | `no_public_primary_data_deposit` |
| `W2-A` | 16 | 39 | `PMC9247867` | `10.1002/cl2.1256` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 17 | 39 | `PMC11236277` | `10.1016/j.neuroimage.2022.119056` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 18 | 36 | `PMC11095461` | `10.1126/sciadv.adm9797` | `2026-12-30T21:11:24Z` | `excluded` | `incomplete_primary_inputs_and_exceeds_size_cap` |
| `W2-A` | 19 | 35 | `PMC8611343` | `10.1098/rsos.210219` | `2026-12-30T21:11:24Z` | `excluded` | `senior_author_overlap_within_wave2` |
| `W2-A` | 20 | 34 | `PMC7573703` | `10.2196/17895` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_brms_stan` |
| `W2-A` | 21 | 32 | `PMC7481691` | `10.1098/rsos.190228` | `2026-12-30T21:11:24Z` | `excluded` | `artifact_url_gone_http_410` |
| `W2-A` | 22 | 31 | `PMC9166874` | `10.3758/s13423-021-01995-w` | `2026-12-30T21:11:24Z` | `excluded` | `not_primary_empirical_biomedical_or_behavioral_study` |
| `W2-A` | 23 | 30 | `PMC8894811` | `10.3389/fpsyg.2022.812926` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 24 | 30 | `PMC9257590` | `10.1098/rsos.211997` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 25 | 30 | `PMC9300037` | `10.1002/aur.2650` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 26 | 30 | `PMC9488786` | `10.1371/journal.pbio.3001310` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 27 | 30 | `PMC12615258` | `10.1038/s41592-025-02856-3` | `2026-12-30T21:11:24Z` | `excluded` | `forbidden_binary_format_and_gpu_or_seurat_dependency` |
| `W2-A` | 28 | 29 | `PMC7836232` | `10.1016/j.neuroimage.2020.117599` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_lavaan_sem` |
| `W2-A` | 29 | 28 | `PMC8970514` | `10.1371/journal.pbio.3001566` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_brms_stan_matlab` |
| `W2-A` | 30 | 28 | `PMC10698034` | `10.1038/s41598-023-44507-7` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_brms_cmdstanr_and_complex_lmer` |
| `W2-A` | 31 | 28 | `PMC10946616` | `10.1002/leap.1544` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 32 | 28 | `PMC12283400` | `10.1038/s41562-025-02163-z` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_brms_stan_and_bayesfactor` |
| `W2-A` | 33 | 27 | `PMC8363012` | `10.1371/journal.pone.0235525` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 34 | 27 | `PMC8386515` | `10.1098/rsos.210190` | `2026-12-30T21:11:24Z` | `excluded` | `not_pre_data_stage2_registered_report` |
| `W2-A` | 35 | 27 | `PMC8641136` | `10.1177/0956797620985832` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 36 | 26 | `PMC7211864` | `10.1098/rsos.191795` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_bayesfactor` |
| `W2-A` | 37 | 25 | `PMC7540789` | `10.1098/rsos.200705` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_lavaan_lgcm` |
| `W2-A` | 38 | 24 | `PMC8280951` | `10.1016/j.neuroimage.2021.118011` | `2026-12-30T21:11:24Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 39 | 24 | `PMC10245199` | `10.1098/rsos.230235` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 40 | 24 | `PMC10963261` | `10.1038/s41562-023-01791-7` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_bayesfactor_and_matlab_fmincon` |
| `W2-A` | 41 | 24 | `PMC12283970` | `10.1038/s41467-025-61949-x` | `2026-12-30T21:11:24Z` | `excluded` | `out_of_domain_physical_diffusion_challenge_and_incomplete_deposit` |
| `W2-A` | 42 | 23 | `PMC7277280` | `10.1098/rsos.200458` | `2026-12-30T21:11:24Z` | `excluded` | `artifact_url_unreachable_http_404` |
| `W2-A` | 43 | 23 | `PMC8025980` | `10.3389/frma.2020.586992` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 44 | 23 | `PMC8170192` | `10.1098/rsos.202356` | `2026-12-30T21:11:24Z` | `excluded` | `exceeds_deposit_size_cap` |
| `W2-A` | 45 | 23 | `PMC9597955` | `10.1186/s12874-022-01750-2` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 46 | 23 | `PMC11470024` | `10.1038/s41467-024-53089-5` | `2026-12-30T21:11:24Z` | `excluded` | `senior_author_overlap_with_wave1` |
| `W2-A` | 47 | 22 | `PMC7840018` | `10.1371/journal.pone.0245865` | `2026-12-30T21:11:24Z` | `excluded` | `stage1_protocol_only_not_stage2_registered_report` |
| `W2-A` | 48 | 22 | `PMC10281720` | `10.1503/jpn.220226` | `2026-12-30T21:11:24Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 49 | 21 | `PMC9428536` | `10.1098/rsos.191456` | `2026-12-30T21:11:24Z` | `excluded` | `unsupported_primary_estimator_lme4_glmer_parametric_bootstrap` |
| `W2-A` | 50 | 21 | `PMC10954134` | `10.1371/journal.pone.0299824` | `2026-12-30T21:11:24Z` | `excluded` | `missing_author_analysis_code` |
| `W2-A` | 51 | 20 | `PMC8194981` | `10.5334/joc.161` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_ordinal_clmm` |
| `W2-A` | 52 | 20 | `PMC9297144` | `10.2196/38837` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 53 | 20 | `PMC11295891` | `10.1098/rsos.191613` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_bayesfactor_lmbf` |
| `W2-A` | 54 | 19 | `PMC9961379` | `10.1523/eneuro.0356-20.2023` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_matlab` |
| `W2-A` | 55 | 18 | `PMC7211853` | `10.1098/rsos.181351` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_bayesfactor` |
| `W2-A` | 56 | 18 | `PMC7618942` | `10.1016/j.neuroimage.2021.118304` | `2026-12-30T21:34:58Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 57 | 18 | `PMC11705512` | `10.1111/jopy.12887` | `2026-12-30T21:34:58Z` | `excluded` | `privacy_pii_incompatible_with_unmodified_upstream_gate` |
| `W2-A` | 58 | 18 | `PMC12290630` | `10.1162/imag_a_00262` | `2026-12-30T21:34:58Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 59 | 17 | `PMC7735343` | `10.1098/rsos.180877` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_lme4_and_stan` |
| `W2-A` | 60 | 17 | `PMC8479338` | `10.1098/rsos.201445` | `2026-12-30T21:34:58Z` | `included` | `eligible_selected_w2a` |
| `W2-A` | 61 | 17 | `PMC10698482` | `10.1098/rsos.220595` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_bayesfactor_brms_jags_stan` |
| `W2-A` | 62 | 17 | `PMC10896732` | `10.1038/s41562-023-01736-0` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_crossed_lme4_glmer_and_glmmtmb` |
| `W2-A` | 63 | 16 | `PMC7526661` | `10.1016/j.cortex.2020.09.007` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_brms_stan_and_lme4` |
| `W2-A` | 64 | 16 | `PMC10009199` | `10.1016/j.dcn.2023.101223` | `2026-12-30T21:34:58Z` | `excluded` | `controlled_access_primary_data_unavailable` |
| `W2-A` | 65 | 16 | `PMC10320355` | `10.1098/rsos.230224` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 66 | 16 | `PMC11460715` | `10.1371/journal.pbio.3002797` | `2026-12-30T21:34:58Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-A` | 67 | 15 | `PMC7283407` | `10.1007/s40037-020-00576-2` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 68 | 15 | `PMC8796160` | `10.1177/21676968211053523` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-A` | 69 | 15 | `PMC9804428` | `10.1111/bjc.12389` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_undeposited_multilevel_mice_and_lmer_mediation` |
| `W2-A` | 70 | 15 | `PMC10957894` | `10.1038/s41598-024-56897-3` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_afni_neuroimaging_binaries` |
| `W2-A` | 71 | 15 | `PMC10973457` | `10.1038/s41467-024-46936-y` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 72 | 15 | `PMC13439764` | `10.1186/s41073-026-00223-0` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 73 | 14 | `PMC7058356` | `10.1371/journal.pgen.1008606` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 74 | 14 | `PMC7540770` | `10.1098/rsos.200793` | `2026-12-30T21:34:58Z` | `included` | `eligible_selected_w2a` |
| `W2-A` | 75 | 14 | `PMC9890107` | `10.1098/rsos.191375` | `2026-12-30T21:34:58Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-A` | 76 | 14 | `PMC10636210` | `10.1038/s41598-023-44349-3` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_r_bayesfactor` |
| `W2-A` | 77 | 13 | `PMC8074887` | `10.1098/rsos.191353` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-A` | 78 | 13 | `PMC9333215` | `10.1371/journal.pone.0272152` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_r_lavaan_sem` |
| `W2-A` | 79 | 13 | `PMC10019715` | `10.1371/journal.pone.0281086` | `2026-12-30T21:34:58Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-A` | 80 | 13 | `PMC11709453` | `10.1098/rsos.241585` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_r_bayesfactor` |
| `W2-A` | 81 | 12 | `PMC8672223` | `10.12688/wellcomeopenres.17029.1` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 82 | 12 | `PMC9119701` | `10.1186/s12916-022-02377-2` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-A` | 83 | 12 | `PMC9670179` | `10.3389/fnhum.2022.997230` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 84 | 12 | `PMC12044733` | `10.1186/s40359-025-02766-1` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_r_brms_stan` |
| `W2-A` | 85 | 12 | `PMC12319989` | `10.1162/imag_a_00431` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_matlab_and_bayesfactor` |
| `W2-A` | 86 | 11 | `PMC7725032` | `10.1186/s41235-020-00266-x` | `2026-12-30T21:34:58Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-A` | 87 | 11 | `PMC8150012` | `10.1098/rsos.191288` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_r_bayesfactor` |
| `W2-A` | 88 | 11 | `PMC8386516` | `10.1098/rsos.210641` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-A` | 89 | 11 | `PMC8938725` | `10.1186/s13104-022-05999-0` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 90 | 11 | `PMC9351632` | `10.1523/eneuro.0017-22.2022` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 91 | 11 | `PMC9727674` | `10.1098/rsos.191727` | `2026-12-30T21:34:58Z` | `excluded` | `unsupported_primary_estimator_matlab_hmetad_lavaan` |
| `W2-A` | 92 | 11 | `PMC10049760` | `10.1098/rsos.230270` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-A` | 93 | 11 | `PMC10445887` | `10.12688/openreseurope.15532.2` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 94 | 11 | `PMC10801229` | `10.1016/j.dcn.2023.101337` | `2026-12-30T21:34:58Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-A` | 95 | 11 | `PMC10870631` | `10.1186/s41073-023-00141-5` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 96 | 11 | `PMC11845849` | `10.1002/glia.24645` | `2026-12-30T21:34:58Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 97 | 11 | `PMC11875158` | `10.1016/j.bpsgos.2024.100446` | `2026-12-30T21:34:58Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-A` | 98 | 10 | `PMC7185998` | `10.7554/elife.51019` | `2026-12-31T03:51:13Z` | `excluded` | `unsupported_primary_estimator_r_metafor_mbess` |
| `W2-A` | 99 | 10 | `PMC8847886` | `10.1098/rsos.201090` | `2026-12-31T03:51:13Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-A` | 100 | 10 | `PMC9128853` | `10.1098/rsos.202202` | `2026-12-31T03:51:13Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 101 | 10 | `PMC9156928` | `10.1098/rsos.210006` | `2026-12-31T03:51:13Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 102 | 10 | `PMC9582371` | `10.1002/hbm.26065` | `2026-12-31T03:51:13Z` | `excluded` | `not_empirical_stage2_registered_report` |
| `W2-A` | 103 | 10 | `PMC11326573` | `10.1371/journal.pbio.3002750` | `2026-12-30T21:34:58Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-A` | 104 | 10 | `PMC11487913` | `10.1093/braincomms/fcae323` | `2026-12-30T21:34:58Z` | `included` | `eligible_selected_case_13` |
| `W2-B1` | 1 | 85 | `PMC7089769` | `10.7554/elife.50927` | `2026-12-30T21:11:14Z` | `excluded` | `missing_empirical_primary_data_theoretical_simulation` |
| `W2-B1` | 2 | 35 | `PMC7180056` | `10.7554/elife.52757` | `2026-12-30T21:11:14Z` | `excluded` | `missing_empirical_primary_data_theoretical_simulation` |
| `W2-B1` | 3 | 23 | `PMC10719384` | `10.1038/s41598-023-48241-y` | `2026-12-30T21:11:14Z` | `excluded` | `unsupported_primary_estimator_lavaan_psych_efa_cfa_irt` |
| `W2-B1` | 4 | 20 | `PMC11295891` | `10.1098/rsos.191613` | `2026-12-30T21:11:14Z` | `excluded` | `unsupported_primary_estimator_bayesfactor_and_gamm` |
| `W2-B1` | 5 | 18 | `PMC7988010` | `10.1038/s41598-021-85363-7` | `2026-12-30T21:11:14Z` | `excluded` | `incomplete_upstream_pipeline_requires_partial_tier` |
| `W2-B1` | 6 | 18 | `PMC11633969` | `10.1371/journal.pone.0308768` | `2026-12-30T21:11:14Z` | `excluded` | `unsupported_primary_estimator_lme4_simr_bootstrap_power` |
| `W2-B1` | 7 | 10 | `PMC7131989` | `10.1093/gigascience/giaa026` | `2026-12-30T21:11:14Z` | `excluded` | `unsupported_multi_container_learners_missing_runner` |
| `W2-B1` | 8 | 4 | `PMC8168350` | `10.1093/gigascience/giab030` | `2026-12-30T21:11:14Z` | `excluded` | `out_of_scope_software_architecture_article` |
| `W2-B1` | 9 | 2 | `PMC9694029` | `10.46471/gigabyte.70` | `2026-12-30T21:11:14Z` | `excluded` | `unsupported_primary_estimator_bioconductor_s4_bam_sv` |
| `W2-B1` | 10 | 2 | `PMC13486849` | `10.1016/j.isci.2026.116661` | `2026-12-30T21:11:14Z` | `excluded` | `incomplete_primary_hyperspectral_scene_inputs` |
| `W2-B1` | 11 | 0 | `PMC13675208` | `10.1038/s44323-026-00108-x` | `2026-12-30T21:11:14Z` | `included` | `` |
| `W2-B1` | 12 | 0 | `PMC13676244` | `10.1167/jov.26.10.14` | `2026-12-30T21:11:14Z` | `excluded` | `senior_author_overlap_within_wave2` |
| `W2-B2` | 1 | 879 | `PMC9068614` | `10.1038/s41467-022-29939-5` | `2026-12-30T21:11:41Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 2 | 551 | `PMC9911355` | `10.1038/s41592-022-01728-4` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 3 | 332 | `PMC7510528` | `10.1016/j.cell.2020.09.049` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 4 | 328 | `PMC8105172` | `10.1038/s41592-021-01117-3` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 5 | 283 | `PMC9718678` | `10.1038/s41592-022-01666-1` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 6 | 252 | `PMC8677623` | `10.1038/s41388-021-02054-3` | `2026-12-30T21:11:41Z` | `excluded` | `prior_audit_dossier_overlap` |
| `W2-B2` | 7 | 245 | `PMC7310298` | `10.1038/s41586-020-2253-5` | `2026-12-30T21:11:41Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 8 | 223 | `PMC8590762` | `10.1186/s13059-021-02527-4` | `2026-12-30T21:11:41Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 9 | 223 | `PMC10891053` | `10.1038/s41467-024-46043-y` | `2026-12-30T21:11:41Z` | `excluded` | `prior_audit_dossier_overlap` |
| `W2-B2` | 10 | 206 | `PMC9632051` | `10.46471/gigabyte.15` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 11 | 177 | `PMC10991508` | `10.1038/s41467-024-47271-y` | `2026-12-30T21:11:41Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 12 | 169 | `PMC9601767` | `10.1002/pro.4466` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 13 | 151 | `PMC9718663` | `10.1038/s41592-022-01681-2` | `2026-12-30T21:11:41Z` | `excluded` | `out_of_scope_software_architecture_article` |
| `W2-B2` | 14 | 148 | `PMC8011154` | `10.1186/s13059-021-02282-6` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 15 | 141 | `PMC9876616` | `10.1038/s41587-020-0661-6` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 16 | 126 | `PMC9452300` | `10.1038/s41586-022-05135-9` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 17 | 120 | `PMC9889778` | `10.1038/s41467-023-35832-6` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_seurat_scrnaseq` |
| `W2-B2` | 18 | 113 | `PMC7430849` | `10.1186/s12859-020-03697-x` | `2026-12-30T21:11:41Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 19 | 107 | `PMC8916958` | `10.1038/s41592-022-01412-7` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_validation_cohorts` |
| `W2-B2` | 20 | 105 | `PMC7923360` | `10.1073/pnas.2011417118` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 21 | 100 | `PMC10981738` | `10.1038/s41467-024-46808-5` | `2026-12-30T21:11:41Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 22 | 99 | `PMC9401560` | `10.1158/1078-0432.ccr-21-0110` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 23 | 98 | `PMC11871309` | `10.1038/s41467-025-57215-9` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 24 | 91 | `PMC7076991` | `10.1186/s12859-020-3443-8` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 25 | 88 | `PMC12367549` | `10.1038/s41586-025-09248-9` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 26 | 87 | `PMC8501103` | `10.1038/s41467-021-26044-x` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_spatial_datasets` |
| `W2-B2` | 27 | 86 | `PMC10442224` | `10.1038/s42256-023-00697-3` | `2026-12-30T21:11:41Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 28 | 83 | `PMC10762261` | `10.1038/s42003-023-05690-5` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_validation_cohorts` |
| `W2-B2` | 29 | 76 | `PMC10927564` | `10.1038/s41592-024-02174-0` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_compiled_cpp_and_alphafold2_pipeline` |
| `W2-B2` | 30 | 76 | `PMC11399107` | `10.1038/s41592-024-02372-w` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 31 | 75 | `PMC10692090` | `10.1038/s41467-023-43600-9` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_r_package_and_gpu_pyro_benchmarks` |
| `W2-B2` | 32 | 72 | `PMC8041623` | `10.1038/s41587-020-00747-w` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 33 | 68 | `PMC9019037` | `10.1038/s41467-022-29498-9` | `2026-12-30T21:11:41Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 34 | 66 | `PMC10991010` | `10.3758/s13428-023-02098-1` | `2026-12-30T21:11:41Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 35 | 63 | `PMC8378822` | `10.1126/sciadv.abh1275` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 36 | 63 | `PMC10356617` | `10.1038/s41586-023-06184-4` | `2026-12-30T21:11:41Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 37 | 62 | `PMC7588427` | `10.1038/s41467-020-18416-6` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_compiled_c_r_package_actionet` |
| `W2-B2` | 38 | 62 | `PMC11788652` | `10.1158/1078-0432.ccr-24-2172` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_clinical_trial_endpoints` |
| `W2-B2` | 39 | 61 | `PMC11148552` | `10.1158/0008-5472.can-23-2040` | `2026-12-30T21:11:41Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 40 | 60 | `PMC7885420` | `10.1186/s12915-021-00949-x` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_r_package_stabilityhmm_and_lavaan` |
| `W2-B2` | 41 | 60 | `PMC8008967` | `10.1038/s42256-020-0173-6` | `2026-12-30T21:11:41Z` | `excluded` | `missing_primary_ct_imaging_cohorts` |
| `W2-B2` | 42 | 59 | `PMC9000961` | `10.7554/elife.74445` | `2026-12-30T21:11:41Z` | `excluded` | `missing_empirical_primary_data_theoretical_simulation` |
| `W2-B2` | 43 | 59 | `PMC9136005` | `10.3389/fimmu.2022.892250` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_spatial_network_inputs` |
| `W2-B2` | 44 | 58 | `PMC12885488` | `10.1126/science.adi1768` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_1000g_archaic_vcfs` |
| `W2-B2` | 45 | 55 | `PMC11024178` | `10.1038/s41467-024-47428-9` | `2026-12-30T21:11:41Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 46 | 52 | `PMC11335749` | `10.1038/s41467-024-51433-3` | `2026-12-30T21:11:41Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 47 | 51 | `PMC10157368` | `10.1158/2159-8290.cd-22-0966` | `2026-12-30T21:11:41Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 48 | 50 | `PMC8769551` | `10.1126/sciadv.abk2039` | `2026-12-30T21:11:41Z` | `excluded` | `codeocean_capsule_without_open_bulk_deposit` |
| `W2-B2` | 49 | 50 | `PMC9714814` | `10.1371/journal.pcbi.1010715` | `2026-12-30T21:11:41Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 50 | 48 | `PMC8789861` | `10.1038/s41467-022-28028-x` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 51 | 48 | `PMC9262088` | `10.1038/s42256-021-00430-y` | `2026-12-30T21:11:41Z` | `excluded` | `incomplete_primary_electrophysiology_recordings` |
| `W2-B2` | 52 | 46 | `PMC8573998` | `10.1186/s13059-021-02515-8` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 53 | 46 | `PMC10284546` | `10.1126/sciadv.ade8187` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 54 | 46 | `PMC11157742` | `10.1186/s13059-024-03293-9` | `2026-12-30T21:45:24Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 55 | 45 | `PMC12498097` | `10.1158/2159-8290.cd-24-1555` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 56 | 44 | `PMC8480667` | `10.1084/jem.20210012` | `2026-12-30T21:45:24Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 57 | 44 | `PMC10618745` | `10.1158/2159-8290.cd-23-0331` | `2026-12-30T21:45:24Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 58 | 44 | `PMC11349999` | `10.1038/s41467-024-51776-x` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 59 | 43 | `PMC8034498` | `10.1038/s41592-021-01103-9` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning_and_matlab` |
| `W2-B2` | 60 | 43 | `PMC12084531` | `10.1038/s41467-025-59878-w` | `2026-12-30T21:45:24Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 61 | 43 | `PMC12675281` | `10.1038/s41586-025-09616-5` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_pytorch_gaston_and_matlab` |
| `W2-B2` | 62 | 42 | `PMC7886883` | `10.1038/s41467-021-21233-0` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 63 | 42 | `PMC8371009` | `10.1038/s41467-021-25183-5` | `2026-12-30T21:45:24Z` | `excluded` | `incomplete_primary_glycomics_scripts` |
| `W2-B2` | 64 | 41 | `PMC11978809` | `10.1038/s41467-025-58511-0` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 65 | 40 | `PMC9177633` | `10.1158/0008-5472.can-21-2542` | `2026-12-30T21:45:24Z` | `included` | `` |
| `W2-B2` | 66 | 40 | `PMC10425735` | `10.1158/0008-5472.can-22-3140` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 67 | 40 | `PMC10786948` | `10.1038/s41467-023-40408-5` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 68 | 39 | `PMC8514445` | `10.1038/s41467-021-26255-2` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning_and_matlab` |
| `W2-B2` | 69 | 38 | `PMC9085874` | `10.1038/s41598-022-11684-w` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 70 | 38 | `PMC9249856` | `10.1016/j.mcpro.2022.100252` | `2026-12-30T21:45:24Z` | `excluded` | `missing_primary_raw_mzml_proteomics_inputs` |
| `W2-B2` | 71 | 38 | `PMC9674521` | `10.1038/s42256-022-00547-8` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 72 | 38 | `PMC10585768` | `10.1186/s13059-023-03054-0` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 73 | 36 | `PMC10739971` | `10.1038/s41467-023-43958-w` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning_and_matlab` |
| `W2-B2` | 74 | 36 | `PMC11145176` | `10.1158/2159-8290.cd-23-1060` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 75 | 35 | `PMC10387328` | `10.1002/ctm2.1351` | `2026-12-30T21:45:24Z` | `excluded` | `missing_primary_longread_sequencing_data` |
| `W2-B2` | 76 | 35 | `PMC11101651` | `10.1038/s41467-024-48649-8` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 77 | 34 | `PMC8097772` | `10.1186/s12859-021-04155-y` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 78 | 34 | `PMC10630141` | `10.1038/s41592-023-02031-6` | `2026-12-30T21:45:24Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 79 | 32 | `PMC8944661` | `10.1073/pnas.2113535119` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_deseq2_rlog_and_loess_bootstrap` |
| `W2-B2` | 80 | 32 | `PMC12457187` | `10.1038/s43588-025-00841-6` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_stan_hmc_and_tvb_simulation` |
| `W2-B2` | 81 | 31 | `PMC7363043` | `10.1038/s42256-020-0201-6` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 82 | 31 | `PMC8574626` | `10.1093/bib/bbab156` | `2026-12-30T21:45:24Z` | `excluded` | `missing_author_code_and_primary_cryoem_maps` |
| `W2-B2` | 83 | 31 | `PMC9928422` | `10.7554/elife.80281` | `2026-12-30T21:45:24Z` | `excluded` | `incomplete_primary_analytical_dataset` |
| `W2-B2` | 84 | 31 | `PMC11167009` | `10.1038/s41467-024-49388-6` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning` |
| `W2-B2` | 85 | 31 | `PMC11186099` | `10.1186/s13059-024-03309-4` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 86 | 30 | `PMC8444265` | `10.1093/gigascience/giab060` | `2026-12-30T21:45:24Z` | `excluded` | `out_of_scope_software_architecture_article` |
| `W2-B2` | 87 | 30 | `PMC11903312` | `10.1038/s41592-025-02599-1` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 88 | 30 | `PMC12081284` | `10.1038/s41588-025-02166-6` | `2026-12-30T21:45:24Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 89 | 30 | `PMC12185311` | `10.1038/s42256-025-01040-8` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 90 | 29 | `PMC8292408` | `10.1038/s41467-021-24638-z` | `2026-12-30T21:45:24Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 91 | 29 | `PMC11271278` | `10.1038/s41467-024-50387-w` | `2026-12-30T21:45:24Z` | `excluded` | `incomplete_primary_hic_wgs_inputs` |
| `W2-B2` | 92 | 29 | `PMC12510875` | `10.1038/s41592-025-02834-9` | `2026-12-30T21:45:24Z` | `excluded` | `incomplete_primary_cryoem_micrographs` |
| `W2-B2` | 93 | 28 | `PMC8762856` | `10.1186/s12859-022-04574-5` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_bioconductor_seurat_s4_package` |
| `W2-B2` | 94 | 28 | `PMC10739559` | `10.1093/bioinformatics/btad755` | `2026-12-30T21:45:24Z` | `excluded` | `incomplete_primary_clinical_cohort_deposit` |
| `W2-B2` | 95 | 27 | `PMC7374045` | `10.1093/gigascience/giaa075` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_compiled_cpp_biocellion_agent_simulator` |
| `W2-B2` | 96 | 27 | `PMC8138830` | `10.1093/gigascience/giab036` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_r_bioconductor_s4_meskit_package` |
| `W2-B2` | 97 | 27 | `PMC10837428` | `10.1038/s41467-024-45244-9` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 98 | 26 | `PMC11735394` | `10.1038/s41588-024-01989-z` | `2026-12-30T21:45:24Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 99 | 25 | `PMC10250193` | `10.1038/s41592-023-01871-6` | `2026-12-30T21:45:24Z` | `excluded` | `unsupported_primary_estimator_gpu_deep_learning_and_matlab` |
| `W2-B2` | 100 | 25 | `PMC11009110` | `10.1038/s41592-024-02211-y` | `2026-12-30T21:45:24Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 101 | 24 | `PMC8650827` | `10.1016/j.cortex.2021.09.007` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 102 | 24 | `PMC9568509` | `10.1038/s41467-022-33681-3` | `2026-12-30T22:21:15Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 103 | 23 | `PMC9678731` | `10.1016/j.isci.2022.105487` | `2026-12-30T22:21:15Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 104 | 23 | `PMC9908983` | `10.1038/s41467-023-36383-6` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_primary_estimator_matlab_and_gpu_cnn` |
| `W2-B2` | 105 | 23 | `PMC11369272` | `10.1038/s41467-024-51508-1` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 106 | 23 | `PMC11821531` | `10.1038/s41586-024-08422-9` | `2026-12-30T22:21:15Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 107 | 22 | `PMC9241225` | `10.1186/s12859-022-04789-6` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_primary_estimator_gpu_capsule_neural_network` |
| `W2-B2` | 108 | 21 | `PMC8100226` | `10.3389/fninf.2021.561689` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 109 | 21 | `PMC11436885` | `10.1038/s41467-024-52580-3` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_training_and_benchmark_pipeline` |
| `W2-B2` | 110 | 21 | `PMC12611764` | `10.1038/s41556-025-01786-8` | `2026-12-30T22:21:15Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 111 | 20 | `PMC7493359` | `10.1186/s12859-020-03725-w` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_software_package_note` |
| `W2-B2` | 112 | 20 | `PMC11711089` | `10.1038/s41586-024-08268-1` | `2026-12-30T22:21:15Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 113 | 20 | `PMC12137754` | `10.1038/s41467-025-60461-6` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_primary_estimator_gpu_graph_neural_network` |
| `W2-B2` | 114 | 19 | `PMC8009088` | `10.1038/s43588-021-00029-8` | `2026-12-30T22:21:15Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 115 | 19 | `PMC11512451` | `10.1093/gigascience/giae073` | `2026-12-30T22:21:15Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 116 | 19 | `PMC12215076` | `10.1038/s41467-025-60727-z` | `2026-12-30T22:21:15Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 117 | 19 | `PMC12218154` | `10.1038/s41467-025-61023-6` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_r_fda_bspline_landmark_registration` |
| `W2-B2` | 118 | 18 | `PMC7869484` | `10.1186/s12859-020-03954-z` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 119 | 18 | `PMC10654420` | `10.1038/s41467-023-43166-6` | `2026-12-30T22:21:15Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 120 | 18 | `PMC12000419` | `10.1038/s41467-025-58871-7` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 121 | 18 | `PMC12407355` | `10.1002/advs.202502774` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 122 | 17 | `PMC8490371` | `10.1038/s41467-021-25974-w` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_platform_infrastructure_article` |
| `W2-B2` | 123 | 17 | `PMC10104575` | `10.1073/pnas.2216698120` | `2026-12-30T22:21:15Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 124 | 17 | `PMC10538526` | `10.1016/j.simpa.2023.100541` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_software_architecture_article` |
| `W2-B2` | 125 | 17 | `PMC10722140` | `10.1158/0008-5472.can-23-0604` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 126 | 17 | `PMC10905516` | `10.1158/2643-3230.bcd-23-0067` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_experimental_assay_datasets` |
| `W2-B2` | 127 | 17 | `PMC11026514` | `10.1038/s41467-024-47598-6` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 128 | 17 | `PMC11754830` | `10.1038/s41467-025-56149-6` | `2026-12-30T22:21:15Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 129 | 17 | `PMC12134253` | `10.1038/s41467-025-60435-8` | `2026-12-30T22:21:15Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 130 | 16 | `PMC8204084` | `10.3389/fphys.2021.619254` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_primary_estimator_matlab_iqm_ode` |
| `W2-B2` | 131 | 16 | `PMC12260508` | `10.1158/0008-5472.can-24-3840` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 132 | 15 | `PMC7116898` | `10.1038/s41592-021-01076-9` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_rcpp_julia_scfind_index` |
| `W2-B2` | 133 | 15 | `PMC7542697` | `10.1186/s12859-020-03741-w` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_sanger_ab1_sequencing_files` |
| `W2-B2` | 134 | 15 | `PMC9726212` | `10.1016/j.asoc.2022.109906` | `2026-12-30T22:21:15Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 135 | 15 | `PMC10486055` | `10.1186/s13073-023-01219-x` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 136 | 14 | `PMC8342486` | `10.1038/s41598-021-94959-y` | `2026-12-30T22:21:15Z` | `excluded` | `unsupported_compiled_cpp_bitepi_binary` |
| `W2-B2` | 137 | 14 | `PMC8898280` | `10.1158/0008-5472.can-21-1747` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 138 | 14 | `PMC11958778` | `10.1038/s41467-025-58341-0` | `2026-12-30T22:21:15Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 139 | 14 | `PMC12092579` | `10.1038/s41467-025-60088-7` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_phenotypic_and_sra_datasets` |
| `W2-B2` | 140 | 14 | `PMC12373284` | `10.1371/journal.pcbi.1013323` | `2026-12-30T22:21:15Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 141 | 14 | `PMC12398620` | `10.1038/s41467-025-62973-7` | `2026-12-30T22:21:15Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 142 | 14 | `PMC12586158` | `10.1038/s41593-025-02055-5` | `2026-12-30T22:21:15Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 143 | 13 | `PMC7011561` | `10.1186/s13063-020-4076-y` | `2026-12-30T22:21:15Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 144 | 13 | `PMC8959118` | `10.1038/s41592-021-01286-1` | `2026-12-30T22:21:15Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 145 | 13 | `PMC10477267` | `10.1038/s41467-023-41011-4` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 146 | 13 | `PMC10564974` | `10.1038/s41467-023-42020-z` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_training_and_experimental_data` |
| `W2-B2` | 147 | 13 | `PMC11686168` | `10.1038/s41467-024-54887-7` | `2026-12-30T22:21:15Z` | `excluded` | `proprietary_or_missing_source_code` |
| `W2-B2` | 148 | 13 | `PMC12371056` | `10.1038/s41467-025-62988-0` | `2026-12-30T22:21:15Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 149 | 12 | `PMC7611676` | `10.1038/s42256-021-00379-y` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 150 | 12 | `PMC8778870` | `10.3390/membranes12010050` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 151 | 12 | `PMC10232289` | `10.1093/ehjdh/ztad018` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 152 | 12 | `PMC10766539` | `10.1038/s43588-021-00119-7` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 153 | 12 | `PMC11850842` | `10.1038/s41467-024-55356-x` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 154 | 12 | `PMC11923197` | `10.1038/s41467-025-57845-z` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 155 | 12 | `PMC12151855` | `10.1038/s42256-024-00810-0` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 156 | 12 | `PMC12215801` | `10.1038/s41467-025-60521-x` | `2026-12-30T22:29:40Z` | `excluded` | `incomplete_primary_validation_cohorts` |
| `W2-B2` | 157 | 12 | `PMC12223510` | `10.1158/2159-8290.cd-24-0415` | `2026-12-30T22:29:40Z` | `excluded` | `missing_primary_analytical_dataset` |
| `W2-B2` | 158 | 12 | `PMC12405515` | `10.1038/s41467-025-63478-z` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 159 | 12 | `PMC12443628` | `10.1038/s43587-025-00926-x` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 160 | 12 | `PMC12485386` | `10.1158/0008-5472.can-24-3595` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 161 | 12 | `PMC12603064` | `10.1038/s41467-025-64846-5` | `2026-12-30T22:21:15Z` | `excluded` | `incomplete_primary_refseq_genome_assemblies` |
| `W2-B2` | 162 | 12 | `PMC12658069` | `10.1038/s41467-025-66546-6` | `2026-12-30T22:21:15Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 163 | 11 | `PMC7109091` | `10.1038/s41598-020-62484-z` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 164 | 11 | `PMC7955155` | `10.1093/gigascience/giab011` | `2026-12-30T22:29:40Z` | `included` | `` |
| `W2-B2` | 165 | 11 | `PMC8973887` | `10.1186/s12859-022-04639-5` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 166 | 11 | `PMC9428926` | `10.1093/nargab/lqac061` | `2026-12-30T22:29:40Z` | `excluded` | `missing_author_code_repository` |
| `W2-B2` | 167 | 11 | `PMC10491955` | `10.1093/bioinformatics/btad532` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 168 | 11 | `PMC11046187` | `10.12688/f1000research.109488.2` | `2026-12-30T22:29:40Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 169 | 11 | `PMC11358417` | `10.1038/s41467-024-51372-z` | `2026-12-30T22:29:40Z` | `excluded` | `unsupported_primary_estimator_julia_semtor_simulation` |
| `W2-B2` | 170 | 10 | `PMC7131989` | `10.1093/gigascience/giaa026` | `2026-12-30T22:29:40Z` | `excluded` | `already_screened_in_higher_precedence_subframe_w2b1` |
| `W2-B2` | 171 | 10 | `PMC9004739` | `10.1371/journal.pcbi.1010022` | `2026-12-30T22:29:40Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 172 | 10 | `PMC11324735` | `10.1038/s42003-024-06646-z` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 173 | 10 | `PMC12580789` | `10.1158/2159-8290.cd-25-0652` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 174 | 9 | `PMC9118710` | `10.1186/s12859-022-04693-z` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 175 | 9 | `PMC11347566` | `10.1038/s41467-024-51783-y` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 176 | 9 | `PMC12084304` | `10.1038/s41467-025-59936-3` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 177 | 9 | `PMC12254128` | `10.1093/biomethods/bpaf040` | `2026-12-30T22:29:40Z` | `excluded` | `incomplete_primary_allergen_training_embeddings` |
| `W2-B2` | 178 | 9 | `PMC12311145` | `10.1038/s41598-025-12451-3` | `2026-12-30T22:29:40Z` | `included` | `` |
| `W2-B2` | 179 | 9 | `PMC12460176` | `10.1038/s41586-025-09501-1` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 180 | 9 | `PMC12586175` | `10.1038/s41593-025-02076-0` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 181 | 9 | `PMC12597823` | `10.1038/s41588-025-02344-6` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 182 | 8 | `PMC7523073` | `10.1186/s12859-020-03711-2` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 183 | 8 | `PMC10629080` | `10.1186/s12859-023-05545-0` | `2026-12-30T22:29:40Z` | `excluded` | `incomplete_primary_analytical_dataset` |
| `W2-B2` | 184 | 8 | `PMC11069217` | `10.1186/s12911-024-02514-2` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 185 | 8 | `PMC11696468` | `10.1038/s41467-024-55066-4` | `2026-12-30T22:29:40Z` | `excluded` | `missing_author_code_and_proprietary_ea_scores` |
| `W2-B2` | 186 | 8 | `PMC12219618` | `10.1038/s41467-025-60695-4` | `2026-12-30T22:29:40Z` | `excluded` | `incomplete_primary_patient_cohort_deposit` |
| `W2-B2` | 187 | 8 | `PMC12311100` | `10.1038/s41698-025-01062-w` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 188 | 8 | `PMC12937581` | `10.1093/bioinformatics/btaf667` | `2026-12-30T22:29:40Z` | `excluded` | `codeocean_capsule_without_open_primary_data_deposit` |
| `W2-B2` | 189 | 8 | `PMC12992920` | `10.1038/s41467-026-70382-7` | `2026-12-30T22:29:40Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 190 | 7 | `PMC8254196` | `10.1016/j.phro.2021.04.001` | `2026-12-30T22:36:10Z` | `excluded` | `senior_author_overlap_within_wave2` |
| `W2-B2` | 191 | 7 | `PMC8707753` | `10.3390/ijms222413494` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 192 | 7 | `PMC9248989` | `10.1016/j.softx.2022.101072` | `2026-12-30T22:36:10Z` | `excluded` | `out_of_scope_software_architecture_article` |
| `W2-B2` | 193 | 7 | `PMC9313468` | `10.3390/biomedicines10071504` | `2026-12-30T22:36:10Z` | `excluded` | `incomplete_primary_analytical_dataset` |
| `W2-B2` | 194 | 7 | `PMC9681852` | `10.1038/s41467-022-34595-w` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 195 | 7 | `PMC11186673` | `10.1093/biomethods/bpae028` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 196 | 7 | `PMC11228280` | `10.1016/j.crmeth.2024.100781` | `2026-12-30T22:36:10Z` | `excluded` | `missing_primary_icgc_pcawg_multiomics_matrices` |
| `W2-B2` | 197 | 7 | `PMC11358383` | `10.1038/s41467-024-51638-6` | `2026-12-30T22:29:40Z` | `excluded` | `unsupported_primary_estimator_julia_semtor_simulation` |
| `W2-B2` | 198 | 7 | `PMC11582675` | `10.1038/s41467-024-54192-3` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 199 | 7 | `PMC11589878` | `10.1038/s41467-024-54162-9` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 200 | 7 | `PMC11763006` | `10.1038/s41467-025-55946-3` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 201 | 7 | `PMC11962136` | `10.1038/s41467-025-58097-7` | `2026-12-30T22:29:40Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 202 | 7 | `PMC12728229` | `10.1038/s41467-025-67856-5` | `2026-12-30T22:29:40Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 203 | 7 | `PMC12982611` | `10.1038/s41467-026-69152-2` | `2026-12-30T22:29:40Z` | `excluded` | `incomplete_primary_pipeline_missing_hpc_modules_and_external_sga_inputs` |
| `W2-B2` | 204 | 7 | `PMC13012253` | `10.1158/0008-5472.can-25-2237` | `2026-12-30T22:29:40Z` | `excluded` | `missing_author_code_and_primary_scrnaseq_matrices` |
| `W2-B2` | 205 | 7 | `PMC13066622` | `10.1038/s41467-026-69625-4` | `2026-12-30T22:29:40Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 206 | 6 | `PMC8815790` | `10.3389/fnins.2021.797421` | `2026-12-30T22:36:10Z` | `excluded` | `forbidden_binary_data_formats` |
| `W2-B2` | 207 | 6 | `PMC9477077` | `10.1093/nargab/lqac067` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 208 | 6 | `PMC10344469` | `10.1117/1.jbo.28.7.075001` | `2026-12-30T22:36:10Z` | `excluded` | `unsupported_primary_estimator_matlab_nirfaster_fem` |
| `W2-B2` | 209 | 6 | `PMC10638730` | `10.1186/s12859-023-05559-8` | `2026-12-30T22:36:10Z` | `excluded` | `incomplete_primary_analytical_dataset` |
| `W2-B2` | 210 | 6 | `PMC10847134` | `10.1038/s41467-024-45145-x` | `2026-12-30T22:36:10Z` | `excluded` | `unsupported_primary_estimator_matlab` |
| `W2-B2` | 211 | 6 | `PMC10950807` | `10.1016/j.csbj.2024.02.027` | `2026-12-30T22:36:10Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 212 | 6 | `PMC11044213` | `10.1021/acsomega.4c00409` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 213 | 6 | `PMC11757225` | `10.1016/j.csbj.2024.12.029` | `2026-12-30T22:36:10Z` | `excluded` | `unsupported_primary_estimator_gpu_esm2_plm` |
| `W2-B2` | 214 | 6 | `PMC12084368` | `10.1038/s41467-025-59683-5` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 215 | 6 | `PMC12209774` | `10.1158/2643-3230.bcd-24-0278` | `2026-12-30T22:36:10Z` | `excluded` | `incomplete_primary_pipeline_missing_validation_cohorts_and_controlled_ega` |
| `W2-B2` | 216 | 6 | `PMC12228748` | `10.1038/s41467-025-61575-7` | `2026-12-30T22:36:10Z` | `excluded` | `codeocean_capsule_without_open_code_repository` |
| `W2-B2` | 217 | 6 | `PMC12246260` | `10.1038/s41467-025-61542-2` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 218 | 6 | `PMC12375041` | `10.1038/s41467-025-63017-w` | `2026-12-30T22:36:10Z` | `excluded` | `incomplete_primary_inputs_and_unsupported_r_bioconductor_pipeline` |
| `W2-B2` | 219 | 6 | `PMC12533135` | `10.1038/s41467-025-64250-z` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 220 | 6 | `PMC12916173` | `10.1093/bioinformatics/btaf623` | `2026-12-30T22:36:10Z` | `excluded` | `codeocean_capsule_without_open_bulk_deposit` |
| `W2-B2` | 221 | 6 | `PMC13056247` | `10.1158/1078-0432.ccr-25-3541` | `2026-12-30T22:36:10Z` | `excluded` | `incomplete_primary_pipeline_requires_partial_tier` |
| `W2-B2` | 222 | 5 | `PMC8379869` | `10.1186/s12859-021-04309-y` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 223 | 5 | `PMC9631954` | `10.46471/gigabyte.13` | `2026-12-30T22:36:10Z` | `excluded` | `out_of_scope_software_toolkit_note` |
| `W2-B2` | 224 | 5 | `PMC11231255` | `10.1038/s41467-024-48069-8` | `2026-12-30T22:36:10Z` | `excluded` | `out_of_scope_non_biomedical_domain` |
| `W2-B2` | 225 | 5 | `PMC11310107` | `10.1093/bioadv/vbae113` | `2026-12-30T22:36:10Z` | `excluded` | `missing_jats_xml_fulltext_body` |
| `W2-B2` | 226 | 5 | `PMC11502814` | `10.1038/s41467-024-53232-2` | `2026-12-30T22:36:10Z` | `excluded` | `exceeds_artifact_size_ceiling` |
| `W2-B2` | 227 | 5 | `PMC11576758` | `10.1038/s41467-024-54339-2` | `2026-12-30T22:36:10Z` | `excluded` | `crossref_correction_or_update_present` |
| `W2-B2` | 228 | 5 | `PMC11589669` | `10.1158/2767-9764.crc-24-0270` | `2026-12-30T22:36:10Z` | `excluded` | `codeocean_capsule_without_open_bulk_deposit` |
| `W2-B2` | 229 | 5 | `PMC11805910` | `10.1038/s41467-025-56567-6` | `2026-12-30T22:36:10Z` | `excluded` | `controlled_or_restricted_primary_data_deposit` |
| `W2-B2` | 230 | 5 | `PMC12029416` | `10.3390/microorganisms13040924` | `2026-12-30T22:36:10Z` | `included` | `` |
| `W2-C1_v2_0` | 1 | 42 | `PMC12219293` | `10.1038/s41467-025-60808-z` | `2026-12-30T21:11:54Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_0` | 2 | 38 | `PMC8912920` | `10.7554/elife.72657` | `2026-12-30T21:11:54Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C1_v2_0` | 3 | 36 | `PMC8101158` | `10.1186/s12916-021-01971-0` | `2026-12-30T21:11:54Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C1_v2_0` | 4 | 35 | `PMC8575305` | `10.1371/journal.pmed.1003844` | `2026-12-30T21:11:54Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_0` | 5 | 35 | `PMC8896831` | `10.7554/elife.72500` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_observational_cohort` |
| `W2-C1_v2_0` | 6 | 34 | `PMC11914575` | `10.1038/s41467-025-57717-6` | `2026-12-30T21:11:54Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_0` | 7 | 32 | `PMC10125995` | `10.1038/s41467-023-37933-8` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_in_silico_simulation` |
| `W2-C1_v2_0` | 8 | 32 | `PMC11903033` | `10.7554/elife.95802` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_methods_framework` |
| `W2-C1_v2_0` | 9 | 26 | `PMC10632453` | `10.1038/s41467-023-42581-z` | `2026-12-30T21:11:54Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_0` | 10 | 24 | `PMC11144215` | `10.1038/s41467-024-49153-9` | `2026-12-30T21:11:54Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C1_v2_0` | 11 | 23 | `PMC11073710` | `10.1371/journal.pmed.1004386` | `2026-12-30T21:11:54Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_0` | 12 | 22 | `PMC12075795` | `10.1038/s41467-025-59643-z` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_0` | 13 | 20 | `PMC10959529` | `10.7554/elife.86491` | `2026-12-30T21:11:54Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C1_v2_0` | 14 | 17 | `PMC11065283` | `10.1371/journal.pmed.1004384` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_0` | 15 | 9 | `PMC13187043` | `10.1038/s41467-026-70509-w` | `2026-12-30T21:11:54Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C1_v2_0` | 16 | 8 | `PMC11567969` | `10.1038/s41467-024-54346-3` | `2026-12-30T21:11:54Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_0` | 17 | 7 | `PMC11081503` | `10.1371/journal.pmed.1004376` | `2026-12-30T21:11:54Z` | `excluded` | `unsupported_primary_estimator_stan` |
| `W2-C1_v2_0` | 18 | 3 | `PMC12126510` | `10.1038/s41467-025-60317-z` | `2026-12-30T21:11:54Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_0` | 19 | 1 | `PMC12748721` | `10.1038/s41467-025-66714-8` | `2026-12-30T21:11:54Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C1_v2_0` | 20 | 0 | `PMC12394595` | `10.1038/s41467-025-63471-6` | `2026-12-30T21:11:54Z` | `excluded` | `controlled_access_nci_cdas_nlst_plco_microdata` |
| `W2-C1_v2_0` | 21 | 0 | `PMC13445795` | `10.1186/s12916-026-05091-5` | `2026-12-30T21:11:54Z` | `excluded` | `unsupported_primary_estimator_limma` |
| `W2-C1_v2_0` | 22 | 0 | `PMC13651341` | `10.1186/s12916-026-05208-w` | `2026-12-30T21:11:54Z` | `excluded` | `not_randomized_controlled_trial_methodological_article` |
| `W2-C1_v2_1` | 1 | 410 | `PMC10427426` | `10.1038/s41591-023-02478-2` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_1` | 2 | 378 | `PMC11031404` | `10.1038/s41591-024-02875-1` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 3 | 299 | `PMC9205785` | `10.1038/s41591-022-01789-0` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_r4ra_clinical_microdata_and_ega_rnaseq` |
| `W2-C1_v2_1` | 4 | 244 | `PMC11031401` | `10.1038/s41591-024-02894-y` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 5 | 224 | `PMC8050319` | `10.1038/s41467-021-22446-z` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 6 | 208 | `PMC10957469` | `10.1038/s41591-024-02805-1` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 7 | 163 | `PMC9708069` | `10.7554/elife.77599` | `2026-12-30T21:56:46Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C1_v2_1` | 8 | 137 | `PMC10878980` | `10.1038/s41591-023-02758-x` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 9 | 136 | `PMC11186768` | `10.1038/s41591-024-02979-8` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 10 | 136 | `PMC11405281` | `10.1038/s41591-024-03083-7` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 11 | 98 | `PMC10878976` | `10.1038/s41591-023-02764-z` | `2026-12-30T21:56:46Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C1_v2_1` | 12 | 90 | `PMC12920132` | `10.1038/s41591-025-04074-y` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 13 | 88 | `PMC12532614` | `10.1038/s41591-025-03842-0` | `2026-12-30T21:56:46Z` | `excluded` | `non_primary_review_meta_analysis_or_protocol` |
| `W2-C1_v2_1` | 14 | 87 | `PMC10579102` | `10.1038/s41591-023-02552-9` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_retrospective_rl_and_restricted_ehr` |
| `W2-C1_v2_1` | 15 | 87 | `PMC10761671` | `10.1038/s41467-023-44475-6` | `2026-12-30T21:56:46Z` | `excluded` | `unsupported_primary_estimator_mice` |
| `W2-C1_v2_1` | 16 | 84 | `PMC10427424` | `10.1038/s41591-023-02469-3` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 17 | 83 | `PMC11996237` | `10.1371/journal.pmed.1004587` | `2026-12-30T21:56:46Z` | `excluded` | `non_primary_review_meta_analysis_or_protocol` |
| `W2-C1_v2_1` | 18 | 80 | `PMC11186754` | `10.1038/s41591-024-02965-0` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_1` | 19 | 79 | `PMC12037212` | `10.1371/journal.pmed.1004589` | `2026-12-30T21:56:46Z` | `excluded` | `non_primary_review_meta_analysis_or_protocol` |
| `W2-C1_v2_1` | 20 | 78 | `PMC10113251` | `10.1038/s41467-023-37648-w` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 21 | 73 | `PMC8892226` | `10.1001/jamanetworkopen.2022.0773` | `2026-12-30T21:56:46Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_1` | 22 | 73 | `PMC11485212` | `10.1038/s41591-024-03143-y` | `2026-12-30T21:56:46Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_1` | 23 | 71 | `PMC10713627` | `10.1038/s41467-023-43929-1` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 24 | 70 | `PMC12353801` | `10.1038/s41591-025-03743-2` | `2026-12-30T21:56:46Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_1` | 25 | 69 | `PMC11186782` | `10.1038/s41591-024-02977-w` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_1` | 26 | 68 | `PMC9117131` | `10.1038/s41591-022-01808-0` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 27 | 68 | `PMC9187670` | `10.1038/s41467-022-30666-0` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 28 | 66 | `PMC10115633` | `10.1038/s41591-023-02273-z` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_1` | 29 | 64 | `PMC8608791` | `10.1038/s41467-021-27029-6` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 30 | 64 | `PMC11753262` | `10.1038/s41591-024-03263-5` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_1` | 31 | 63 | `PMC12003195` | `10.1038/s41591-024-03486-6` | `2026-12-30T21:56:46Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C1_v2_1` | 32 | 62 | `PMC11133480` | `10.1038/s41467-024-48416-9` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 33 | 60 | `PMC8130925` | `10.1371/journal.pmed.1003595` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 34 | 57 | `PMC8439488` | `10.1371/journal.pmed.1003758` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_1` | 35 | 57 | `PMC10957468` | `10.1038/s41591-024-02822-0` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_participant_data` |
| `W2-C1_v2_1` | 36 | 55 | `PMC10287640` | `10.1038/s41467-023-39383-8` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 37 | 54 | `PMC11405258` | `10.1038/s41591-024-03093-5` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C1_v2_1` | 38 | 54 | `PMC11557583` | `10.1038/s41467-024-52528-7` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C1_v2_1` | 39 | 53 | `PMC10803295` | `10.1038/s41467-024-44880-5` | `2026-12-30T21:56:46Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C1_v2_1` | 40 | 51 | `PMC10504073` | `10.1038/s41591-023-02503-4` | `2026-12-30T21:56:46Z` | `excluded` | `unsupported_primary_estimator_racmacs_antigenic_cartography` |
| `W2-C1_v2_1` | 41 | 48 | `PMC10667091` | `10.1038/s41591-023-02576-1` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C1_v2_1` | 42 | 48 | `PMC10803249` | `10.1038/s41591-023-02633-9` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C1_v2_1` | 43 | 47 | `PMC9395368` | `10.1038/s41467-022-32551-2` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 44 | 46 | `PMC11835724` | `10.1038/s41591-024-03352-5` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C1_v2_1` | 45 | 45 | `PMC11021407` | `10.1038/s41467-024-47420-3` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C1_v2_1` | 46 | 45 | `PMC12223067` | `10.1038/s41467-025-60987-9` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C1_v2_1` | 47 | 44 | `PMC11263573` | `10.1038/s41467-024-50485-9` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_design` |
| `W2-C1_v2_1` | 48 | 43 | `PMC8318294` | `10.1371/journal.pmed.1003711` | `2026-12-30T21:56:46Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C1_v2_1` | 49 | 43 | `PMC10516894` | `10.1038/s41467-023-40994-4` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_1` | 50 | 43 | `PMC12092258` | `10.1038/s41591-025-03575-0` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_1` | 51 | 42 | `PMC8186790` | `10.1371/journal.pmed.1003650` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 52 | 42 | `PMC12219293` | `10.1038/s41467-025-60808-z` | `2026-12-30T21:56:46Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C1_v2_1` | 53 | 41 | `PMC8433183` | `10.1038/s41467-021-25667-4` | `2026-12-30T21:56:46Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C1_v2_1` | 54 | 41 | `PMC12443602` | `10.1038/s41591-025-03800-w` | `2026-12-30T21:56:46Z` | `excluded` | `missing_primary_voxelwise_asl_pet_inputs_precomputed_outputs_only` |
| `W2-C1_v2_1` | 55 | 38 | `PMC8912920` | `10.7554/elife.72657` | `2026-12-30T21:56:46Z` | `excluded` | `not_clinical_intervention_endpoint_viral_phylogenetics_pipeline` |
| `W2-C1_v2_1` | 56 | 38 | `PMC11806070` | `10.1038/s41467-025-56537-y` | `2026-12-30T21:56:46Z` | `excluded` | `not_randomized_controlled_trial_single_arm_phase2` |
| `W2-C1_v2_1` | 57 | 37 | `PMC8319759` | `10.1001/jamanetworkopen.2021.18702` | `2026-12-30T21:56:46Z` | `included` | `eligible_all_gates_passed` |
| `W2-C2_v2_0` | 1 | 257 | `PMC8203641` | `10.1038/s41467-021-23853-y` | `2026-12-30T21:12:03Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C2_v2_0` | 2 | 134 | `PMC8887739` | `10.1371/journal.pmed.1003907` | `2026-12-30T21:12:03Z` | `excluded` | `missing_internal_analytic_variables_and_weights` |
| `W2-C2_v2_0` | 3 | 71 | `PMC10482941` | `10.1038/s41467-023-41017-y` | `2026-12-30T21:12:03Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C2_v2_0` | 4 | 70 | `PMC12003192` | `10.1038/s41591-024-03452-2` | `2026-12-30T21:12:03Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C2_v2_0` | 5 | 25 | `PMC10485022` | `10.1038/s41467-023-41300-y` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C2_v2_0` | 6 | 22 | `PMC12675792` | `10.1038/s41467-025-66096-x` | `2026-12-30T21:12:03Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C2_v2_0` | 7 | 15 | `PMC9560157` | `10.7554/elife.73120` | `2026-12-30T21:12:03Z` | `excluded` | `unsupported_primary_estimator_lme4` |
| `W2-C2_v2_0` | 8 | 14 | `PMC10447511` | `10.1038/s41467-023-39858-8` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_biobank_japan_and_ukb_genotypes` |
| `W2-C2_v2_0` | 9 | 14 | `PMC12660745` | `10.1038/s41467-025-64940-8` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_clinical_cta_cohort_microdata` |
| `W2-C2_v2_0` | 10 | 10 | `PMC9018757` | `10.1038/s41467-022-29619-4` | `2026-12-30T21:12:03Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C2_v2_0` | 11 | 9 | `PMC9038190` | `10.7554/elife.76123` | `2026-12-30T21:12:03Z` | `excluded` | `unsupported_primary_estimator_r2winbugs_bayesian_mcmc` |
| `W2-C2_v2_0` | 12 | 6 | `PMC11649113` | `10.1371/journal.pmed.1004486` | `2026-12-30T21:12:03Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C2_v2_0` | 13 | 5 | `PMC11548784` | `10.1371/journal.pmed.1004479` | `2026-12-30T21:12:03Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C2_v2_0` | 14 | 2 | `PMC13672336` | `10.1038/s41467-026-77009-x` | `2026-12-30T21:12:03Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C2_v2_0` | 15 | 1 | `PMC12828025` | `10.1038/s41467-025-67272-9` | `2026-12-30T21:12:03Z` | `excluded` | `unsupported_primary_estimator_stan` |
| `W2-C2_v2_0` | 16 | 1 | `PMC13434749` | `10.1038/s41467-026-74419-9` | `2026-12-30T21:12:03Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C2_v2_0` | 17 | 1 | `PMC13454268` | `10.1038/s41467-026-73982-5` | `2026-12-30T21:12:03Z` | `excluded` | `out_of_subframe_scope_enzyme_biochemistry_not_epidemiology` |
| `W2-C2_v2_0` | 18 | 1 | `PMC13493769` | `10.1038/s41467-026-75581-w` | `2026-12-30T21:12:03Z` | `excluded` | `unsupported_primary_estimator_stan_bayesian_spatiotemporal` |
| `W2-C2_v2_0` | 19 | 0 | `PMC13372311` | `10.7554/elife.109461` | `2026-12-30T21:12:03Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C2_v2_0` | 20 | 0 | `PMC13387525` | `10.1371/journal.pmed.1004821` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C2_v2_0` | 21 | 0 | `PMC13502698` | `10.1371/journal.pmed.1004791` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C2_v2_0` | 22 | 0 | `PMC13793229` | `10.1038/s41467-026-78816-y` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C2_v2_0` | 23 | 0 | `PMC13872814` | `10.1371/journal.pmed.1005311` | `2026-12-30T21:12:03Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C2_v2_1` | 1 | 715 | `PMC8478214` | `10.1371/journal.pmed.1003773` | `2026-12-30T22:28:10Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C2_v2_1` | 2 | 512 | `PMC8440190` | `10.1038/s41591-021-01433-3` | `2026-12-30T22:28:10Z` | `excluded` | `controlled_access_patient_data_not_public` |
| `W2-C2_v2_1` | 3 | 415 | `PMC11405266` | `10.1038/s41591-024-03164-7` | `2026-12-30T22:28:10Z` | `excluded` | `controlled_access_uk_biobank_and_china_kadoorie_biobank` |
| `W2-C2_v2_1` | 4 | 377 | `PMC8331176` | `10.7554/elife.69336` | `2026-12-30T22:28:10Z` | `included` | `eligible_all_gates_passed` |
| `W2-C3_v2_0` | 1 | 263 | `PMC8091031` | `10.1016/j.xcrm.2021.100287` | `2026-12-30T21:12:11Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_0` | 2 | 144 | `PMC10878973` | `10.1038/s41591-023-02702-z` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 3 | 80 | `PMC11186754` | `10.1038/s41591-024-02965-0` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 4 | 58 | `PMC10110236` | `10.7554/elife.82364` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_0` | 5 | 44 | `PMC9758830` | `10.1186/s13073-022-01143-6` | `2026-12-30T21:12:11Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_0` | 6 | 41 | `PMC10238095` | `10.7554/elife.86032` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 7 | 35 | `PMC12532567` | `10.1038/s41591-025-03885-3` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 8 | 32 | `PMC11149411` | `10.1016/j.xcrm.2024.101536` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 9 | 29 | `PMC11031398` | `10.1038/s41591-024-02843-9` | `2026-12-30T21:12:11Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C3_v2_0` | 10 | 21 | `PMC12047519` | `10.1016/j.xcrm.2025.102031` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 11 | 18 | `PMC13278948` | `10.1038/s41591-026-04357-y` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 12 | 15 | `PMC12208317` | `10.1016/j.xcrm.2025.102188` | `2026-12-30T21:12:11Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_0` | 13 | 14 | `PMC12629800` | `10.1016/j.xcrm.2025.102371` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 14 | 13 | `PMC12700527` | `10.7554/elife.104815` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 15 | 12 | `PMC10394258` | `10.1016/j.xcrm.2023.101121` | `2026-12-30T21:12:11Z` | `excluded` | `prior_published_audit_overlap` |
| `W2-C3_v2_0` | 16 | 12 | `PMC12432380` | `10.1016/j.xcrm.2025.102299` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_0` | 17 | 11 | `PMC11103968` | `10.1186/s13073-024-01331-6` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_mll_patient_cohort_and_outrider_drop` |
| `W2-C3_v2_0` | 18 | 11 | `PMC12208333` | `10.1016/j.xcrm.2025.102143` | `2026-12-30T21:12:11Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_0` | 19 | 9 | `PMC11293307` | `10.1016/j.xcrm.2024.101611` | `2026-12-30T21:12:11Z` | `excluded` | `unsupported_primary_estimator_seurat` |
| `W2-C3_v2_0` | 20 | 7 | `PMC13198256` | `10.1016/j.xcrm.2026.102751` | `2026-12-30T21:12:11Z` | `excluded` | `unsupported_primary_estimator_seurat` |
| `W2-C3_v2_0` | 21 | 6 | `PMC12173458` | `10.7554/elife.99337` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_0` | 22 | 6 | `PMC12711661` | `10.1016/j.xcrm.2025.102423` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_0` | 23 | 6 | `PMC12711693` | `10.1016/j.xcrm.2025.102450` | `2026-12-30T21:12:11Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C3_v2_0` | 24 | 5 | `PMC13130630` | `10.1016/j.xcrm.2026.102716` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 25 | 3 | `PMC13455466` | `10.1186/s13073-026-01727-6` | `2026-12-30T21:12:11Z` | `excluded` | `missing_primary_raw_counts_matrix_in_repository` |
| `W2-C3_v2_0` | 26 | 3 | `PMC13577906` | `10.1038/s41591-026-04488-2` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 27 | 2 | `PMC12765840` | `10.1016/j.xcrm.2025.102461` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 28 | 2 | `PMC13006442` | `10.1016/j.xcrm.2026.102682` | `2026-12-30T21:12:11Z` | `excluded` | `forbidden_raw_binary_format_illumina_idat` |
| `W2-C3_v2_0` | 29 | 2 | `PMC13863454` | `10.1038/s41591-026-04695-x` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 30 | 1 | `PMC12765946` | `10.1016/j.xcrm.2025.102512` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 31 | 1 | `PMC12771788` | `10.1186/s13073-025-01585-8` | `2026-12-30T21:12:11Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_0` | 32 | 1 | `PMC12923955` | `10.1016/j.xcrm.2025.102576` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 33 | 1 | `PMC13151107` | `10.1186/s13073-026-01644-8` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 34 | 1 | `PMC13589474` | `10.1016/j.xcrm.2026.102987` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_0` | 35 | 0 | `PMC13198276` | `10.1016/j.xcrm.2026.102785` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 36 | 0 | `PMC13400193` | `10.1016/j.xcrm.2026.102887` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_0` | 37 | 0 | `PMC13589504` | `10.1016/j.xcrm.2026.103012` | `2026-12-30T21:12:11Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_0` | 38 | 0 | `PMC13710547` | `10.1016/j.xcrm.2026.103080` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_0` | 39 | 0 | `PMC13811246` | `10.1016/j.xcrm.2026.103102` | `2026-12-30T21:12:11Z` | `excluded` | `missing_primary_274col_methylation_matrix_in_zenodo` |
| `W2-C3_v2_0` | 40 | 0 | `PMC13811293` | `10.1016/j.xcrm.2026.103119` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_0` | 41 | 0 | `PMC13831946` | `10.1186/s13073-026-01795-8` | `2026-12-30T21:12:11Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_0` | 42 | 0 | `PMC13872814` | `10.1371/journal.pmed.1005311` | `2026-12-30T21:12:11Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C3_v2_1` | 1 | 1000 | `PMC8853656` | `10.7554/elife.73420` | `2026-12-30T22:28:25Z` | `excluded` | `unsupported_primary_estimator_sas_proprietary_runtime_required` |
| `W2-C3_v2_1` | 2 | 463 | `PMC9873552` | `10.1038/s41591-022-02115-4` | `2026-12-30T22:28:25Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 3 | 415 | `PMC11405266` | `10.1038/s41591-024-03164-7` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_1` | 4 | 410 | `PMC10427426` | `10.1038/s41591-023-02478-2` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 5 | 378 | `PMC11031404` | `10.1038/s41591-024-02875-1` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 6 | 334 | `PMC9985263` | `10.1186/s13073-023-01164-9` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 7 | 263 | `PMC8091031` | `10.1016/j.xcrm.2021.100287` | `2026-12-30T22:28:25Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 8 | 262 | `PMC11564113` | `10.1038/s41591-024-03254-6` | `2026-12-30T22:28:25Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 9 | 205 | `PMC8651293` | `10.7554/elife.71601` | `2026-12-30T22:28:25Z` | `excluded` | `out_of_subframe_scope_meta_research_synthesis_not_survival_study` |
| `W2-C3_v2_1` | 10 | 181 | `PMC10260021` | `10.7554/elife.80721` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 11 | 178 | `PMC8268616` | `10.1186/s13073-021-00922-x` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 12 | 168 | `PMC8128260` | `10.1371/journal.pmed.1003620` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 13 | 167 | `PMC10353941` | `10.1038/s41591-023-02397-2` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 14 | 149 | `PMC11485228` | `10.1038/s41591-024-03201-5` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C3_v2_1` | 15 | 144 | `PMC10878973` | `10.1038/s41591-023-02702-z` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 16 | 137 | `PMC9117146` | `10.1038/s41591-022-01786-3` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 17 | 137 | `PMC10878980` | `10.1038/s41591-023-02758-x` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 18 | 136 | `PMC7616143` | `10.1038/s41591-024-03040-4` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 19 | 136 | `PMC11405281` | `10.1038/s41591-024-03083-7` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 20 | 135 | `PMC9239688` | `10.7554/elife.76284` | `2026-12-30T22:28:25Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C3_v2_1` | 21 | 131 | `PMC11186787` | `10.1038/s41591-024-02969-w` | `2026-12-30T22:28:25Z` | `excluded` | `prior_published_audit_overlap` |
| `W2-C3_v2_1` | 22 | 128 | `PMC10897617` | `10.1016/j.xcrm.2024.101420` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 23 | 125 | `PMC8880990` | `10.7554/elife.71802` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 24 | 122 | `PMC8136167` | `10.1186/s13073-021-00906-x` | `2026-12-30T22:28:25Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 25 | 121 | `PMC11835752` | `10.1038/s41591-024-03362-3` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 26 | 119 | `PMC10115638` | `10.1038/s41591-023-02255-1` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 27 | 117 | `PMC10439253` | `10.1016/j.xcrm.2023.101146` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 28 | 111 | `PMC9976489` | `10.1186/s13073-023-01161-y` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 29 | 109 | `PMC8370767` | `10.7554/elife.64846` | `2026-12-30T22:28:25Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 30 | 107 | `PMC8463077` | `10.7554/elife.67312` | `2026-12-30T22:28:25Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 31 | 97 | `PMC11148512` | `10.1016/j.xcrm.2024.101511` | `2026-12-30T22:28:25Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 32 | 90 | `PMC10983046` | `10.1016/j.xcrm.2024.101448` | `2026-12-30T22:28:25Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 33 | 87 | `PMC10518604` | `10.1016/j.xcrm.2023.101162` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 34 | 84 | `PMC9729884` | `10.1016/j.xcrm.2022.100819` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 35 | 84 | `PMC10427424` | `10.1038/s41591-023-02469-3` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 36 | 84 | `PMC10579097` | `10.1038/s41591-023-02525-y` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C3_v2_1` | 37 | 83 | `PMC9115949` | `10.1186/s13073-022-01055-5` | `2026-12-30T22:28:25Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 38 | 83 | `PMC9307483` | `10.1038/s41591-022-01874-4` | `2026-12-30T22:28:25Z` | `excluded` | `artifact_url_unreachable_or_empty` |
| `W2-C3_v2_1` | 39 | 83 | `PMC9596158` | `10.7554/elife.80150` | `2026-12-30T22:28:25Z` | `excluded` | `missing_8_of_10_validation_cohorts_in_public_deposit` |
| `W2-C3_v2_1` | 40 | 82 | `PMC11271412` | `10.1038/s41591-024-02993-w` | `2026-12-30T22:28:25Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 41 | 80 | `PMC11186754` | `10.1038/s41591-024-02965-0` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 42 | 80 | `PMC11271405` | `10.1038/s41591-024-03044-0` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 43 | 79 | `PMC9798026` | `10.1016/j.xcrm.2022.100856` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 44 | 79 | `PMC10033412` | `10.1038/s41591-023-02240-8` | `2026-12-30T22:28:25Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_1` | 45 | 77 | `PMC11564103` | `10.1038/s41591-024-03224-y` | `2026-12-30T22:28:25Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 46 | 72 | `PMC10591051` | `10.1016/j.xcrm.2023.101231` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 47 | 70 | `PMC12823406` | `10.1038/s41591-025-04060-4` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 48 | 68 | `PMC8143797` | `10.7554/elife.62857` | `2026-12-30T22:28:25Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_1` | 49 | 67 | `PMC11320883` | `10.1186/s13073-024-01367-8` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 50 | 67 | `PMC12176615` | `10.1038/s41591-025-03577-y` | `2026-12-30T22:28:25Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 51 | 66 | `PMC10115633` | `10.1038/s41591-023-02273-z` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 52 | 62 | `PMC10439270` | `10.1016/j.xcrm.2023.101158` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 53 | 61 | `PMC10773105` | `10.1186/s13073-023-01265-5` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 54 | 61 | `PMC11750707` | `10.1038/s41591-024-03286-y` | `2026-12-30T22:51:10Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 55 | 60 | `PMC11866545` | `10.1016/j.xcrm.2025.101934` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 56 | 59 | `PMC11108774` | `10.1038/s41591-024-02915-w` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 57 | 58 | `PMC10110236` | `10.7554/elife.82364` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_1` | 58 | 58 | `PMC10666928` | `10.7554/elife.88359` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_1` | 59 | 58 | `PMC11485234` | `10.1038/s41591-024-03172-7` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 60 | 58 | `PMC12920147` | `10.1038/s41591-025-04133-4` | `2026-12-30T22:51:10Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C3_v2_1` | 61 | 57 | `PMC9499866` | `10.1038/s41591-022-01957-2` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_1` | 62 | 57 | `PMC10694604` | `10.1016/j.xcrm.2023.101248` | `2026-12-30T22:51:10Z` | `excluded` | `unsupported_primary_estimator_matlab_and_bioconductor_stvea` |
| `W2-C3_v2_1` | 63 | 57 | `PMC10897541` | `10.1016/j.xcrm.2024.101393` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 64 | 57 | `PMC10985969` | `10.1186/s13073-024-01320-9` | `2026-12-30T22:51:10Z` | `excluded` | `missing_author_survival_scripts_and_gsa_scrnaseq_only` |
| `W2-C3_v2_1` | 65 | 56 | `PMC10155987` | `10.1371/journal.pmed.1004223` | `2026-12-30T22:51:10Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 66 | 56 | `PMC10783603` | `10.1016/j.xcrm.2023.101315` | `2026-12-30T22:51:10Z` | `excluded` | `unsupported_primary_estimator_consensusclusterplus_gsva_dreamai` |
| `W2-C3_v2_1` | 67 | 56 | `PMC11148773` | `10.1016/j.xcrm.2024.101547` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_cptac_gdc_and_dreamai_signatureanalyzer` |
| `W2-C3_v2_1` | 68 | 55 | `PMC10033451` | `10.1038/s41591-023-02221-x` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 69 | 55 | `PMC10823713` | `10.1186/s13073-023-01272-6` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 70 | 54 | `PMC8867854` | `10.1186/s13073-022-01024-y` | `2026-12-30T22:51:10Z` | `excluded` | `missing_all_primary_input_datasets_in_repository` |
| `W2-C3_v2_1` | 71 | 54 | `PMC10512518` | `10.1186/s13073-023-01226-y` | `2026-12-30T22:51:10Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_1` | 72 | 54 | `PMC12618253` | `10.1038/s41591-025-03891-5` | `2026-12-30T22:51:10Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 73 | 53 | `PMC10313938` | `10.1016/j.xcrm.2023.101078` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 74 | 53 | `PMC10897548` | `10.1016/j.xcrm.2024.101400` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 75 | 53 | `PMC11149410` | `10.1016/j.xcrm.2024.101532` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 76 | 53 | `PMC11722093` | `10.1016/j.xcrm.2024.101831` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 77 | 51 | `PMC8233664` | `10.1016/j.xcrm.2021.100297` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 78 | 51 | `PMC9975294` | `10.1016/j.xcrm.2023.100934` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 79 | 49 | `PMC10897549` | `10.1016/j.xcrm.2024.101399` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 80 | 48 | `PMC9150319` | `10.1186/s13073-022-01060-8` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 81 | 48 | `PMC9264601` | `10.1186/s13073-022-01079-x` | `2026-12-30T22:51:10Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 82 | 47 | `PMC11230627` | `10.7554/elife.87292` | `2026-12-30T22:51:10Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 83 | 46 | `PMC9245005` | `10.1016/j.xcrm.2022.100655` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 84 | 46 | `PMC11034943` | `10.7554/elife.93019` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 85 | 46 | `PMC11835724` | `10.1038/s41591-024-03352-5` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_cprd_sail_opensafely` |
| `W2-C3_v2_1` | 86 | 45 | `PMC8808996` | `10.1186/s13073-022-01012-2` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 87 | 45 | `PMC10591028` | `10.1016/j.xcrm.2023.101206` | `2026-12-30T22:51:10Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 88 | 44 | `PMC9758830` | `10.1186/s13073-022-01143-6` | `2026-12-30T22:51:10Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 89 | 44 | `PMC11293361` | `10.1016/j.xcrm.2024.101615` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 90 | 43 | `PMC10394173` | `10.1016/j.xcrm.2023.101092` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 91 | 43 | `PMC12092258` | `10.1038/s41591-025-03575-0` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 92 | 42 | `PMC8186790` | `10.1371/journal.pmed.1003650` | `2026-12-30T22:51:10Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 93 | 42 | `PMC10140599` | `10.1016/j.xcrm.2023.101006` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 94 | 42 | `PMC10829875` | `10.1016/j.xcrm.2023.101377` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 95 | 41 | `PMC9661744` | `10.1186/s12916-022-02595-8` | `2026-12-30T22:51:10Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 96 | 41 | `PMC10238095` | `10.7554/elife.86032` | `2026-12-30T22:51:10Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 97 | 41 | `PMC10772343` | `10.1016/j.xcrm.2023.101307` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 98 | 41 | `PMC10772345` | `10.1016/j.xcrm.2023.101302` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 99 | 41 | `PMC12092251` | `10.1038/s41591-025-03563-4` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C3_v2_1` | 100 | 41 | `PMC12532606` | `10.1038/s41591-025-03901-6` | `2026-12-30T22:51:10Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 101 | 40 | `PMC8484511` | `10.1016/j.xcrm.2021.100382` | `2026-12-30T23:02:15Z` | `excluded` | `missing_survival_time_and_event_columns_in_public_tables` |
| `W2-C3_v2_1` | 102 | 40 | `PMC10337060` | `10.1186/s13073-023-01207-1` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 103 | 38 | `PMC9725750` | `10.7554/elife.83433` | `2026-12-30T23:02:15Z` | `excluded` | `non_primary_review_meta_analysis_or_protocol` |
| `W2-C3_v2_1` | 104 | 38 | `PMC10040454` | `10.1016/j.xcrm.2023.100977` | `2026-12-30T23:02:15Z` | `excluded` | `exceeds_3gib_case_and_1gib_file_size_caps` |
| `W2-C3_v2_1` | 105 | 38 | `PMC10783557` | `10.1016/j.xcrm.2023.101335` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 106 | 38 | `PMC11405286` | `10.1038/s41591-024-03195-0` | `2026-12-30T23:02:15Z` | `excluded` | `artifact_repository_unreachable_http_404` |
| `W2-C3_v2_1` | 107 | 37 | `PMC8411513` | `10.1186/s13073-021-00956-1` | `2026-12-30T23:02:15Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 108 | 37 | `PMC8714941` | `10.1016/j.xcrm.2021.100472` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 109 | 37 | `PMC10983039` | `10.1016/j.xcrm.2024.101463` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 110 | 36 | `PMC9683788` | `10.7554/elife.81952` | `2026-12-30T23:02:15Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 111 | 36 | `PMC10174694` | `10.7554/elife.83867` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 112 | 36 | `PMC11564094` | `10.1038/s41591-024-03214-0` | `2026-12-30T23:02:15Z` | `excluded` | `software_framework_benchmark_missing_clinical_cohort_microdata` |
| `W2-C3_v2_1` | 113 | 35 | `PMC11228400` | `10.1016/j.xcrm.2024.101576` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 114 | 35 | `PMC12532567` | `10.1038/s41591-025-03885-3` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 115 | 34 | `PMC8139834` | `10.7554/elife.60467` | `2026-12-30T23:02:15Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_1` | 116 | 34 | `PMC11148514` | `10.1016/j.xcrm.2024.101505` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 117 | 33 | `PMC10313917` | `10.1016/j.xcrm.2023.101055` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 118 | 33 | `PMC10897606` | `10.1016/j.xcrm.2024.101411` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 119 | 33 | `PMC11792408` | `10.1186/s12916-025-03889-3` | `2026-12-30T23:02:15Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C3_v2_1` | 120 | 33 | `PMC12618259` | `10.1038/s41591-025-03942-x` | `2026-12-30T23:02:15Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 121 | 32 | `PMC8337072` | `10.7554/elife.68812` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 122 | 32 | `PMC11149411` | `10.1016/j.xcrm.2024.101536` | `2026-12-30T23:02:15Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 123 | 31 | `PMC11524894` | `10.1016/j.xcrm.2024.101697` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 124 | 30 | `PMC9531948` | `10.7554/elife.80547` | `2026-12-30T23:02:15Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 125 | 30 | `PMC10694667` | `10.1016/j.xcrm.2023.101282` | `2026-12-30T23:02:15Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 126 | 30 | `PMC10694756` | `10.1016/j.xcrm.2023.101297` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 127 | 30 | `PMC11228667` | `10.1016/j.xcrm.2024.101589` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 128 | 30 | `PMC11564089` | `10.1038/s41591-024-03245-7` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 129 | 30 | `PMC11564108` | `10.1038/s41591-024-03204-2` | `2026-12-30T23:02:15Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 130 | 30 | `PMC11970403` | `10.1016/j.xcrm.2025.101989` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 131 | 29 | `PMC8576943` | `10.1186/s13073-021-00975-y` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 132 | 29 | `PMC10694769` | `10.1016/j.xcrm.2023.101287` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 133 | 29 | `PMC11031398` | `10.1038/s41591-024-02843-9` | `2026-12-30T23:02:15Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C3_v2_1` | 134 | 29 | `PMC11031428` | `10.1016/j.xcrm.2024.101489` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 135 | 28 | `PMC9873829` | `10.1016/j.xcrm.2022.100877` | `2026-12-30T23:02:15Z` | `excluded` | `missing_rnaseq_and_de_input_tables_and_survival_scripts` |
| `W2-C3_v2_1` | 136 | 28 | `PMC9975319` | `10.1016/j.xcrm.2023.100938` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_1` | 137 | 28 | `PMC10897627` | `10.1016/j.xcrm.2024.101416` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 138 | 28 | `PMC11866502` | `10.1016/j.xcrm.2024.101924` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 139 | 27 | `PMC9238165` | `10.1186/s13073-022-01070-6` | `2026-12-30T23:02:15Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 140 | 27 | `PMC10439272` | `10.1016/j.xcrm.2023.101155` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 141 | 27 | `PMC10518628` | `10.1016/j.xcrm.2023.101189` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_checkmate025_ega_and_bms_iion_wsis` |
| `W2-C3_v2_1` | 142 | 27 | `PMC11384945` | `10.1016/j.xcrm.2024.101666` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 143 | 26 | `PMC8356429` | `10.1186/s13073-021-00944-5` | `2026-12-30T23:02:15Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 144 | 26 | `PMC9133468` | `10.1016/j.xcrm.2022.100621` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 145 | 26 | `PMC9815822` | `10.7554/elife.82860` | `2026-12-30T23:02:15Z` | `excluded` | `missing_author_analysis_scripts` |
| `W2-C3_v2_1` | 146 | 26 | `PMC10787499` | `10.1186/s13073-024-01286-8` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 147 | 26 | `PMC12283384` | `10.1038/s41591-025-03647-1` | `2026-12-30T23:02:15Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 148 | 25 | `PMC8366997` | `10.1371/journal.pmed.1003736` | `2026-12-30T23:02:15Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 149 | 25 | `PMC10152735` | `10.1186/s13073-023-01182-7` | `2026-12-30T23:02:15Z` | `excluded` | `missing_author_analysis_scripts_third_party_links_only` |
| `W2-C3_v2_1` | 150 | 25 | `PMC10655992` | `10.1371/journal.pmed.1004310` | `2026-12-30T23:02:15Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C3_v2_1` | 151 | 25 | `PMC11723586` | `10.7554/elife.95720` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 152 | 24 | `PMC10140610` | `10.1016/j.xcrm.2023.101013` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 153 | 24 | `PMC10394163` | `10.1016/j.xcrm.2023.101110` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 154 | 24 | `PMC10683300` | `10.1186/s12916-023-03164-3` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 155 | 24 | `PMC10829797` | `10.1016/j.xcrm.2023.101359` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_synapse_nda_abcd` |
| `W2-C3_v2_1` | 156 | 24 | `PMC10982988` | `10.1016/j.xcrm.2024.101435` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 157 | 24 | `PMC11228554` | `10.1016/j.xcrm.2024.101582` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 158 | 24 | `PMC11384950` | `10.1016/j.xcrm.2024.101679` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 159 | 24 | `PMC13004696` | `10.1038/s41591-025-04175-8` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 160 | 23 | `PMC8605608` | `10.1186/s13073-021-01002-w` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 161 | 23 | `PMC9244979` | `10.1016/j.xcrm.2022.100541` | `2026-12-30T23:44:30Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C3_v2_1` | 162 | 23 | `PMC9643007` | `10.7554/elife.81114` | `2026-12-30T23:44:30Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 163 | 23 | `PMC10010007` | `10.1186/s13073-023-01165-8` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 164 | 23 | `PMC11658439` | `10.1186/s13073-024-01411-7` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_dbgap` |
| `W2-C3_v2_1` | 165 | 23 | `PMC11722130` | `10.1016/j.xcrm.2024.101848` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 166 | 22 | `PMC11866435` | `10.1016/j.xcrm.2024.101881` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 167 | 22 | `PMC12353790` | `10.1038/s41591-025-03739-y` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 168 | 22 | `PMC13472881` | `10.1038/s41591-026-04502-7` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 169 | 21 | `PMC10897544` | `10.1016/j.xcrm.2023.101390` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_1` | 170 | 21 | `PMC11970383` | `10.1016/j.xcrm.2025.102021` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C3_v2_1` | 171 | 21 | `PMC12047519` | `10.1016/j.xcrm.2025.102031` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 172 | 20 | `PMC8598236` | `10.7554/elife.66721` | `2026-12-30T23:44:30Z` | `excluded` | `missing_author_analysis_scripts_third_party_links_only` |
| `W2-C3_v2_1` | 173 | 20 | `PMC10792919` | `10.1186/s12916-023-03175-0` | `2026-12-30T23:44:30Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C3_v2_1` | 174 | 20 | `PMC11148643` | `10.1016/j.xcrm.2024.101526` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 175 | 20 | `PMC11228397` | `10.1016/j.xcrm.2024.101572` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 176 | 20 | `PMC11722126` | `10.1016/j.xcrm.2024.101838` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 177 | 20 | `PMC12147904` | `10.1016/j.xcrm.2025.102100` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 178 | 19 | `PMC8849344` | `10.7554/elife.71265` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_nhs_hpfs_cohort_microdata_not_deposited` |
| `W2-C3_v2_1` | 179 | 19 | `PMC9975248` | `10.1016/j.xcrm.2022.100859` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 180 | 19 | `PMC11228401` | `10.1016/j.xcrm.2024.101571` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 181 | 19 | `PMC11604547` | `10.1016/j.xcrm.2024.101825` | `2026-12-30T23:44:30Z` | `excluded` | `prior_published_audit_overlap` |
| `W2-C3_v2_1` | 182 | 19 | `PMC12047528` | `10.1016/j.xcrm.2025.102076` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 183 | 19 | `PMC12648815` | `10.1186/s12916-025-04393-4` | `2026-12-30T23:44:30Z` | `excluded` | `artifact_url_unreachable_or_empty` |
| `W2-C3_v2_1` | 184 | 18 | `PMC9998086` | `10.7554/elife.80840` | `2026-12-30T23:44:30Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C3_v2_1` | 185 | 18 | `PMC10772634` | `10.1016/j.xcrm.2023.101344` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C3_v2_1` | 186 | 18 | `PMC10983036` | `10.1016/j.xcrm.2024.101444` | `2026-12-30T23:44:30Z` | `excluded` | `non_primary_review_meta_analysis_or_protocol` |
| `W2-C3_v2_1` | 187 | 18 | `PMC10985907` | `10.1186/s13073-024-01318-3` | `2026-12-30T23:44:30Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C3_v2_1` | 188 | 18 | `PMC11970384` | `10.1016/j.xcrm.2025.102000` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C3_v2_1` | 189 | 18 | `PMC12490219` | `10.1016/j.xcrm.2025.102307` | `2026-12-30T23:44:30Z` | `excluded` | `controlled_access_primary_data_gsa_human` |
| `W2-C3_v2_1` | 190 | 18 | `PMC13190252` | `10.1038/s41591-026-04299-5` | `2026-12-30T23:44:30Z` | `included` | `eligible_all_gates_passed` |
| `W2-C4_v2_0` | 1 | 220 | `PMC8799469` | `10.1038/s41591-021-01576-3` | `2026-12-30T21:12:20Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C4_v2_0` | 2 | 208 | `PMC8828052` | `10.7554/elife.72904` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_multi_consortium_mri_cohorts_and_gamlss` |
| `W2-C4_v2_0` | 3 | 196 | `PMC9548151` | `10.1186/s13073-022-01120-z` | `2026-12-30T21:12:20Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C4_v2_0` | 4 | 144 | `PMC10878973` | `10.1038/s41591-023-02702-z` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C4_v2_0` | 5 | 141 | `PMC7806265` | `10.7554/elife.63502` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_tcr_immunology_not_diagnostic_validation` |
| `W2-C4_v2_0` | 6 | 139 | `PMC10695830` | `10.1038/s41591-023-02605-z` | `2026-12-30T21:12:20Z` | `excluded` | `previously_screened_exclusion_missing_matrices` |
| `W2-C4_v2_0` | 7 | 87 | `PMC10579102` | `10.1038/s41591-023-02552-9` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_hospital_ehr_and_pytorch_rl` |
| `W2-C4_v2_0` | 8 | 70 | `PMC10547479` | `10.7554/elife.85530` | `2026-12-30T21:12:20Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C4_v2_0` | 9 | 42 | `PMC9262398` | `10.7554/elife.77634` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_cpp_openmalaria_simulation_no_clinical_cohort` |
| `W2-C4_v2_0` | 10 | 28 | `PMC10614358` | `10.1186/s13073-023-01243-x` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_bacterial_gwas_pipeline` |
| `W2-C4_v2_0` | 11 | 26 | `PMC9683781` | `10.7554/elife.81498` | `2026-12-30T21:12:20Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C4_v2_0` | 12 | 13 | `PMC12169849` | `10.7554/elife.96803` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C4_v2_0` | 13 | 13 | `PMC12795501` | `10.7554/elife.106464` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_cognitive_neuroscience_not_clinical_prediction` |
| `W2-C4_v2_0` | 14 | 9 | `PMC12952791` | `10.7554/elife.107259` | `2026-12-30T21:12:20Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C4_v2_0` | 15 | 8 | `PMC10486091` | `10.1186/s13073-023-01214-2` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_rare_disease_patient_wes_vcfs` |
| `W2-C4_v2_0` | 16 | 6 | `PMC11649113` | `10.1371/journal.pmed.1004486` | `2026-12-30T21:12:20Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C4_v2_0` | 17 | 6 | `PMC12173458` | `10.7554/elife.99337` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_restricted_zenodo_record` |
| `W2-C4_v2_0` | 18 | 6 | `PMC13363218` | `10.7554/elife.105399` | `2026-12-30T21:12:20Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C4_v2_0` | 19 | 3 | `PMC11390107` | `10.7554/elife.95524` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_literature_image_meta_research_and_cnn` |
| `W2-C4_v2_0` | 20 | 2 | `PMC13046278` | `10.1371/journal.pmed.1005024` | `2026-12-30T21:12:20Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C4_v2_0` | 21 | 2 | `PMC13863454` | `10.1038/s41591-026-04695-x` | `2026-12-30T21:12:20Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C4_v2_0` | 22 | 1 | `PMC12771788` | `10.1186/s13073-025-01585-8` | `2026-12-30T21:12:20Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C4_v2_0` | 23 | 1 | `PMC12838086` | `10.1186/s13073-025-01592-9` | `2026-12-30T21:12:20Z` | `excluded` | `missing_validation_cohort_inputs_and_unsupported_hla_binaries` |
| `W2-C4_v2_0` | 24 | 1 | `PMC13268646` | `10.7554/elife.90013` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_psychophysiology_experiment_not_diagnostic_prediction` |
| `W2-C4_v2_0` | 25 | 1 | `PMC13743075` | `10.7554/elife.110315` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_cognitive_eeg_attention_experiment` |
| `W2-C4_v2_0` | 26 | 0 | `PMC13561354` | `10.1371/journal.pmed.1004864` | `2026-12-30T21:12:20Z` | `excluded` | `out_of_subframe_scope_compartmental_epidemic_simulation_model` |
| `W2-C4_v2_0` | 27 | 0 | `PMC13623375` | `10.7554/elife.110631` | `2026-12-30T21:12:20Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C4_v2_0` | 28 | 0 | `PMC13806153` | `10.1371/journal.pmed.1004975` | `2026-12-30T21:12:20Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C4_v2_0` | 29 | 0 | `PMC13831946` | `10.1186/s13073-026-01795-8` | `2026-12-30T21:12:20Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C4_v2_1` | 1 | 575 | `PMC8674135` | `10.1038/s41591-021-01595-0` | `2026-12-30T22:28:40Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C4_v2_1` | 2 | 408 | `PMC9671812` | `10.1038/s41591-022-01980-3` | `2026-12-30T22:28:40Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C4_v2_1` | 3 | 378 | `PMC11031404` | `10.1038/s41591-024-02875-1` | `2026-12-30T22:28:40Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C4_v2_1` | 4 | 282 | `PMC9205783` | `10.1038/s41591-022-01850-y` | `2026-12-30T22:28:40Z` | `excluded` | `controlled_access_gdpr_all_6_raw_proteomics_clinical_files_omitted` |
| `W2-C4_v2_1` | 5 | 267 | `PMC8205492` | `10.7554/elife.65554` | `2026-12-30T22:28:40Z` | `excluded` | `controlled_access_primary_data_uk_biobank` |
| `W2-C4_v2_1` | 6 | 265 | `PMC10202814` | `10.1038/s41591-023-02332-5` | `2026-12-30T22:28:40Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C4_v2_1` | 7 | 230 | `PMC9117129` | `10.1038/s41591-022-01734-1` | `2026-12-30T22:28:40Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C4_v2_1` | 8 | 228 | `PMC12176611` | `10.1038/s41591-025-03622-w` | `2026-12-30T22:28:40Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C4_v2_1` | 9 | 220 | `PMC8799469` | `10.1038/s41591-021-01576-3` | `2026-12-30T22:28:40Z` | `excluded` | `out_of_subframe_scope_scrnaseq_neutrophil_atlas` |
| `W2-C4_v2_1` | 10 | 218 | `PMC10353937` | `10.1038/s41591-023-02396-3` | `2026-12-30T22:28:40Z` | `included` | `eligible_all_gates_passed` |
| `W2-C5_v2_0` | 1 | 238 | `PMC9531456` | `10.1186/s13059-022-02775-y` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C5_v2_0` | 2 | 203 | `PMC8981716` | `10.1186/s13073-022-01019-9` | `2026-12-30T21:12:29Z` | `excluded` | `controlled_access_mendelian_patient_rnaseq_and_drop_pipeline` |
| `W2-C5_v2_0` | 3 | 166 | `PMC8635420` | `10.1038/s41467-021-27137-3` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C5_v2_0` | 4 | 122 | `PMC10796318` | `10.1038/s41467-023-44288-7` | `2026-12-30T21:12:29Z` | `excluded` | `out_of_subframe_scope_structural_bioinformatics_sequence_tool` |
| `W2-C5_v2_0` | 5 | 95 | `PMC9902543` | `10.1038/s41467-023-36314-5` | `2026-12-30T21:12:29Z` | `excluded` | `missing_study_specific_analysis_scripts_and_pride_raw_ms` |
| `W2-C5_v2_0` | 6 | 93 | `PMC7994645` | `10.1038/s41467-021-22170-8` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 7 | 93 | `PMC8831649` | `10.1038/s41467-022-28467-6` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_matlab_runtime_required` |
| `W2-C5_v2_0` | 8 | 84 | `PMC9837924` | `10.1186/s13059-022-02844-2` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_edger` |
| `W2-C5_v2_0` | 9 | 84 | `PMC10475049` | `10.1038/s41467-023-41146-4` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C5_v2_0` | 10 | 79 | `PMC10709323` | `10.1038/s41467-023-43974-w` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C5_v2_0` | 11 | 73 | `PMC9334349` | `10.1038/s41467-022-32155-w` | `2026-12-30T21:12:29Z` | `excluded` | `software_package_framework_article_r_tidymass` |
| `W2-C5_v2_0` | 12 | 67 | `PMC10693636` | `10.1038/s41467-023-43010-x` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 13 | 66 | `PMC9803359` | `10.7554/elife.78808` | `2026-12-30T21:12:29Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C5_v2_0` | 14 | 65 | `PMC10444861` | `10.1038/s41467-023-40715-x` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_raw_expression_and_clinical_matrices_precomputed_plot_sheets_only` |
| `W2-C5_v2_0` | 15 | 62 | `PMC11199551` | `10.1038/s41467-024-49620-3` | `2026-12-30T21:12:29Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C5_v2_0` | 16 | 61 | `PMC10667261` | `10.1038/s41467-023-43485-8` | `2026-12-30T21:12:29Z` | `excluded` | `missing_real_clinical_cohort_data_simulated_demo_only` |
| `W2-C5_v2_0` | 17 | 60 | `PMC8640037` | `10.1038/s41467-021-27204-9` | `2026-12-30T21:12:29Z` | `excluded` | `controlled_access_synapse_rosmap_ad_cohorts_and_wgcna` |
| `W2-C5_v2_0` | 18 | 57 | `PMC11303401` | `10.1038/s41467-024-51071-9` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 19 | 54 | `PMC9729625` | `10.1038/s41467-022-35172-x` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C5_v2_0` | 20 | 51 | `PMC8803922` | `10.1038/s41467-022-28253-4` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_edger` |
| `W2-C5_v2_0` | 21 | 46 | `PMC8440555` | `10.1038/s41467-021-25704-2` | `2026-12-30T21:12:29Z` | `excluded` | `controlled_access_mmrf_commpass_ega_phs000748` |
| `W2-C5_v2_0` | 22 | 46 | `PMC9008061` | `10.1038/s41467-022-29733-3` | `2026-12-30T21:12:29Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C5_v2_0` | 23 | 43 | `PMC8048365` | `10.1186/s13059-021-02325-y` | `2026-12-30T21:12:29Z` | `excluded` | `controlled_access_primary_data_ega` |
| `W2-C5_v2_0` | 24 | 43 | `PMC8523693` | `10.1038/s41467-021-26246-3` | `2026-12-30T21:12:29Z` | `excluded` | `software_tool_benchmark_raw_ms_iprox_and_deep_learning` |
| `W2-C5_v2_0` | 25 | 43 | `PMC9584923` | `10.1038/s41467-022-34031-z` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_ms_input_tables_in_repository` |
| `W2-C5_v2_0` | 26 | 41 | `PMC8413311` | `10.1038/s41467-021-25514-6` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_deseq_v1_locfit_local_dispersion_and_homer` |
| `W2-C5_v2_0` | 27 | 41 | `PMC10037803` | `10.1186/s13059-023-02891-3` | `2026-12-30T21:12:29Z` | `excluded` | `out_of_domain_agricultural_plant_genomics_and_raw_sra_pipeline` |
| `W2-C5_v2_0` | 28 | 40 | `PMC8518154` | `10.1186/s13059-021-02502-z` | `2026-12-30T21:12:29Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C5_v2_0` | 29 | 40 | `PMC11218413` | `10.1186/s13059-024-03301-y` | `2026-12-30T21:12:29Z` | `excluded` | `forbidden_raw_binary_data_format` |
| `W2-C5_v2_0` | 30 | 37 | `PMC7794507` | `10.1038/s41467-020-20338-2` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 31 | 35 | `PMC9072321` | `10.1038/s41467-022-30183-0` | `2026-12-30T21:12:29Z` | `excluded` | `controlled_access_primary_data_upon_request_or_restricted` |
| `W2-C5_v2_0` | 32 | 35 | `PMC10324135` | `10.1186/s13059-023-03002-y` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 33 | 35 | `PMC12098709` | `10.1038/s41467-025-59779-y` | `2026-12-30T21:12:29Z` | `excluded` | `crossref_post_publication_update_present` |
| `W2-C5_v2_0` | 34 | 34 | `PMC8831537` | `10.1038/s41467-022-28485-4` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C5_v2_0` | 35 | 34 | `PMC9747981` | `10.1038/s41467-022-35507-8` | `2026-12-30T21:12:29Z` | `excluded` | `out_of_domain_plant_genome_assembly_pipeline` |
| `W2-C5_v2_0` | 36 | 34 | `PMC10390529` | `10.1038/s41467-023-39921-4` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 37 | 34 | `PMC11910601` | `10.1038/s41467-025-57828-0` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_pytorch_esm_autogluon_deep_learning` |
| `W2-C5_v2_0` | 38 | 33 | `PMC10465578` | `10.1038/s41467-023-41000-7` | `2026-12-30T21:12:29Z` | `excluded` | `exceeds_pack_storage_size_cap` |
| `W2-C5_v2_0` | 39 | 32 | `PMC9283445` | `10.1038/s41467-022-31832-0` | `2026-12-30T21:12:29Z` | `excluded` | `missing_author_analysis_scripts_third_party_links_only` |
| `W2-C5_v2_0` | 40 | 32 | `PMC10602318` | `10.1371/journal.pbio.3002354` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_gtex_tcga_ccle_input_matrices_in_repository` |
| `W2-C5_v2_0` | 41 | 32 | `PMC11914627` | `10.1038/s41467-025-57510-5` | `2026-12-30T21:12:29Z` | `excluded` | `raw_sequencing_or_array_pipeline_missing_self_contained_tabular_matrix` |
| `W2-C5_v2_0` | 42 | 31 | `PMC10951270` | `10.1038/s41467-024-46771-1` | `2026-12-30T21:12:29Z` | `excluded` | `unsupported_primary_estimator_deep_learning_or_imaging_weights` |
| `W2-C5_v2_0` | 43 | 31 | `PMC11347596` | `10.1038/s41467-024-51258-0` | `2026-12-30T21:12:29Z` | `excluded` | `missing_primary_analytical_data_in_public_repositories` |
| `W2-C5_v2_0` | 44 | 30 | `PMC11449902` | `10.1038/s41467-024-52087-x` | `2026-12-30T21:12:29Z` | `included` | `eligible_all_gates_passed` |

</details>
