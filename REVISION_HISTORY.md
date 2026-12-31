# Revision History & Amendment Log (`negative_controls_v1`)

Original calibration registration details are preserved in [`PREREGISTRATION.md`](./PREREGISTRATION.md).

## Public Releases (`science-buddy-audits/calibration-negative-controls`)

- **Rev. 1 (2026-12-26):** Initial public release of 7 substantive calibration dossiers (`5 HOLDS`, `2 FRAGILE`, `0 INVALIDATED`; `70%` substantive coverage) and 3 abstained/unverified cases (`case_02` `UNVERIFIED`, `case_04` `UNDERSPECIFIED_CANNOT_DECIDE`, `case_08` `UNDERSPECIFIED_CANNOT_DECIDE`).
- **Rev. 2 — Traceable Publication Rollout & Independent Audit Remediation (2026-12-28):** Backfilled all 7 substantive dossiers (`case_01`, `case_03`, `case_05`, `case_06`, `case_07`, `case_09`, `case_10`) to the traceable publication standard and remediated independent adversarial review findings:
  - Modularized `reproduce_audit.py` across all 7 substantive dossiers and flattened all `audit_metrics.json` registries to reviewed flat scalar keys (numeric metrics and boolean code-audit flags; zero nested dicts/lists).
  - Corrected `case_03` (`site_subject`) mixed-effects model to include both `site` random intercept (`re_formula="1"`) and nested `subject` variance component, with explicit fit/convergence diagnostics.
  - Separated `case_07` mean percentage of features declared significant from formal complete-null empirical FDR (`mean(R_r > 0)`).
  - Reframed `case_09` unequal-dispersion Wilcoxon simulation as an estimand-sensitivity stress test (reporting tie-adjusted `P(X > Y)` alongside a matched-distribution exchangeable null control) and replaced the aggregate 4-bug count with an evidence-based discrepancy taxonomy.
  - Audited all 31 claim comparators, uncertainty estimand bindings, execution modes, and single-unit cohort accounting records.
  - Hardened `publication_inventory.json`, `run_hygiene_checks`, and `verify_publication.py` with registered-slate/scorecard validation, headline-value consistency checks, canonical `reproduction_command` static validation, and cohort partition checks.

---

## 2026-12-31 — Wave 2 Screening-Ledger Arithmetic & Post-Execution Remediation Record

- **Immutable Public Registration Preserved:** Wave 2 public preregistration commit `42b98605c651ec24aa05fb90d3e1db3765b93de7` and all 15 registered Wave 2 candidates (`case_11`–`case_25`; 25 combined with Wave 1) remain unchanged.
- **Screening-Ledger Arithmetic Reconciliation (`A7`):** Updated the summary exclusion-frequency table in `PREREGISTRATION.md` to match the final `SCREENING_LEDGER_WAVE2.csv` (`767` screening rows across frames, `732` distinct PMCIDs, `15` included, `752` excluded; zero selection decisions changed).
- **Rev. 1 Execution Preserved (`nc_v2_wave2_20261231`):** All 120 original Rev. 1 result files remain frozen and SHA-256 verified. Original Rev. 1 scorecards: Wave 2 `12/15` substantive (`3 HOLDS`, `7 FRAGILE`, `2 INVALIDATED`, `3 UNVERIFIED`, `0 UNDERSPECIFIED`); Combined `19/25` substantive (`8 HOLDS`, `9 FRAGILE`, `2 INVALIDATED`, `4 UNVERIFIED`, `2 UNDERSPECIFIED`).
- **Separately Versioned Deterministic Remediations:** Recorded `case_20` 32-row factorial matrix (`case20_remediation_matrix.json`), `case_13` executable H1–H3 + 5-metric + 65,536-pattern exact permutation audit (`case13_remediation_results.json`), and production-equivalent 15-case offline replay (`offline_recertification_replay_v4.json`).
