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
