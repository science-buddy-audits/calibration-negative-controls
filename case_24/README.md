# Machine learning for ECG diagnosis and risk stratification of occlusion myocardial infarction

**Independent Audit Brief · `CASE_24`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Al-Zaiti et al., Nature Medicine (2023) · Multi-Center External Validation
- **Published:** Nature Medicine (2023)
- **DOI:** [10.1038/s41591-023-02396-3](https://doi.org/10.1038/s41591-023-02396-3)
- **Full Text:** [PMC10353937](https://pmc.ncbi.nlm.nih.gov/articles/PMC10353937/)
- **Audit Date:** 2026-12-31
- **PDF Brief:** [case_24_audit_brief.pdf](./case_24_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_24
uv run python case_24/reproduce_audit.py
uv run python case_24/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **External AUROC (RF / HGB)** | `0.868 vs 0.905` | Notebook RF 0.8678 (74 feat) & HistGB 0.9051 (70 feat) vs ST80-only 0.6591 (n=3,287) |
| **External TrelAmp Shift** | `2,985 / 3,287 Neg` | Distribution/sign discrepancy (univ. AUROC 0.657→0.357; LogReg74 0.360→LogReg70 0.856) |
| **Matched Spec 93 / 80** | `0.589 / 0.761` | Notebook RF single-threshold Sens vs Clinician 0.58 & DXL 0.79 (3-tier Low<5 = 0.818) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Al-Zaiti et al.* (*Nature Medicine*, 2023, `PMC10353937`), a multi-center 12-lead ECG machine-learning study for acute coronary occlusion myocardial infarction (OMI) across derivation (n = 4,026, 5.22% OMI) and external validation (n = 3,287, 6.36% OMI) cohorts.
>
> - **Layer 1 (Plain English):** The headline AUROC reproduces closely and stronger models confirm genuine multi-lead ECG signal far above an ST80-only baseline. However, clinical superiority claims depend on comparing a 2-threshold (3-tier) triage score against single-threshold benchmarks, and the external matrix contains a major distribution/sign discrepancy in `TrelAmp` (2,985/3,287 negative values).
> - **Layer 2 (Methodological Walkthrough):** Strict separation of 2-threshold triage vs. matched single-threshold comparisons, descriptive bootstrap intervals, external distribution/sign shift diagnostics, subgroup heterogeneity, and scikit-learn version sensitivity.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_24/reproduce_audit.py` (`audit_metrics.json`, scikit-learn `1.7.0`) on the unmodified derivation and external validation CSVs.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Al-Zaiti et al. (2023) trained a calibrated random forest on 73 morphological 12-lead ECG features (plus demographics/age) from 4,026 chest-pain patients and externally validated it on 3,287 patients. Independent offline replication confirms that genuine multi-lead ischemic signal exists, while identifying three structural fragilities in the released model and clinical comparisons (see Figure 1).

Four empirical findings anchor this calibration review:

1. **Headline AUROC and genuine multi-lead ECG signal hold:** Executing the published notebook reproduces internal test AUROC = 0.911 (reported 0.91) and external validation AUROC = 0.868 (95% CI 0.842–0.895; reported 0.87). Models trained on the 70 unshifted ECG features achieve even higher external accuracy—HistGradientBoosting AUROC = 0.905 and 300-tree RF AUROC = 0.894—dramatically outperforming an ST80-only baseline (AUROC = 0.659).
2. **2-threshold (3-tier) triage must be separated from single-threshold comparisons:** The paper's headline sensitivity (+28 percentage points) and precision (+32 percentage points) gains pair the Low (<5) rule-out threshold (reproduced external Sens = 0.818, NPV = 0.984) and the High (>20) rule-in threshold (Spec = 0.960, PPV = 0.450)—leaving 758/3,287 patients (23.1%) and 71/209 OMIs (34.0%) in the intermediate tier—against single binary thresholds for clinicians (Sens 0.58, Spec 0.93) and Philips DXL (Sens 0.79, Spec 0.80). At matched single specificities, the published 20-tree RF achieves Sens = 0.589 at Spec 0.93 and Sens = 0.761 at Spec 0.80 (whereas 70-feature HistGB reaches 0.665 and 0.833).
3. **External distribution/sign discrepancy in TrelAmp:** In the released external validation table, 2,985 of 3,287 rows (90.8%) have negative TrelAmp values (vs. 0 in derivation), flipping its univariate OMI AUROC from 0.657 to 0.357 and shifting the median Tamp/TampInfl1 ratio from 2.409 to 0.866. Under frozen z-score scaling, linear L2 logistic regression collapses to external AUROC = 0.360 on all 74 features but recovers to 0.856 on the 70 unshifted features.
4. **Subgroup drop and library version sensitivity:** External notebook RF accuracy drops in wide-QRS ECGs (≥120 ms, n = 472, AUROC = 0.776, PPV = 0.269) and non-contiguous-ST80 ECGs (n = 2,221, AUROC = 0.725, rule-out Sens = 0.412), and exact 20-tree RF operating metrics shift slightly across scikit-learn versions.

### Figure 1 · Plain-English Summary: Multi-Lead ECG Signal Holds Despite External TrelAmp Shift

![Figure 1 · Plain-English Summary: Multi-Lead ECG Signal Holds Despite External TrelAmp Shift](./figures/fig1_layer1_plain_english.png)

*Models trained on the 70 unshifted ECG features (HistGB AUROC 0.905, 300-tree RF 0.894, L2 LogReg 0.856) strongly outperform the ST80-only baseline (0.659), confirming genuine multi-lead diagnostic signal. Under frozen z-score scaling on all 74 features, the external TrelAmp sign/distribution discrepancy (2,985/3,287 negative values) collapses linear LogReg to AUROC 0.360.*

> [!WARNING]
> **Why the Verdict Is 'Fragile' (Materiality & Guardrail Framing)**
>
> **Original Automated Rev. 1 Verdict: `FRAGILE`** (preserved unchanged). **Independent Post-Execution Materiality Review:** Endorses **`FRAGILE`** (not `INVALIDATED`) because multi-lead ECG ML genuinely detects OMI beyond ST80 amplitudes (HistGB 0.905 vs. 0.659). Three guardrails apply: (1) the 2,985/3,287 negative external `TrelAmp` values are framed strictly as an **external distribution/sign discrepancy**, not proven data corruption without upstream ECG extraction logs; (2) 2-threshold (3-tier) triage is evaluated separately from matched single-threshold comparisons, with bootstrap exceedance fractions treated as descriptive uncertainty; and (3) minor metric drift between Rev. 1 Cloud Run (`0.8687`) and local `scikit-learn 1.7.0` (`0.8678`) reflects library version sensitivity.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced deterministically offline by `case_24/reproduce_audit.py` (`audit_metrics.json`, scikit-learn `1.7.0`) on the unmodified derivation (`n = 4,026`) and external validation (`n = 3,287`) tables (see Figure 2).

| Claim / Check | Cohort / Design | Audit Result (sklearn 1.7.0) | Sensitivity / Control | Status |
| --- | --- | --- | --- | --- |
| **Headline AUROC Reproduction** | Internal (806) & External (3,287) | Int **0.9109**; Ext **0.8678** [0.842–0.895] | 50-split Int mean 0.8809 (split99 84th pctile) | Holds (Rev.1: 0.8687) |
| **Multi-Lead Signal vs. ST80** | 70 unshifted feat. vs. 10 ST80 | HistGB **0.9051**; RF300 **0.8944** | ST80-only LogReg **0.6591** (+0.246 gain) | Holds |
| **3-Tier vs. Single-Threshold** | External (n=3,287, 209 OMI) | 3-tier Low<5 Sens **0.818**, High>20 PPV **0.450** (23.1% Int.) | Matched Spec93 **0.589** (vs 0.58); Spec80 **0.761** (vs 0.79) | Comparator Gap |
| **External TrelAmp Discrepancy** | Derivation vs. External (74 feat.) | **2,985/3,287** (90.8%) neg; univ. AUROC 0.657→**0.357** | LogReg74 **0.3604** → LogReg70 **0.8559**; RF drop TrelAmp 0.8772 | Distribution Shift |
| **QRS & ST80 Subgroups** | External Notebook RF | Wide QRS (n=472) **0.7764** (PPV 0.269) | Narrow QRS **0.8815**; Non-contig ST80 **0.7252** (RO Sens 0.412) | Heterogeneous |

### Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity

![Figure 2 · Matched Single-Threshold vs. 3-Tier Operating Points & Subgroup Heterogeneity](./figures/fig2_layer2_thresholds_and_subgroups.png)

*Left: Separating matched single-threshold comparisons from the 2-threshold (3-tier) Low<5 rule-out shows that Notebook RF ties reported clinicians at Spec=0.93 (0.589 vs 0.58) and trails Philips DXL at Spec=0.80 (0.761 vs 0.79), whereas 70-feature HistGB outperforms both. Right: External Notebook RF discrimination declines in wide-QRS (>=120 ms, AUROC 0.776) and non-contiguous-ST80 ECGs (AUROC 0.725).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `python3 case_24/reproduce_audit.py` (`audit_metrics.json`) using `Derivation_dataset.csv` and `External_validation_dataset.csv`.

### 1. Executed Metrics (`case_24/reproduce_audit.py` → `audit_metrics.json`, `scikit-learn 1.7.0`)
- **Cohorts & Published `main.ipynb` Pipeline:** Derivation `n = 4,026` (`210` OMI, `5.22%`); External Validation `n = 3,287` (`209` OMI, `6.36%`). Internal Test (`n = 806`, split `99`): `AUROC = 0.910901`, `AUPRC = 0.5615`, Low `<5` `74.69%` (`Sens = 0.9048`, `NPV = 0.9934`), High `>20` `4.47%` (`Spec = 0.9777`, `PPV = 0.5278`). External Validation (`n = 3,287`): `AUROC = 0.867775` (95% CI `[0.8418, 0.8954]`; Rev. 1 Cloud Run reference `0.868708`), `AUPRC = 0.4653`, `Brier = 0.04473`.
- **2-Threshold (3-Tier) Triage vs. Matched Single-Threshold (External):** 3-tier: Low `<5` `2,307/3,287` (`70.19%`, `Sens = 0.8182`, `NPV = 0.9835`), Intermediate `5–20` `758/3,287` (`23.06%`, `71/209 = 33.97%` of OMIs), High `>20` `222/3,287` (`6.75%`, `Spec = 0.9604`, `PPV = 0.4505`). Matched single-threshold: `@Spec = 0.93` `Sens = 0.5885` (95% CI `[0.5190, 0.6596]`, descriptive bootstrap fraction `>0.58 = 0.595`); `@Spec = 0.80` `Sens = 0.7608` (95% CI `[0.7030, 0.8238]`, descriptive bootstrap fraction `>0.79 = 0.209`).
- **External Distribution/Sign Discrepancy & 70-Feature Models:** Adversarial Derivation-vs-External 5-fold RF `AUROC = 0.9921`; `TrelAmp < 0` in `2,985/3,287` external rows vs. `0/4,026` derivation rows (univariate AUROC `0.6574 → 0.3570`); median `Tamp/TampInfl1` `2.4088 → 0.8657`. Frozen-scaler L2 LogReg `0.3604` (74 feat.) → `0.8559` (70 unshifted feat.); dropping `TrelAmp` raises notebook RF to `0.8772`. 70-feature HistGB+isotonic `AUROC = 0.9051` (`@Spec93 = 0.6651`, `@Spec80 = 0.8325`); 300-tree RF+sigmoid `AUROC = 0.8944` (`@Spec93 = 0.6746`, `@Spec80 = 0.8230`); ST80-only LogReg `AUROC = 0.6591`.
- **Subgroups & Split Stability:** Narrow QRS (`<120 ms`, `n = 2,815`) `AUROC = 0.8815`, `PPV = 0.506` vs. Wide QRS (`>=120 ms`, `n = 472`) `AUROC = 0.7764`, `PPV = 0.269`. Contiguous ST80 proxy: flagged (`n = 1,066`) `AUROC = 0.8683`, rule-out `Sens = 0.949` vs. non-flagged (`n = 2,221`) `AUROC = 0.7252`, rule-out `Sens = 0.412`. 50-split multiverse: internal mean `0.8809 ± 0.0251` (split 99 at `84.0th` pctile), external mean `0.8680 ± 0.0060` (split 99 at `46.0th` pctile).
