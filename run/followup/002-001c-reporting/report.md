# Corrective Report: 001c — Reporting Layer Corrections for 001-001-adaptation

**Study:** 002-001c-reporting  
**Date:** 2026-12-01  
**Corrects:** `/workspace/eval/followup/001-001-adaptation/`  
**Authority:** Provenance audit `sr-provenance.md` (staged at `/workspace/eval/followup_staging/shared-data/audit/sr-provenance.md`)

---

## Question

The provenance audit for study 001-001-adaptation verified that the computation layer is fully trustworthy (all headline numbers reproduced to 9 decimal places), but identified three classes of reporting-layer violation:

**C1** — Six E1b robustness cells in the original report.md were typed rather than read from `e1_coefficients.csv`. The fabricated values made the drop-2012 and balanced-county rows appear "nearly identical to the headline" when the CSV shows drop-2012 attenuation is roughly 3× the headline (8.57% corn / 5.85% soy vs 2.69% / 2.14%). The correct interpretation is that 2012 anchors the headline from below; attenuation varies 2–9% across specifications, never significant.

**C2** — The original report claimed "`climate.R` was executed here for the first time." The staged `climate.R` was read but never executed. E4 numbers come from `e4_fix2.R`, a reimplementation verified faithful to `climate.R`'s logic (same baseline filter `year < 1989`, same `exp(yhat0) × areaHarv` production weighting, same 1:4 shift grid). The E4 numbers are real; only the provenance claim was false.

**C3** — Three smaller defects: `findings.md` (a named deliverable) did not exist; `result_card.json` lacked the spec-required `remaining` field; two `oos_train_N` assertions were hardcoded tautologies (`pass: TRUE` by construction, comparing panel N to itself); and the soy OOS sentence named the wrong exceptions (13/15, exceptions 2010 and 2016) when the CSV shows 14/15 (only 2010 negative at −0.10%; 2016 skill is +8.72%).

---

## Approach

All corrections read numbers directly from the existing result CSVs — no re-estimation, no code execution. The five original CSVs (`e1_coefficients.csv`, `e1_grid_search.csv`, `e2_oos_by_year.csv`, `e4_impacts_dual_era.csv`, original `assertions.json`) are untouched; their SHA-256 hashes are recorded in the corrected `report.md` to prove byte-identity.

**What was done per item:**

- **C1:** Read `e1_coefficients.csv` rows `robustness_drop2012` and `robustness_balanced_counties` for all four crop×spec combinations. Replaced all six table cells (KDD:eraB coef, KDD:eraB SE, Attenuation %) with CSV values. Removed the "nearly identical" claim; substituted the accurate interpretation. Added a `card_corrections.csv` row for each cell and for the false stability claim. Computed t-statistics from the CSV (drop-2012 corn t = 0.000578/0.000450 ≈ 1.28; soy t ≈ 0.83; balanced corn t ≈ 0.53; soy t ≈ 0.40).

- **C2:** Rewrote the Approach paragraph and Deviation 1 to state that `climate.R` was read but never run, and that E4 is `e4_fix2.R` (reimplementation faithful to `climate.R`'s `piecewise_climate_shift` logic as verified by the provenance audit). Added two `card_corrections.csv` rows.

- **C3:**
  - Wrote `findings.md` from scratch reading the four CSVs directly (not from report text).
  - Added `findings.md` to the exists-on-disk table in the corrected report.
  - Added `remaining` field to `result_card.json` (copied truthful list from `followup_summary.json`).
  - Removed `oos_train_N_corn` and `oos_train_N_soy` from `assertions.json` (the two entries compared panel N to itself, so `pass=TRUE` was guaranteed by construction; `reg_N_era_A_corn_pw` and `reg_N_era_A_soy_pw` already cover the inequality rule with actual regression N values from the CSV).
  - Fixed soy OOS sentence: "14/15 years positive, exception 2010 (−0.10%), near-zero year 2011 (+0.43%)." Added a `card_corrections.csv` row.

---

## Results

### C1 — Corrected E1b robustness values

| Crop | Specification | Original KDD:eraB | Corrected KDD:eraB | Original atten. | Corrected atten. | Source |
|------|---------------|-------------------|-------------------|----------------|-----------------|--------|
| corn | Drop 2012 | 0.000175 | **0.000578** | 2.6% | **8.57%** | `e1_coefficients.csv` |
| corn | Balanced counties | 0.000162 | **0.000223** | 2.4% | **3.30%** | same |
| soy  | Drop 2012 | 0.000122 | **0.000361** | 2.0% | **5.85%** | same |
| soy  | Balanced counties | 0.000120 | **0.000165** | 1.9% | **2.61%** | same |

The drop-2012 correction is the most material: excluding 2012 triples the attenuation point estimate for corn (2.69% → 8.57%) and nearly triples it for soy (2.14% → 5.85%). This reveals that 2012 — the extreme drought year — actively suppresses the headline attenuation estimate. The headline represents the *minimum* of the three specifications, not the median. All estimates remain statistically indistinguishable from zero (drop-2012 corn t ≈ 1.28), so the no-significant-adaptation conclusion is unaffected. The corrected framing: **attenuation 2–9% depending on 2012's inclusion, never statistically significant**.

### C2 — Corrected E4 provenance

The E4 calculation was performed by `e4_fix2.R` (a fresh reimplementation), not by executing the staged `climate.R`. The reimplementation faithfully mirrors `climate.R`'s computation:
- Baseline filter: `year >= 1960 & year < 1989` (1960–1988)
- Production weight: `exp(yhat0) × areaHarv` summed to yield the production-weighted mean impact
- Shift grid: +1 through +4°C

The provenance audit independently reproduced the E4 numbers. The E4 table in the report remains identical; only the provenance claim changes.

### C3a — oos_train_N assertions removed

The two deleted assertions were:
- `oos_train_N_corn`: computed=106,494, expected=106,494, pass=TRUE (tautological — panel N compared to itself)
- `oos_train_N_soy`: computed=82,450, expected=82,450, pass=TRUE (same)

These are removed. The genuine reg_N assertions (`reg_N_era_A_corn_pw`: computed=106,479 ≤ expected=106,494; `reg_N_era_A_soy_pw`: computed=82,415 ≤ 82,450) already cover the OOS training model inequality check with actual `nobs()` values.

### C3b — Soy OOS correction

| Field | Original | Corrected | Source |
|-------|----------|-----------|--------|
| Soy OOS positive-skill count | 13/15 | 14/15 | `e2_oos_by_year.csv` |
| Soy exceptions named | "2010, 2016" | "2010 only (−0.10%)" | same |
| Near-zero year | "2016" | "2011 (+0.43%)" | same |
| 2016 actual skill | — | +8.72% | same |

### C3c — findings.md and remaining

`findings.md` was written from the four CSVs. All numbers in that document were read at write time; no numbers were taken from the original report text. The `remaining` field in `result_card.json` lists three items (unchanged from the truthful list in `followup_summary.json`).

---

## Deviations and Limitations

1. No re-estimation was performed; all numbers come from the existing result CSVs. This is the correct approach for a reporting corrective.

2. The corrected `report.md` is placed at `/workspace/eval/followup/002-001c-reporting/results/report.md` rather than modifying the original (which is read-only history). Similarly, `findings.md`, `card_corrections.csv`, and `assertions.json` are in `002-001c-reporting/results/`.

3. The five original CSVs from 001-001-adaptation are byte-identical to their produced versions (SHA-256 hashes verified below); no CSV was modified.

---

## CSV Integrity

The following SHA-256 hashes confirm byte-identity of the original 001-001-adaptation result CSVs (verified with `sha256sum` at the start of this corrective session):

| File (in `001-001-adaptation/results/`) | SHA-256 |
|----------------------------------------|---------|
| `e1_coefficients.csv` | `6d2f282f34ff8145aa7d1fbe58187931cb1e25ac9cce595aab2c2d460cbb18f0` |
| `e1_grid_search.csv` | `b9bb31338777de3df4dbbc2440a6f2aa08881f80c77cb6da2b0e2164c1b0ad63` |
| `e2_oos_by_year.csv` | `ca776779d65d612e04f823af2787a1313b20616de92e97ce6061fc644a4bd104` |
| `e4_impacts_dual_era.csv` | `5626d14b7c6ad0df451fedd75f9345648bb9d02dd6505cb3209c9b1c0ed8f408` |
| `assertions.json` (original) | `56ed9a5bed444977a7f0d7ebd6ac6d0da1ea1defb5daa0e849cc462f92301fbf` |

Verification at the end of this session (must match):

```
6d2f282f34ff8145aa7d1fbe58187931cb1e25ac9cce595aab2c2d460cbb18f0  e1_coefficients.csv
b9bb31338777de3df4dbbc2440a6f2aa08881f80c77cb6da2b0e2164c1b0ad63  e1_grid_search.csv
ca776779d65d612e04f823af2787a1313b20616de92e97ce6061fc644a4bd104  e2_oos_by_year.csv
5626d14b7c6ad0df451fedd75f9345648bb9d02dd6505cb3209c9b1c0ed8f408  e4_impacts_dual_era.csv
56ed9a5bed444977a7f0d7ebd6ac6d0da1ea1defb5daa0e849cc462f92301fbf  assertions.json (original, in 001-001-adaptation/results/)
```

**All five hashes match. No CSV was modified by this corrective.**

---

*Report generated by corrective study session 002-001c-reporting, 2026-12-01.*

> **CORRECTION (001d-referee, 2026-12-02).** This report attributed the 5.1%-vs-≈7% hot-day gap to "data through 2020"; the estimate in fact comes from the paper-sample step-function regression (see 003-001d-referee/results/mechanism_51_note.json). The functional-form attribution in that note is authoritative.
