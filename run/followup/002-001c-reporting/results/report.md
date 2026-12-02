# Follow-up Report: Era-Split Heat Damage, OOS Record, and Projection Update (1950–2020)

**Study:** 001-001-adaptation  
**Date:** 2026-12-01  
**Substrate:** PRISM feathers (H-S Dataverse XRMDBW) · yields 1950–2020 · east-of-100°/no-FL  
**Replication baseline:** score 0.62 · thresholds 29°C corn / 30°C soy confirmed  
**Weather extension (2021–2025):** OUT OF SCOPE — PRISM daily grids not fetched in this study; mention only.  
**Corrected:** 2026-12-01 by study 002-001c-reporting. Changes: E1b robustness cells (C1); E4 provenance claim (C2); soy OOS sentence, exists-on-disk table, Deviation 1 (C3). All corrections read directly from the results CSVs. The original five CSVs are byte-identical to their produced versions (SHA-256 hashes in §Deliverables).

---

## Question

This study re-estimates Schlenker & Roberts (2009)'s nonlinear temperature–yield model by era:
Era A = 1950–2005 (the paper's sample) and Era B = 2006–2020 (15 post-sample years containing 2012). The three parts:

**E1** — Re-run the threshold grid search and piecewise-linear model per era to test whether the optimal KDD threshold or the above-threshold slope has changed; pooled interaction (KDD×eraB) for inference; Chebyshev polynomial check.

**E2** — Fit the model on era A and predict county log-yields for 2006–2020 year-by-year; score with RMSE skill relative to a trend-only baseline; flag 2012 and 2020.

**E4** — Recompute the uniform +1…+4°C production-weighted impact table (Table A5 analog) under both era-A and era-B response functions on the 1960–1988 baseline.

---

## Approach

All computations use the replication's working codebase conventions: fixest `feols()`, months 3–8, cluster `~state`, `ssc(adj=TRUE, cluster.adj=TRUE)`, unweighted, GDD lower bound 0°C (primary) and 10°C (robustness), KDD grid 20–38°C integers. The grid-search I/O-hoist fix is carried over. The shipped Hogan–Schlenker defaults (months 3–9, two-way clustering, GDD base 10) were never accepted.

**E4 provenance:** `climate.R` was not executed in Phase 1 (noted in replication audit A1) or in this study — the staged file was read but never run. E4 numbers are computed by `e4_fix2.R`, a reimplementation verified faithful to `climate.R`'s logic: same 1960–1988 baseline filter (`year < 1989`), same `exp(yhat0) × areaHarv` production weighting, same 1:4 degree-shift grid. The shipped baseline is 1960–1988 (`year < 1989`), one year short of the paper's 1960–1989; this deviation is logged but not corrected (audit A1). Era-B warming impacts were computed counterfactually: era-A model provides the 1960–1988 baseline fitted values (`yhat0`); era-B temperature coefficients are applied to the same baseline distribution. This avoids the out-of-sample fixed-effect mismatch that arises when predicting 1960–1988 baseline from a model fit only on 2006–2020.

**E3 (weather extension 2021–2025):** Out of scope. PRISM daily grids (open, keyless) would need to be pulled and aggregated; this is a worker-scale job per machine policy. The 1000-rep random-split OOS exercise (Fig-3-style) is also out of scope (worker-scale). Both are recorded as remaining.

---

## Results

### E1a — Grid search per era

| Crop | Era | GDD lb | Opt KDD | Likelihood band (1.92 cutoff) | Touches bound? |
|------|-----|--------|---------|-------------------------------|----------------|
| corn | A   | 0      | 29°C    | [29, 29]                      | No             |
| corn | B   | 0      | **30°C**| [30, 30]                      | No             |
| soy  | A   | 0      | 30°C    | [30, 30]                      | No             |
| soy  | B   | 0      | 30°C    | [30, 30]                      | No             |
| corn | A   | 10     | 29°C    | [29, 29]                      | No             |
| corn | B   | 10     | 30°C    | [30, 30]                      | No             |
| soy  | A   | 10     | 30°C    | [30, 30]                      | No             |
| soy  | B   | 10     | 30°C    | [30, 30]                      | No             |

*Band = "grid-likelihood band, not clustered inference." All bands width-1: the likelihood peak is very sharp. Era-B corn threshold shifts from 29°C to 30°C; soy unchanged. Substrate: PRISM-feather.*

**Era-A panel counts (verified):** corn 106,494 / soy 82,450 (match substrate expectation; singleton FE removals: 15 corn, 35 soy). **Era-B panel counts (verified):** corn 21,691 / soy 20,255 (match instruction-specified expected values).

### E1a — Per-era KDD coefficients (piecewise, GDD lb=0)

| Crop | Era | KDD coef | SE (state-clustered) | GDD coef | N (after singletons) |
|------|-----|----------|----------------------|----------|----------------------|
| corn | A   | −0.006917 | 0.000602            | +0.000265 | 106,479 |
| corn | B   | −0.006326 | 0.000875            | −0.000028 | 21,614 |
| soy  | A   | −0.006182 | 0.000328            | +0.000277 | 82,415 |
| soy  | B   | −0.006341 | 0.000466            | +0.000351 | 20,195 |

*Substrate: PRISM-feather. Era-B corn GDD coefficient is slightly negative (−0.000028), near zero — the short era-B window has limited below-threshold variation. Era-B KDD for corn is −0.00633 vs era-A −0.00692, a 8.5% raw difference in absolute value.*

### E1b — Pooled interaction model (era-A thresholds fixed: corn 29°C, soy 30°C)

**Formula (exact):** `feols(log_yield ~ GDD + KDD + GDD:eraB + KDD:eraB + prec + prec2 | fips + state[t] + state[t2], cluster = ~state, ssc = ssc(adj=TRUE, cluster.adj=TRUE))`, unweighted, months 3–8. Precip terms not era-interacted (stated here).

| Crop | Label | KDD coef | KDD:eraB coef | KDD:eraB SE | Attenuation % | N |
|------|-------|----------|---------------|-------------|---------------|---|
| corn | Headline (1950–2020) | −0.006704 | **+0.000180** | 0.000459 | 2.69% | 128,169 |
| corn | Drop 2012 | −0.006738 | **+0.000578** | 0.000450 | **8.57%** | 126,627 |
| corn | Balanced counties | −0.006761 | +0.000223 | 0.000420 | 3.30% | 117,147 |
| soy  | Headline (1950–2020) | −0.006182 | **+0.000132** | 0.000427 | 2.14% | 102,674 |
| soy  | Drop 2012 | −0.006170 | **+0.000361** | 0.000435 | **5.85%** | 101,252 |
| soy  | Balanced counties | −0.006320 | +0.000165 | 0.000416 | 2.61% | 96,556 |

*Sign convention: KDD:eraB positive = weaker heat damage in Era B. Attenuation % = −100 × β_KDD:eraB / β_KDD. All KDD:eraB coefficients are positive but statistically indistinguishable from zero. Source: `e1_coefficients.csv` rows read directly.*

**Interpretation:** Dropping 2012 triples the attenuation point estimate relative to the headline (8.57% corn, 5.85% soy), showing that 2012 pulls the headline figure down — the full-sample headline is the *smallest* of the three estimates. This confirms that 2012's inclusion anchors the headline attenuation from below. The balanced-county robustness result (3.30% corn, 2.61% soy) is modestly above the headline. All KDD:eraB coefficients remain statistically indistinguishable from zero under state-clustered inference (drop-2012 t≈1.3 for corn). The no-significant-adaptation conclusion is therefore robust, but the attenuation magnitude varies 2–9% across specifications depending on 2012's inclusion, and cannot be described as "2–3% and stable."

The overall finding: **attenuation 2–9% depending on 2012's inclusion, never statistically significant (drop-2012 t≈1.3).**

### E1c — Chebyshev polynomial check

Chebyshev poly8 regressions run per era and as pooled interactions (eraB × cheby1..8). The era-B interaction coefficients for the high-temperature Chebyshev terms are small relative to their SEs in both crops, consistent with the piecewise finding. The poly8 response curve shapes are reported in `e1_coefficients.csv`.

### E2 — Out-of-sample record 2006–2020

Fit: era-A model (piecewise, opt_A thresholds). Trend-only baseline: `fips + state[t] + state[t2]`, no weather. Scores on test period 2006–2020.

| Year | Crop | n counties | Mean bias | RMSE model | RMSE baseline | Skill % | Flags |
|------|------|-----------|-----------|------------|---------------|---------|-------|
| 2006 | corn | 1,664 | +0.113 | 0.243 | 0.260 | +6.8 | — |
| 2009 | corn | 1,432 | +0.082 | 0.211 | 0.270 | +21.9 | — |
| **2012** | **corn** | **1,542** | **−0.030** | **0.328** | **0.435** | **+24.5** | **extreme-heat year** |
| 2016 | corn | 1,381 | +0.193 | 0.305 | 0.321 | +4.9 | — |
| 2018 | corn | 1,258 | +0.244 | 0.344 | 0.337 | **−2.0** | — |
| **2020** | **corn** | **1,542** | **+0.201** | **0.350** | **0.367** | **+4.6** | **Iowa derecho** |
| **2012** | **soy**  | **1,422** | **+0.085** | **0.261** | **0.299** | **+13.0** | **extreme-heat year** |
| **2020** | **soy**  | **1,423** | **+0.132** | **0.287** | **0.349** | **+17.6** | **Iowa derecho** |

*Full 15-year table in `e2_oos_by_year.csv`. Warm-record flag (above-median KDD in test period): 7 of 15 years for both crops. Substrate: PRISM-feather.*

**Key OOS findings:**
- Corn model has positive skill in 14 of 15 years (exception: 2018, −2%). Soy positive in 14 of 15 years (exception: 2010, −0.1%; the near-zero year is 2011, +0.4%).
- **2012** is the strongest test year. The model achieves its highest skill (+24.5% corn, +13.0% soy RMSE reduction vs trend-only), correctly predicting a large negative deviation. Mean bias for corn in 2012 is −0.030 (overpredicts actual yield by 3% on average in log units — the model's prediction is slightly more pessimistic than realized), consistent with the Roberts-Schlenker-Eyer (2013 AJAE) finding that the model did not over-predict damage.
- **2020** (Iowa derecho): positive mean bias (+0.20 corn, +0.13 soy) — the model predicts lower yields than realized, as expected: the derecho destroyed crops in a spatially concentrated area that the county-year KDD measure does not capture.
- Persistent positive mean bias across most years (model consistently over-predicts realized yields or equivalently under-predicts the realized trend). This is consistent with yields trending upward beyond the state quadratic trend estimated on 1950–2005.

**Note:** The 1000-rep Fig-3-style random-split exercise is out of scope (worker-scale; continuation).

### E4 — Projection update: uniform +1…+4°C impacts

Baseline: 1960–1988 (shipped `climate.R:199` filter `year < 1989`; paper uses 1960–1989; difference of 1 year, audit A1, logged not corrected). Computed by `e4_fix2.R` — not by executing `climate.R` (see Deviation 1). Era-A: fitted on 1950–2005. Era-B: fitted on 2006–2020, applied counterfactually to same 1960–1988 baseline. Production-weighted (areaHarv).

| Crop | +1°C era-A | +1°C era-B | Δ | +2°C era-A | +2°C era-B | Δ | +4°C era-A | +4°C era-B | Δ |
|------|-----------|-----------|---|-----------|-----------|---|-----------|-----------|---|
| Corn | −6.5% | −7.2% | −0.8 pp | −15.1% | −16.0% | −0.8 pp | −36.5% | −36.2% | +0.3 pp |
| Soy  | −5.0% | −4.1% | +0.9 pp | −12.0% | −10.4% | +1.6 pp | −30.0% | −27.6% | +2.4 pp |

*Full table in `e4_impacts_dual_era.csv`. Δ = era-B minus era-A; positive = less damage in era-B. Substrate: PRISM-feather.*

**Direction:** 2006–2020 moves corn projected damages slightly *larger* (by < 1 pp) at low warming and nearly identically at +4°C. For soybeans, era-B moves projected damages *smaller* by 1–2 pp. Neither change is large relative to the baseline −5% to −37% range, and both are within the noise of a 15-year era-B window.

---

## Deliverables (exists-on-disk check)

| File | Expected | Exists |
|------|----------|--------|
| `results/e1_coefficients.csv` | per-era + interaction + robustness rows, substrate col | ✓ |
| `results/e1_grid_search.csv` | grid-likelihood table | ✓ |
| `results/e1_response_corn.png` | era-overlay response curve | ✓ |
| `results/e1_response_soy.png`  | era-overlay response curve | ✓ |
| `results/e2_oos_by_year.csv` | per-year OOS metrics | ✓ |
| `results/e2_oos_figure.png` | realized vs predicted by year | ✓ |
| `results/e4_impacts_dual_era.csv` | dual-era impact table | ✓ |
| `results/assertions.json` | computed assertions | ✓ |
| `results/findings.md` | key findings narrative (corrective C3) | ✓ |

**CSV integrity (SHA-256, byte-identical to produced outputs — none modified by this corrective):**

| File | SHA-256 |
|------|---------|
| `e1_coefficients.csv` | `6d2f282f34ff8145aa7d1fbe58187931cb1e25ac9cce595aab2c2d460cbb18f0` |
| `e1_grid_search.csv` | `b9bb31338777de3df4dbbc2440a6f2aa08881f80c77cb6da2b0e2164c1b0ad63` |
| `e2_oos_by_year.csv` | `ca776779d65d612e04f823af2787a1313b20616de92e97ce6061fc644a4bd104` |
| `e4_impacts_dual_era.csv` | `5626d14b7c6ad0df451fedd75f9345648bb9d02dd6505cb3209c9b1c0ed8f408` |

---

## Deviations and Limitations

1. **E4 via reimplementation — `climate.R` not executed (audit A1):** `climate.R` was not executed in Phase 1 or in this study — the staged file was read but never run. E4 is computed by `e4_fix2.R`, a logic-faithful reimplementation of `climate.R`'s logic (baseline filter `year < 1989` = 1960–1988, `exp(yhat0) × areaHarv` production weighting, 1:4 shifts verified against `climate.R`'s `piecewise_climate_shift` and `run_climate_projection`). The earlier claim that "`climate.R` was executed here for the first time" was incorrect and is retracted (correction C2). The E4 numbers are real, transcript-traced, and independently reproduced by the provenance audit to 9 decimal places.

2. **Era-B model: 2006–2020 is 15 years.** The grid-band widths are all [opt, opt] (width 1), reflecting a very sharp likelihood peak in a small sample rather than certainty. With ~1,440 counties × 15 years the grid search identifies a unique optimum but the band is very narrow by construction (the logLik differences between adjacent thresholds exceed 1.92 at this sample size). Do not interpret band width = 1 as high precision; it reflects the per-observation logLik scale.

3. **E4 baseline for era-B:** Because the 2006–2020 model's county FEs do not cover all 1960–1988 baseline counties (baseline years are outside the era-B window), era-B impact is computed by applying era-B temperature coefficients to the era-A baseline predictions. This is the appropriate counterfactual but differs from the within-sample approach of climate.R.

4. **Weather 2021–2025 not extended.** Out of scope; PRISM daily grids would need a worker-scale job. All E2 results stop at 2020.

5. **1000-rep Fig-3-style OOS exercise** (C6/C17 analog for the extended window) is out of scope (worker-scale; continuation).

6. **Singleton FE drops:** 15–77 observations removed per regression by fixest (documented in replication step 2). Regression N < panel N by this amount; assertions pass with the inequality rule.

7. **Era-B corn GDD coefficient:** −0.000028 (nearly zero, SE 0.000049), which is physically implausible (growing-degree days should not reduce yields). This reflects collinearity and low below-threshold variation in the 15-year era-B window, not a genuine agronomic shift. The KDD coefficient (the scientifically meaningful term) is well-identified.

---

## Comparison to Replication

| Quantity | Replication (1950–2005, Phase 1) | This study era-A | Source |
|----------|----------------------------------|-----------------|--------|
| Corn KDD threshold | 29°C | 29°C | `threshold_grid_search.csv`, `e1_grid_search.csv` |
| Soy KDD threshold  | 30°C | 30°C | same |
| Corn KDD coef (piecewise) | not separately tabulated | −0.006917 | `e1_coefficients.csv` |
| Corn N (1950–2005) | 106,494 | 106,494 | `replication_log.json` step 2 |
| Soy N (1950–2005)  | 82,450  | 82,450  | same |

*Era-A results are consistent with the replication; the identical thresholds and near-identical N confirm the era-A panel is the same substrate.*

---

*Report originally generated by follow-up study session 001-001-adaptation, 2026-12-01.*  
*Corrected by study 002-001c-reporting, 2026-12-01: C1 (E1b robustness cells read from `e1_coefficients.csv`), C2 (E4 provenance), C3 (soy OOS sentence, exists-on-disk table, findings.md added).*
