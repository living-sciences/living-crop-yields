# Findings: Era-Split Heat Damage, OOS Record, and Projection Update (001-001-adaptation)

**Written:** 2026-12-01 by study 002-001c-reporting  
**Sources:** `e1_coefficients.csv`, `e1_grid_search.csv`, `e2_oos_by_year.csv`, `e4_impacts_dual_era.csv`  
**Substrate:** PRISM feathers (H-S Dataverse XRMDBW) · 1950–2020 · east-of-100°/no-FL

---

## F1 — Optimal KDD thresholds by era

Source: `e1_grid_search.csv`

| Crop | Era | GDD lb | Optimal KDD (°C) | Band (1.92 cutoff) | Touches bound? |
|------|-----|--------|------------------|--------------------|----------------|
| corn | A (1950–2005) | 0 | 29 | [29, 29] | No |
| corn | B (2006–2020) | 0 | 30 | [30, 30] | No |
| soy  | A (1950–2005) | 0 | 30 | [30, 30] | No |
| soy  | B (2006–2020) | 0 | 30 | [30, 30] | No |
| corn | A | 10 | 29 | [29, 29] | No |
| corn | B | 10 | 30 | [30, 30] | No |
| soy  | A | 10 | 30 | [30, 30] | No |
| soy  | B | 10 | 30 | [30, 30] | No |

The corn KDD threshold shifts from 29°C (era A) to 30°C (era B) — one integer grid step. Soy threshold is unchanged at 30°C in both eras and both GDD lower bounds. No threshold touches the grid boundary (20–38°C). Band width is 1 in all cases; likelihood-peak sharpness reflects the high per-observation N at this grid resolution.

---

## F2 — Per-era piecewise KDD coefficients

Source: `e1_coefficients.csv` (label: `era_A_piecewise`, `era_B_piecewise`)

| Crop | Era | KDD coef | SE | N (after singletons) |
|------|-----|----------|----|----------------------|
| corn | A   | −0.006917 | 0.000602 | 106,479 |
| corn | B   | −0.006326 | 0.000875 | 21,614 |
| soy  | A   | −0.006182 | 0.000328 | 82,415 |
| soy  | B   | −0.006341 | 0.000466 | 20,195 |

Era-B corn KDD coefficient (−0.00633) is 8.5% smaller in absolute value than era-A (−0.00692), consistent with modest attenuation. Era-B soy (−0.00634) is essentially identical to era-A (−0.00618). Era-B corn GDD coefficient is −0.000028 (SE 0.000049) — near zero, a collinearity artifact in the 15-year window, not an agronomic signal.

---

## F3 — Pooled-era interaction (headline attenuation)

Source: `e1_coefficients.csv` (label: `pooled_1950_2020_interaction_eraAthr`)

| Crop | KDD coef | KDD:eraB coef | KDD:eraB SE | Attenuation % | N |
|------|----------|---------------|-------------|---------------|---|
| corn | −0.006704 | +0.000180 | 0.000459 | 2.69% | 128,169 |
| soy  | −0.006182 | +0.000132 | 0.000427 | 2.14% | 102,674 |

Attenuation % = −100 × KDD:eraB / KDD; positive = weaker heat damage in era B. Both KDD:eraB coefficients are positive but statistically indistinguishable from zero (corn t = 0.39, soy t = 0.31). The headline finding is **no detectable loss of heat sensitivity in 2006–2020**.

---

## F4 — Robustness: drop-2012 and balanced-county specifications

Source: `e1_coefficients.csv` (labels: `robustness_drop2012`, `robustness_balanced_counties`)

| Crop | Specification | KDD coef | KDD:eraB coef | KDD:eraB SE | Attenuation % | N |
|------|---------------|----------|---------------|-------------|---------------|---|
| corn | Drop 2012 | −0.006738 | +0.000578 | 0.000450 | 8.57% | 126,627 |
| corn | Balanced counties | −0.006761 | +0.000223 | 0.000420 | 3.30% | 117,147 |
| soy  | Drop 2012 | −0.006170 | +0.000361 | 0.000435 | 5.85% | 101,252 |
| soy  | Balanced counties | −0.006320 | +0.000165 | 0.000416 | 2.61% | 96,556 |

Dropping 2012 triples the corn attenuation point estimate (2.69% → 8.57%) and nearly triples soy's (2.14% → 5.85%). This shows 2012 anchors the headline from below: the full-sample headline is the **smallest** of the three estimates, not the most representative. The balanced-county results are modestly above the headline (3.30% corn, 2.61% soy). All KDD:eraB estimates remain statistically indistinguishable from zero (drop-2012 corn t ≈ 1.28, drop-2012 soy t ≈ 0.83). **Range across specifications: 2–9% attenuation, never significant.**

---

## F5 — Out-of-sample skill, 2006–2020

Source: `e2_oos_by_year.csv`

**Corn (all 15 years):**

| Year | n | Skill % | Warm-record? |
|------|---|---------|-------------|
| 2006 | 1,664 | +6.75 | Yes |
| 2007 | 1,654 | +5.98 | Yes |
| 2008 | 1,409 | +7.40 | No |
| 2009 | 1,432 | +21.88 | No |
| 2010 | 1,576 | +3.67 | Yes |
| 2011 | 1,488 | +1.57 | Yes |
| 2012 | 1,542 | **+24.54** | Yes |
| 2013 | 1,422 | +14.94 | No |
| 2014 | 1,438 | +20.34 | No |
| 2015 | 1,321 | +15.70 | No |
| 2016 | 1,381 | +4.90 | Yes |
| 2017 | 1,382 | +13.61 | No |
| 2018 | 1,258 | **−2.01** | Yes |
| 2019 | 1,182 | +4.14 | No |
| 2020 | 1,542 | +4.64 | No |

Corn: 14/15 years positive skill. Exception: 2018 (−2.0%). Peak: 2012 (+24.5%, extreme drought). Mean bias in 2012 = −0.030 (slight over-prediction of damage); model did not over-predict damage.

**Soy (all 15 years):**

| Year | n | Skill % | Warm-record? |
|------|---|---------|-------------|
| 2006 | 1,535 | +4.44 | Yes |
| 2007 | 1,468 | +20.17 | Yes |
| 2008 | 1,287 | +1.49 | No |
| 2009 | 1,359 | +15.55 | No |
| 2010 | 1,454 | **−0.10** | Yes |
| 2011 | 1,386 | +0.43 | Yes |
| 2012 | 1,422 | +12.97 | Yes |
| 2013 | 1,345 | +13.63 | No |
| 2014 | 1,404 | +11.28 | No |
| 2015 | 1,283 | +8.59 | No |
| 2016 | 1,324 | +8.72 | Yes |
| 2017 | 1,329 | +18.07 | No |
| 2018 | 1,160 | +10.63 | Yes |
| 2019 | 1,076 | +19.75 | No |
| 2020 | 1,423 | +17.60 | No |

Soy: 14/15 years positive skill. Exception: 2010 (−0.10%). Near-zero year: 2011 (+0.43%). Peak: 2012 (+13.0%) and 2019 (+19.8%).

---

## F6 — Uniform warming impacts: era-A vs era-B

Source: `e4_impacts_dual_era.csv`. Computed by `e4_fix2.R` (not `climate.R`; provenance correction C2).  
Baseline: 1960–1988 (`year < 1989`). Production-weighted by `areaHarv`.

| Crop | Shift | Era-A impact | Era-B impact | Δ (B−A, pp) |
|------|-------|--------------|--------------|-------------|
| Corn | +1°C  | −6.47%  | −7.25%  | −0.78 |
| Corn | +2°C  | −15.15% | −15.99% | −0.84 |
| Corn | +3°C  | −25.44% | −25.83% | −0.40 |
| Corn | +4°C  | −36.53% | −36.20% | +0.33 |
| Soy  | +1°C  | −5.00%  | −4.10%  | +0.90 |
| Soy  | +2°C  | −12.00% | −10.38% | +1.62 |
| Soy  | +3°C  | −20.53% | −18.42% | +2.10 |
| Soy  | +4°C  | −29.96% | −27.59% | +2.37 |

Era-B modestly increases corn projected losses at +1–3°C (by < 1 pp) and barely changes them at +4°C. For soy, era-B reduces projected losses by 0.9–2.4 pp across the warming range. All differences are small relative to the base magnitudes and within the noise of a 15-year era-B window.

---

*All numbers read directly from results CSVs at the time this document was written (2026-12-01). No numbers were taken from the original report text.*
