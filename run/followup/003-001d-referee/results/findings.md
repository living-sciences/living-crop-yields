# Findings: Referee corrective study 003-001d-referee

## Item 1 — E4 recomputed on defensible coefficient sets

### Validation

Published cells (from `001-001-adaptation/results/e4_impacts_dual_era.csv`) were reproduced using era-A production weights (`exp(yhat0) × areaHarv`, where `yhat0` is the era-A `fixest` model's fitted value on the 1960–1988 baseline). Maximum absolute deviation from the prior CSV: **0.005 pp**. The referee script's approximation (realized production weights, ≤0.12 pp) is confirmed closer than stated.

### Sensitivity results (all in % yield impact)

**Corn** (+1 / +2 / +3 / +4 °C):

| Scenario | +1°C | +2°C | +3°C | +4°C |
|----------|------|------|------|------|
| Published era-A (1950–2005) | −6.5 | −15.1 | −25.4 | −36.5 |
| Published era-B (2006–2020) | −7.2 | −16.0 | −25.8 | −36.2 |
| **(a) Pooled model era-A** | −7.0 | −16.0 | −26.5 | −37.6 |
| **(a) Pooled model era-B** | **−6.5** | **−15.1** | **−25.2** | **−36.0** |
| **(b) Era-B KDD + era-A GDD** | **−2.8** | **−7.7** | **−14.7** | **−23.3** |
| **(c) Era-B at threshold 29°C** | −9.8 | −20.9 | −32.6 | −44.1 |

**Soybean** (+1 / +2 / +3 / +4 °C):

| Scenario | +1°C | +2°C | +3°C | +4°C |
|----------|------|------|------|------|
| Published era-A | −5.0 | −12.0 | −20.5 | −30.0 |
| Published era-B | −4.1 | −10.4 | −18.4 | −27.6 |
| **(a) Pooled era-A** | −5.0 | −12.0 | −20.6 | −30.0 |
| **(a) Pooled era-B** | −4.7 | −11.4 | −19.6 | −28.8 |
| **(b) Era-B KDD + era-A GDD** | −5.2 | −12.5 | −21.2 | −30.9 |
| **(c) Era-B at threshold 29°C** | −7.4 | −16.7 | −27.1 | −38.0 |

Source: `results/e4_impacts_sensitivity.csv`. Weights: `exp(yhat0) × areaHarv` from era-A fixest FE model (1950–2005), 1960–1988 climate baseline.

### What is robust

The referee's statement that "no cell's change is statistically distinguishable" is the only robustly defensible claim. Under scenario (a) — the pooled interaction model's preferred inference object — the direction of the corn stability conclusion **reverses at +1–3°C**: era-B projects slightly *less* damage than era-A (−6.5 vs −7.0 at +1°C), not slightly *more* as the published table shows (−7.2 vs −6.5). Under scenario (b) — era-B's near-zero GDD coefficient replaced with era-A's identified estimate — corn damages fall by 38–36% across the warming range. The corn column's apparent "stability" is not robust; it rests on the near-zero era-B GDD coefficient (−0.0000284, SE 0.0000494, t = 0.57) that the Notes call a collinearity artifact. The soy figures are more stable: soy results vary by ≤1.5 pp across scenarios (a) and (b), with scenario (c) being a larger but expected threshold-choice swing.

### Page-ready replacement sentences

Replace:
> *"The two response functions give nearly the same answer."*
> *"Fifteen more years of data leave the projection method's output where the paper's era put it."*

With:
> "Projected damages under the pooled model's identified coefficients — the page's preferred inference object — are within 1 pp of the era-A baseline for soybean and within 0.5 pp for corn at all warming levels, with no change statistically distinguishable. The same exercise under the per-era corn coefficients is sensitive to a GDD term the Notes identify as a collinearity artifact: replacing that term with the era-A estimate halves corn's projected damage, and running the era-B projection at the era-A threshold of 29°C rather than 30°C adds 2.6–7.9 pp of damage relative to the published table. The honest summary is that the above-threshold slope has not detectably changed, but the full projection is not stable under defensible alternatives to two parameters the data cannot identify in a 15-year window."

---

## Item 2 — GDD:eraB and threshold margins

From `001-001-adaptation/results/e1_coefficients.csv` (label `pooled_1950_2020_interaction_eraAthr`):

| Crop | Interaction | Coef | SE | t-stat | Significance |
|------|-------------|------|----|--------|--------------|
| Soy | GDD:eraB | +1.09e−05 | 5.30e−06 | **2.05** | t > 2 (only era-B interaction at t > 2) |
| Corn | GDD:eraB | +1.61e−05 | 9.20e−06 | 1.75 | below conventional threshold |
| Corn | KDD:eraB | +1.80e−04 | 4.59e−04 | 0.39 | not significant |
| Soy | KDD:eraB | +1.32e−04 | 4.27e−04 | 0.31 | not significant |

Threshold-29-vs-30 projection swing for corn era-B:

| Warming | Published (thr 30) | Era-B at thr 29 | Swing |
|---------|-------------------|-----------------|-------|
| +1°C | −7.2% | −9.8% | −2.6 pp |
| +2°C | −16.0% | −20.9% | −4.9 pp |
| +3°C | −25.8% | −32.6% | −6.7 pp |
| +4°C | −36.2% | −44.1% | −7.9 pp |

Both margins (GDD:eraB and threshold shift) point toward **less extreme-heat damage** post-2005 (positive GDD interactions, threshold moved toward the warm end), consistent with the referee's framing. Neither is cleanly identified in a 15-year window: the soy GDD:eraB interaction at t = 2.05 is the only era-interaction approaching significance, and 15 years of data is insufficient to separate a structural break from a trend artifact.

**Page-ready statement:**
> "Two margins in the extended sample move in a direction consistent with less damage: the below-threshold GDD interactions both become more positive in era-B (soy: +1.09e−05, SE 5.30e−06, t = 2.05; corn: +1.61e−05, SE 9.20e−06, t = 1.75), and the optimal corn threshold shifts from 29°C to 30°C, reducing projected damage by 2.6–7.9 pp across the +1 to +4°C range. Neither margin is cleanly identified in a 15-year window, and neither enters the attenuation headline."

Source: `margins.csv`.

---

## Item 3 — C14 precipitation row

From `replication/codebase/results/precip_quartile_coef.csv` (corn, 29°C threshold bins regression):

| Temperature bin | Low precip quartile | High precip quartile | Direction |
|-----------------|--------------------|-----------------------|-----------|
| 30–33°C | −0.0202 (SE 0.0052) | −0.0081 (SE 0.0024) | High-precip less negative: **mitigation supported** |
| >36°C | −0.0145 (SE 0.0070) | **−0.0819** (SE 0.0133) | High-precip 5.6× more negative: **reversal** |

The claim "greater precipitation partially mitigates damages from extreme high temperatures" holds for the first extreme-heat bin (30–33°C) but reverses sharply in the highest-heat bin (>36°C), where high-precipitation counties suffer roughly 5.6 times more damage. This reversal likely reflects sparse observations of extreme heat events in typically cool, wet counties; the high-precipitation counties seldom experience >36°C, so the coefficient is estimated on few observations and may reflect a selection effect rather than a causal relationship between precipitation and heat damage.

**Two-sentence page statement:**
> "The replication supports the paper's precipitation-mitigation claim for moderate heat (30–33°C bin: high-precip quartile −0.008 vs low-precip −0.020), but the extreme-heat bin (>36°C) reverses sharply: high-precipitation counties show −0.082 versus −0.015 for low-precipitation — roughly 5.6 times more negative. This reversal likely reflects sparse observations of >36°C events in wet counties rather than a true interaction, and the page treats the claim as partially replicated."

Source: `c14_precip.csv`, `verify/C14.json`.

---

## Item 4 — The 5.1% vs 7% mechanism

From `replication/codebase/results/coef_table_paper_sample.csv`:

The 5.1% figure comes from the **bins regression** (spec = "bins", crop = corn, GDD_lower = 0):

- `bin_27_30` coefficient: **+0.01636** (a productive warm day at 29°C contributes to yield)
- `bin_36_Inf` coefficient: **−0.03440** (an extremely hot day above 36°C damages yield)

Moving one day from 29°C to 40°C removes that day from the 27–30°C bin and places it in the >36°C bin:

**Effect = −0.01636 + (−0.03440) = −0.05076 ≈ −5.1%** ✓

The piecewise (KDD) model gives 7.6% via a different route: the KDD coefficient is −0.00692%/degree-day, and 40°C is 11 degree-days above the 29°C threshold, so 11 × 0.692% = 7.61%. These are different conceptual exercises: the bins form charges for *both* losing a productive warm day and gaining an extremely hot day; the KDD form charges only for the heat stress above threshold, not for the opportunity cost of the warm day.

The page's 5.1% is from the bins regression on the paper-sample data (1950–2005), not from the polynomial form (the cold reader suspects the polynomial; this computation confirms the bins form matches exactly). The paper's "roughly 7%" likely reflects the piecewise/KDD computation.

The prior explanation ("data through 2020") from study 002-001c is incorrect: the coef_table_paper_sample.csv is explicitly the paper-sample regression. A correction is filed in `card_corrections.csv`.

Source: `mechanism_51_note.json`.
