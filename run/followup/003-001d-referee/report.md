# Report: Referee corrective study 003-001d-referee

## Question

Two referee reports flagged that the adaptation page's E4 projection table rests critically on a corn GDD coefficient the Notes themselves disavow as a collinearity artifact. This study (a) recomputes E4 under defensible alternative coefficient sets and validates the published cells; (b) tabulates the below-threshold era interactions and threshold-lever swing; (c) adds the omitted C14 precipitation-mitigation row; and (d) identifies which specification yields the 5.1% corn damage figure and reconciles it with the 7.6% cold-reader arithmetic.

## Approach

**Reused from prior work:**
- Era-A and era-B per-era piecewise coefficients, pooled interaction model coefficients, and grid search results: `001-001-adaptation/results/e1_coefficients.csv`
- Published E4 dual-era impacts: `001-001-adaptation/results/e4_impacts_dual_era.csv`
- Precipitation quartile coefficients: `replication/codebase/results/precip_quartile_coef.csv`
- Paper-sample regression coefficients: `replication/codebase/results/coef_table_paper_sample.csv`
- C14 verdict: `verify/C14.json`

**New computation:**
- Adapted `001-001-adaptation/workspace/scripts/e4_fix2.R` → `workspace/scripts/e4_sensitivity.R` to compute six scenarios: published era-A, published era-B, (a) pooled model era-A, (a) pooled model era-B, (b) era-B KDD + era-A GDD, (c) era-B at threshold 29. Used production weights (`exp(yhat0) × areaHarv`) from an era-A `fixest` FE model, 1960–1988 climate baseline (same design as the original production E4). Data: PRISM feather, same path as prior studies.
- Items 2–4 derived analytically from existing CSVs (Python); no new regressions needed.

## Results

### Item 1 — Validation and sensitivity

Validation: published cells reproduced to max 0.005 pp using production weights (prior study used approximated realized weights, ≤0.12 pp; production weights are tighter). The coefficients from the fixest models match `e1_coefficients.csv` exactly.

**Key sensitivity findings for corn:**

| Scenario | +1°C | +2°C | +3°C | +4°C | Interpretation |
|----------|------|------|------|------|---------------|
| Published era-B | −7.2% | −16.0% | −25.8% | −36.2% | Baseline for comparison |
| (a) Pooled era-B | −6.5% | −15.1% | −25.2% | −36.0% | **Direction reverses vs published**: era-B less damaging than era-A by 0.5–1.5 pp |
| (b) Era-B KDD + era-A GDD | −2.8% | −7.7% | −14.7% | −23.3% | **Halved or more**: artifact GDD coef drove apparent stability |
| (c) Era-B at thr 29°C | −9.8% | −20.9% | −32.6% | −44.1% | +2.6 to +7.9 pp MORE damage (threshold lever is the single largest source of variation) |

Soybean results are more robust: scenarios (a) and (b) differ from published era-B by ≤1.5 pp; scenario (c) swings 3.3–10.4 pp toward more damage.

**What is robust:** The only defensible claim is "no cell's change is statistically distinguishable." The direction (more vs. less damage in era-B) is not robust for corn; the magnitude is not robust for corn; the soybean figures are more stable. The 2012 sign correction (see card_corrections row C4d) holds regardless: mean_bias_pw (realized − predicted) for corn 2012 = −0.030, confirming the model overpredicted yields (understated damage), not underpredicted.

### Item 2 — GDD:eraB and threshold margins

Pooled interaction model (label `pooled_1950_2020_interaction_eraAthr` in `e1_coefficients.csv`):

- Soy GDD:eraB: +1.09e−05 (SE 5.30e−06, t = 2.05) — the only era interaction at t > 2
- Corn GDD:eraB: +1.61e−05 (SE 9.20e−06, t = 1.75)
- Corn KDD:eraB: +1.80e−04 (SE 4.59e−04, t = 0.39) — not significant
- Soy KDD:eraB: +1.32e−04 (SE 4.27e−04, t = 0.31) — not significant

Threshold-29-vs-30 swing for corn era-B: +2.6 pp (at +1°C) to +7.9 pp (at +4°C) more damage under threshold 29 vs. the native threshold 30. The page's Notes correctly note "a one-degree change inside the search grid" but understate the projection consequence: 7.9 pp at +4°C is larger than any cell-to-cell change in the published dual-era table.

### Item 3 — C14 precipitation (omitted from page)

From `replication/codebase/results/precip_quartile_coef.csv` and `verify/C14.json`:

- 30–33°C bin: low-precip quartile −0.0202, high-precip −0.0081 (high-precip 2.5× less negative → supports mitigation)
- >36°C bin: low-precip −0.0145, high-precip −0.0819 (high-precip 5.6× more negative → reversal)

The replication verdict is "partial" (C14.json). The claim holds for mild extreme heat but reverses for the most extreme temperatures. This was absent from the page entirely, despite the page reporting smaller discrepancies.

### Item 4 — 5.1% vs 7% mechanism

From `replication/codebase/results/coef_table_paper_sample.csv` (spec = "bins", crop = corn, GDD_lower = 0):

- `bin_27_30` = +0.01636 (a productive warm day at 27–30°C)
- `bin_36_Inf` = −0.03440 (an extremely hot day above 36°C)

Moving one day from 29°C to 40°C removes it from `bin_27_30` and adds it to `bin_36_Inf`:

**−0.01636 + (−0.03440) = −0.0508 ≈ −5.1%**

This is the **bins form**, not the polynomial. The cold reader's 7.6% uses the KDD piecewise coefficient (−0.00692%/dd × 11 dd = 7.61%), which charges only for heat stress above 29°C, not for the opportunity cost of the warm productive day. The two calculations are conceptually different and not in conflict; the page should state which specification produces the 5.1% figure.

The prior explanation ("data through 2020") is factually wrong: `coef_table_paper_sample.csv` is the 1950–2005 paper-sample regression. See `card_corrections.csv` row C4a.

## Deviations and limitations

1. **R arrow installation required:** The original e4_fix2.R uses `arrow::read_ipc_file`; the package was not installed in the container. Installed to `~/R/library` and run successfully.

2. **Scenario (c) interpretation:** The referee's threshold scenario (c) applies era-B coefficients to threshold-29 climate variables. Era-B coefficients were estimated at threshold 30, so this is a cross-threshold application, not a re-estimated model. This is the referee's intended "cancellation probe" and the most transparent way to show the threshold lever.

3. **14 corn / 21 soy NAs in baseline:** 14 (corn) and 21 (soy) county-years in 1960–1988 have missing era-A model predictions. These were dropped with `na.rm=TRUE`, matching the production script behavior.

4. **2012 sign correction (C4d):** The correct framing is that corn 2012 mean log-yield residual (realized − predicted) = −0.030, meaning the model overpredicted yields (predicted higher than realized), i.e., it slightly understated the magnitude of 2012 damage. The page as written says "predictions land slightly below realized yields" which is the opposite sign.
