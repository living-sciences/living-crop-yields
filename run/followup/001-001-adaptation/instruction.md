# Living update: has the nonlinear heat damage changed? Era-split, out-of-sample record, and projection update (1950–2020)

The paper's central claim is a sharp nonlinear yield–temperature response (thresholds
29°C corn / 30°C soybeans) with "limited historical adaptation". Twenty more years of
data exist. This study re-estimates the response by era, scores the paper's
out-of-sample record, and recomputes the uniform-warming projections under both eras'
response functions — all on the staged lab-substrate panels (PRISM feathers through
2020; NASS yields staged through 2025 but estimation here ends at the weather panel's
end). The 2021–2025 weather extension is a separate staged step and is OUT of this
study's scope; say so in the report rather than improvising.

Read first: `shared-data/recency/recency-research.md`; `operator_notes.md` (run root)
(substrate banding rules; explicit paper args override the shipped Hogan–Schlenker
defaults — paper months 3–8, the paper's clustering and trends, piecewise lower bound
0°C); `report/replication_report.md` (score 0.62; response functions replicate;
C14's extreme-bin behavior is a known caveat).

Substrate (verified on disk 2026-12-01): `shared-data/data/hogan-schlenker-dataverse-XRMDBW/prism/weather_{corn,soy}.feather`
(1950–2020; months 1 and 3–10 present — filter months 3–8; integer-°C dday/time
ladders −5..40°C) and `shared-data/data/hogan-schlenker-dataverse-XRMDBW/yields/yieldData.feather`
(corn+soy, 1950–2020, east-of-100°/no-FL already applied). Era panel counts to assert
against: corn 106,494 (1950–2005) / 21,691 (2006–2020); soy 82,450 / 20,255.

Framing rules (binding): every era contrast is within-substrate (feathers + the
verified port), never substrate-vs-print; a threshold or slope estimate carries its
grid/CI construction beside it; an out-of-sample statistic names its fit window and
test window in the same table row; a check outside tolerance is reported failed;
numbers, never adaptation-verdict adjectives, in CSVs; `remaining` truthful.

## Items

1. **E1 era-split response functions (headline).** Corn and soybeans, counties east of
   the 100th meridian as in the paper. Eras: A = 1950–2005 (the paper's), B =
   2006–2020 (15 years with 2012 inside — stated, and handled by the labelled
   robustness rows in (b)). (a) Re-fit the paper's piecewise-linear degree-day model
   per era with the replication's threshold grid search (integer °C grid 20–38, lower
   bound 0°C primary and 10°C robustness, grid-search I/O-hoist fix carried over);
   report the era-A and era-B optimal thresholds with the grid-likelihood band: all
   integer thresholds whose logLik is within 1.92 of that era's maximum, reported as a
   min–max range labelled "grid-likelihood band, not clustered inference", plus a
   computed flag when the band touches a grid bound. (b) Pooled
   1950–2020 piecewise model with GDD and KDD fixed at the era-A optimal thresholds,
   both interacted with an era-B dummy (year ≥ 2006), estimated exactly as
   `feols(log_yield ~ GDD + KDD + GDD:eraB + KDD:eraB + prec + prec2 | fips + state[t]
   + state[t2], cluster = ~state, ssc = ssc(adj=TRUE, cluster.adj=TRUE))`, unweighted,
   months 3–8 — never the shipped H-S defaults (months 3–9, two-way clustering, GDD
   base 10); precip terms not era-interacted (state this). Report the KDD×eraB
   coefficient, its state-clustered SE, and attenuation % = −100 × β_KDD:eraB / β_KDD
   (positive = weaker heat damage in era B), sign convention printed in the CSV
   header. Robustness rows in the same CSV, labelled: (i) drop-2012, (ii) balanced
   counties (fips present in both eras). The headline is the full-sample row. (c) The same with the paper's third functional form — the 8th-order
   Chebyshev polynomial in temperature exposure (per `panelRegression.do` and the
   port; the paper has no spline) — as a functional-form check. Deliver the files named in Deliverables (one coefficient CSV carrying per-era,
   interaction, and robustness rows; the grid-search CSV; one era-overlay
   response-curve figure per crop, explicit y-limits).
2. **E2 out-of-sample record (deterministic — one fit, one test window; no
   resampling, no seeds, rep count = 0).** Fit the piecewise model (era-A thresholds)
   on 1950–2005; predict county log yields 2006–2020 using the era-A coefficients with
   county FE and state quadratic trends extrapolated to the prediction year.
   Trend-only baseline = the same fips + state[t] + state[t2] regression with no
   weather/precip terms, fit on the same era-A rows, extrapolated identically, scored
   on the same test rows. The Fig-3-style 1000-rep random-split exercise is OUT of
   this study's scope (worker-scale; continuation only). Deliver a per-year OOS CSV
   (n counties, mean bias, model RMSE, baseline RMSE, skill = % RMSE reduction), with
   2012 flagged as the extreme-heat year, 2020 flagged for the Iowa derecho
   (non-climatic shock), and warm-record years flagged; one figure of realized vs
   predicted anomalies by year (explicit y-limits). No claim about 2021–2025 (data not
   in this study).
3. **E4 projection update.** The paper's uniform +1…+4°C impact table (Table A5
   analog; the staged `climate.R` re-indexing loop runs 1:4 — do not extend it)
   computed under era-A and era-B response functions, production-weighted (areaHarv),
   both eras on the shipped 1960–1988 baseline, labelled as such (audit A1: the
   paper's is 1960–1989 — keep the shipped one, state it). `climate.R` was never
   executed in Phase 1: any fix needed to run it is logged as a fix, not silently
   applied;
   one CSV with both eras side by side and the difference; state plainly in the report
   which direction 2006–2020 moves the projected damages. Hadley III remains
   unobtainable (replication C2–C5); do not emulate it.
4. **Honest-partial rule.** Any item not computable from the staged feathers +
   checkpoints is reported not-computed with the exact blocker; no fetches, no
   substitute weather sources in this study.

## Deliverables

report.md; findings.md; result_card.json (status, headline; `remaining` names every
not-computed item and deliverable); and exactly these, enumerated in report.md with an exists-on-disk check:
e1_coefficients.csv (per-era + interaction + robustness rows, a substrate column on
every row), e1_grid_search.csv, e1_response_corn.png, e1_response_soy.png,
e2_oos_by_year.csv, e2_oos_figure.png, e4_impacts_dual_era.csv, assertions.json.
assertions.json is computed by code, never prose: each entry = {name, computed,
expected, pass}; required entries: era×crop panel counts vs the verified
yieldData.feather counts above; grid-bound-touched flag per era×crop; regression N vs
panel N with singleton drops stated. A failed assertion stays `pass: false` in the
report — relabelling or hand-editing an assertion value is a spec violation. No table
row compares substrate to print except inside one clearly labelled context block;
every comparison row carries a substrate label.

## Rules

Foreground only; NO fetches (feathers, yields, checkpoints staged); reuse the
replication port's model code (`replication/codebase`, WITH its applied fixes —
grid-search I/O hoist, trimws path fix, marginaleffects rename; do not revert them);
every regression call passes the explicit paper args (months 3–8, cluster='state',
unweighted, years per era) — shipped H-S defaults are never accepted silently;
`--timeout 21600`.
Continuation: 001-adaptation-cont.