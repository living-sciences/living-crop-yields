# Replication package: Schlenker & Roberts (2009, PNAS)

**"Nonlinear temperature effects indicate severe damages to U.S. crop yields under
climate change"**, doi:10.1073/pnas.0906865106.

This package holds the **code** (the spec). The **data substrate** is staged separately in
`../data/hogan-schlenker-dataverse-XRMDBW/` and is read-only. Provenance for every file:
`../data/SOURCES.md`.

## Provenance split (read this first)

- **Authors' code, verbatim** — the paper's official replication share (Schlenker's Dropbox)
  has rotted: the folder zip now returns only the directory skeleton plus one do-file. What
  survives is staged here unmodified:
  - `codeSTATA/1_analysis/panelRegression.do` — the paper's panel regressions (piecewise
    linear / 3°C-bin step function / 8th-order Chebychev), 2021 vintage (reghdfe, sample
    parameter up to 2020). **It only defines program `panelRegression`; the driver with the
    actual calls was not recovered.** Crop/threshold/sample arguments must be taken from the
    paper: corn breakpoint 29°C, soybeans 30°C, cotton 32°C; season months 3-8 (Mar-Aug) for
    corn/soy, 4-10 (Apr-Oct) for cotton; print sample 1950-2005. It also calls `conleyPanel`
    (Conley spatial SEs), which was **not recovered**.
  - `codeSTATA/2_figures/`, `dataSTATA/`, `resultSTATA/*/` — empty; they document the
    authors' intended layout only. The original `dataSTATA/` panels (`yieldData.dta`,
    `weather_{corn,soybeans,cotton}.dta`) are **no longer distributed anywhere**.
  - `dailyWeather/` — the authors' fine-scale weather construction kit (Dropbox daily-data
    folder): `sampleCode/degreeDays.do` (sine-interpolated degree days from daily
    tMin/tMax), `metaData/{cropArea.dta, linkGridnumberFIPS.dta, gridInfo.csv}`,
    `dataDescription_2010wayback.pdf`. `rawDataByYear_v2020/` is intentionally empty: the
    daily 2.5x2.5-mile grids (~140 GB) are not staged, so a from-scratch weather rebuild is
    NOT possible here.

- **Schlenker-lab substrate (approved replacement for the lost `dataSTATA/`)** —
  `climate_data_yields-main/` is the Hogan & Schlenker (2024) re-implementation of the same
  pipeline by Schlenker's own group (GitHub dylanhogan/climate_data_yields,
  doi:10.5281/zenodo.10976195), R + fixest, no Stata. Its data deposit (Harvard Dataverse
  doi:10.7910/DVN/XRMDBW, staged at `../data/hogan-schlenker-dataverse-XRMDBW/`) carries the
  PRISM-derived SR weather aggregates in open formats, extended through 2020:
  `prism/weather_{corn,soy}.feather` (monthly county panels: dday-5C..dday40C,
  time-5C..time40C ladders, tMin/tMax/tavg, prec, plus ddayThom*/ddayTavg*/ddayTmax34C for
  the SI competitor models) and `yields/yieldData.feather` (corn+soy, 1950-2020, with
  areaHarv; east-of-100°-meridian/no-Florida restriction already applied). `era5/` and
  `gmfd/` are alternative weather sources for sensitivity only. **The deposit has no cotton
  files** (no cotton weather, no cotton yields).

## Why this substrate is legitimate

`panelRegression.do` expects exactly the columns the feathers provide (monthly `ddayXC`,
`timeXC`, `prec` by fips-year-month; yields by crop-fips-year). The feathers are the same
PRISM-station interpolation the paper describes (SI Appendix §1), re-run by the same lab on
the v2020 daily data, and the lab's own analysis code reproduces the paper's three
specifications against them with KDD thresholds 29 (corn) / 30 (soy) — the paper's printed
thresholds. It is, however, not the authors' 2009 panel: counts on 1950-2005 are corn
106,494 / soy 82,450 vs the paper's 105,981 / 82,385 (~0.5% from NASS revisions and the
re-interpolation). Grade accordingly (see `../run/operator_notes.md`).
