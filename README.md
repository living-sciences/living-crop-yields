# Nonlinear temperature effects indicate severe damages to U.S. crop yields under climate change (Schlenker & Roberts 2009) — living paper working files

This repository holds the working directory of an automated replication and
extension of the paper, produced by [SAI](https://sai.science) agents. It backs
the public living-paper page:

**https://livingscience.ai/econ/living-crop-yields**

## The paper

Wolfram Schlenker, Michael J. Roberts (2009). Nonlinear temperature effects
indicate severe damages to U.S. crop yields under climate change. Proceedings
of the National Academy of Sciences 106(37): 15594–15598.
https://doi.org/10.1073/pnas.0906865106

## What is here

- `run/replication/` — the replication run: the ported/executed codebase, its
  outputs, logs and docs. The paper's original 2009 Stata/data distribution is
  no longer available (the authors' Dropbox share now serves only a code
  skeleton); the replication ran on the authors' group's later open
  re-implementation (Hogan & Schlenker 2024 deposit, doi:10.7910/DVN/XRMDBW).
  Files derived from either remain under their original authors' terms.
- `run/repair/` — the blind-repair pass (code and outputs).
- `run/followup/` — the extension studies, each with instruction, workspace
  code, results and report:
  - `001-001-adaptation/` — era-split adaptation test (1950–2005 vs 2006–2020),
    out-of-sample record, dual-era uniform-warming projections. Its report
    carries a correction banner; the results/ CSVs are authoritative.
  - `002-001c-reporting/` — reporting-conformance corrective (supersedes 001's
    report prose; card_corrections.csv names each corrected cell).
- `run/LARGE_FILES_OMITTED.md` — files omitted for size, with provenance.

Later studies supersede earlier ones where their result cards say so.

## Caveats

Replication outcomes measure whether claims reproduce under our agents' effort
and public data access, not whether the original authors did anything wrong.
The paper's end-century projection numbers rest on Hadley III scenario data
that is not archived anywhere we could find; cotton weather likewise. Read
each study's report and result card before quoting any number; the living page
carries the reviewed summary.
