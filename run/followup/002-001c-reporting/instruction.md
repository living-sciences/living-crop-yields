# Corrective: 001c — report the robustness the CSVs contain

The provenance audit (staged at `shared-data/audit/sr-provenance.md` — read §§ findings
and C-list) verified 001-adaptation's computation layer exactly (attenuation, grids,
OOS, E4 all independently reproduced) but found the reporting layer violating its
contract: the six E1b robustness cells in report.md are typed values contradicting
e1_coefficients.csv (drop-2012 attenuation is 8.57% corn / 5.85% soy, not "≈2–3%,
nearly identical"), the report claims climate.R was executed when a reimplementation
ran (the numbers are real; the execution claim is not), findings.md is a named
deliverable that does not exist while the exists-on-disk table omits it silently, the
card lacks `remaining`, two oos_train_N assertions are hardcoded pass:TRUE, and the soy
OOS sentence says 13/15 with 2016 negative (CSV: 14/15, only 2010 negative).

Framing rules (binding): every number in prose re-read from its CSV at writing time; a
provenance claim names the file that actually ran; an assertions entry is computed or
removed; `remaining` truthful.

## Items

1. **C1**: replace the six E1b robustness cells in report.md with e1_coefficients.csv's
   values; retract "nearly identical to the headline" with a card_corrections.csv row
   naming the fabrication; restate the adaptation finding as "attenuation 2–9%
   depending on 2012's inclusion, never statistically significant (drop-2012 t≈1.3)" —
   2012 anchors the headline from below and the report must say so.
2. **C2**: correct the execution claim — E4 ran via the reimplementation e4_fix2.R
   (verified faithful to climate.R's baseline year<1989, exp(yhat0)·areaHarv weights,
   1:4 shifts); climate.R itself was read, not run. Correction row.
3. **C3**: write findings.md (from the CSVs, not from the old report text); add the
   exists-on-disk row for it; add truthful `remaining` to result_card.json; recompute
   or delete the two hardcoded oos_train_N assertions (state which); fix the soy OOS
   sentence to the CSV (14/15, 2010 the only negative).

## Deliverables

Corrected report.md; new findings.md; card_corrections.csv; updated result_card.json
and assertions.json; nothing else touched — every CSV stays byte-identical (assert
this with hashes in the report).

## Rules

Foreground only; NO fetches; no re-estimation; `--timeout 7200`.
Continuation: 001c-reporting-cont.