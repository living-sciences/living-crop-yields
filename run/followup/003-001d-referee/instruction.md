# Corrective study: 001d-referee-response — projections without the artifact coefficient

Two referee reports on the public page (staged at `shared-data/review/referee.md` and
`shared-data/review/cold.md` — read both fully) found the E4 projection table's
stability conclusion rides on the era-B corn GDD coefficient the Notes themselves
disavow as a collinearity artifact, a knife-edge cancellation. The referee's own
recomputation (left at `run/review/econ_read_e4_decomp.py`, validated to ≤0.12pp
against the published cells) shows the conclusion flips or halves under defensible
alternatives. This study recomputes E4 properly and fills the two reporting gaps that
need computation. Authoritative prior outputs: 002-001c-reporting > 001-001-adaptation
(results CSVs authoritative).

Framing rules (binding): every number read from disk at writing time; a conclusion that
depends on a disavowed coefficient is not a conclusion; sensitivity rows are labelled by
exactly what varies; `remaining` truthful.

## Items

1. **E4 recomputed on defensible coefficient sets** (referee concern 1): produce
   e4_impacts_sensitivity.csv with the published cells PLUS, per crop and +1..+4°C:
   (a) both eras from the pooled interaction model's coefficients at the era-A
   thresholds (the page's preferred inference object); (b) era-B per-era coefficients
   with era-A's GDD (the referee's cancellation probe); (c) era-B at threshold 29 vs 30
   (the threshold lever). Validate the published cells first (the referee's script is a
   starting point; recompute with the study's own production weights, state which
   weights). One paragraph in findings.md stating what is robust: per the referee, only
   "no cell's change is statistically distinguishable" — verify whether even that holds
   under (a)-(c), and the honest replacement sentences for the page.
2. **GDD:eraB and threshold margins reported** (concern 3): one CSV row set carrying the
   below-threshold interactions (soy +1.09e-05, SE 5.29e-06 — verify from
   e1_coefficients.csv) and the threshold-29-vs-30 projection swing, so the page can
   state that the two margins that did move point toward less damage and are not
   cleanly identified in a 15-year window.
3. **C14 precipitation row** (concern 4): extract from the replication outputs
   (run/verify/C14.json, replication/codebase/results/precip_quartile_coef.csv) the
   paper-claim row the page omitted: 30–33°C bin supports mitigation (−0.0081 vs
   −0.0202), >36°C bin reverses (−0.0819 vs −0.0145). One small CSV + the two-sentence
   honest statement with the sparse-support caveat.
4. **The 5.1-vs-7 mechanism** (smaller point): determine from
   replication/codebase/results/coef_table_paper_sample.csv which specification yields
   5.1% and reconcile with the 0.69%/degree-day slope (the cold reader's arithmetic:
   11 degree-days × 0.69 ≈ 7.6%); state the correct attribution in one paragraph (if
   the 5.1 is the bins/polynomial form, say so; if the report's prior explanation was
   wrong, a card_corrections row).
5. `remaining` truthful.

## Deliverables

results/: e4_impacts_sensitivity.csv; margins CSV; c14_precip.csv; the 5.1-mechanism
note; findings.md with page-ready replacement sentences; report.md;
card_corrections.csv; result_card.json.

## Rules

Foreground only; NO fetches (feathers + checkpoints staged); `--timeout 10800`.
Continuation: 001d-referee-cont.