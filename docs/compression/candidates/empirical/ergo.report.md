# Candidate report: empirical

- **Model / unit:** Amazon Ergo / `empirical`
- **Branch:** `cand/empirical/ergo`
- **Base:** `HEAD:manuscript.typ`, saved as `/tmp/base_empirical_ergo.typ`
- **Prose words before:** 564
- **Prose words after:** 550

## Editorial choices

I kept the discovery-led arc: the two flagship observations, the fitted
envelope and its failures, direct slope estimates, the GC-conserving
component, the preregistered test, and the closing question about a C/G
site. The main changes make the logic more explicit while shortening the
prose. Census uncertainty now attaches unambiguously to the two census
estimates. The fitted height is introduced immediately as neither a
bound nor a calibrated interval, and the two above-scale taxa lead
directly to dependence on the census sample. The high-census caveat now
sits beside the two slopes it qualifies. I placed the component results
before a single, explicit statement that total and component slopes are
separate regressions on the same genomes, not additive or independent
replications; the same sentence group retains their exploratory status
and lack of phylogenetic covariance. Finally, the mechanistic bridge
uses direct questions and active constructions so that the section ends
by opening the physical hypothesis rather than defending the fit.

## Cut and recast list

No complete scientific claim or quantitative result was deliberately
removed. The following sentences or constructions were cut or recast:

- “These values are not equally precise” became “Census precision
  differs”, making the referent explicit while retaining the caveat.
- The separate statement that the survey places the observations in a
  broad cloud was folded into the flagship contrast; the upper edge
  still varies less than the median, and the contrast remains
  illustrative rather than exact.
- The sentence defining the slope-comparison sample was compressed, and
  the census-axis dependence now refers directly to which taxa have
  census estimates.
- “Typical diversity nevertheless continues to rise” became “Typical
  diversity continues to rise”; the contrast with a shallow upper edge
  remains in the surrounding sentences.
- The component conclusion and phylogenetic caveat were reorganised.
  The explicit non-additivity/non-independence wording states the
  required claim boundary rather than introducing a new empirical
  result.
- “What could bring mutation and the loss of variation into balance…”
  became the shorter equivalent “What could balance mutation and the
  loss of variation…”.
- The passive description of repair without chromosome-arm exchange was
  recast actively; it still says that such repair can change the
  inherited tract.
- “Paired assemblies let us … ask which alleles lie together” became
  “Paired assemblies locate … and … reveal which alleles lie together”.
  This concerns observed phase only, not transmission.

## Numbers, citations and labels removed

None. The deterministic check reports no missing or added numbers,
citation keys or labels. In particular, `@yang2026`,
`Supplementary Table S20`, `Supplementary results`, and
`<fig_pi_vs_nc>` remain, as do all numerical claims. The Figure 1 block
and caption were not edited.

## Validation

- `python3 analysis/compression/slice.py`: `empirical words=550`, exactly
  the target.
- `python3 analysis/compression/checks.py --original
  /tmp/base_empirical_ergo.typ --candidate manuscript.typ --unit
  empirical`: no missing/added numbers, citations or labels; no spaced
  em dash.
- `PYTHONPATH=/tmp/typst-python python3
  analysis/check_submission_render.py --out /tmp/proofs-empirical-ergo`:
  zero Typst warnings; manuscript rendered with 3 figures and 0 tables.
  The checker also reports local-font/version pagination differences
  (manuscript 22 versus 21 pages; supplement 43 versus 37), unrelated
  to this text-only unit.

## Uncertainties

- I interpreted “These values are not equally precise” in the opening
  paragraph as referring to the two census estimates, because the next
  two sentences qualify precisely those estimates.
- The frozen excerpt did not spell out the non-additivity/non-
  independence boundary in full. I made it explicit because the unit
  instructions name it as a boundary to preserve; the wording follows
  the supplied style decision and the supplementary component-fit
  description rather than adding data.
