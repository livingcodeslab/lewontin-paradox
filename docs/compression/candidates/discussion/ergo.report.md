# Candidate report: discussion

- **Model:** Amazon Ergo
- **Unit:** `discussion`
- **Branch:** `cand/discussion/ergo`
- **Prose words before:** 498
- **Prose words after:** 514 (target/ceiling 570)

## Editorial choices

The Discussion was already below its ceiling, so the edit uses 16 additional
words rather than cutting for its own sake. The main intervention is
conceptual signposting. The assembly paragraph now names its three questions
as opportunity, phase and transmission, with the third explicitly left
unmeasured by the assemblies; the pedigree caveat still follows immediately,
so co-transmission is not allowed to become evidence of preferential
whole-tract transmission. The opening now distinguishes the empirical upper
edge from the isolated-site bound on expected W/S-site heterozygosity and
restores mutation's role in that bound. The proposed test of tract composition
is kept conditional and its event-selection and control requirements are
unchanged. In the multi-variant paragraph, a semicolon series keeps the three
Schweiger percentages and their sampling units explicit, and a paragraph break
separates the observations from what they cannot identify. The close now
contrasts exposure with sufficiency while preserving the proposed test of
repeated conversion as effective population size grows. Rewritten prose uses
British spellings, including *modelled*, *favoured* and *neighbouring*.

## Cut list

No claims or numeric statements were deliberately removed. Every qualification
and claim boundary in the unit brief is retained, including the
co-transmission caveat, the passenger's ability to change backgrounds,
alternative explanations for similar slopes, the non-uniformity of
multi-variant conversion observations, the pre-meiotic component, the
calibration caveat, and the distinction between a constant proportional
shortening of genealogies and an increasing one.

## Numbers, citations and labels removed

None. The deterministic check reports no missing or added numbers, citation
keys or labels. In particular, all Schweiger et al. percentages, sample sizes
and the 95% CI remain attached to their original referents, as do
`@fig_repair`, `@lesecque2013`, `@li2019`, `@porsborg2025`,
`<gergelits2021>` and `<schweiger2026>`.

## Validation

- `python3 analysis/compression/slice.py`: discussion 498 -> 514 words.
- `python3 analysis/compression/checks.py --original /tmp/base_discussion_ergo.typ --candidate manuscript.typ --unit discussion`: clean; `spaced_em_dash: false`.
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-discussion-ergo`: all checks passed, zero Typst warnings. It emitted the expected local-font/version pagination REVIEW for manuscript and supplement.

## Uncertainties

The labels *opportunity*, *phase* and *transmission* are presentational
signposts for distinctions already in the source, not a new taxonomy. I also
read the final assembly sentence as a statement about modelled exposure rather
than measured transmission, and chose *exposed* to keep that boundary visible.
No substantive uncertainty arose about numbers, citations or labels.