# Candidate report

- **Model:** Ergo (provider: lunaroute)
- **Unit:** `linked`
- **Prose words before:** 1170
- **Prose words after:** 967 (target about 950)
- **Base:** `git show HEAD:manuscript.typ > /tmp/base_linked_ergo.typ`

## Editorial choices

I reorganised the unit around its sequence of questions: why parallel
component slopes do not identify biased tract transmission, how often a
repair tract creates an opportunity for phase to matter, what local phase
adds beyond spacing, and what pedigrees and finite models can establish.
I made the GC-changing and GC-conserving components the explicit subjects
of the opening, tightened the high-effective-size qualification, and
merged repeated explanations with the results they qualify. The tract
calculation now moves directly from opportunity to reinforcement and the
matched random references, with numerical referents kept explicit. In the
phase analysis, the sign and linear responses, their different site sets,
the conditional null, censoring and the reinforcement estimand remain
distinct. The three-site simulation, separate scaled experiment and
two-locus model remain separate. I also made the pedigree boundary
explicit: co-transmission is not preferential transmission of a GC-richer
tract. British spellings (*neighbour*, *favour*, *modelled*) replace the
corresponding forms in rewritten prose. The main Figure 3 block and its
caption are unchanged, as are the cross-references to Supplementary Fig.
S30 and the two Supplementary theory sections.

## Deliberately cut claims and sentences

- Removed the preliminary draw-level window summary that followed the
  tract-sensitivity paragraph. This removes the statements that, across
  15 maternal/paternal-labelled entries, median fractions were 31.0% for
  retained windows with at least one W/S difference and 14.7% with at
  least two; that 27.3% had a nonzero net GC difference, rising to 72.1%
  among multi-W/S windows and 70.1% for the long component alone; that
  nonzero net contrast correlated with core W/S density
  (Spearman $rho = 0.946$), with the same correlation under the exact
  fair-swap reference; and that these censored, model-based window
  fractions were not fractions of the genome under selection. This was
  the one substantive results block cut. It is a preliminary summary
  separate from the subsequent 125-pair phase analysis, and removing it
  lets the argument proceed directly from tract opportunity to the
  allele-specific question. Related exploratory phase-pilot material
  remains in Supplementary Results, “Two-sided tract opportunity and
  local phase”.
- Removed or merged repeated connective and explanatory wording, including
  the closing promise to examine coupled inheritance, the verbal
  restatement of the two response definitions, and repeated descriptions
  of the null and site restrictions. These were prose compressions, not
  removals of the qualifications themselves.
- Condensed the pedigree account while retaining the 459-event selection
  logic, the 33 flank-selected events, middle-allele transmission in 20
  events, and the randomly paired expectation of 21.3. Detailed
  ascertainment remains in Supplementary theory, “Conditional
  co-transmission in human noncrossovers”.

## Numbers, citations and labels removed

The deterministic check reports exactly these missing numeric tokens:
`31.0%`, `14.7%`, `27.3%`, `72.1%`, `70.1%`, `0.946`, and one occurrence
of `15`. All belong to the deliberately removed draw-level summary above.
The separate 15 maternal/paternal entries within the retained 125-pair
phase analysis are still stated. No numbers were added.

No citation keys, labels, figure/table blocks or captions were removed.
In particular, `@palsson2025`, `<fig_tract_opportunity>`,
`Supplementary Fig. S30`, and both Supplementary theory references remain.

## Validation and uncertainties

- `python3 analysis/compression/slice.py`: `linked` 967 words, target
  950; all other unit counts unchanged.
- `python3 analysis/compression/checks.py --original
  /tmp/base_linked_ergo.typ --candidate manuscript.typ --unit linked`:
  no added numbers, no missing or added citations or labels, and no
  spaced em dash or `---`; missing numbers are the deliberate cut listed
  above.
- Submission render: PASS, 22 manuscript pages, three figures, zero Typst
  warnings. The script reports only its local-font/version pagination
  review (22 versus 21 pages).
- The main residual uncertainty is editorial: the cut removes the
  preliminary fair-swap geometry result from the main narrative. I judged
  the later, explicitly conditioned 125-pair analysis the stronger use of
  the limited space, but that preliminary block should be restored in
  shortened form if the independent fair-swap comparison is considered
  essential to the main-text argument.
