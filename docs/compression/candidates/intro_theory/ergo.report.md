# Candidate report

- **Model:** `ergo` (LunaRoute)
- **Unit:** `intro_theory`
- **Branch:** `cand/intro_theory/ergo`
- **Prose words:** 516 before; 476 after (target 470; 40 words removed)

## Editorial choices

I kept the unit's full argumentative arc, from the toad--lanternfish contrast
and the effective/census-size distinction to the isolated W/S bound and the
descriptive census-axis curve. The main work was syntactic: combine the
opening measurement qualification with the contrast, make the neutral
benchmark and the two objects of Lewontin's question share a sentence, and
turn the final pair of questions into a tighter two-step question. I defined
GC explicitly at its first use, retained W/S notation and the stationarity
qualification, and kept the total-diversity curve explicitly descriptive
and hypothetical. The census substitution and the open height of any
total-diversity limit remain explicit, as does the distinction between
processes that lower $N_e$ and a nearly size-independent boundary. British
spelling now includes *favouring* and *favours*.

## Cut list

No complete scientific claim was deliberately removed. The following source
sentences or formulations were cut as standalone prose and their content
merged into the rewrite:

- “Each value measures differences between paired assemblies of one
  individual” was folded into the opening heterozygosity statement.
- “It concerns effective population size” and the two following sentences
  about the upper edge were combined without dropping either the $N_e$/$N_c$
  distinction or the two objects of Lewontin's question.
- The separate sentences saying that linked-selection processes help explain
  low diversity but do not themselves identify a size-independent boundary
  were combined; both qualifications remain.
- The explanation of C/G variation was recast rather than removed. “G and C”
  became the explicit definition “guanine and cytosine (GC)”; “different
  stretches of DNA” became “different sequence contexts”; and the paired
  assembly statement now says that we can phase nearby differences along
  each homolog.
- “If it can, the next question is whether…” was compressed into the direct
  second question about whether the reduction grows with population size
  enough to limit total diversity.
- The low-diversity neutral approximation and the small-/large-$x$ behaviour
  of $H(x)$ were tightened syntactically, but their equations, limits and
  qualifications were retained.

No methodological details or supplement locations were removed. No figure or
table blocks or captions occur in this unit, and none was changed.

## Numbers, citations and labels removed

- **Numbers:** none. The deterministic check reports no missing or added
  numeric tokens.
- **Citations:** none removed or added (`lewontin1974`, `buffalo2021`,
  `corbettdetig2015`, `charlesworth2022` and `achaz2023` remain attached to
  their claims).
- **Labels/cross-references:** none removed or added; `fig_pi_vs_nc` remains.

## Validation and uncertainties

- `python3 analysis/compression/slice.py`: `intro_theory` is 476 words.
- `python3 analysis/compression/checks.py --original
  /tmp/base_intro_theory_ergo.typ --candidate manuscript.typ --unit
  intro_theory`: no missing/added numbers, citation keys or labels, and no
  spaced em dash.
- `PYTHONPATH=/tmp/typst-python python3
  analysis/check_submission_render.py --out /tmp/proofs-intro_theory-ergo`:
  manuscript rendered as 21 pages with three figures and zero Typst warnings.
  The command's only `REVIEW` concerned supplement pagination under the local
  font/version (43 versus 37), not this unit.

No unresolved scientific or editorial uncertainty remains in the candidate.
