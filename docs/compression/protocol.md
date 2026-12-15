# Compression and editorial pass — protocol

Branch: `edit/compression-2026-12` (integration), off `e960a74`. Base mechanical
commit: `9680e1a` (Table 1, Fig. 3 and Fig. 5 moved to supplement).
`main` is not touched during this pass.

## Goal

One pass, four independent writers, a blind judge, and a tracked decision
record. The aim is not merely fewer words. Every section should be a pleasure
to read: **human readability, clarity, conceptual cleanliness, and
enjoyability**, while preserving every scientific claim and qualification.

The editorial brief's target is a ~6,130-word main text (plus captions,
references, and three retained figures) for nine printed pages in
*Philosophical Transactions B*. The three retained main-text displays are
Figure 1 (plateau), Figure 2 (repair schematic), and Figure 3 (tract
opportunity; formerly Figure 4). Moved displays: Supplementary Figure S29
(single-site calculation; formerly main Fig. 3), Supplementary Figure S30
(local phase/exposure; formerly main Fig. 5), Supplementary Table S20
(phylogenetic regressions; formerly main Table 1).

## Editing units

| unit | starts | ends before | prose target |
|---|---|---|---:|
| `intro_theory` | `= Introduction` | `= The empirical plateau` | 470 |
| `empirical` | `= The empirical plateau` | `= A physical model of biased transmission` | 550 |
| `physical_model` | `= A physical model of biased transmission` | `== GC-changing and GC-conserving diversity rise together` | 720 |
| `linked` | `== GC-changing and GC-conserving diversity rise together` | `#pagebreak(weak: true)\n= Discussion` | 950 |
| `discussion` | `= Discussion` | `#pagebreak(weak: true)\n= Methods` | 570 |
| `methods` | `= Methods` | `= Funding, acknowledgments, contributions` | 950 |

Prose word counts exclude display captions and mathematics, include headings,
and are measured by `analysis/compression/slice.py`. Targets are aims, not
hard caps; a slight overrun is acceptable if the prose deserves it. A large
overrun is not.

## Writers — loose but honest

Each writer works in its own worktree and branch. It may rewrite its unit
freely: reorganise paragraphs, combine or split paragraphs, reorder sentences
within the unit, choose what to cut. It must not change order or content of
other sections, figures, tables, or labels.

### Non-negotiables

1. Do not change numbers, percentages, CIs, p-values, sample sizes, species
   counts, or units. Do not add numbers. If a whole claim is cut, its numbers
   may disappear with it — record the cut.
2. Do not add claims, citations, or data. Keep citations attached to the
   claims they support.
3. Preserve scientific qualification and claim boundaries, including:
   * the difference between the gBGC single-site bound and the observed
     upper edge;
   * exploratory status of the ocular/upper-edge fits and the failed
     preregistered flat-high-census prediction;
   * synthetic rates, observed-spacing simulations, matched-scale local
     null, and the distinction between opportunity/exposure and transmission
     probability;
   * "not a strict bound or calibrated prediction interval";
   * co-transmission in pedigrees is not preferential transmission of a
     GC-richer tract;
   * code counts for 514 survey entries are entry-level model medians, not
     species counts or observed repair events.
4. Keep defined terms and notation: *Lewontin's Plateau*, W/S, GC-changing,
   GC-conserving, $N_c$, $N_e$, $H$, $u$, $delta$, etc.
5. Leave figure/table blocks and captions unchanged. Leave cross-references to
   moved displays as written (`Supplementary Fig. S29`, `Supplementary Fig.
   S30`, `Supplementary Table S20`).
6. Do not change the preregistration paragraph or its history.
7. British English in prose you write or rewrite (favour, neighbour, modelled,
   behaviour, centre). Do not alter proper names, software names, cited titles
   or quoted terms.
8. Typst typography: never write a spaced em dash (` — `) or `---`; keep
   `--` as used in the source where it belongs. Keep existing Typst markup
   style (no new custom commands unless necessary).
9. Do not edit anything outside your assigned unit and your candidate report.
   Do not edit `supplement.typ`, analysis files, figures, or `main`.

### Workflow for a writer

* Work only in your own worktree/branch (given in the prompt).
* Read `docs/compression/protocol.md`, `docs/compression/style-decisions.md`,
  the full `manuscript.typ`, and relevant parts of `supplement.typ`.
* Apply the edit to your unit in `manuscript.typ`.
* Run:
  `python3 analysis/compression/slice.py`
  and for your unit:
  `python3 analysis/compression/checks.py --original <base-rev>:manuscript.typ --candidate manuscript.typ --unit <unit>`
  (or save the base copy as `base_manuscript.typ` in /tmp and pass it).
  You may also run
  `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-<unit>-<model>`.
* Write `candidate_report.md` in the worktree root with: model/unit, prose
  word count before/after, one-paragraph explanation of the editorial choices,
  a list of claims/sentences deliberately cut, any numbers/citations/labels
  removed with their claims, and anything you were unsure about.
* Commit both `manuscript.typ` and `candidate_report.md` on your candidate
  branch. Do not push. Do not merge.

## Judge protocol (DeepSeek, same model as orchestrator)

The judge is read-only and never rewrites. For each unit it receives the
original unit, four candidates anonymised and shuffled (A–D), the unit target,
the deterministic check output, and the rubric. It returns a structured report:

* per candidate: words, fidelity problems (changed/missing numbers, dropped
  claims or qualifiers, citation/label problems), and what was cut;
* reader-experience assessment (flow, clarity, conceptual cleanliness,
  pleasure of reading; does the section earn its length?);
* ranking, with a recommended winner and concrete reasons;
* any specific sentences from another candidate worth transplanting.

Fidelity beats compression; compression beats decoration. Ties break toward the
candidate that teaches the idea more clearly.

## Selection and integration

The orchestrator records all candidate text and metadata under
`docs/compression/candidates/`, judge reports under `docs/compression/judge/`,
and the winner and reasons in `docs/compression/selection.md`. One winner per
unit; a revision pass only for explicitly flagged defects. After all units, a
restructuring study compares whole-paper architectures before the final
integration and QA pass.

## Tracking layout

```
docs/compression/
  protocol.md            this file
  style-decisions.md     running decisions and glossary
  units/<unit>.md        unit excerpt + notes for writers
  prompts/               task prompt templates
  candidates/<unit>/     candidate text, metadata JSON, report
  judge/<unit>.md        blinded judge report
  selection.md           winners, reasons, revisions
  report.md              final report before restructuring
  restructuring.md       architecture options and decision
analysis/compression/
  slice.py               unit extraction and word counts
  checks.py              deterministic candidate checks
```
