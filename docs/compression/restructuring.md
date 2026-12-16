# Restructuring study and decision

After the six units were selected and the draft applied, four writers were
asked for a whole-paper architecture proposal. Proposals are stored in
`docs/compression/restructuring/proposals/` (Astra, Sol, GLM; Ergo returned no
text). A blind DeepSeek judge compared them against the current manuscript
and the author's constraints: keep the five figures and Table 1 as
Supplementary Table S20, keep the empirical opening, preserve claims and
numbers, priority on human readability, clarity, conceptual cleanliness and
enjoyment.

## Proposals in brief

* **Astra and Sol** proposed moving `The empirical plateau` ahead of the
  theory section, retiring or renaming the early theory heading, moving
  single-site derivation and the single-site comparison into a new theory
  section, giving linked variation a four-question heading structure, moving
  the draw-level pilot to the supplement, and splitting the pedigree and
  finite-model subsections.
* **GLM** kept the author-approved theory-before-data order while making the
  same §4/§5 boundary correction, the C/G bridge move, the pilot move and
  the pedigree/model split. Its Methods plan accepted the practical ~1,200
  word floor instead of the brief's 950.

## Judge decision

The judge recommended **GLM's architecture minus its §2/§3 swap** and
rejected the empirical-before-theory swap: the theory section is short, it
explains Figure 1's curve, and the earlier author-approved order was
deliberate; moving empirical first also forced either a curve-paragraph split
or a figure-number-order problem. Astra and Sol were judged over-restructured
and were looking at the stale three-figure state.

## Applied decision

1. **Keep order:** 1 Introduction; 2 What a diversity limit would require;
   3 The empirical plateau; 4 A physical model of biased transmission;
   5 Linked variation: opportunity, phase and transmission; 6 Discussion;
   7 Methods; back matter unchanged.
2. **§4/§5 boundary fixed:** the two single-site subsections and
   `fig_single_site` (Figure 3) now sit inside §4 under the persistence
   hypothesis; the old heading `From one mismatch to linked variation` was
   removed and `Linked variation: opportunity, phase and transmission` opens
   the rest of §5 at `GC-changing and GC-conserving diversity rise together`.
   Figure order remains 1 plateau, 2 repair schematic, 3 single-site,
   4 tract opportunity, 5 exposure.
3. **C/G bridge moved:** the "At a C/G site..." question now opens §4, while
   the Introduction keeps the first statement of the problem.
4. **Draw-level pilot moved to supplementary Results:** the 15-entry pilot
   paragraph (31.0%, 14.7%, 27.3%, 72.1%, 70.1%, Spearman 0.946) was placed
   in the local-phase pilot account in the supplement, with a one-sentence
   pointer left in the main text (keeps the fair-swap/conditional-null
   distinction and censoring caveat intact).
5. **Pedigree/model split:** `== What human pedigrees show` and
   `== Linked diversity in finite models` now separate observation from
   consequence within §5.
6. **Not done:** the §2/§3 swap, the curve-paragraph split, moving single-site
   algebra or repair-history normalisation to the supplement, and Methods
   relocations requiring new supplement text. Methods remains 1,304 words;
   the judge judged 950 unnecessary once five figures are kept and the
   remaining ~10–11 printed-page estimate accepted.
7. `analysis/compression/slice.py` boundaries were updated to the new §5
   heading. Both documents were rebuilt; `check_submission_render.py` passes
   with 20 manuscript pages, 5 figures, 0 tables; supplement 41 pages,
   28 figures, 20 tables; zero Typst warnings.

## Final structure

| § | Heading | Main display |
|---|---|---|
| 1 | Introduction | — |
| 2 | What a diversity limit would require | — |
| 3 | The empirical plateau | Figure 1 |
| 4 | A physical model of biased transmission (with single-site derivation) | Figure 2, Figure 3 |
| 5 | Linked variation: opportunity, phase and transmission | Figure 4, Figure 5 |
| 6 | Discussion | — |
| 7 | Methods | — |

The remaining pre-existing flags (not introduced by restructuring):
displayed $+0.124$ vs `ws_stratified_core_results.tsv` $0.1249$; fringe
"within 0.05" vs one-sided implementation; global British-English sweep and
bibliography orphan audit. These belong to the author check before
submission.
