# Candidate report — compression pass, unit `empirical`

- **Model:** GLM-5.3 (LunaRoute)
- **Unit:** `empirical` — `= The empirical plateau` up to (not including)
  `= A physical model of biased transmission`
- **Worktree/branch:** `cand/empirical/glm`; base revision `cb291b1`
  (base file saved as `/tmp/base_empirical_glm.typ` via
  `git show HEAD:manuscript.typ`)
- **Prose words:** **564 before → 553 after** (target 550; measured by
  `analysis/compression/slice.py`, which excludes the Figure 1 block,
  math and captions)

## Deterministic checks

- `python3 analysis/compression/slice.py`: `empirical words=553`
  (all other units unchanged).
- `python3 analysis/compression/checks.py --original
  /tmp/base_empirical_glm.typ --candidate manuscript.typ --unit empirical`:
  `numbers_missing: []`, `numbers_added: []`,
  `citation_keys_missing: []`, `citation_keys_added: []`,
  `labels_missing: []`, `labels_added: []`, `spaced_em_dash: false`.
- The Figure 1 block (`<fig_pi_vs_nc>`) and its caption are
  byte-identical to the base (verified by diff of the extracted block).
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py
  --out /tmp/proofs-empirical-glm`: PASS — manuscript 22 pages, 3
  figures, 0 tables, zero Typst warnings. The script's two REVIEW notes
  ("Local font or version changed pagination") are environment notices
  about expected page counts, not errors introduced by this edit.

## Editorial choices

The unit was already close to target (564 vs 550) and every sentence
carries a distinct claim or qualifier from the unit checklist, so this
pass was surgical rather than structural; the paragraph order was kept
because it already funnels well (flagship pair → fitted height →
quantile slopes → components → pre-registration history → transition
to repair). Four changes were made. First, at the reveal of the survey
pattern the prose now names it — "whose upper edge—Lewontin's
Plateau—is much less variable than its median" — so the section that
shows the pattern also speaks its name, tying prose to the title and
the Figure 1 caption; the name and the pattern it labels are both
already established (Introduction definition, caption), so this is a
use of a defined term, not a new claim. In the same sentence "the
observations" became "both", which makes the trailing "their ratio"
unambiguously refer to the flagship pair rather than to the cloud.
Second, in the fit paragraph "At _Spea_ it gives" became "The curve
gives _Spea_", fixing a genuine antecedent bug: in the two preceding
sentences "it" meant the fitted height, then silently switched to the
curve. The caveat "It is not a strict bound or a calibrated prediction
interval" was welded to its number with a closed em dash ("1.497%—not
a strict bound or a calibrated prediction interval") so that the value
and its health warning travel together, and two stock phrases were
compressed ("the height of the curve" → "the curve's height"; "the
logarithm of census size" → "log census size"; Methods specify the
weights as log₁₀ N_c). Third, "from differences between" became "from
those between", removing a word repetition in the components
paragraph. Fourth, the closing transition was tightened: "bring …
into balance at a level that becomes nearly independent" became "hold …
in balance at a level nearly independent", and the two repair sentences
were merged with a colon — "We ask whether the repair of meiotic DNA
breaks could do this: repair without an exchange of chromosome arms can
still change the sequence inherited across a short tract" — so the
proposal and the noncrossover-conversion fact that motivates it read as
one move. Everything protected was left byte-identical: the
"horizontal asymptote by construction" sentence, the entire
pre-registration paragraph, "These exploratory fits omit phylogenetic
covariance", "their ratio is an illustration, not an exact
measurement", "which may exceed one million", the
Supplementary Table S20 and Supplementary results cross-references,
and the Figure 1 block and caption.

## Claims or sentences deliberately cut

**None.** No claim, qualifier, number, citation, label or sentence was
removed. Only phrasing was deleted, in four places, none of which
carries a claim on its own:

1. "It is not" — merged into the em-dash appositive after 1.497%; the
   full boundary phrase "not a strict bound or a calibrated prediction
   interval" survives verbatim.
2. "that becomes" (in "a level that becomes nearly independent of
   effective population size") — the near-independence is now stated
   directly; the asymptotic approach it hinted at is still carried by
   "A process that limits diversity can leave the initial rise intact"
   and "A rising quantile can approach a limit from below".
3. "A break can be repaired … yet the sequence inherited across a
   short tract can change" — merged into "repair without an exchange of
   chromosome arms can still change the sequence inherited across a
   short tract"; the noncrossover-conversion fact is intact.
4. "the observations" (→ "both") and "bring … into" (→ "hold … in") —
   referent and idiom swaps only.

## Numbers, citations or labels removed with their claims

**None.** `checks.py` reports empty sets for numbers, citation keys and
labels, missing and added. Every numeric expression in the unit is
byte-identical to the base, including the spelled-out "Thirty-nine"
(kept spelled out so it is not counted as a new number).

## Uncertainties

- The insertion of "—Lewontin's Plateau—" adds the defined term to
  this unit's prose. I judged it a use of an existing defined term for
  an existing claim (the Introduction defines it; the caption of the
  figure it points to opens with it), not an added claim, but flag it
  in case the judge reads any addition strictly.
- "The full survey places both within a broad cloud": "both" now refers
  to the flagship pair, where the original "the observations" could be
  read as all survey observations. The cloud, its upper edge, and the
  upper-edge-versus-median contrast are unchanged and the figure shows
  the full cloud; flagged in case the judge prefers the original
  referent.
- "log census size" compresses "the logarithm of census size"; if the
  judge prefers the long form it costs three words (556 total).
- 553 words is a three-word overrun of the 550 aim. The two words
  spent naming the plateau and the fix of the "it" antecedent are, in
  my judgement, worth it; going further would require touching
  load-bearing caveats ("Only about one observation lies in the top 1%
  of a sample that size", the cutoff sentence, or the
  unequal-precision flag), each of which carries a distinct
  qualification from the unit checklist.
- The manuscript mixes apostrophe styles for "Lewontin's" (curly in
  the abstract, straight elsewhere); I used the straight apostrophe to
  match the Introduction definition and the Figure 1 caption.
