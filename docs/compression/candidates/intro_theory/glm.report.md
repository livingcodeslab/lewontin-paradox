# Candidate report: `intro_theory`

- **Model:** GLM-5.3 (Lunaroute), worker session
- **Unit:** `intro_theory` — `= Introduction` through the end of
  `= What a diversity limit would require` (ends before `= The empirical plateau`)
- **Worktree/branch:** `/mnt/nvme1n1/erikg/lewontin-compress-work/intro_theory-glm`, branch `cand/intro_theory/glm`
- **Prose words:** 516 (base) → 475 (candidate); target 470 (aim, not a hard cap)
- **Deterministic checks:** `numbers_missing/added`, `citation_keys_missing/added`,
  `labels_missing/added` all empty; `spaced_em_dash` false. Render check passes
  (21 pages, 3 figures, 0 tables, zero Typst warnings).

## Editorial choices

The unit's argument order was sound, so this pass tightened joints rather than
reordering the logic. The two sentences introducing the neutral benchmark were
merged into one that binds the symbol ($N_e$) at first mention, letting later
references say "$N_e$" instead of repeating "effective population size".
Signposting was removed where the question could simply be asked ("the next
question is whether" → "does"; "the possibility that" → "whether"), and
sentence pairs sharing a subject were joined ("We call… We ask…" → "We call…
and ask…"). In the C/G paragraph the assemblies capability is now a single
sentence: the repair combinations appear as an appositive and the single-pair
limitation as its contrast; "favors" was corrected to British "favouring". The
theory section keeps its three-part explanation of where the Figure 1 curve
comes from (low-diversity benchmark, isolated W/S bound, descriptive curve with
fitted height $A$ and the census substitution); the curve's limiting behaviour
is now one sentence with a colon expansion, and the δ definition is phrased as
"excess probability above one half", matching the formal definition used later
in "From one mismatch to linked variation". Claim boundaries are untouched: the
bound is stated "at stationarity of the mean", the curve stays "descriptive",
the census substitution "can move the apparent bend", and the isolated-site
calculation still leaves the height of a possible limit on total diversity open.

## Deliberate cuts and compressions

1. **"identify nearby differences"** (intro, assemblies sentence). The original
   claimed paired assemblies "let us identify nearby differences and
   establish which alleles lie together on each homolog". The variant-detection
   half was cut; it is restated immediately in the next section ("Paired
   assemblies let us locate those differences and, where phase is resolved,
   ask which alleles lie together" in `= The empirical plateau`). The positive
   claim "A single pair can reveal the combinations available to repair" was
   folded into the appositive "—the combinations available to repair—".
2. **"the next question is whether"** — signpost removed; the second closing
   question is asked directly ("does that reduction grow strong enough…").
   The two-step structure (does a linked effect exist; does it scale with
   population size) is preserved.
3. **"the possibility that"** — "Here, we examine the possibility that…"
   became "Here, we examine whether…".
4. **"We use the descriptive curve" + the three staccato limiting sentences**
   — merged into "the descriptive curve … illustrates what a transition from
   initial rise to plateau might look like: it follows $4 mu x$ at small $x$
   and approaches the fitted height $A$ at large $x$". The curve is still
   introduced as descriptive (not derived) and the "we ask what … might look
   like" hedge survives as "might".
5. **Benchmark restatement in section 2** — "When diversity is low, the neutral
   approximation … with effective population size $N_e$" became "At low
   diversity, the benchmark … predicts an initial rise with $N_e$", keeping the
   formula, the low-diversity qualifier and the $N_e$ attribution.
6. **"an initial rise to a plateau" → "initial rise to plateau"** — articles
   dropped in the merged sentence.
7. **Phrasal tightenings** — "below that height" → "beneath it"; "as effective
   population size grows" → "as $N_e$ grows" (symbol bound in the same
   paragraph); "They do not by themselves identify" → "but by themselves do not
   identify" (subject carried over); "the two alleles may have" → "they may
   have"; "paired assemblies of one individual" → "one individual's paired
   assemblies"; "In @fig_pi_vs_nc we have estimates of census size $N_c$, so
   we plot" → "Because the survey provides census sizes, @fig_pi_vs_nc plots";
   "increases the chance of transmitting S by $delta$ above one half" →
   "transmits S with excess probability $delta$ above one half" (same quantity,
   matches the later definition of δ); "A difficulty for this explanation is
   that" → "This explanation faces a difficulty:"; "under a rule that favors
   GC" → "under a rule favouring GC" (British spelling).

## Numbers, citations, labels removed

None. "1.5%" and "sixteen-millionfold" are retained verbatim; all mathematics
(including the constants 4 and 1 inside $H(x)$ and $E[pi] approx 4 N_e mu$) is
unchanged; citation keys @lewontin1974, @buffalo2021, @corbettdetig2015,
@charlesworth2022 (twice, including the "Biased Gene Conversion" section
pointer), @achaz2023 and the @fig_pi_vs_nc cross-reference are all retained; no
labels occur in this unit. `checks.py` reports empty number/citation/label
diffs. No methods content and no supplement locations were touched (this unit
contains none).

## Uncertainties

- "beneath it" replaces "below that height"; the antecedent (the upper edge)
  seemed unambiguous, but it is a pronoun where the original repeated the noun.
- Cutting "identify nearby differences" relies on the next section restating
  it; the judge may prefer the fuller capability claim in the intro.
- "transmits S with excess probability $delta$ above one half" is more compact
  and harmonized with the paper's later δ definition, but slightly more formal
  than the original phrasing.
- 475 words is 5 over the 470 aim; I judged the retained connectives ("carried
  through this paper", "the benchmark", "whereas", "a single pair") worth more
  than hitting the number exactly. The protocol allows a slight overrun.
- No claims, qualifications or claim boundaries were intentionally altered. If
  the judge reads "the descriptive curve illustrates what a transition … might
  look like" as less hedged than "we ask what … might look like", the original
  framing can be restored at +3 words.
