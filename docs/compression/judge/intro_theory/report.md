# Blind judge report — `intro_theory`

**Basis.** Original 516 words, target 470. Read `docs/compression/protocol.md`, `style-decisions.md`, `units/intro_theory.md`, and the four candidates plus `checks.json` under `docs/compression/judge/intro_theory/`. All four pass the deterministic checks: **A 476, B 470, C 470, D 475** words; no missing/added numbers, citation keys or labels; no spaced em dash. All references below are to the files in `docs/compression/judge/intro_theory/`.

## Candidate A — 476 words

- **Fidelity:** None. Numbers, citations, `@lewontin1974`, `@fig_pi_vs_nc`, "at stationarity of the mean" (`A.typ:51`), "independent of $N_e$" and "The isolated-site calculation leaves the height of a possible limit on total diversity open" are intact. "different stretches of DNA" → "different sequence contexts" (`A.typ:31`) and "establish which alleles lie together on each homolog" → "phase them along each homolog" (`A.typ:33–34`) are meaning-preserving. Dropping "for this explanation" from "A difficulty" (`A.typ:27`) is safe by context.
- **Cut/recast:** Merges the paired-assembly sentence into the opening (`A.typ:3–7`), tightens connectives, adds the "guanine and cytosine (GC)" gloss. No claim cut.
- **Reader experience:** Smooth and close to the original's rhythm; preserves the "two distinct objects" distinction and the difficulty hinge. "phase them along each homolog" is a jargon bump and less explicit than the original's "which alleles lie together." Earns its 476 words.
- **Sentence worth keeping:** "A difficulty is that guanine and cytosine (GC) can still vary even if biased conversion has driven A and T to low frequency @charlesworth2022[“Biased Gene Conversion”]."

## Candidate B — 470 words

- **Fidelity:** None material. One added qualification: "where phase is resolved" (`B.typ:35–36`) is not in the original and narrows the phasing claim. `style-decisions.md:62` records 302 pseudohaplotype entries, so this is plausibly a needed accuracy correction rather than drift; verify against Methods. "The isolated-site bound does not predict this curve or say whether total diversity levels off, let alone at what height" (`B.typ:62`) is a stronger negative than the original's last sentence, but consistent with the unit note against implying a functional form. "among covered events" (`B.typ:50`) correctly makes $delta$ conditional, matching the $u delta$ formula. All numbers, citation keys and labels intact.
- **Cut/recast:** Compresses the opening heterozygosity sentence; defines $N_e$ and $mu$ inline; defines GC; uses "GC-changing (W/S)" (`B.typ:47`); writes "expected W/S-site heterozygosity" (`B.typ:52`); compresses section 2's opener into one question (`B.typ:44`). Drops "two distinct objects" (`B.typ:14`), "keep", and the explicit "A difficulty for this explanation" frame; these are emphasis losses only.
- **Reader experience:** Best written. Definitions land where readers need them, paragraph logic is clean, the bound → curve → census-substitution sequence is easy to follow, and the closing scope statement is crisp. Restoring "two distinct objects" would recover the one conceptual note it softens.
- **Sentence worth keeping:** "At stationarity of the mean, our fixed-rate model gives an $N_e$-independent bound on expected W/S-site heterozygosity: $E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$."

## Candidate C — 470 words

- **Fidelity:** Minor notes only; no numbers, citation keys or labels lost. Same added "where phase is resolved" (`C.typ:35–36`). "as $N_e$ grows" (`C.typ:41`) replaces "as population size increases"; it is consistent with the earlier "limit approached as effective population size grows" and likely the intended referent, but it is a literal referent change—confirm. Mild recasts: "makes A and T rare" vs "has driven A and T to low frequency" (`C.typ:28–29`); "diversity can fall below" vs "species fall below" (`C.typ:20`); "@lewontin1974" attached to "the paradox" rather than "Lewontin's question" (`C.typ:11`). "It does not tell us whether total heterozygosity approaches a limit or how high that limit might be" (`C.typ:57–58`) preserves and sharpens the final boundary.
- **Cut/recast:** Reorders blocks: Plateau naming and height/distribution distinction move before the benchmark (`C.typ:9–12`); "We ask whether…" and "Could biased transmission…" move to a short paragraph after linked selection (`C.typ:19–21`). Adds "proportional to $N_e$ for a given mutation rate $mu$" (`C.typ:46`) and "the neutral approximation when $x = N_e$" (`C.typ:63`), both formula-consistent. Drops "We derive it below"; moves the open-limit caveat earlier and ends on "Substituting $N_c$ for $N_e$ can shift the apparent bend" (`C.typ:65`). Content is safe; signposting and close are weaker.
- **Reader experience:** Lively in patches—"But C and G can have different neighbours" is excellent, and "Given coverage" is clear—but the reordering creates two short hinge paragraphs, the "paradox" wording loosens the Lewontin citation link, and ending on the bend shift costs the section its conceptual punch.
- **Sentence worth keeping:** "For small $x$ the curve follows $4 mu x$, the neutral approximation when $x = N_e$."

## Candidate D — 475 words

- **Fidelity:** Minor loss: drops "Paired vertebrate assemblies let us identify nearby differences" and folds "A single pair can reveal the combinations available to repair" into a general "Paired vertebrate assemblies establish which alleles lie together on each homolog—the combinations available to repair—though a single pair cannot measure their population frequencies" (`D.typ:34–36`). This is the only clear source-claim omission among the four; restore "identify nearby differences and" and consider keeping "a single pair can reveal." Everything else is highly faithful: "two distinct objects" (`D.typ:14`), "This explanation faces a difficulty" (`D.typ:28`), "We derive it below" (`D.typ:54`), and the final open-limit sentence (`D.typ:62`) all survive. No additions or referent shifts.
- **Cut/recast:** Light tightening; adds "$N_e$" after "effective population size" (`D.typ:11–12`); "transmits S with excess probability $delta$ above one half" (`D.typ:51–52`) and "from initial rise to plateau" (`D.typ:58`) are slightly clipped; the em-dash appositive is heavy but valid. Retains "homolog" where B/C use British "homologue"; minor, inherited from the original.
- **Reader experience:** Reads like a lightly tightened original—coherent, strong opening and close—but the assemblies sentence is dense and loses information, and a few compressed phrases are less polished than B/A. Earns its 475 words.
- **Sentence worth keeping:** "This explanation faces a difficulty: G and C can still vary even if biased conversion has driven A and T to low frequency @charlesworth2022[“Biased Gene Conversion”]."

## Ranking (best to worst)

1. **B**
2. **A**
3. **C**
4. **D**

B and A both preserve fidelity; B wins on teaching clarity and exact target. A is the safest fallback. C preserves every substantive claim and is often vivid, but accumulates more referent/signpost changes and loses the conceptual closer; its $N_e$ choice is likely right but unverified. D is the most conservative after A but is the only candidate to drop a source claim ("identify nearby differences"), which places it fourth despite its faithful ending.

## Recommended winner: B

- Exact target (470) with no number, citation or label change.
- Best claim-boundary prose: "an $N_e$-independent bound on expected W/S-site heterozygosity" (`B.typ:52`), "among covered events" (`B.typ:50`), and "does not predict this curve or say whether total diversity levels off, let alone at what height" (`B.typ:62`) collectively stop the bound being read as a total-diversity prediction.
- Best reader experience: integrated definitions (GC, $N_e$, $mu$, W/S, GC-changing), clean paragraph logic, strong ending.
- Two small revisions before integration: restore "two distinct objects" from A/D; verify "where phase is resolved" against Methods and keep it only if supported.

**Verdict:** B recommended; no P0/P1 blockers in B or A. If C or D are used instead, fix the noted referent/omission first.

## Transplant suggestions (material only)

- **B ← A/D:** Replace "Lewontin's question @lewontin1974 concerns the height of the upper edge and the distribution of species beneath it" (`B.typ:14`) with "Lewontin's question @lewontin1974 therefore contains two distinct objects: the height of the upper edge and the distribution of species beneath it." Restores the original conceptual distinction and the "therefore" link to effective vs census size at nearly the same length.
- **B ← C:** Add ", the neutral approximation when $x = N_e$" after "It follows $4 mu x$ at small $x$" (`B.typ:58`), from `C.typ:63`. It links the curve's small-$x$ limit to the neutral benchmark and to $N_e$; real clarity gain (~6 words, so B lands ~476).
- **If A is chosen:** transplant B's "among covered events", "expected W/S-site heterozygosity" and closing negative; plus C's $x = N_e$ gloss.
- **If D is used:** restore "identify nearby differences and" (`D.typ:34–36`) and smooth "from initial rise to plateau" (`D.typ:58`).
- **If C is used:** pin the "population size" vs $N_e$ referent and consider restoring "We derive it below."

## Overall note on the prompt/contract

- The 470 target was feasible. The 516 → 470 cut (~9%) was reached by all four (470–476) with every number, citation key, label and defined term intact; the saving came from connective tissue and sentence merging, not claim deletion. **Compression was not the binding constraint.**
- What was at risk was **qualification drift**: "at stationarity of the mean", the conditional scope of $delta$, "expected W/S-site heterozygosity", "possible limit", and the non-implication of the bound. B and C improved these explicitly; C's $N_e$ shift and D's dropped method claim are exactly the semantic changes the deterministic checks cannot see, confirming the pilot's warning about explicit referents.
- Contract points to clarify for later units: (i) whether "Define GC before first use" requires in-unit redefinition when the abstract already defines it (A/B/C define it; D relies on the abstract, as the original does); (ii) the intended referent of "population size" in the final question ($N_e$ vs $N_c$); (iii) whether writers may add corrective hedges such as "where phase is resolved" when the frozen original overstates relative to the recorded assembly classes; and (iv) whether signposts like "We derive it below" and final-sentence placement are protected or fair game.