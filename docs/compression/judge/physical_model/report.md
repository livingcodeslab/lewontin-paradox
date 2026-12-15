## Review — blind judge, `physical_model`

**Counts (from `*.checks.json`; includes headings, excludes math/captions):** original 1143 words, target ≈720.

| Candidate | Prose words | Δ vs 720 | Deterministic checks |
|---|---:|---:|---|
| A | 730 | +10 | clean |
| B | 732 | +12 | clean |
| C | 731 | +11 | clean |
| D | 928 | +208 | missing `lee2015`, `lee2017`, `seol2019`; missing number tokens `1`, `2`, `2`, `2` |

**Correct (all candidates):** all four keep the figure block, caption, `@fig_repair` label and `Supplementary Fig. S29` reference; no spaced em dash; all avoid saying gBGC is “dropped” or asserting a D-loop lifetime as fact. A–C pass every deterministic check and land within ~1.5% of the target.

---

### Candidate A — 730 words (+10)

**Fidelity problems:**
- No hard failures; all numbers, citation keys and labels are present.
- `A.typ:107` says “Converted markers and meioses are not interchangeable (Methods).” The original says the product “does not distinguish a converted marker from a complete meiosis (Methods)” (`physical_model.md:157–159`). This is a different assertion about the model; restore the original limitation.
- `A.typ:80–81`: “GC counts also match between equal-length, gap-free homologues…” drops the modal from “can have identical GC counts” (`physical_model.md:113`).
- `A.typ:77–79` drops the explicit panel-C premise “(A/G, A/T, T/C)” and “three diploids”; the caption retains it, so this is a small loss of prose self-containment.
- `A.typ:102` lowercases “Supplementary theory” (original: “Supplementary Theory”).
- `A.typ:135` adds “against census size”; plausible and likely correct for `N_c`, but not in the excerpt—verify.
- Adds an accurate `PhaseReversal.lean` scope sentence (`A.typ:73–75`); consistent with `style-decisions.md:8` and the unit note, though absent from the frozen excerpt.

**Cut/recast and safety:** removes the first two subheads and “The physical complication” heading, placing recombination, sequence evidence, complication and `T_D` all under `== The persistence hypothesis` (`A.typ:3–46`). Content mostly survives, but the heading mislabels the opening ~350 words. Cuts “The complete sequence context…”, “persistence is only one factor…”, and “analytically tractable marginal limit”; the ideas survive except the marginal-limit framing. Keeps RecQ/HRDC detail, RAD51/DMC1 contrast, both worked examples, `s = 2d`, weak-drift limits, and all final-section numbers. “Ordinary co-copying can carry a neighbour with S under mismatch-specific bias alone” (`A.typ:72–73`) is an added distinction but murky—does “with S” modify “neighbour”? The key distinction is clearer in B.

**Reader experience:** Crisp, active, strong opener; final two paragraphs are excellent and tight (“0.71%, not an empirical bound… peaks at 1.27% in `_Spea_`”). The misleading heading structure, the “Ordinary co-copying…” stumble, and the missing panel-C genotype premise make it slightly less clean than B, but it reads well and earns its length.

**Worth keeping:** “An inherited tract need not record every round of copying.” (`A.typ:5`)

---

### Candidate B — 732 words (+12)

**Fidelity problems:**
- No deterministic failures.
- **Dropped qualification:** `B.typ:102–103` says “The product assumes coverage and bias combine across sampled contexts on the same sampling unit (Methods)” but omits the original “it does not distinguish a converted marker from a complete meiosis (Methods)” (`physical_model.md:157–159`). Restore this.
- `B.typ:74–75`: “have equal GC counts” drops the modal from “can have identical GC counts” (`physical_model.md:113`).
- `B.typ:83–84`: “GC measured on the final copied tract would depend on survival” is weaker than the original “would define the predictor through the survival outcome itself” (`physical_model.md:133–134`)—the circularity point is blunted.
- `B.typ:97`: “the outcomes reduce to W and S” drops “the analytically tractable marginal limit of the physical model” (`physical_model.md:145–146`).
- `B.typ:113–114` adds “`N_e`-independent” and “at these rates” (true from the formula, not in the original) and says “total diversity” for “total heterozygosity.” Minor.
- `B.typ:129`: “23 of 275 census entries” recasts original “23 of 275 species”; all candidates do this—see terminology note below.
- Adds accurate `PhaseReversal.lean` scope (`B.typ:54–55`) and “exploratory” for the upper-quantile fit (`B.typ:129–130`), consistent with the style log.

**Cut/recast and safety:** reorders well: recombination opening before `== The persistence hypothesis`; hypothesis, tract effect, figure, panel-C/ATG examples; then sequence evidence, complication, `T_D`, math. Cuts the first two subheads and “The physical complication” heading, so sequence/complication/`T_D` sit under “The persistence hypothesis,” but the order still teaches. Keeps every citation key, the RecQ/HRDC mechanism, the RAD51/DMC1 “differently” claim, panel-C genotypes, the ATG/GCT example, `s = 2d`, and both weak-drift limits. Cuts “The complete sequence context…” and the exact “persistence is only one factor…” sentence, but retains their substance (“GC count does not set the energetics”; “longer pairing need not increase transmission”; “whole pathway”). All cuts are safe except the omitted Methods caveat.

**Reader experience:** Best of the four. Smooth, well-paragraphed, finished-sounding prose. The sentence “A tract preference, beyond mismatch-specific bias and ordinary co-copying, could also favour a GC-conserving passenger or even W” (`B.typ:20–22`) nails the conceptual distinction; the panel-C paragraph is concrete; the final “How close” paragraph is compact, exact and clear. The sequence evidence arrives after the hypothesis/examples, a slight back-step, but it is short and coherent.

**Worth keeping:** “A tract preference, beyond mismatch-specific bias and ordinary co-copying, could also favour a GC-conserving passenger or even W (@fig_repair).” (`B.typ:20–22`)

---

### Candidate C — 731 words (+11)

**Fidelity problems:**
- No deterministic failures, but substantive claim losses the checker cannot see.
- **RecQ/HRDC evidence hollowed out:** `C.typ:21–22` reduces the original (`physical_model.md:35–39`) “Bacterial RecQ unwinds less stable DNA more readily and pauses at more stable duplex regions; its HRDC domain amplifies those pauses. This provides a physical precedent for sequence-dependent processing that could discriminate between strand invasions @seol2019” to “Bacterial RecQ/HRDC provides a physical precedent for sequence-dependent processing @seol2019.” The citation survives but its supporting claim and the link to “strand invasions” are gone.
- **RAD51/DMC1 claim lost:** `C.typ:22–24`: “RAD51 and DMC1 mismatch tolerance depends on mismatch identity, position and distribution” omits original “Mismatch tolerance differs between RAD51 and DMC1 and depends on…” (`physical_model.md:42–44`). The between-protein difference is dropped, and the sentence reads awkwardly.
- **Modal strengthening:** `C.typ:67–69`: “substrate GC content affects homologous pairing and productive strand exchange differently” for original “can affect the two differently” (`physical_model.md:104–106`); also drops “separate homologous pairing from productive strand exchange.”
- **Worked examples cut:** after the figure (`C.typ:38–40`), `C.typ:64` jumps straight to `== The physical complication`; the entire panel-C swapping argument and ATG/GCT comparison (`physical_model.md:87–98`) are gone from prose. The general claim survives (“even a locally GC-decreasing allele can travel with a favoured tract”), and the caption retains panel C, but the ATG/GCT example and the concrete demonstration of “local allele and whole haplotype need not point the same way” are lost.
- Small omissions: “successive” base-triplet stabilisation (`C.typ:17–18` vs `physical_model.md:34`); “direction” in “Phase can change predicted transmission” (`C.typ:38` vs `physical_model.md:61`); “survey entries” for “species” (`C.typ:139`)—this one risks collision with the 514 survey entries terminology.
- Note: C preserves the Methods caveat exactly (`C.typ:105–107`), “can have identical GC counts” (`C.typ:74`), all formal results (`s = 2d`, weak-drift limits), and adds two accurate scope clarifications: “Persistence means survival after extension begins, not mismatch-specific resolution or ordinary copying alone” (`C.typ:31–33`) and Lean “not the tract-level phase prediction” (`C.typ:118–119`). It gives no `PhaseReversal` scope sentence (contract ambiguity—see note).

**Cut/recast and safety:** retains the original section architecture and headings, which is a real strength. The math and final section are almost verbatim-faithful and compact. The RecQ collapse and worked-example cuts are not safe for teaching; the general claims survive but the section is noticeably thinner.

**Reader experience:** Easiest to navigate because it keeps the original headings, and its final paragraph (“Three scales summarise the comparison…”) is the best of the four—exact and clear. But the sequence paragraph is dense and, in the RecQ and RAD51 sentences, less informative and less grammatical than B; the phase section ends abruptly after the figure. Brisk and accurate in the math, less satisfying as an explanation.

**Worth keeping:** “Persistence means survival after extension begins, not mismatch-specific resolution or ordinary copying alone.” (`C.typ:31–33`)

---

### Candidate D — 928 words (+208)

**Fidelity problems (hard):**
- **Missing citations and their claims:** `D.checks.json` flags `lee2015`, `lee2017`, `seol2019`. `D.typ:14–22` has no “homology recognition and strand exchange proceed through successive stabilization of base triplets @lee2015 @lee2017” (`physical_model.md:33–34`) and no RecQ/HRDC precedent at all (`physical_model.md:35–39`). This fails the citation-key requirement and removes two evidence claims.
- **Missing results/numbers:** `D.checks.json` reports missing number tokens `["1","2","2","2"]`. D omits the genic coefficient “`s = 2d`” (`D.typ:122–124`; original `physical_model.md:155–159`) and the two weak-drift limiting expressions `f^* approx mu_(S arrow W)/(2u delta)` and `E[2f(1-f)] approx mu_(S arrow W)/(u delta)` (`physical_model.md:177–179`; absent from `D.typ:142–149`). Consequently, “only as a smooth interpolation between those limiting regimes” (`D.typ:147–149`) refers to a second limiting regime that is never stated. These are substantive result/notation losses, not just word counts.
- **Dropped claim:** `D.typ:6–9` says only “in both crossover and noncrossover outcomes,” omitting “Noncrossover resolution retains the original flanking chromosome; crossover-associated branch migration shares early intermediates but resolves them differently” (`physical_model.md:21–23`).
- **Dropped definition:** no “Write W for A or T and S for G or C” (`physical_model.md:57`); D.typ:22–25 uses S/W without defining it in the unit.
- **Dropped premise:** panel-C prose (`D.typ:64–68`) no longer states the three diploids’ identical unphased genotypes (A/G, A/T, T/C), spacing and total GC (`physical_model.md:87–89`); only the caption carries it.
- **Modal strengthening:** `D.typ:16–17` “GC pairs increase the residence time” removes “can also” (`physical_model.md:40–42`).
- `D.typ:160`: “23 of the 275 census-bearing entries” invents an undefined modifier; original is “23 of 275 species.”

**Protocol compliance:** 928 words is a 29% overrun; protocol says a large overrun is not acceptable. It also violates British-English rule 7 in prose it rewrites: `D.typ:73` “stabilizes,” `D.typ:81` “homologs,” `D.typ:92–93` “summarizing… normalized,” `D.typ:153` “summarize,” mixed with British “behaviour,” “neighbouring,” “favoured.” The caption’s American spellings are fine because captions must remain unchanged; these are in rewritten prose.

**Cut/recast and safety:** D is mostly original prose lightly compressed, which explains the length; its cuts hit evidence, results and definitions rather than redundant framing. It does preserve several exact qualifications well—e.g. “This is a bound on expected heterozygosity at a W/S site, not on every generation, every species, or total heterozygosity, and individual generations may exceed it” (`D.typ:136–138`), the converted-marker/meiosis clause (`D.typ:124–127`), and “analytically tractable marginal limit” (`D.typ:117–119`). But the hard failures dominate.

**Reader experience:** Reads smoothly because it is close to the original; the physical-complication paragraph and the bound caveat are strong. But it is not compressed, the missing citations leave visible gaps, “between those limiting regimes” dangles, “census-bearing entries” is clunky, and the American/British mix jars. It does not earn its 928 words.

**Worth keeping:** “This is a bound on expected heterozygosity at a W/S site, not on every generation, every species, or total heterozygosity, and individual generations may exceed it.” (`D.typ:136–138`)

---

## Ranking (best to worst)

1. **B** — 732 words; clean checks; best prose and conceptual clarity; preserves nearly all evidence and formal results. One dropped qualification plus two small modal/framing losses, all easy transplants.
2. **A** — 730 words; clean checks; crisp and lively; preserves more evidence/examples than C; weak heading architecture, minor paraphrase of the Methods caveat, modal/framing losses.
3. **C** — 731 words; clean deterministic checks and the best structure/final paragraph/math fidelity, but substantive non-deterministic losses: RecQ evidence hollowed out, RAD51/DMC1 difference dropped, worked examples cut.
4. **D** — 928 words; hard citation and result/number failures, 29% over target, British-English violations. Fails both fidelity and compression.

## Recommended winner: B

**Reasons:**
- **Fidelity:** No missing or added numbers, citations or labels; keeps all citation keys, the RecQ/HRDC mechanism, the RAD51/DMC1 difference, the panel-C genotypes and ATG/GCT example, `s = 2d`, both weak-drift limits and the full single-site comparison. Its only real qualification loss is the converted-marker/meiosis clause; the other issues are wording/modal.
- **Reader experience:** The cleanest thread and best sentence-level polish; the “beyond mismatch-specific bias and ordinary copying” distinction is exactly what the section needs; the final “How close” paragraph is compact and exact. It reads like a finished edit rather than a compression exercise.
- **Compression:** 732 words vs 720 target (+1.7%), while preserving more scientific content than C and more evidence than C/D. (D demonstrates that retaining original prose does not equal fidelity.)
- **Repairability:** its remaining fidelity gaps can be closed with short transplants from C/D without further restructuring.

**Transplant suggestions for B (in priority order):**
1. **Must (fidelity):** after `B.typ:102–103`, restore the Methods caveat from D (`D.typ:124–127`) or C (`C.typ:105–107`): “The product assumes that coverage and conditional bias can be combined over the sampled contexts, and does not distinguish a converted marker from a complete meiosis (Methods).” This fixes the one dropped qualification.
2. **Must (fidelity):** replace “have equal GC counts” (`B.typ:74–75`) with C’s “can have identical GC counts” (`C.typ:74`).
3. **Recommended (fidelity):** replace “GC measured on the final copied tract would depend on survival” (`B.typ:83–84`) with D/C’s “computing GC over the tract ultimately copied would define the predictor through the survival outcome itself” (`D.typ:102–104`; `C.typ:88–90`). Restores the circularity point exactly.
4. **Recommended (clarity/fidelity):** after the `S(t|C)` display (`B.typ:81–82`), add A’s “At fixed $t$ we predict higher $S(t | C)$ for otherwise comparable GC-richer segments.” (`A.typ:42–43`). This puts the directional hypothesis in prose rather than only in the caption.
5. **Recommended (clarity/fidelity):** replace “the outcomes reduce to W and S” (`B.typ:97`) with C’s “leaves W and S as alternatives: the physical model’s analytically tractable marginal limit” (`C.typ:99–100`). Restores the reason the single-site limit is singled out.
6. **Optional (fidelity):** replace “GC count does not set the energetics” (`B.typ:71–72`) with “GC content alone does not determine the relevant free energies” (`C.typ:69–70`; `physical_model.md:106–107`).

Only items 1–2 are strictly needed; 1–3 add roughly 15 words (~747 words, still a slight overrun), and 4–5 are clarity improvements if budget allows.

## Overall note on the prompt/contract

- **Feasibility:** the 720-word target was feasible. A, B and C reach 730–732 while retaining all core quantitative claims and the single-site calculation. D shows the failure mode of treating the task as light copy-editing: 928 words and still missing required citations/results. The 37% cut needs structural choices (dropped subheads, shortened connective prose, selected examples), which is where the candidates diverged.
- **Qualification risk:** the deterministic checker catches D’s missing citations and numeric tokens, but not the losses that most affect scientific meaning: B’s dropped converted-marker/meiosis caveat, C’s hollowed-out `@seol2019` citation and dropped “differs between RAD51 and DMC1,” modal “can” losses in A/B/D, and the missing standalone ATG/GCT example in C. The contract’s “every claim preserved” also sits in tension with “if a whole claim is cut, its numbers may disappear with it—record the cut” at a 37% reduction; the judge’s claim-level read cannot be replaced by the checks.
- **Terminology:** all four rewrite “23 of 275 species” as entries (`A.typ:133`, `B.typ:129`, `C.typ:139`, `D.typ:160`). This is consistent with `style-decisions.md` (“not ‘species’ where the denominator is entries”) if 275 is entry-level; I was instructed not to read the analysis files to verify that referent. A/B’s “census entries” is the cleanest formulation; C’s “survey entries” risks collision with the 514 survey entries, and D’s “census-bearing entries” should be rejected. Confirm the denominator and standardize.
- **Contract inconsistency:** the unit note says “Keep … the scope of PhaseReversal” (`physical_model.md:8`), but the frozen original excerpt contains no `PhaseReversal` sentence. A and B add an accurate scope statement consistent with `style-decisions.md:8`; C and D omit it. The orchestrator should decide whether this is a required addition or an out-of-unit boundary; it should not decide the winner.
- **Exploratory status:** A and B add “exploratory” to the upper-quantile fit (`A.typ:135`; `B.typ:129`), matching `style-decisions.md`’s requirement to preserve exploratory status of upper-edge fits; C and D retain the original unlabelled wording. If that boundary applies to this fit, B/A are safer and the integrated winner should keep “exploratory.”

**Selection verdict:** OK with notes — select **B**, with transplants 1–3 applied before integration.