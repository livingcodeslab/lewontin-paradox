## Review

**Scope and counts.** Original prose: 1170 words; target ~950. Candidate counts: **A 967, B 968, C 959, D 971** (checks JSON). All four leave the figure block/caption unchanged, keep `@fig_tract_opportunity`, `@palsson2025`, `Supplementary Fig. S30`, and both supplementary theory titles intact; none uses a spaced em dash; rewritten prose uses British spelling. `C.checks.json` and `D.checks.json` report no missing or added numbers, citations, or labels; A and B report missing numbers only.

- **Correct:** All four preserve the headline numbers (0.490/0.240, 0.213/0.088, 125/514, 1.10%, 0.798/0.794, 33/20/21.3, 286/459) and the main model distinctions. C and D preserve every number in the unit.
- **Fixed:** None. Read-only judge; no files were edited.

### Candidate A — 967 words
- **Fidelity problems:**
  - **[P1] Whole pilot paragraph cut.** `A.checks.json` lists `0.946`, `14.7%`, `15`, `27.3%`, `31.0%`, `70.1%`, `72.1%` missing. This paragraph is a distinct result (“scale of the configuration”) and carries its own qualification (“censored, model-based window fractions, not fractions of the genome under selection”). The protocol permits whole-claim cuts if recorded, but this is a substantial loss when C and D reach the target without it.
  - **[P1] Meaning shift, `A.typ:16-17`:** “The absence of selective flattening here constrains typical diversity, not the high-$N_e$ prediction” vs original “limits the explanation of typical diversity, not the high-$N_e$ prediction.” Dropping “the explanation of” changes what is constrained; “constrains typical diversity” reads as constraining observed diversity rather than its explanation.
  - **[P2] `A.typ:35`:** “Two GC-changing differences reinforce one another when their GC alleles share a homolog” drops the original “can” and moves “in a count-based model” to the cancel clause only.
  - **[P2] `A.typ:45`:** “all estimates derive from binned distances” broadens the original “it is a model-based estimate from binned distances.”
  - **[P2] `A.typ:75,85`:** “I compared” (twice) vs original “We.” This is an editorial voice defect in a co-authored manuscript.
  - **[P2] `A.typ:109`:** fronting “In every available alignment direction” can scope over the “five entirely below zero” count, not just the 101 above-zero pairs.
- **Cut/recast and safety:** Pilot paragraph cut; other changes are mostly sentence-level tightening. Keeps 191-subset, Spea/Electrona, bin-edge numbers, the explicit co-transmission boundary (`A.typ:130-132`), and all other numbers. Losing “That is the reason to examine coupled inheritance” slightly weakens the transition.
- **Reader experience:** Efficient and clear overall, but the two “I” slips and “constrains typical diversity” are jarring; cutting the pilot makes it leaner but less grounded.
- **Sentence worth keeping:** “Because events were selected for both markers copying the same source, this count follows directly from transmission at the GC-changing marker: it demonstrates co-transmission, not preferential transmission of a GC-richer tract.” (`A.typ:130-132`)

### Candidate B — 968 words
- **Fidelity problems:**
  - **[P1] Four result blocks cut; 18 numbers missing** (`B.checks.json`: `0.089, 0.164, 0.176, 0.190, 0.202, 0.241, 0.242, 0.277, 0.335, 0.471, 0.946, 14.7%, 15, 191, 27.3%, 31.0%, 70.1%, 72.1%`). Specifically: the 191-entry screened-subset medians for both q_any (0.471/0.242) and q_both (0.202/0.089); the entire Spea/Electrona paragraph (0.277/0.176 and 0.335/0.164); the integer-bin-edge sensitivity (0.190/0.241); and the pilot paragraph. These are robustness, flagship-species, and sensitivity results, not redundancy. Given C/D reach ~950 with all numbers, these cuts are not safe under a fidelity-first rubric.
  - **[P2] Missing explicit co-transmission boundary.** `B.typ:128-131` keeps the original entailment (“because both markers copied the same source in the selected events, this count follows directly from transmission at the GC-changing marker”) but, unlike A/C/D, never states that co-transmission is not preferential transmission of a GC-richer tract, which `units/linked.md` and `style-decisions.md` list as a claim boundary.
  - No alterations to retained numbers or claims; keeps “local W/S density” (`B.typ:86`), “entry-specific” (`B.typ:43`), “entirely” (`B.typ:107-108`), “controls regime membership,” and the “We” voice.
- **Cut/recast and safety:** Retained recasts are safe and often very close to the original; the cuts are the problem. “These sensitivities are not confidence intervals” now follows only the short/long-component alternatives, with bin-edge sensitivities removed.
- **Reader experience:** Smoothest prose of the four; faithful voice, good signpost (`B.typ:19-20` “That is the reason to examine coupled inheritance.”), clean flow. But it is thinned: fewer concrete robustness checks and no flagship-species opportunity comparison.
- **Sentence worth keeping:** “That is the reason to examine coupled inheritance.” (`B.typ:19-20`)

### Candidate C — 959 words
- **Fidelity problems:**
  - **[P1, verify] Added method claim, `C.typ:4-5`:** “Unlike the exploratory upper-edge fits, these regressions account for phylogeny.” This is not in the frozen original excerpt. It adds a phylogeny claim and, by attaching “exploratory” only to the upper-edge fits, does not state the exploratory status of these component slopes that `units/linked.md` asks to preserve (“component slopes and their exploratory status”). If the linked slopes are exploratory phylogenetic regressions, say so explicitly; if not, confirm the contrast. The judge cannot verify this from the listed paths.
  - **[P2] Referent shift, `C.typ:75`:** “70.1% of long-component windows” vs original “70.1% for the long component alone.” Shifts from a tract-length model variant to a window class. Shared with D.
  - **[P2] `C.typ:10`:** “single-site explanation of typical diversity” adds “single-site” (likely correct per style-decisions, but an addition to the original sentence).
  - **[P2] `C.typ:72,76`:** “In a pilot” recasts “initial draw-level summary”; “correlated identically” is awkward and less precise than the original “exact fair-swap reference has the same correlation.”
  - **[P2] `C.typ:103`:** “reversing the single-site prediction” slightly strengthens “opposing”; drops the phrase “controls regime membership” (though the 30/9 numbers demonstrate it); “GC counts differed” is slightly less precise than “nonzero net GC difference.”
  - No missing/added numbers or citations; keeps “local W/S density” (unlike D), “entry-specific random references,” “entirely above/below zero,” explicit co-transmission boundary (`C.typ:145`), matched-scale null, and model distinctions.
- **Cut/recast and safety:** No whole claims cut. Reorganises the first section, moves the proxy formula earlier, adds the excellent double-counting explanation for q_both, renames the subsection heading, and separates the matched-scale experiment into its own paragraph (`C.typ:153`). Safe except for the method-status sentence to verify and the 70.1% referent.
- **Reader experience:** Best of the four. Conceptually clean and well-paced: “Conditioning on coverage favours longer tracts” (`C.typ:25`), “The term we subtracted to avoid double counting…” (`C.typ:37`), “To separate phase from spacing…,” “Can linked transmission reduce diversity?” Clear separation of models and a strong sense of questions leading to answers. Minor awkwardness in “correlated identically” and “In a pilot.”
- **Sentence worth keeping:** “The term we subtracted to avoid double counting is the probability that a contiguous tract reaches both neighbours, $q_\"both\" = K(a+b)$.” (`C.typ:37-38`)

### Candidate D — 971 words
- **Fidelity problems:**
  - **[P1] Wrong referent, `D.typ:94-95`:** “correlations with core W/S density (Spearman $rho = 0.870$ and $0.859$, respectively)” vs original “Both tracked local W/S density similarly (Spearman $rho = 0.870$ and $0.859$).” Changes the variable from local to core W/S density; numbers are unchanged, so deterministic checks do not catch it. The pilot’s “core W/S density” is a different correlation (`D.typ:75`, rho = 0.946). This is exactly the pronoun/referent shift `style-decisions.md` warns about.
  - **[P2] Referent shift, `D.typ:73`:** “70.1% among retained long-component windows” (same issue as C).
  - **[P2] Precision losses:** `D.typ:37` “All 514 primary two-sided estimates exceeded their matched references” drops “entry-specific random reference”; `D.typ:113` “95% genomic-block bootstrap intervals lay above zero for 101 of 125 pairs and below zero for five” drops “entirely” twice and fronts “In every available alignment direction” so it may scope over the five below-zero cases; `D.typ:117` “On matched complete sites” loses “restricting both sides of the comparison to those sites” (observed and permuted).
  - **[P2] Additions/recast:** `D.typ:146` adds “synthetic” bias and “for the passenger” to the two-locus model (verify; likely true but not in original); relocates “In a GC-count model, two W/S differences add…” from the q_both paragraph to the pilot paragraph, preserving the claim but removing the motivation at the point where q_both is introduced.
  - Positive: `D.typ:3-4` “Separate exploratory phylogenetic regressions on core estimates from the same screened entries ($n = 192$)” explicitly preserves “exploratory” and “separate regressions on the same entries” (but adds “phylogenetic” and “census”; verify). `D.typ:42` “describe co-coverage, not transmission.” `D.typ:131-133` explicit co-transmission boundary.
- **Cut/recast and safety:** No whole numbers or claims cut; all 18 numbers present. Reorganises and recasts; the main safety issue is the local→core referent error, with several smaller precision losses.
- **Reader experience:** Good and compact, with clear transmission/co-transmission boundaries, but less clean than C: the relocated reinforcement sentence weakens the q_both motivation, the paired-median sentence is dense (“0.490 versus 0.240 for reaching at least one flank and 0.213 versus 0.088 for reaching both…”), “matched complete sites” is vague, and the method-first opening is dry.
- **Sentence worth keeping:** “Because both markers had to copy the same source, co-transmission follows from S transmission and does not demonstrate preference for a GC-richer tract.” (`D.typ:131-133`)

## Ranking (best to worst)

1. **C** — 959 words; all numbers/claims intact; no whole-claim cuts; best conceptual clarity and reader experience; closest to target. Needs verification of the component-slope method sentence and a one-referent fix at 70.1%.
2. **D** — 971 words; all numbers intact, strong explicit boundaries and exploratory-status wording, but a clear local→core referent error and several precision losses; reader experience slightly below C.
3. **A** — 967 words; keeps more results than B, including 191-subset/Spea/Electrona/bin edges and the explicit co-transmission boundary, but cuts the pilot paragraph, shifts “constrains typical diversity,” and uses “I compared.”
4. **B** — 968 words; smoothest prose and closest to original wording in retained text, but cuts four result blocks/18 numbers and omits the explicit co-transmission boundary statement—the largest fidelity loss.

## Recommended winner

**C**, with two flagged revisions before release:

1. **Verify/repair the component-slope status (`C.typ:4-5`).** Replace or qualify “Unlike the exploratory upper-edge fits, these regressions account for phylogeny” so it preserves the exploratory status of these component slopes required by `units/linked.md`. If confirmed, D’s wording, “Separate exploratory phylogenetic regressions on core estimates from the same screened entries ($n = 192$)…”, is the safer formulation.
2. **Restore the 70.1% referent (`C.typ:75`).** Use the original “70.1% for the long component alone” rather than “70.1% of long-component windows.”

Optional minor cleanups: restore “controls regime membership” and “nonzero net GC difference.”

**Why C:** It preserves every number, sample size, label, and citation (clean checks), cuts no claims or result blocks, keeps all model distinctions (screened subset, flagship species, bin-edge sensitivities, pilot summary, separate finite models), reaches 959 words (closest to 950), and teaches the geometry and claim boundaries more clearly than the other candidates. Its defects are localized and fixable; D’s local→core error is a concrete factual error, while A and B lose whole results.

## Transplant suggestions

- **D → C (material):** the method sentence at `D.typ:3-4`, “Separate exploratory phylogenetic regressions on core estimates from the same screened entries ($n = 192$)…”, if verified. It explicitly preserves “exploratory” and the separate-regression/same-entries boundary that C’s current sentence omits.
- **D → C (optional clarity):** “These binned-distance estimates describe co-coverage, not transmission.” (`D.typ:42`). C’s caption carries this boundary, but a prose echo is cleaner.
- **B → C (optional flow):** “That is the reason to examine coupled inheritance.” (`B.typ:19-20`). It gives C’s first section a smoother hand-off to the tract question; not a fidelity fix.

Only the first transplant materially improves fidelity; the others are minor clarity options.

## Overall note on the unit and contract

- **The 950-word target was feasible without losing results.** C (959) and D (971) kept every number in the unit; A (967) and B (968) reached the target mainly by deleting whole claims/results (A: pilot paragraph; B: pilot, 191-entry subset, Spea/Electrona, bin-edge sensitivity). The protocol’s non-negotiable 1 allows whole-claim cuts when recorded, but the stated goal and judge rubric require preserving every scientific claim and qualification. The contract should state explicitly whether whole-claim cuts are acceptable when the target is achievable by tightening, or require writers to hit the target without deleting result blocks.
- **Deterministic checks did not catch the most dangerous shifts.** D has zero missing numbers yet changes “local W/S density” to “core W/S density” for rho = 0.870/0.859; A shifts “limits the explanation of typical diversity” to “constrains typical diversity”; C adds “these regressions account for phylogeny”; both C and D recast “70.1% for the long component alone” as “long-component windows.” All are invisible to `checks.json`. The style-decisions warning about explicit numerical referents proved exactly relevant.
- **The exploratory-status requirement is underspecified in the frozen excerpt.** `units/linked.md` says to preserve “component slopes and their exploratory status,” but the original excerpt never states that status. Writers supplied context differently (D: “exploratory phylogenetic regressions”; C: “Unlike the exploratory upper-edge fits, these regressions account for phylogeny”; A/B: nothing). The judge cannot verify these from the listed paths. The unit notes should quote the exact required status, or the unit excerpt should include the surrounding context; candidate reports should log any restored context as they log cuts.
- **“Keep the separate-model paragraphs distinct” was interpreted inconsistently.** C splits the matched-scale experiment into its own paragraph; D keeps it with the three-site simulation; A and B keep all three models in one paragraph. If literal paragraph separation is intended, the note should say so.
- The major claim boundaries (opportunity/exposure vs transmission, co-transmission not preference, matched-scale null, lower bound, sensitivities not CIs) largely survived intact; the main risks were unnecessary cuts (B), subtle referent/method shifts (D, C, A), and omission of the explicit co-transmission statement (B).

**Merge verdict: OK with notes** — select C, subject to the two flagged revisions (component-slope exploratory status; 70.1% referent).