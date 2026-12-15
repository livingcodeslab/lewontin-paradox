# Candidate report: physical_model

- **Model / unit:** GLM-5.3 (LunaRoute) / `physical_model` (A physical model of biased transmission)
- **Branch:** `cand/physical_model/glm`
- **Base:** `HEAD:manuscript.typ`, saved as `/tmp/base_physical_model_glm.typ`
- **Prose words before:** 1143 (`analysis/compression/slice.py`)
- **Prose words after:** 928 (target 720; see *Uncertainties*, item 1)

## Editorial choices

I kept the unit's two-level architecture—molecular mechanism first, single-site
calculation second—and tightened every paragraph rather than reordering claims.
The recombination primer now runs from break to D-loop to the repeated-invasion
cycle that @ahuja2021 documents, closing on the sentence that motivates
everything after it (the inherited tract is the surviving record of a
complicated history). The sequence-dependence evidence became one sentence with
three experimental anchors, so that the section's conclusion—the complete
sequence context, not a GC count alone, is the relevant physical object—stands
as its own sentence. The persistence hypothesis keeps the mechanism paragraph
and now defines gBGC in the same breath as the phase prediction, pointing at
Figure 2. The post-figure prose adds only what the caption lacks: the
flanking-swap that removes the contrast, and the ATG/GCT comparison in which
tract-level and local directions oppose. The physical complication keeps all
four of its hedges (GC can hinder the opening required for invasion; a longer
intermediate lifetime does not necessarily mean greater donor transmission; the
sign requires experimental confirmation; equal-GC homologs supply no
directional contrast). The formal section keeps every display equation
byte-identical and every claim boundary: the extension-initiation origin of the
persistence clock, the donor interval fixed before extension together with the
circularity rationale, the marker-versus-meiosis caveat, the W/S-site scope of
the bound, the Lean verification sentence (the PhaseReversal-adjacent scope
statement), the "only as a smooth interpolation" caveat, and the
single-site/observed-edge distinction. The three-scale comparison keeps every
number with an explicit referent and recasts "23 of 275 species" as "23 of the
275 census-bearing entries" per the assembly-entries terminology decision. The
long formal paragraph was split into three (weights, time origin, marginal
limit) for readability; British spelling was applied to the rewritten prose
(neighbouring, favoured, favour, behaviour).

## Cut list (claims and sentences deliberately removed)

1. **Bacterial RecQ precedent** — "Disruption is sequence-dependent too.
   Bacterial RecQ unwinds less stable DNA more readily and pauses at more
   stable duplex regions; its HRDC domain amplifies those pauses. This provides
   a physical precedent for sequence-dependent processing that could
   discriminate between strand invasions; the meiotic counterpart remains to be
   established." Rationale: the most indirect of the four sequence-dependence
   anchors (a bacterial helicase, not a meiotic repair protein); three
   independent anchors remain (@qi2015, @karymov2008, @borgogno2016 @luo2021
   @xu2021), and the honest "remains to be established" boundary survives in
   "its sign requires experimental confirmation".
2. **Base-triplet stepping** — "homology recognition and strand exchange
   proceed through successive stabilization of base triplets". Rationale: the
   Rad51-lifetime result carries the stability-follows-composition point.
3. **Noncrossover/crossover resolution contrast** — "Noncrossover resolution
   retains the original flanking chromosome; crossover-associated branch
   migration shares early intermediates but resolves them differently."
   Recast as "in both crossover and noncrossover outcomes"; the empirical unit
   already defines this repair in plain words ("repaired without an exchange of
   chromosome arms") and the Figure 2 caption names the noncrossover pathway.
4. **W/S re-definition** — "Write W for A or T and S for G or C." Defined two
   sections earlier in "What a diversity limit would require"; this was its
   third statement.
5. **Panel-C genotype list and summary** — "(A/G, A/T, T/C)" and "The
   arrangement of the same differences changes the prediction." The caption
   states the shared unphased genotypes and spacing and works all three
   examples; the main text keeps the flanking-swap point, which the caption
   lacks.
6. **ATG/GCT closing sentence** — "The local allele and the whole haplotype
   need not point the same way." Folded into "shows how a local change can
   oppose the tract-level direction".
7. **Free-energies clause** — "GC content alone does not determine the relevant
   free energies." Subsumed by the integration sentence and the equal-GC
   boundary.
8. **Post-establishment scope sentence** — "The proposed effect concerns
   persistence and productive processing after an intermediate has become
   established." The scope survives in the formal section: the clock starts at
   the initiation of extension, and the survival function is conditional on
   "extension initiated".
9. **Genic coefficient** — "and the genic coefficient is $s = 2d$". $s$ is not
   used again in the main text, and the supplement's Formalization narrative
   defines it independently (`genicCoeff_eq_double_drive`).
10. **Weak-drift deterministic balance** — "With weak drift and W rare, the
    balance approaches $f^* approx mu_(S arrow W)\/(2u delta)$ and
    $E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$." This showed the bound is
    attained in the deterministic limit; the interpolation sentence still
    bridges the neutral and bounded regimes.
11. **Absorbed restatements** (no claim lost): "The sequence dependence of
    these interactions is experimentally accessible" → "These interactions are
    experimentally sequence-dependent"; "and define a conditional survival
    function" → "with conditional survival function"; "obtained from" → "from";
    "summarizing the probability of the repair histories that produce it, and
    normalize the weights" → "summarizing the repair histories that produce it,
    normalized"; sentence merges around the displays.

No methodological details were removed (this unit contains no Methods text);
the supplement pointers it carries are unchanged: "The tetrad calculation and
the marginal-coalescent connection are in Supplementary Theory" and
"Supplementary Fig. S29". The "(Methods)" pointer on the product caveat is
retained.

## Numbers, citations and labels removed

- **Citations:** `@seol2019` (removed with the RecQ claim, item 1); `@lee2015`
  and `@lee2017` (removed with the triplet claim, item 2). `@ahuja2021` remains
  attached to repeated invasion in both prose and caption; `@qi2015`,
  `@karymov2008`, `@borgogno2016`, `@luo2021`, `@xu2021`, `@gupta1998`,
  `@gupta1999` and `@gupta2001` all retain their claims.
- **Numbers:** exactly four tokens, all inside the two cut claims of items 9
  and 10: one "2" from $s = 2d$; one "2" from $f^* approx mu_(S arrow
  W)\/(2u delta)$; one "2" and one "1" from $E[2f(1-f)] approx mu_(S arrow
  W)\/(u delta)$. Every other number—0.71%, 1.22%, 1.27% (_Spea_), 1.7,
  0.4–1.8%, 0.635–0.812%, 23, 275, and every digit inside the display
  equations—is unchanged and keeps an explicit referent.
- **Labels:** none removed or added. The Figure 2 block, its caption and the
  `<fig_repair>` label are byte-identical to the base.
- **Additions:** none (checker reports empty `numbers_added`,
  `citation_keys_added`, `labels_added`).

## Uncertainties

1. **Word target.** 928 against the 720 aim (+29%). After three tightening
   rounds, every remaining block is either on the unit-notes keep-list
   (mechanism; distinction from mismatch-specific bias; persistence definition
   from extension initiation; PhaseReversal/Lean scope; isolated-site
   inequality with 0.71%/1.22%/23-of-275; honest discrepancy; Figure 2 and
   Supplementary Fig. S29 references) or carries a style-decisions claim
   boundary (equal-GC no-contrast; donor interval fixed independently of
   survival; smooth-interpolation caveat). Reaching 720 requires removing
   load-bearing content that is *not* on that list; I escalated the choice and
   the supervisor was unavailable, so I shipped the fidelity-first candidate.
   The menu, with costs, for a revision pass:
   (a) ATG/GCT + panel-C prose after Figure 2, −74 (the caption carries panel C;
   the mismatch-distinction survives in one clause of the persistence
   paragraph);
   (b) the gupta1998/1999/2001 cluster with the "GC-rich donor duplex resists
   invasion" claim, −38 (the physical complication's hedges would rest on
   assertion);
   (c) the karymov2008 GC-junction clause, −11 (the only direct GC-specific
   stabilization anchor);
   (d) the $4 N_e mu$ recovery sentence, −11 (the $N_e^*$ crossover definition
   stays; the linked unit uses "crossover");
   (e) the $w(H | C)$ normalization display and lead-in, −20.
   (a)+(c)+(d)+(e) ≈ 795; adding (b) ≈ 760. I do not see a path to 720 without
   cutting keep-list items themselves.
2. **Terminology recast.** "23 of the 275 census-bearing entries" replaces
   "23 of 275 species" per the assembly-entries decision; the supplement
   still says "species" for the same count, so main text and supplement now
   differ in wording (not in substance) on this denominator.
3. **British English.** Applied to rewritten prose (neighbouring, favoured,
   favour, behaviour). The frozen Figure 2 caption retains its original
   "favors", so a caption/prose spelling split remains that only a caption
   edit (out of scope in this pass) could remove.
4. **En dashes.** "0.4–1.8%" and "0.635–0.812%" use literal U+2013 characters
   in the source; they were preserved byte-for-byte (some file viewers render
   them as "--").
5. **Weight function.** The $w(H | C)$ normalization display was kept with
   shortened prose. The supplement's "Optional equilibrium weighting" section
   uses $w(H | C)$ for a different, illustrative Boltzmann weight; no conflict
   arises either way, but cutting the main-text display (menu item e) would
   leave the supplement's usage as the only definition of $w$.

## Validation

- `python3 analysis/compression/slice.py`: `physical_model` 928 (base 1143);
  all other units byte-identical to base (intro_theory 516, empirical 564,
  linked 1170, discussion 498, methods 3141).
- `python3 analysis/compression/checks.py --original /tmp/base_physical_model_glm.typ
  --candidate manuscript.typ --unit physical_model`:
  words 1143 → 928; `numbers_missing` ["1","2","2","2"]; `citation_keys_missing`
  [lee2015, lee2017, seol2019]; `numbers_added`/`citation_keys_added`/
  `labels_missing`/`labels_added` empty; `spaced_em_dash` false.
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py
  --out /tmp/proofs-physical_model-glm`: PASS — manuscript 21 pages,
  3 figures, 0 tables, zero Typst warnings; PASS closed em dashes including
  soft wraps; REVIEW "supplement 43 vs 37 pages" is the same local pagination
  artifact the empirical pilot candidates reported (the supplement is
  untouched here).
- The Figure 2 block, caption and all display equations are byte-identical to
  the base; the diff is confined to the `physical_model` unit.
