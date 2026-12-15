# Candidate report — discussion unit

**Model:** GLM-5.3 (LunaRoute)
**Unit:** `discussion`
**Branch:** `cand/discussion/glm`
**Prose words:** 498 → 520 (target 570; the unit was already under target, so nothing was cut for its own sake)

## Editorial choices

The original Discussion was faithful but flat: it announced "three questions" and then answered them without signposts, its long second paragraph mixed assembly findings with pedigree caveats and alternative explanations, and the closing "next test" referred to the genealogies only through the pronoun "them". The rewrite keeps every claim, number, citation, label and qualification in place and spends its small word allowance on structure and explicit referents. The three questions are now labelled with the manuscript's own terms — opportunity, phase, transmission — which reinforces the standing claim boundary that opportunity/exposure is not a transmission probability; the paragraph then ends at the third question, so the pedigree evidence with its co-copying caveat, the averaging-away caveat, and the shared-demography/background-selection alternative stand as a separate paragraph about what transmission evidence currently exists. Small clarity repairs: "over a broad range" now reads "over a broad range of census sizes"; "Once their positions are fixed" becomes "once the variant positions are fixed"; "Pedigree data show that..." becomes "Pedigree data address the third question:..."; the two model-scope sentences are joined by a colon; the Schweiger percentage list uses semicolons so that its three denominators read unambiguously; and the final paragraph's "shortens them" is expanded to "shortens the genealogies of linked variants", making the closing test explicitly echo the opening requirement (an effect on the genealogies of linked variants that persists as recombination changes their backgrounds). American spellings in the rewritten prose were converted to British (modelled, favoured, neighbouring), and one awkward mid-phrase line break ("single- and / multi-SNP") was reflowed. No new claims were added: the unit still runs from the plateau-versus-isolated-site-bound framing, through the three questions and their limits, to the proposed test, the multi-variant conversion literature, and the model-scope/next-test close.

## Deliberately cut

Nothing. No claim, sentence, number, citation, label or qualification was removed. The net change is +22 words. (Not applicable: no methodological details or supplement locations were removed, as this is the discussion unit.)

## Numbers, citations, labels removed

None. All Schweiger et al. percentages and denominators are retained in full (60.7% GC bias among 1,815 converted SNPs in 1,692 human sperm noncrossovers; 65.7% among converted SNPs in NCO reads overlapping a DSB–PRDM9 motif, $n = 841$; 62.3% in multi-SNP tracts, $n = 218$ converted SNPs, 95% CI 55.7--68.6%), each with its referent kept explicit, per the pilot decision on numerical referents. All citation keys and labels are retained (`@fig_repair`, `@lesecque2013`, `@li2019`, `@gergelits2021`, `@porsborg2025`, `@schweiger2026`); `checks.py` reports no missing or added numbers, keys or labels, and no spaced em dash.

## Uncertainties

- "The models show why that reach alone may be insufficient" keeps the original's referent for "the models" (the three-site and two-locus simulations of the preceding section); I did not coin a narrower label such as "the finite models", which the section heading uses but the prose never does.
- "Multi-variant conversion measurements bear directly on this regime" was kept as written; "this question" would have been more proximate but slightly overstates how directly these measurements probe tract composition, as opposed to the multi-variant regime itself.
- The three-question labels (opportunity, phase, transmission) are my inference from the manuscript's own section structure and terminology ("tract opportunity", "local phase", transmission); the underlying findings are the original's own sentences apart from the British spellings and the antecedent repairs noted above.
- "(see above)" was retained as the pointer to the pedigree results; the manuscript has no section cross-reference mechanism to replace it with.
- The render check (`check_submission_render.py`) passes with zero Typst warnings but reports REVIEW notes on pagination (manuscript 23 vs 21 pages, supplement 43 vs 37) attributable to the local font or Typst version: the untouched supplement shows the same shift, so this is environmental rather than an effect of the edit.

## Validation

- `python3 analysis/compression/slice.py`: discussion 498 → 520 words (ceiling 570); all other units unchanged.
- `python3 analysis/compression/checks.py --original /tmp/base_discussion_glm.typ --candidate manuscript.typ --unit discussion`: no numbers missing/added, no citation keys missing/added, no labels missing/added, `spaced_em_dash: false`.
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-discussion-glm`: PASS, zero Typst warnings for manuscript and supplement.
