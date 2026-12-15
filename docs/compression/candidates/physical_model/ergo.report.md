# Candidate report: `physical_model`

- **Model:** Ergo (LunaRoute)
- **Unit:** `physical_model`
- **Branch:** `cand/physical_model/ergo`
- **Base:** `40af995`; original saved as `/tmp/base_physical_model_ergo.typ`
- **Prose words:** 1,143 before; **731 after** (target 720; 412 words removed, 36.0%)

## Editorial choices

I kept the existing architecture but made the argumentative sequence more direct: contiguous repair creates a tract, sequence can tune intermediate lifetime, persistence after extension initiation adds a tract-level effect to mismatch-specific gBGC, opposing physical effects leave its sign open, and the isolated-site formalism leads to the empirical scale comparison. The main saving came from removing prose that repeated the untouched Figure 2 caption or developed supplementary asides. I also compressed the molecular evidence and the derivation’s signposting while retaining its equations, definitions, estimand, and qualifications. British spelling and closed punctuation were applied throughout the rewritten prose. Following the terminology decision, the final comparison now says “23 of 275 survey entries” rather than “23 of 275 species”; the numerical referent is unchanged.

The inequality remains explicitly a bound on expected W/S-site heterozygosity, not total heterozygosity or every generation/species. The Lean statement remains restricted to the finite-state implication and is explicitly separated from the tract-level phase prediction. The central 0.71% scale, 1.22% fitted GC-changing scale, 1.27% observed maximum, sensitivity intervals, 23-of-275 comparison, and honest discrepancy statement all remain. The Figure 2 block and caption are byte-identical, and Supplementary Fig. S29 remains the single-site reference.

## Deliberately cut claims and sentences

- **Post-figure panel-C walkthrough and ATG/GCT example.** I removed the prose restating the identical unphased genotypes, spacing and total GC content; the central-allele and flanking-pair swaps; and the separate ATG/GCT demonstration that local and whole-haplotype directions can oppose one another. The unchanged figure and detailed caption retain the three conditional diploid examples and their non-measurement caveat. This was the largest single cut. The deleted ATG/GCT and flanking-swap examples contained only spelled-out quantities (“one more GC base”, “net gain of one GC base”, and “one GC gain”), not numeral tokens.
- **Unbiased-conversion aside.** I removed the paragraph stating that unbiased conversion leaves expected allele frequency unchanged while potentially changing associations among sites, together with its pointer to the tetrad and marginal-coalescent treatment in Supplementary Theory. This was a self-contained aside rather than part of the isolated-site derivation.
- **Enumerated integration stages.** I removed the standalone list saying that net transmission bias integrates recognition, invasion, extension, disengagement, annealing and subsequent repair. The surrounding complication still contrasts pairing with productive exchange and cautions that lifetime need not determine donor transmission.
- **Molecular-evidence detail and framing.** I removed the opening claim that sequence dependence is experimentally accessible and the closing statement that complete sequence context, rather than GC count alone, is the relevant physical object; the latter boundary survives in the physical-complication paragraph. The RecQ sentence no longer specifies that it unwinds less-stable DNA more readily, pauses at stable duplex regions, or has pauses amplified by HRDC; it now retains only the cited physical precedent and the unestablished meiotic counterpart. The Rad51, base-triplet, Holliday-junction and mismatch-tolerance evidence remains attached to its citations.
- **Rhetorical and repeated signposting.** I replaced the opening question about donor advantage with the direct persistence mechanism and folded repeated warnings about time origin, survival-defined predictors and later processing into shorter statements. No associated qualification was intentionally dropped.

## Numbers, citations and labels removed

- **Numeral tokens:** none. `checks.py` reports no missing or added numbers.
- **Citation keys:** none. All prose citations and the figure’s `#cite(<ahuja2021>, form: "prose")` remain.
- **Labels/cross-references:** none. `<fig_repair>` and `@fig_repair` are unchanged; no labels were added.
- **Typography check:** no spaced em dash or `---`.

## Validation

- `python3 analysis/compression/slice.py` → `physical_model words=731 target=720`.
- `python3 analysis/compression/checks.py --original /tmp/base_physical_model_ergo.typ --candidate manuscript.typ --unit physical_model` → no missing/added numbers, citations or labels; `spaced_em_dash: false`.
- A separate byte comparison confirmed that the figure block is unchanged and all text outside `physical_model` is unchanged.
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-physical_model-ergo` → manuscript PASS: 21 pages, three figures, zero Typst warnings. The command’s only `REVIEW` line concerned supplement pagination changing from 43 to 37 under the local font/version; supplement compilation itself passed.

## Uncertainties and residual risks

The two substantive cuts above are the main residual risk: the ATG/GCT local-versus-haplotype example and the unbiased-conversion/marginal-coalescent aside are no longer present in this unit. I judged them the cleanest removable material because the former is closely related to the retained conditional examples and the latter is explicitly developed in Supplementary Theory.

The unit notes also name the scope of `PhaseReversal.lean`, but that module is not named in the base unit. I did not import a new module-level claim from the supplement; instead, I kept the existing Lean statement explicitly bounded to finite-state algebra and stated that it does not check the tract-level phase prediction.
