# Candidate report: `empirical`

- **Model:** GPT-6.2 Sol (`gpt-6.2-sol`)
- **Unit:** `empirical` (`= The empirical plateau` to before `= A physical model of biased transmission`)
- **Prose:** 564 → 553 words (11 fewer; target 550), measured by `analysis/compression/slice.py`.

## Editorial choices

The opening reads the toad–lanternfish contrast off Figure 1 before giving the limits of the census estimates. I separated the fitted height from the count above the curve, then set the rising typical diversity against the shallower direct estimates at the upper quantiles. The omission and census-range checks sit together so readers can see what makes the tail slope fragile. The component fits are an internal check on the same genomes, not independent confirmations, and the close asks whether a C/G allele can gain a transmission advantage from the DNA around it. Figure 1 and the preregistration text are unchanged.

## Cuts

- No scientific claims or qualifications were removed.
- Replaced the stand-alone question about GC-conserving differences with the result it introduces.
- Folded the stand-alone explanation of the census cutoff into the comparison of the two slope samples. Folded the opening question about mutation–loss balance into the sentence that motivates meiotic break repair.
- No numbers, citations, cross-references or labels were removed.

## Uncertainties and checks

- The 39 of 275 count is for observations above the fitted curve at their estimated census sizes, not above its 1.497% asymptote. This reading is confirmed by `analysis/fig01_plateau.R` and the frozen fit table. The numerical scale and the tail slope retain their separate sampling caveats.
- Fidelity checks found no numerical, citation, label or typography changes. A byte comparison verified that all out-of-unit text, the Figure 1 block and caption, and the unit's preregistration paragraph are unchanged.
- Both Typst proofs passed with zero Typst warnings. The local proofs are 22 manuscript and 43 supplement pages, versus the script's 21 and 37 references. The frozen base also renders at 22 manuscript pages, and the supplement source is unchanged.
