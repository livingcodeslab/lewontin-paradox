# Empirical section candidate

- **Model:** GPT-6.3 Astra (`gpt-6.3-astra`)
- **Unit:** `empirical` (The empirical plateau)
- **Prose words:** 564 before, 550 after (target 550; `analysis/compression/slice.py`)

## Editorial choices

I opened with the two axes of Figure 1: the toad and lanternfish are far apart on one and almost coincide on the other. The survey-wide rise in typical diversity now precedes the exploratory fit, so readers can distinguish the phylogenetic regression from the quantile comparisons. I distinguished the 39 observations above the curve at their respective census sizes from the two examples outside the census sample above its fitted height. The unchanged preregistration paragraph follows the census-range sensitivity. The GC-conserving result then leads into the C/G question: could repair favour a whole tract? I made explicit why the component fits are an internal check rather than independent replications.

## Cut list

No scientific claim or qualification was removed. The following standalone sentences were absorbed into the argument:

- The sentence announcing the slope-comparison cut-off: the sample definition and the change in cut-off now show its role directly.
- The question about GC-conserving variants and the sentence spelling out the partition: the result now leads, with A/T or C/G and the previously defined W/S beside their respective classes.
- “We ask whether the repair of meiotic DNA breaks could do this.” The text now turns directly to repair and ends with the question about preferential transmission.

**Numbers, citations and labels removed:** none. The fidelity checker also found no additions. Figure 1, its caption, the preregistration paragraph and all manuscript text outside `empirical` are byte-identical to the base.

## Uncertainties and checks

No unresolved scientific wording issue. The pointwise interpretation of “above the curve” agrees with `analysis/fig01_plateau.R` and the render check. Both proofs passed with zero Typst warnings. The checker flagged local pagination (22 manuscript pages versus 21 expected; 43 supplement pages versus 37). The unedited base manuscript also rendered to 22 pages here, and the supplement was untouched.
