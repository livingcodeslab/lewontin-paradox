# Candidate: `intro_theory`

**Model:** GPT-6.3 Astra

**Prose words:** 516 before, 470 after (46 fewer; target 470), measured by `analysis/compression/slice.py`.

## Editorial choices

The opening now puts the sampling unit beside the estimate of about 1.5% heterozygosity in each species. It names the observed upper edge before asking what might set its height. The neutral benchmark introduces the distinction between effective and census size, and the C/G example shows why neighbouring sequence might matter even when neither allele has a direct advantage. Section 2 separates conversion coverage from bias conditional on coverage and specifies which mean is stationary. It then distinguishes the bound on expected W/S-site heterozygosity from the descriptive curve for total heterozygosity, tracing the curve’s initial rise back to the neutral approximation before substituting census size.

## Cuts

- No scientific claims or methodological details removed.
- Folded “Each value measures differences between paired assemblies of one individual” into the opening comparison. Cut the lead-in “Their contrast poses the question carried through this paper” and asked the question directly.
- Removed “We derive it below.” The derivation remains in “From repair histories to the isolated-mismatch limit”.
- Combined the question about a possible transition in total heterozygosity with the introduction of the descriptive curve.
- Numbers, citations, citation locators, labels and cross-references removed: none.

## Checks and uncertainties

The unit check found no changes to numbers, citation keys or labels and no dash violations. The manuscript outside the unit is byte-identical to the base. Both proofs compiled without Typst warnings. The render check flagged only pagination of the unchanged supplement (43 pages locally versus 37 expected). No unresolved editorial questions.
