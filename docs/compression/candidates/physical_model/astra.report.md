# Candidate: physical_model

- Model: GPT-6.3 Astra (`gpt-6.3-astra`)
- Unit: `physical_model` in `manuscript.typ`
- Prose: 1,143 → 730 words (413 fewer, 36.1% reduction; target about 720), measured by `analysis/compression/slice.py`.

## Editorial choices

I put the persistence hypothesis immediately after the account of repeated copying, then brought the evidence, the opposing difficulty of opening a GC-rich duplex and the conditional survival equation together. This separates what might happen after synthesis starts from what survives repair. The phase examples now follow Figure 2, with ordinary co-copying and the narrow per-mismatch result in `PhaseReversal.lean` distinguished from a preference for whole tracts. The isolated-site calculation keeps the assumptions beside the equations. The comparison closes on the unexplained gap between the human-parameter scale and the exploratory GC-changing fit, not on the wider interval that accommodates the fit.

## Cut list

- Removed the announcement that sequence dependence is experimentally accessible and the separate headings for the pathway, sequence evidence and physical complication. The cited observations and the caveat about meiotic processing remain.
- Left the branch-migration detail and the three panel C haplotype pairs to the unchanged figure and caption rather than repeating the pathway and listing the unphased genotypes `(A/G, A/T, T/C)` in prose. Kept the fixed genotypes, spacing and total GC, both swaps and the separate ATG/GCT example.
- Folded the repeated explanations of the time origin, outcome-dependent GC counting, later processing, unbiased conversion and the scope of the stationary-mean bound into their definitions or qualifications. Cut the repeated takeaway after ATG/GCT and the opening signpost about three scales.
- No scientific result, equation or methodological assumption deliberately removed.

## Fidelity and uncertainties

- Numbers, citations and labels removed: none. The deterministic checks found no additions or omissions. A separate comparison confirmed that every original mathematical expression remains, all figure blocks are byte-identical and nothing outside the unit changed in the manuscript.
- The 23 of 275 count refers to GC-changing diversity above 0.71%, not above the fitted curve. I used “census entries” because Methods includes named subspecies as separate entries. The proof boundary follows Supplementary methods, “Formalization”; the co-copying distinction follows the Discussion.
- The render check passed with zero Typst warnings. The manuscript rendered at 21 pages. The unchanged supplement triggered a pagination review notice (43 pages versus the script’s reference of 37). No unresolved editorial questions.
