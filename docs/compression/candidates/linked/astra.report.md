# Linked variation: editorial candidate

- Model: GPT-6.3 Astra (`gpt-6.3-astra`)
- Unit: `linked` on `cand/linked/astra`, base `40af995`
- Prose (`analysis/compression/slice.py`): **1,170 → 959 words** (211 fewer; target about 950)

## Editorial choices

I distinguished the screened phylogenetic slopes from the exploratory upper-edge fits, then asked what a repair tract can reach. The overlap subtracted when counting either neighbour becomes the answer to the next question: how often can both neighbours contribute? I kept the 514-entry spacing comparison, the censored 15-entry pilot and the 125-pair local permutation distinct, pairing each reversal fraction with its own reference and site criterion. The pedigree comparison turns on how events were selected. It shows co-transmission without establishing preference for a GC-richer tract. Separate paragraphs distinguish the observed-spacing simulation with synthetic rates, the unresolved matched-scale experiment and the strong-bias two-locus result.

## Cut list

- Cut the transition “That is the reason to examine coupled inheritance.” The next section asks the tract-sharing question directly.
- Cut the introduction “An initial draw-level summary gives the scale of the configuration.” The pilot now opens with its sample, denominator and medians.
- Folded “The two responses also use different sites” into the sign and linear eligibility statements. Folded “The positive direction persists even as the median nearly halves” into the complete-site result.
- No scientific claim or methodological detail removed. No numbers, citations or labels removed or added. Figure 3, including its caption and label, is unchanged. The reference to Supplementary Fig. S30 is retained.

## Checks and uncertainties

- `checks.py --unit linked` returned empty added/missing lists for numbers, citation keys and labels, and no dash issue. A separate comparison against the saved base confirmed byte-identical text outside `linked` and an identical figure block.
- `analysis/check_submission_render.py` passed with zero Typst warnings. It flagged local pagination for review: 22 manuscript pages rather than 21, 43 supplement pages rather than 37. The saved base also rendered to 22 manuscript pages locally; the supplement was not edited.
- Kept the supplied screened GC-conserving slope **+0.124** as required. `results/vgp500/v1/pgls/ws_stratified_core_results.tsv` reports `0.1249` for screened `pi_co`, which would conventionally round to +0.125 at three decimal places. This predates the edit and merits an author check.
