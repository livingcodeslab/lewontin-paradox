# Compression candidate: `physical_model`

- Model: GPT-6.2 Sol (`gpt-6.2-sol`)
- Prose words (`analysis/compression/slice.py`): **1143 before, 732 after** (411 words cut; target 720).

## Editorial choices

The section now moves from a repair history to a prediction about what gets inherited. Figure 2 and the phase examples come before the molecular precedents, so the reader knows what those studies do and do not support. The persistence probability is defined with the mechanism, leaving the isolated-site derivation to follow the inherited outcomes through to the stationary-mean bound. The closing comparison distinguishes the human-parameter scale, the exploratory fit and the observed maximum, and keeps the quantitative gap explicit.

## Cut list

- Removed the separate repair-pathway and molecular-background headings and generic lead-ins about experimental accessibility and the three scales. The pathway and evidence remain in the prose and Figure 2; the calibration values are stated directly.
- Cut the recaps that phase changes the prediction and that local and tract-wide GC effects can point opposite ways. The central and flanking swaps and the ATG/GCT example now demonstrate those points without restating them.
- Reduced the repeated pathway inventory to the statement that net transmission reflects the whole pathway. The account of invasion, extension and resolution remains in the opening and Figure 2A.
- Cut the repeated negatives about when the persistence clock does not start and the second statement of the persistence hypothesis. The conditional survival function still starts at extension initiation and compares donor intervals fixed before extension at matched initial extension length.
- Kept the same-sampling-unit requirement without unpacking converted markers versus whole meioses (Methods, “Conversion-rate parameterization”). The main text refers to Supplementary Theory for the unbiased result; the tetrad and marginal-coalescent argument is in “Symmetric copying and the marginal coalescent”.

## Numbers, citations and labels removed

None. The display equations, Figure 2 block and caption, and the reference to Supplementary Fig. S29 are unchanged. The 23 of 275 denominator is described as census entries, consistent with Methods, which notes that named subspecies may be separate assembly entries.

## Uncertainties and validation

The tract mechanism is a hypothesis, not a measured D-loop lifetime or donor preference. The scope sentence for `PhaseReversal.lean` restates the existing boundary in Supplementary Methods, “Formalization”. The 0.71% comparison uses the manuscript's model normalisation, and the wider sensitivity range is not evidence of agreement at the central estimate.

The slice and fidelity checks passed, and a byte comparison found no change outside the unit or to any figure block. Both Typst proofs rendered without warnings; the check noted the local pagination difference for the unchanged supplement (43 pages versus 37 expected).
