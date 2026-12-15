# Unit `discussion`

Starts at `'= Discussion'`; ends before `'#pagebreak(weak: true)\n= Methods'`. Prose target: **570** words.
Current prose words: **498**.

## Unit-specific notes

The Discussion is already under its target word count (about 500 words versus a 570 ceiling), so do not cut for the sake of cutting. Improve clarity, flow and conceptual cleanliness where it helps; keep every claim boundary, the distinction between the empirical plateau and the isolated-site bound, the three questions, the pedigree/co-transmission caveat, the model-scope paragraph, and the proposed next test. You may tighten repetition and awkward phrasing. Do not add new claims or citations.

## Original excerpt (frozen base `9680e1a`)

```typst
= Discussion

The empirical question is whether diversity approaches a limit as
effective size grows. Our census survey shows a rising median and a
shallow upper edge over a broad range. The isolated-site calculation
shows how a fixed transmission bias can generate a limit for one class
of variants. Extending that argument to total diversity requires an
effect on the genealogies of linked variants that persists as
recombination changes their backgrounds.

The assembly comparisons separate three questions. Nearby variants
share modeled tracts more often than homogeneous spacing predicts.
Once their positions are fixed, local phase adds a small excess of
reinforcement, with little evidence for excess reversals. Whether a
GC-richer tract is actually transmitted more often is not measured by
these assemblies. Pedigree data show that a GC-conserving passenger can
travel with a favored neighboring allele (see above), but because
both markers were converted that observation does not separate
whole-tract GC preference from ordinary co-copying. A passenger can
switch backgrounds, so even a transmission advantage in one event could
average away across generations. Shared demography and background selection could also
produce similar diversity slopes across nucleotide classes.

Does tract composition itself affect transmission? The prediction in
@fig_repair is that changing phase can reverse which passenger is
favored. A test of the additional contribution of tract composition
would compare transmission with that expected under mismatch-specific
bias and ordinary co-copying. It would require events identified
independently of the passenger outcome and controls for break
initiation, donor orientation, marker spacing, mismatch context and
event detection. In yeast crossovers, terminal mismatches were more
informative than total GC content @lesecque2013. Identifying
D-loop persistence as the mediator would additionally require a
measure of intermediate stability after synthesis begins.

Multi-variant conversion measurements bear directly on this regime,
but the observations are not uniform. A high-resolution mouse study
found no aggregate GC bias in multi-SNP noncrossovers @li2019.
#cite(<gergelits2021>, form: "prose") reported substantial bias in both
single- and
multi-SNP noncrossovers and cautioned that historical GC bias in the
surrounding sequence and hotspot ascertainment complicate the
comparison. Long-read primate and human sperm data also found bias in
multi-variant events @porsborg2025. #cite(<schweiger2026>, form: "prose")
report 60.7% GC bias among 1,815 converted SNPs in 1,692 human sperm
noncrossovers, 65.7% among converted SNPs in NCO reads overlapping a
DSB–PRDM9 motif ($n = 841$), and 62.3% in multi-SNP tracts ($n = 218$
converted SNPs, 95% CI 55.7--68.6%). Substantial GC bias can therefore
persist in multi-variant tracts. These observations do not distinguish
preferential whole-tract transmission from mismatch processing or their
combination. Schweiger et al. also identify an apparently pre-meiotic
component with little evidence of GC bias, so these percentages cannot
be inserted directly into the population-genetic calibration without
matching event classes and conditioning.

The assembly comparisons identify where biased transmission could reach
variants that preserve GC content. The models show why that reach alone
may be insufficient. If biased transmission always shortens genealogies
by the same fraction, their lengths can still grow with population size.
The next test is whether repeated conversion shortens them by an
increasing fraction as effective population size grows, even as
recombination changes which alleles travel together.
```
