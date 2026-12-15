# Selection record

## Empirical (pilot)

Blinding key (recorded after judging):
A = Ergo, B = Sol, C = Astra, D = GLM.

Judge report: `docs/compression/judge/empirical/report.md`.
Judge recommended A (Ergo) and flagged "above the curve" in B/C as a
fidelity error, saying the 39 observations are above the 1.497% fitted
height rather than the curve. **That flag is wrong.** The original
manuscript said "Thirty-nine of 275 observations lie above it" with "it"
referring back to the fitted curve (the same curve that gives 0.89% at
*Spea*); `analysis/fig01_plateau.R` defines the count with
`mean(dc$pi_total > curve(dc$nc))`, and
`results/vgp500/v1/swdef_audit/fig01_curve.tsv` records
`fraction_above = 0.141818181818182` (39/275), with
`n_below_1e4_above = 19`, `n_above_1e7_above = 0`. So "above the curve"
is the exact, clearer wording; "above it" after "The fitted height was
1.497%" is ambiguous and risks the opposite reading. The judge also
praised A/D for keeping "above it" anchored to the height, which is the
opposite of the underlying statistic.

**Winner: B (GPT-6.2 Sol), 553 words.** Best read among candidates with the
correct "above the curve" referent; preserves the original structure,
adds the component internal-check boundary accurately, and keeps all
numbers, citations and labels. Minor 3-word overrun accepted. No
revision pass needed. The judge's P1 finding is overridden for the
evidence above; its other observations (B's strong opening/ending,
C's structural bridge break, D's light edit) stand.

Selected candidate text: `docs/compression/candidates/empirical/sol.typ`.
Candidates and metadata: `docs/compression/candidates/empirical/`.

## Intro + theory

Blinding key: A = Ergo, B = Sol, C = Astra, D = GLM.
Judge report: `docs/compression/judge/intro_theory/report.md`.

**Winner: B (GPT-6.2 Sol), 470 words** (before revision), the judge's top
rank for claim-boundary prose and reader clarity. Applied revision:
restored "two distinct objects" in the Lewontin question from the original
(`docs/compression/selected/intro_theory.typ`, 474 words). "where phase is
resolved" kept (supported by the assembly classes and Supplementary
material). Optional `x = N_e` gloss not added; the neutral approximation
is already stated at the start of the section.

## Physical model and single-site calculation

Blinding key: A = Astra, B = Sol, C = Ergo, D = GLM.
Judge report: `docs/compression/judge/physical_model/report.md`.

**Winner: B (GPT-6.2 Sol), 732 words** (before revision), the judge's top
rank on prose and fidelity. Applied the judge's required fidelity repairs:
restored the Methods caveat "does not distinguish a converted marker from
a complete meiosis", restored the modal "can have identical GC counts",
restored the circularity wording "define the predictor through the survival
outcome itself", and restored "analytically tractable marginal limit".
Selected text: `docs/compression/selected/physical_model.typ` (760 words,
+5.6% over target; accepted for fidelity). D (GLM, 928 words) failed hard
citations/numbers and was not considered.

## Linked variation

Blinding key: A = Ergo, B = GLM, C = Astra, D = Sol.
Judge report: `docs/compression/judge/linked/report.md`.

**Winner: C (GPT-6.3 Astra), 959 words** (before revision), the judge's
top rank; all numbers, citations, labels and result blocks retained and the
best question-led structure.

Revisions applied (`docs/compression/selected/linked.typ`, 971 words):

1. Fixed the 70.1% referent to "70.1% for the long component alone" and
   restored the original pilot paragraph framing ("nonzero net GC
   difference", Spearman comparison with the exact fair-swap reference).
   The judge correctly flagged the "long-component windows" shift.
2. Component-slope opening recast as "In phylogenetic regressions on
   screened cores ($n = 192$), slopes per decade of $N_c$ were ...".
   `analysis/ws_stratified_core.R` is a phylogenetic independent-contrast
   regression, so "phylogeny" is accurate. The judge's alternative demand
   to add "exploratory" was not adopted: the original excerpt, Methods and
   supplement never label these stratified PGLS fits exploratory (the
   exploratory language belongs to the quantile upper-edge fits). The
   candidate's "Unlike the exploratory upper-edge fits..." sentence was
   therefore dropped as unnecessary.

Pre-existing numeric discrepancy recorded for author confirmation: the
manuscript displays $+0.124$ for the screened GC-conserving slope, while
`results/vgp500/v1/pgls/ws_stratified_core_results.tsv` gives $0.1249$
(which rounds to $+0.125$ at three decimals). The compression pass keeps
the original displayed value and flags the rounding mismatch rather than
changing a result.

## Discussion

Blinding key: A = Ergo, B = Sol, C = Astra, D = GLM.
Judge report: `docs/compression/judge/discussion/report.md`.

**Winner: D (GLM), 520 words** (before revision), the only candidate with no
material fidelity issue; preserves "persist" and "reach alone" and adds an
explicit opportunity/phase/transmission structure. Applied small
clarifications: opening now names *Lewontin's Plateau*, and the isolated-site
sentence says it can "bound expected W/S-site heterozygosity".
Selected text: `docs/compression/selected/discussion.typ` (519 words).

## Methods

Blinding key: A = GLM, B = Ergo, C = Sol, D = Astra.
Judge report: `docs/compression/judge/methods/report.md`.

**Winner: C (GPT-6.2 Sol), 1,198 words** before revision, the judge's top rank
and the only candidate combining near-target length with complete kernel
and estimator definitions. Revisions applied (`docs/compression/selected/methods.typ`,
1,304 words):

1. Restored the coverage/conditional-bias product assumption.
2. Restored the high-census numbers and qualifier ($u delta = 8.23 times
   10^(-7)$, 82 screened / all 109, ceiling 0.01215; a height-budget
   consistency check, not an independent estimate; substitution remains an
   assumption).
3. Restored the per-species conserving-site-weighted $q(a,b)$ estimator.
4. Restored the lower-bound framing for $q_"both"$ (missing same-side
   multiples) and the "combining component means with length-biased weights"
   link.
5. Restored the names of the four retained tract models
   (human two-component, short-only, long-shift, mean-only), which were
   absent from both the supplement and every candidate.
6. Replaced "33 neutral-line violators" with the explicit condition and
   restored "20 screened"; restored the minimum-four-entry rule for
   half-decade bins; tightened the $L=0.0165$ scope to "maximum in the
   screened census sample plus a margin" (matching `analysis/limit_fit.R`
   and the supplement).

**Target feasibility.** The 950-word target is not achievable while keeping
all unsupplemented methods; the judge estimates the practical floor for a
self-contained Methods section at roughly 1,200–1,300 words. The selected
1,304-word Methods is about 37% above the brief's aim but 58% below the
3,141-word base. The remaining unsupplemented items the judge identified
(four-model names now restored; the others) should be moved into
`supplement.typ` if the nine-page target is enforced. This is carried to the
restructuring round and the final report.
