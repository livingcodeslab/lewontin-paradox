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
