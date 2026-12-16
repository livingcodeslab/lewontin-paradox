# Style and wording decisions

Running log. Every phrasing decision that future edits should respect is
recorded here.

## Adopted before this pass

* **Free-slope quantile fits (2026-12).** Do not say "without imposing a
  plateau". Write: "Because the fitted curve has a horizontal asymptote by
  construction, we also estimated quantile slopes directly, without assuming
  that the upper edge flattens." The point is that the *statistical model*
  does not assume the flattening; the shallow upper edge is an empirical
  result, not a denial of the data.
* **Abstract (197 words, six keywords).** Includes "In a separate model with
  strong bias, mean time to common ancestry remained about 20% below the
  neutral expectation as population size doubled." Keep this result, not the
  earlier "doubling still nearly doubled" formulation.
* **Title.** *Lewontin's Plateau* is retained; it names the observed shallow
  upper edge.
* **Abstract should not say** "Only linkage could extend this ceiling"; the
  one-site inequality does not transfer automatically and other processes can
  affect both components.
* **British English** in prose: favour, neighbour, modelled, behaviour,
  centre. Preserve proper names, software names, cited titles, quoted terms.
* **Typst typography.** Closed em dashes only; never ` — ` or `---`.
  Checker scans newlines.

## Claim boundaries that must survive every rewrite

* "Lewontin's Plateau" is the observed upper edge; the gBGC ceiling is the
  isolated-W/S-site bound. Neither by itself establishes the cause of the
  plateau.
* The empirical plateau and linked-passenger effects are distinct.
* The single-site bound applies to expected W/S-site heterozygosity; a
  quantitative explanation of total diversity remains open.
* Component-specific upper edges are an internal consistency check, not an
  independent bound; component and total slopes come from separate
  regressions on the same genomes and are neither additive nor independent
  replications.
* 49% and 24% are different questions from 21.3% and 8.8%. All four are
  medians of entry-level model estimates; 514 are survey entries, not species,
  and not experimentally observed repair events.
* Pedigree co-transmission is not preferential transmission of a GC-richer
  tract.
* Simulations carry synthetic rates or observed spacings; matched-scale
  experiments do not resolve the linked effect. Opportunity/exposure is not a
  transmission probability.
* Preserve the failed preregistered whole-alignment q90 test (legacy maximum
  plus margin, $L=0.0165$) and the exploratory status of the core-maximum
  analysis and component fits.
* Do not say gBGC is "dropped". Do not use base-editing language; Ahuja et al.
  (2021) supports repeated invasion/template switching, not GC-dependent
  stability.
* A stability prediction needs an independently motivated asymmetry; GC
  richness alone gives no directional contrast.
* Persistence is defined from extension initiation; the compared donor
  interval is fixed independently of survival.
* `PhaseReversal.lean` proves orientation invariance of a stipulated
  per-mismatch resolution probability only.
* Censoring is part of the estimand; run-local linear statistic; assembly
  classes stratified (15 maternal/paternal, 110 haplotype 1/2, 302
  pseudohaplotype, 100 other; flagships pseudohaplotype).
* The v2.0-biorxiv archive is historical. Never cite it as the final version of
  record.

## Terminology

* Assembly entries / survey entries (not "species" where the denominator is
  entries).
* "GC-changing (W/S)" and "GC-conserving (A/T or C/G)".
* "Upper edge" or "shallow upper edge" for the empirical pattern; "plateau"
  only as the named phenomenon (*Lewontin's Plateau*).
* "Expected W/S-site heterozygosity" where the bound applies.
* "Recombination-associated conversion" or "biased gene conversion"; do not
  attribute an unmeasured D-loop lifetime as fact.
## Pilot decisions (empirical unit)

* **39 above the curve.** "Thirty-nine of 275 observations lie above the
  curve" is the exact statement; the count is defined by
  `analysis/fig01_plateau.R` as `pi_total > curve(nc)`. Do not rewrite it
  as "above the fitted height" or leave the antecedent as "above it" after
  a sentence naming 1.497%. The curve is below its 1.497% asymptote at
  finite $N_c$; 39/275 is the count above the curve.
* **Explicit numerical referents.** Keep the referent of every number
  explicit; the pilot showed that a clean deterministic check can still
  hide a pronoun shift.
* **Component boundary.** Where the text discusses total and component
  slopes, keep the explicit boundary: separate regressions on the same
  genomes, neither additive nor independent replications, exploratory and
  without phylogenetic covariance.
* **Judge calibration.** The blind judge can be wrong about the meaning of
  a source number. Record and resolve such disagreements against the
  analysis scripts/data, not by majority.

## Figure and table map (author decision, 15 December 2026)

* Main article keeps all five figures in the original order: Figure 1
  plateau, Figure 2 repair schematic, Figure 3 single-site calculation,
  Figure 4 tract opportunity, Figure 5 local phase/exposure.
* Table 1 (phylogenetic regressions) remains Supplementary Table S20.
* Supplement contains Figures S1--S28 and Tables S1--S20.
* Do not restore the brief's three-figure layout; the author wants five
  figures.
