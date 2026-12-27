# Molecular origins of Lewontin's plateau — initial research inventory

Stage 1 inventory for dialectic run `d-20261227T124609-d028f4ff`, base
`origin/research/plateau-dialectic-2026-12` at `5ecbb8a` (charter commit
`0c19260`). An operational `git fetch origin` during Stage 1 is recorded in
`analysis/molecular_origins_stage1/operational_evidence.json`; the new Stage 1
commits descend from the charter commit and were pushed to the research branch. Sources inspected include `manuscript-content.typ`,
`supplement-content.typ`, `main.md`, `review.md`, the `docs/plateau-*` and
`docs/passenger-*` reports, `lean/README.md` and every
`lean/src/LewontinParadox/*.lean` declaration, and the analysis/results trees
for the prior dialectic, VGP survey, tract/phase, passenger and recombination
analyses. The inventory is provisional and intended to be revised as evidence
changes.

## A. Established mathematical results (paper-level)

1. **Isolated-site W/S bound and stationary condition.** Under the stipulated
   stationary additive mean update, for W frequency \(f\), heterozygosity
   \(h=2f(1-f)\) and \(d=u\delta\),
   \(dE[h]=\alpha-(\alpha+\beta)E[f]\le\alpha\), hence
   \(E[h]\le\alpha/d\). At fixed rates it bounds an expectation, not a
   trajectory or every realization. The interpolation
   \(4N_e\mu/(1+4N_e d)\) is a shape assumption. The human midpoint calculation
   gives 0.71%; the survey's fitted W/S upper scale is about 1.22% and 23/275
   observations exceed 0.71%. (`manuscript-content.typ:203–236,410–490`;
   `supplement-content.typ`; `L/StationaryMean.lean`,
   `L/AsymmetricMutation.lean`, `L/Composition.lean`.)
2. **Transmission-level invariance / refutation of homogenization pressure.**
   Unbiased gene conversion is a mean-zero martingale at the allele-frequency
   level; the tetrad 3:1 variance does not add Wright–Fisher drift. The
   marginal coalescent at one site is invariant to conversion, so
   \(E[\pi]=4N_e\mu\) is independent of conversion rate. The old
   \(\pi=\mu/(cL)\) balance matches neutrality only on the measure-zero
   relation \(cLN_e=1/4\). Scope of Lean: `Transmission.lean`,
   `DocumentModel.lean`, `Refutation.lean` and `Drift.lean` check the
   transmission-martingale algebra; `Coalescent.lean` defines/imports
   \(E[T_{\rm MRCA}]=2N_e\) as the Kingman mean and verifies its algebraic
   consequences (`E[π]=4N_eμ` and c-independence), not the coalescent process
   itself. The supplement distinguishes this imported assumption.
   (`docs/passenger-c-m.md`, `docs/plateau-synthesis.md`,
   `supplement-content.typ:305–320`.)
3. **Linked two-locus / passenger identities.** Whole-tract biased copying
   can affect a neighbouring passenger through shared transmission; the signed
   moments, phase contraction and two-locus fixed-point balance are derived,
   with bounds for the systematic and quadratic contributions. Under sparse
   calibrated effects the passenger suppression is far smaller than needed to
   explain the survey compression. (`docs/passenger-c-m.md`,
   `L/TwoLocus.lean`, `L/LinkedDynamics.lean`, `L/WrightFisherMoments.lean`,
   `L/RandomPhase.lean`, `L/TractTransmission.lean`, `L/PassengerEquilibrium.lean`,
   `L/PassengerCM.lean`.)
4. **Whole-tract collective-choice identities.** For signed tract contrast
   \(G_T=\sum s_i\) and \(m_T=\sum |s_i|\) under the sign rule, exchange
   symmetry, tie fairness, single-site limits and expected GC gains
   \(\delta|G_T|\) versus \(\delta m_T\) are proved, with exact three-base
   examples and the pooled-excess identity. (`L/TractChoice.lean`.)
5. **Phase reversal and orientation averaging.** At stipulated per-mismatch
   resolution probability \(1/2+\delta\), W→S and S→W phases have the same
   recipient strong-allele probability; opposite-phase pairs cancel drift and
   retain \(2\delta\) bias. (`L/PhaseReversal.lean`.)
6. **Random-phase one-generation control.** Randomising passenger labels among
   fixed counts gives \(E[D]=0\) and
   \(E[D^2]=p(1-p)q(1-q)/(M-1)\); the extra one-step loss is
   \(H(p)b^2q(1-q)/M\le H(p)b^2/(4M)\). (`L/RandomPhase.lean`.)
7. **Ancestry and coalescence bounds.** Block/ancestral inequalities,
   parental-S and pair-coalescence bounds, two-locus time bounds, and
   founder-frequency concentration \(E[Q_{t+1}]\le 1/M+B^2E[Q_t]\) are
   established. The founder bound implies escape from every fixed genealogical
   depth as \(M\to\infty\) under fixed \(B\) (\(P(T\le t)\to0\) for
   each fixed \(t\)). It does **not** by itself imply
   \(E[T]=\Theta(M)\) without additional uniform control assumptions; the
   neutral \(B=1\) baseline gives exact \(E[T]=M\), while the bounded
   parental-amplification case yields a finite-depth escape/concentration
   statement with constants that can deteriorate when mutation margins shrink.
   (`docs/plateau-synthesis.md`, `docs/plateau-alternatives.md`,
   `L/ParentalBounds.lean`, `L/TwoLocusCoalescence.lean`,
   `L/LineageConcentration.lean`.)
8. **GC-only hidden-identity obstruction.** Under bounded opportunities,
   independent symmetric uniform mixing of the identity bit, and independent
   class evolution, an auxiliary binary tag tends to mutation saturation at
   fixed flip rate; the four-base obstruction gives
   \(|\pi_{\rm co}-(1-\pi_{\rm ch})/2|\le E[r_*^{2T}]/2\), hence
   \(\liminf\pi\ge 1/2\) under the founder conditions. Paper-level proof and
   finite four-base test are in `docs/plateau-alternatives.md` and
   `docs/plateau-closure-review-2026-12-26.md`; not all steps are Lean-checked.
9. **Saturation self-limitation and composition balance.** gBGC substrate
   vanishes at fixation; mutation–conversion composition equilibrium is
   positive and independent of \(N\) in the strong regime; these are bounds on
   the W/S component, not total diversity. (`L/Saturation.lean`,
   `L/Composition.lean`, `L/MutationSelectionDrift.lean`.)
The new Stage 1 genealogy-conditioned tract-occupancy derivation is a
numerical/analytical Stage 1 result rather than one of the established paper
theorems above; it is listed under §D and §C with its formalization status
explicit.

## B. Checked Lean results

All current declarations in `lean/src/LewontinParadox/` were inspected by
module/declaration inventory. The guard in `lean/ci.sh` passed (no `sorry`/
`admit`, no axiom declarations), and `cd lean && lake build` completed
successfully on the pinned toolchain (`leanprover/lean4:v4.32.0-rc1`,
2,121 jobs, exit code 0; evidence in
`analysis/molecular_origins_stage1/operational_evidence.json` and
`lean_build.log`). This was a local build using prebuilt/replayed Mathlib jobs,
not an independent fresh-checkout formal verification; only unused-variable
linter warnings were emitted. It confirms the existing formal libraries compile
and pass the source guards; it does not establish the paper-level or open
results listed below.

- **Heterozygosity / composition / transmission:** `Heterozygosity.lean`,
  `Transmission.lean`, `DocumentModel.lean`, `Coalescent.lean`,
  `Refutation.lean`, `Drift.lean`, `Composition.lean`,
  `MutationSelectionDrift.lean`, `Selection.lean`, `ObservableFraction.lean`,
  `Repeats.lean`, `GenomeMix.lean`.
- **Two-locus and linked dynamics:** `TwoLocus.lean`,
  `TractTransmission.lean`, `WrightFisherMoments.lean`,
  `LinkedDynamics.lean`, `PassengerEquilibrium.lean`, `PassengerCM.lean`,
  `RandomPhase.lean`, `PhaseReversal.lean`.
- **Tract collective choice and kernels:** `TractChoice.lean`,
  `TractKernel.lean`, `Saturation.lean`.
- **Ancestry/coalescence:** `LineageConcentration.lean`,
  `ParentalBounds.lean`, `TwoLocusCoalescence.lean`.
- **Boundary and homology/saturation:** `StationaryMean.lean`,
  `AsymmetricMutation.lean`, `RecombinationHomology.lean`, `Bounds.lean`.
- **What is not yet formally checked:** the four-base hidden-identity
  obstruction in its full stochastic-process form; exact random-phase
  \(E|D|\) asymptotics for general finite \(m\); growth/decay of background
  complexity; overlapping conversion events; sequence-energy stationary laws;
  finite-population feedback models; and the Stage 1 Gamma occupancy formulas
  (Stage 1 uses an independent numerical/closed-form check, not Lean).

## C. Paper proofs and derivations awaiting formalization

These are written paper-level arguments or explicit derivations in the
repository, not Lean-checked theorems. Open conjectures and programme targets
are deliberately kept in §G rather than presented here as established proofs.

- Chain reversal, ancestral conditioning, coupling and equality of forward and
  backward mismatch averages in the two-locus/coalescent argument
  (`docs/passenger-c-m.md`, supplement methods).
- Four-base hidden-identity inequality and the finite-population truncation
  bound under independent, symmetric, uniform within-class label mixing
  (`docs/plateau-alternatives.md` §1; `docs/plateau-closure-review-2026-12-26.md`
  §3). The inequality is a paper derivation with a numerical truncation check,
  not a complete Lean theorem or a theorem for arbitrary class-dependent
  sequence effects.
- Shared-pulse/family-sharing bounds and the fixed-rate sufficient phase-reset
  condition for unbounded autonomous backgrounds
  (`docs/plateau-alternatives.md` §§4,6).
- The rank-based four-base sufficiency bound for direct within-class
  discrimination (`docs/plateau-closure-review-2026-12-26.md` §4) is a paper
  derivation/sketch that still lacks exhaustive four-allele count-chain
  verification and Lean formalization.
- New Stage 1 Gamma(2,1) tract-occupancy formulas are derived and numerically
  verified against quadrature and Monte Carlo, but are not a paper theorem or
  Lean result; recombinant/local-tree extensions remain open.

**Not yet established (do not cite as existing proofs):** general finite-\(m\)
saturation asymptotics such as \(E|D|\sim m\sqrt{2/(\pi m)}\), exact parity
and pivotal-probability formulas for arbitrary bounded odd responses,
joint transmission moments, growth/decay of arbitrary linked backgrounds,
overlapping-tract extensions, sequence-energy/Gibbs stationary laws, rank-order
composition theorems, context-dependent mutation–copying stationary laws,
finite-population plateau-width/crossover/hysteresis laws, and a quantitative
molecular-origins solution to Lewontin's plateau. These are targets for
subsequent stages (see §G and the governing charter).

## C2. Prior dialectic central findings (recovered and preserved)

The inventory must carry forward the central results of both earlier
dialectics, not merely name their stages:

- **Old run Stage 1–4 (cap, joint model and share-slope intervention).**
  The survey does not establish a predictive requirement for a cap (60 archived
  slopes reproduced; Stage 1 verdict negative/exploratory). The joint
  nonsaturating model did not outperform Stage 1 overall; its high-census
  \(\pi_{\rm co}\) coverage was `0.6514`/`0.7890` at q90/q95, and the fitted
  cap was seed-sensitive and failed census-threshold extrapolation. Under the
  corrected six-quantile objective, \(k=0\) was near-optimal in 30/30 fits,
  \(\pi_{\rm ch}\) improved in 29/30 and tied in 1/30 (never worsened) while
  \(\pi_{\rm co}\) worsened in 29/30; cap identification therefore failed
  under the corrected objective (per-fit profiles:
  `analysis/plateau_stage3/stage3_k_profiles.tsv`).
- **Persistent conditional GC-conserving tail undercoverage.** Stage 4 showed
  that high-census \(\pi_{\rm co}\) upper-tail undercoverage persists after
  conditioning on observed total diversity (`docs/plateau-stage4.md`: residual
  term large and positive under both continuing growth and `held_T`), with
  strong location/dispersion misspecification in conditional logit-`p`
  residuals. The restricted share-slope intervention was rejected (overall and
  strict overall negative; aggregation-dependent; worse than `held_T`).
- **New run Stages 1–4 (census-proxy null, level-matched model, omnibus
  calibration, mask/deletion stability).** Stage 1's census-proxy neutral null
  is rejected model-relatively: high-census required mutation is
  \(\sim10^{-13}\) (medians \(9.33\times10^{-14}\)/
  \(1.01\times10^{-13}\) at \(N_c\ge10^9\)), published/required median
  ratios \(3.49\times10^4\)/\(3.23\times10^4\), log-log slopes
  \(-0.940\)/\(-0.941\), and implied \(N_e/N_c\) median
  \(2.87\times10^{-5}\)/\(3.10\times10^{-5}\). Stage 2's level-matched
  generative analysis (7,056 scenarios) found no jointly compatible
  \(\beta=1\) model; all 155 jointly compatible pairs had \(\beta=0\),
  nested \(N_c\ge10^{10}\) compatibility only at low scatter, and the
  upper-edge was supported in primary baseline scenarios; \(\beta=0\)
  residual concentration was not unusually tight at \(N_c\ge10^9\).
  Stage 3's omnibus calibration tested **total diversity only**; its central
  finding was **36 all-four-compatible parameter pairs** spanning \(\beta=0\)–0.1
  and sigma 0.10–0.225 (4 at \(\beta=0\)), with insufficient power to distinguish
  flat from shallow growth at this sample size. Persistent GC-conserving
  undercoverage is established by the old-run conditional tail analyses
  (`docs/plateau-stage3.md`, `docs/plateau-stage4.md`) and Stage 2's high-census
  \(\pi_{\rm co}\) coverage (0.6514/0.7890 at q90/q95), not by the Stage 3
  total-diversity omnibus.
- **Stage 4 mask influence and deletion stability (new run).** All 28
  mask-cohort-specific deletion comparisons are confirmation-limited:
  `simulation_limited_or_unresolved` 28/28 under comparison-level and
  supplemental boundary confirmation; 395 conflicts occur across all 40
  datasets; fixed-reference beta=1 compatible in 0/28 deletions and free-scatter
  beta=1 in 0/28; 13 prior candidate flips persist on confirmation but only
  *Hirundo rustica* changes pooled fixed-region emptiness; 8 primary pooled
  fixed-region emptiness changes reduce to 3 confirmed contrasts; 5/6
  current-full gains lose all confirmed cells; 359/360 validation rows pass
  with one genuine tolerance failure; obs-var substitution yields 0/144
  flips; measurement-priority ranking assigns all 28 designs to tier 2.
  Per-design/per-adjustment tables are
  `analysis/plateau_mask_influence_stage4/stage4_deletion_reconciliation.tsv`
  and `stage4_deletion_stability.tsv`.

These findings are preserved in `docs/plateau-stage4.md`,
`docs/plateau-effective-sampling-stage1.md`,
`docs/plateau-level-matched-stage2.md`,
`docs/plateau-joint-calibration-stage3.md` and
`docs/plateau-mask-influence-stage4.md`; old superseded numbers must not be
reused without the final reports and protocol amendments.

## D. Numerical and empirical results available

- **Survey:** the 511-row `species_survey_protocol.tsv` has 510 named species
  plus a `?` row; assay columns have different ranges and must not be conflated.
  `pi_g` has median 0.0056635 and span 2.202 orders (0.000443–0.0705065);
  `pi_c` median 0.0046555, span 2.218; `pi_survey` median 0.0048835, span
  2.202; `pi_agent` median 0.0066798, span 3.875; the legacy 511-row
  two-compartment core table (`two_compartment_1mb.tsv`) has
  \(\pi_{\rm core}\) median 0.00312993, span 3.368
  (1.82e-5–0.0424176). The previously quoted pairing median 0.0067 with a
  2.2-order span mixed `pi_agent` median with `pi_g`/`pi_survey` span and must
  not be repeated. Broad quantile slopes (at \(N_c\ge10^4\), 256 taxa)
  total .117/.054/.039/.003 at q50/90/95/99; W/S and conserving pairs .114/.003
  and .150/.018; 275-taxon weighted curve imposes 1.497% asymptote with 39
  observations above the curve. Survey quantile summaries are exploratory and
  should not be interpreted as an ordered conditional distribution at the top.
  (`docs/plateau-synthesis.md`, `results/vgp500/v1/swdef_audit/`.)
- **Tract opportunity/exposure:** 527 pairs / 514 core species; observed core
  median any-side W/S opportunity .49035 and both-side .21297 under the
  human 2-component tract mixture; homogeneous-Poisson medians .24011/.08787;
  shared Gamma(2,1) medians .29944/.11449 (Stage 1 independent verification
  and species-specific extension in
  `analysis/molecular_origins_stage1/`). Phase-pilot experiments
  (`analysis/phase/`, `analysis/phase2/`, `results/vgp500/v1/phase_pilot/`)
  exist but have not yet established a positive transmission effect.
- **Stage 1 finite-M prototype:** `finite_population.py` evaluates the
  stationary W/S class diffusion by exact all-row Kummer ratios (50-digit
  mpmath), and within-class identity from the exact two-state coalescent
  calibrated to reproduce the exact neutral four-allele total. Random-phase
  saturation uses event-frequency tract weights (not coverage-length weights
  twice). Across \(N_c=10^2\text{--}10^{13}\) it finds a component-specific
  W/S ceiling (exact deterministic \(x(\sqrt{1+x^2}-x)\) with
  \(x=2(a/s_0)=2\mu/(3u\delta)\), 0.2188% direct; 0.2429%
  random-phase-saturated at high diversity, \(F\approx0.901\)) while total
  diversity keeps growing in the biologically accessible range; converged local
  elasticities satisfy the component identity and an illustrative
  demographic-deceleration competitor gives
  \(\beta_{\rm total}(N_c)=0.1039\text{--}0.1160\).
  See `docs/molecular-origins-stage1.md` §3; this is a scenario prototype, not
  a fitted explanation.
- **Passenger/tract simulations:** exact reference, empirical MC, fixture
  scaling, low-\(\nu\) extrapolation, matched-rate simulations; predicted
  linked effects are far smaller than required under calibrated sparse
  parameters. `analysis/passenger/`, `results/vgp500/v1/tract_*.tsv`,
  `sequence_scaling.tsv`, `passenger_scaling.tsv`.
- **Recombination analyses:** zebra finch, chicken, stickleback and Gacu
  window maps (`results/vgp500/v1/analysis_recomb/`); feasibility and
  limitations documented in `analysis_recomb/FEASIBILITY.md`.
- **Prior dialectic stages:** Stage 1 effective sampling (v47 census-proxy
  null), Stage 2 level-matched generative model, Stage 3 omnibus calibration,
  Stage 4 mask influence/deletion stability. Final committed evidence on
  origin is at `5ecbb8a`; Stage 4 worktree has a separate local WIP branch
  `wip/plateau-stage4-postaudit-fixes` (unverified late audit edits), not for
  integration without review.
- **Phylogeny/demography:** PGLS/PIC exploratory outputs, census interval
  inventory (only 2/9 high-census species), PSMC arm abandoned as infeasible;
  `docs/plateau-*` reports.

## E. Empirical calibration assumptions and unresolved measurements

- **Mutation:** bird/fish clade geometric means from the Stage 1 12-species
  deduplicated calibration; mammals/reptiles are separate clade means in some
  sensitivities (215/507 predictions), amphibians uncalibrated; context- and
  class-specific mutation rates are not yet integrated.
- **Conversion:** human 2-component tract mixture \(f=(.99475,.00525)\),
  means \(m=(16.9,724.7)\); short-only, long-shift, mean-only sensitivity
  mixtures. Genome-wide NCO rate and transmission excess \(u\delta\) remain
  uncertain, including factor-of-two denominator and marker-ascertainment
  questions.
- **Census:** current census \(N_c\) (not reproducing copies), sparse interval
  coverage, source heterogeneity and possible recent demographic history.
  Effective population size is not directly measured; avoid circular
  \(\pi/(4\mu)\) inversion.
- **Sequence/alignment:** aligned core masks, GC-class definitions, callable
  windows, exclusion of divergent sequence and assembly filtering can affect
  both components; the two masks (`legacy_primary`, `current_paf_matched`)
  differ in H, lower-reference H and observation proxy.
- **Observation/measurement:** Stage 1 window-precision proxy is scenario-
  dependent; finite sampling, mutation-rate heterogeneity, regional GC and
  local tree variation remain unmodeled in the Stage 1 occupancy baseline.

## F. Results invalidated or requiring correction

- The original **conversion-homogenization ceiling** \(\pi=\mu/(cL)\)
  decoupling diversity from \(N_e\): refuted by transmission martingale,
  marginal coalescent invariance and Lean `Refutation.master_refutation`.
- **gBGC/cross-species scaling as an established cause** of the survey
  compression: prior analysis found only weak/clade-specific relationships
  and an interaction p≈0.126; not a general vertebrate explanation. The
  weighted curve's imposed asymptote and the preregistered high-census
  prediction were not confirmed.
- **PSMC arm** abandoned (cost scales with heterozygosity and was infeasible).
- **Stage 1 effective-sampling revisions:** survey-level free-Ne/clade-proxy
  grid and v1–v46 variants superseded by the v47 census-proxy null; earlier
  lower/prediction interpretations corrected (see
  `docs/plateau-effective-sampling-stage1.md` and superseded design JSONs).
- **Stage 2–4 corrections:** Stage 2 quantile/validation and Stage 3
  calibration-tail/seed corrections; Stage 4 matched-innovation seeds,
  comparison-level confirmation conflicts, region-aware reconciliation,
  inclusive validation tolerance and two-sided confirmation flags. Old
  numbers/claims in these areas must not be reused without consulting the
  final reports and protocol amendments.
- **Stage 1 new result caveat:** the shared-neutral Gamma baseline is not a
  copying-bias test; residual excess is not proof of selection or molecular
  mechanism.

## G. Remaining theoretical and biological questions (ranked for next stages)

1. **Finite-population mapping and plateau width.** Derive
   \(\pi(M)\) and \(\beta(M)\) for calibrated sequence-dependent copying;
   identify whether a finite plateau occurs, its height/width and crossover
   over biologically plausible \(M\) and census mappings. Separate asymptotic
   escape from finite compressive effects.
2. **Saturation and response functions.** Complete finite-\(m\)/random-density
   theory for general bounded odd \(h(D)\), correlated phase and empirical
   tract mixtures; quantify marginal bias versus total discrimination and
   test whether real diversity enters the saturation regime.
3. **Four-base symmetry breaking and physical models.** Establish what
   identity distinctions are sufficient/necessary; build physically calibrated
   sequence-energy/nearest-neighbour models; check stationary sequence
   entropy and GC composition constraints; develop counterexamples and
   material robustness.
4. **Empirical residual excess.** Extend the Stage 1 Gamma baseline with
   recombination/local-tree variation, demography, mutation heterogeneity,
   regional GC and callable-mask sensitivity; independently verify residual
   excess across taxa and test whether any copying signal survives.
5. **Demographic and linked-selection alternatives.** Quantify competing
   history, family skew, structure, background selection/draft and mutation
   evolution; design discriminating predictions and held-out tests.
6. **Calibration and experimental evidence.** Audit conversion-rate factor of
   two, mutation-class rates and primary mismatch-repair/sequence-context
   experiments; build a quantitative evidence matrix connecting molecular
   discrimination to transmission bias.
7. **Formalization and computation.** Extend Lean (random-phase asymptotics,
   four-base obstruction, ancestry bounds, sequence models, finite-M
   feedback) with clean CI and statement audits; build independent numerical
   solvers and cross-checks.
8. **Manuscript integration and novelty.** Rewrite the main text and
   supplement around the resulting science, with a living citation/novelty
   audit and reproducible figures/PDFs.

## H. Discoveries deserving manuscript integration

- Collective repair saturation and random-phase cancellation: per-mismatch
  discrimination declines with tract mismatch count while total contrast
  preference grows; phase correlations and empirical tract mixtures matter.
- Four-base hidden-identity obstruction: GC-only copying cannot generically
  explain a low asymptotic ceiling; sequence-dependent identity is required.
- Lineage concentration and bounded parental amplification: sharp ancestor/
  diversity bounds under biologically natural sampling assumptions.
- Genealogy-conditioned tract-occupancy reference: shared neutral genealogy
  increases both-side W/S opportunity by ~0.06/~0.027 over homogeneous
  Poisson and explains roughly 23–25% of the median excess in the primary
  mixture (all core; ~27–29% in the screened census subset), with substantial
  residual excess; this changes interpretation of observed tract exposure and
  should enter Methods/limitations.
- Finite-population prototype: a calibrated gBGC model gives a W/S component
  plateau yet leaves a growing GC-conserving total over the biologically
  accessible range, whereas a simple demographic-deceleration competitor
  produces the observed shallow slope scale; the main open target remains
  whether sequence-dependent feedback quantitatively compresses total
  diversity over biologically accessible \(M\), not merely whether molecular
  discrimination exists.

## Stage 1 reproduction

- `analysis/molecular_origins_stage1/genealogy_null.py`
  (`python3 ...`) reads tracked raw tract histogram and metadata, independently
  recomputes observed union/both-side occupancy, evaluates homogeneous Poisson
  and exact Gamma(2,1) shared-genealogy references for four tract mixtures,
  writes `genealogy_null_by_species.tsv` (2,056 rows), summary and metrics.
- `analysis/molecular_origins_stage1/finite_population.py` evaluates the
  finite-M neutral/gBGC/demographic prototype across the 45-point census grid
  and writes `finite_population_predictions.tsv`, summary and metrics.
- `analysis/molecular_origins_stage1/checks.py` independently replays the
  observed histogram calculation, verifies every stored Gamma value against
  numerical quadrature and fixed-seed Monte Carlo, checks preliminary published
  numbers and all aggregate counts, and independently verifies all
  finite-population outputs. It passes.
