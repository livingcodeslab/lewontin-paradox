# Candidate report — unit `methods`

- **Model:** Ergo (Amazon)
- **Unit:** `methods` (`= Methods` to before `= Funding, acknowledgments, contributions`)
- **Branch:** `cand/methods/ergo`
- **Prose words:** 3,141 before; 1,722 after (`analysis/compression/slice.py`, which includes headings and excludes mathematics and display captions).

## Editorial choices

I kept the Methods architecture and made the prose more direct, while retaining the sample definitions, the one-individual interpretation of assembly pairs, both alignment filters, the core-classification rule, census sources, the observations and weights behind each fit, the tract assumptions, the phase null, the preregistration history, and the data/code and Lean pointers. The pre-registration paragraph is byte-identical to the base. Repeated explanations were compressed into cross-references to the Supplementary Methods and Supplementary Results sections that carry the detail. No figure or table block, caption, label, citation key, number that remains in the unit, or other editing unit was changed. The prose uses British English and closed em dashes.

## Concern: the 950-word target was not reached

The brief makes 950 words an aim, but also forbids cutting Methods detail unless the corresponding supplementary section preserves it. A substantial residue has no supplementary home: the pairing-identifier procedure and BioSample caveat; the 20-mismatch exclusion; the core-classification thresholds and per-species outputs; the tract histogram construction, exact tract kernel and random-spacing closed forms; the sign/bounded run-breaking rules; the retention and complete-fraction summaries; the assembly-artefact caveat; the conversion marker/gamete/meiosis unit definitions; the census-axis infeasibility and free-parameter numbers; the VGP tree construction; and the census-source list. Keeping those details, plus the required reproducibility pointers, accounts for the overrun. I chose fidelity over the target and flag the overrun rather than silently dropping unreproduced methods.

## Removed methodological details and their supplementary locations

### Within-individual diversity from paired assemblies

- Pair-selection implementation (project, species and haplotype records) is in Supplementary Methods, **“Alignment source and direction accounting”**.
- The full direction accounting (producer inventory 1,056 directions; study input 1,053; tract input 1,050; 523 reciprocal pairs and four single-direction pairs) is in the same section and its two tables.
- Triage counts and categories (503 named vertebrate labels, 11 named non-vertebrate labels, one unclassified; 463 primary labels; 279 with census estimates; 275 with legacy compartments) are in Supplementary Methods, **“Sample accounting”** (`tab_sample_accounting`).
- The four named census-bearing species recovered in current-PAF windows, rather than added to the legacy core table, are named in the `tab_sample_accounting` caption.
- The _Canis lupus_ / _C. l. baileyi_ display-label example and the separation of full species labels, assemblies and tree tips are in **“Sample accounting”** and Supplementary Results, **“Independent checks on the upper edge”**.
- The flagged-comparison categories (duplication candidates, unconfirmed biosample identity, direction inconsistency) are in Supplementary Results, **“Survey construction and published-pi concordance”**.
- Rebuilding windows and masks from the current PAFs and the legacy/current mask comparison are in Supplementary Methods, **“Current-PAF compartment masks”**.
- The 100-kb scale-check census is in Supplementary Results, **“Supplementary limits and sensitivities”** (the compartment-thresholds bullet).

### Upper-edge and W/S fits

- The free-regression leave-one-out key (full species label) and the half-decade bins with at least four species weighted by bin size are in Supplementary Results, **“Independent checks on the upper edge”**. The survey-series construction itself remains in Methods.
- The census-threshold and matched-alignment calculations, the `edge_sensitivity/` output directory and the leave-one-out slope range are in the same section and in **“Alignment-set sensitivity of the upper-quantile fits”**. The proxy-crossover scenario itself is retained in Methods.

### Stratified ceiling test

- The whole-genome regression inputs and outputs, and the distinction between whole-genome sensitivities and core-stratum estimates, are in Supplementary Methods, **“Whole-genome regression sensitivity”**. The output name `ws_stratified_core_results.tsv` occurs there; `ws_core_high_census_sensitivity.tsv` is in Supplementary Results, **“Sensitivity map”**.

### Tract-sharing opportunity

- The alternative tract-length sensitivities (short component alone, mean-matched single component, 2% long-component fraction) and conservative/permissive integer bin-edge assignments are in Supplementary Results, **“Two-sided tract opportunity and local phase”** (`tab_both_flanks_models` and caption).
- The current-PAF window-regeneration and mask scripts (`analysis/run_tract_windows.sh`, `analysis/core_mask.py`) and the legacy/current classifier validation are in Supplementary Methods, **“Current-PAF compartment masks”**.
- The $q_"any"$ and $q_"both"$ formulas are stated in the main unit “How often can phase matter within a repair tract?” and Supplementary Results, **“Two-sided tract opportunity and local phase”**; Methods now points to those definitions rather than repeating them.

### Directional exposure and local phase

- The draw and complete-site algorithm (16 draws per component per site; at least two accepted draws per positive-weight component; length-biased component weights; distinct-draw cross-products for mean squares; separate finite-draw $|B_i|$ histograms) is in Supplementary Results, **“Directional exposure of individual alleles”** (response-metrics and convergence passages) and **“Haplotypic reinforcement of the focal GC allele”** (`tab_reinforcement` caption).
- The fixed-site first-16/all-64 comparison on 15 parent-labelled entries, the two C/G sign-mean-square sign changes, and the residual uncertainty of an individual near-zero $B_i$ are in **“Directional exposure of individual alleles”**.
- The 5- and 20-kb edge-margin analyses, the 5/20/100 null-block sensitivity on the 15-entry pilot, the independent fair-swap reference and the conditional-exchange rule are in the same section.
- The 200-replicate exposure block bootstrap, the non-independence of reciprocal directions, entry-direction intervals and the direction-concordance rule are in **“Directional exposure of individual alleles”** (`tab_direction_bootstrap` and text).
- The reinforcement estimator, 1,000 bootstrap replicates, resampling of the same 5-Mb blocks within assembly pair and direction, and the clade/retention sensitivities are in **“Haplotypic reinforcement of the focal GC allele”**.
- Compact phase-2 output names (`phase2_entries.tsv`, `phase2_response_summary.tsv`, `phase2_bootstrap.tsv`, `phase2_bootstrap_summary.tsv`, `convergence64_parents/phase2_convergence_summary.tsv`) are listed in those two Supplementary Results sections. The main Methods retains `analysis/phase2/README.md`, the reinforcement code/test pointers, and the `phase2_retention.tsv`, `null_block_sensitivity.tsv` and `reinforcement/` output pointers.

### Census-axis substitution fit

- The large-census/panmixia qualification, including the caveat that high fecundity can still decouple $N_e$ from $N_c$, is in Supplementary Results, **“Census-axis substitution details”**.
- The statement that the high-census arm constrains the ratio $mu \/ (u delta)$ is in the same section.

### Phylogenetic correction

- The explicit statement that the dated class-level whole-genome analysis is a sensitivity rather than a core-stratum result is in Supplementary Methods, **“Whole-genome regression sensitivity”**.

### Formalization

- The fuller module inventory, including partial randomization, mutation and the neutral low-mutation baseline, is in Supplementary Methods, **“Formalization”**.

## Numbers, citations and labels removed

No citation key and no label was removed; `checks.py` reports empty `citation_keys_missing`, `citation_keys_added`, `labels_missing` and `labels_added`. No number was added.

The substantive numeric tokens removed are listed below with their supplementary homes. The checker also reports repeated mathematical constants (`1`, `10`) and digits split from comma-formatted counts (`000`, `050`, `053`, `056`); these are not distinct numerical claims and are accounted for by the removed direction accounting, duplicate formulas and scientific-notation statements itemized above.

| Removed number(s) | Supplementary location |
|---|---|
| 1,000 (bootstrap replicates) | “Haplotypic reinforcement of the focal GC allele” |
| 1,050; 1,053; 1,056 (directions) | “Alignment source and direction accounting” |
| 100 (kb scale check) | “Supplementary limits and sensitivities” |
| 100 (null-block size) | “Directional exposure of individual alleles” |
| 11 (named non-vertebrate labels) | “Sample accounting” |
| 15 (parent-labelled entries / pilot) | “Directional exposure of individual alleles”; “Two-sided tract opportunity and local phase” |
| 16 (draws per component; first-16 convergence) | “Directional exposure of individual alleles” |
| 2% (long-component sensitivity) | “Two-sided tract opportunity and local phase” |
| 20 (kb edge margins) | “Directional exposure of individual alleles” |
| 20 and 100 (null-block sizes) | “Directional exposure of individual alleles” |
| 200 (bootstrap replicates) | “Directional exposure of individual alleles” |
| 275 and 279 (census-bearing labels with legacy compartments) | “Sample accounting” |
| 5 (kb edge margins; null-block size; 5-Mb bootstrap blocks for reinforcement and other exposure summaries) | “Directional exposure of individual alleles”; “Haplotypic reinforcement of the focal GC allele” |
| 503 (named vertebrate labels) | “Sample accounting” |
| 523 (reciprocal pairs) | “Survey construction and published-pi concordance” |
| 527 (one repeated direction-accounting occurrence) | “Alignment source and direction accounting” |
| 64 (all-64 convergence) | “Directional exposure of individual alleles” |
| 8 (one occurrence consolidated into the single statement $mu = mu_(c o) = 10^(-8)$) | Methods “Notation” retains both definitions; no distinct value is lost |

## Validation

- `python3 analysis/compression/slice.py` reports `methods words=1722 target=950`.
- `python3 analysis/compression/checks.py --original /tmp/base_methods_ergo.typ --candidate manuscript.typ --unit methods` reports no added numbers, no missing/added citation keys, no missing/added labels, and no spaced em dash. Its raw `numbers_missing` list is accounted for above; several entries are repeated constants or comma-split fragments rather than distinct numbers.
- `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-methods-ergo` passes all assertions, including the manuscript render with zero Typst warnings. It prints REVIEW lines only because local fonts/Typst version change pagination (manuscript 19 pages versus the check's 21-page reference; supplement 43 versus 37).

## Other uncertainties

- I verified the supplementary homes by searching `supplement.typ`; a few reproducibility filenames removed from Methods are preserved only indirectly through the supplementary sections' own output lists, as noted above.
- The pre-registration paragraph was deliberately left untouched and compares byte-identical to the base.
