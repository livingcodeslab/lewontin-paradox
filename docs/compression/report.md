# Compression pass — report before restructuring

Branch: `edit/compression-2026-12` (pushed; `main` untouched at `e960a74`).
Worktree: `/mnt/nvme1n1/erikg/lewontin-compression`.
Base mechanical commit: `9680e1a`. Selected-draft commit: `464c562`.

## What was moved first, and the author's figure decision

`9680e1a` initially moved former main Figure 3 (single-site calculation),
former main Figure 5 (local phase/exposure) and former main Table 1
(phylogenetic regressions) into the supplement as Supplementary Fig. S29,
S30 and Supplementary Table S20, following the editorial brief's
nine-page plan.

On 15 December 2026 the author directed that the paper keep **all five
figures**. Figures 3 (single-site) and 5 (local phase/exposure) were
restored to main at their original positions, reference numbers returned
to the five-figure order (1 plateau, 2 repair schematic, 3 single-site,
4 tract opportunity, 5 exposure), and the supplement returned to Figures
S1--S28. Table 1 remains Supplementary Table S20. Both documents were
rebuilt and checked.

## Candidates and selections

Prose words measured by `analysis/compression/slice.py` (headings included,
captions and mathematics excluded). Full candidate texts, reports and
deterministic checks are under `docs/compression/candidates/<unit>/`; blinded
judge reports under `docs/compression/judge/<unit>/`; full reasoning in
`docs/compression/selection.md`. Final selected texts are in
`docs/compression/selected/`.

| unit | original | target | Astra | Sol | GLM | Ergo | judge winner | selected |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| intro_theory | 516 | 470 | 470 | 470 | 475 | 476 | Sol | **474** |
| empirical | 564 | 550 | 550 | 553 | 553 | 550 | Ergo* | **553** (Sol) |
| physical_model | 1143 | 720 | 730 | 732 | 928 | 731 | Sol | **760** |
| linked | 1170 | 950 | 959 | 971 | 968 | 967 | Astra | **971** |
| discussion | 498 | 570 | 516 | 492 | 520 | 514 | GLM | **519** |
| methods | 3141 | 950 | 1018 | 1198 | 2260 | 1722 | Sol | **1304** |
| **total** | **7032** | **4210** | | | | | | **4581** |

`*` The empirical judge recommended Ergo, but its decisive P1 finding —
that "above the curve" in Sol/Astra is a fidelity error and the 39 count is
above the 1.497% fitted height — was incorrect. `analysis/fig01_plateau.R`
computes the count as `mean(dc$pi_total > curve(dc$nc))`; the committed
`fig01_curve.tsv` gives `fraction_above = 0.141818...` (39/275),
`n_below_1e4_above = 19`, `n_above_1e7_above = 0`. The judge was overridden
with this evidence; Sol was selected because it has the correct referent
and the best prose. This is recorded in `selection.md` and
`style-decisions.md`.

Other judge corrections recorded in `selection.md`: (i) the linked judge
asked for "exploratory" to be added to the stratified PGLS component slopes;
the source methods and `analysis/ws_stratified_core.R` do not label those
fits exploratory (the exploratory language belongs to the upper-edge
quantile fits), so the selected text uses "In phylogenetic regressions on
screened cores ..." without that label; (ii) the judge correctly flagged the
70.1% "long-component windows" referent shift, which was fixed; (iii) the
$L=0.0165$ scope wording was resolved to "maximum in the screened census
sample plus a margin", matching `analysis/limit_fit.R` and the supplement.

## Revisions applied to selected winners

* **intro_theory** (Sol): restored "two distinct objects" in the Lewontin
  question. Kept "where phase is resolved" (supported by the assembly
  classes). 474 words.
* **physical_model** (Sol): restored the Methods caveat that the product
  does not distinguish a converted marker from a complete meiosis; modal
  "can have identical GC counts"; the circularity wording "define the
  predictor through the survival outcome itself"; and "analytically
  tractable marginal limit". 760 words (+5.6%).
* **linked** (Astra): fixed the 70.1% pilot paragraph to the original
  wording; recast the opening as "In phylogenetic regressions on screened
  cores ($n=192$), slopes per decade of $N_c$ were ..."; dropped the
  candidate's unnecessary comparison to "exploratory upper-edge fits".
  971 words (+2.2%).
* **discussion** (GLM): named *Lewontin's Plateau* in the opening question
  and sharpened the isolated-site clause to "bound expected W/S-site
  heterozygosity". 519 words.
* **methods** (Sol): restored the coverage/conditional-bias product
  assumption; the high-census $u\delta = 8.23\times10^{-7}$ values and
  "height-budget consistency check, not an independent estimate" qualifier;
  the per-species conserving-site-weighted $q(a,b)$ estimator; the
  lower-bound framing; the names of the four tract models; the explicit
  neutral-line condition (33 entries, 20 screened); the minimum-four-entry
  bin rule; and the resolved $L=0.0165$ scope. 1304 words.

## Current document state

Applied to `manuscript.typ` on the compression branch with all five figures
restored: **20 pages** (from 22), 5 figures, 0 tables; supplement 41 pages,
28 figures, 20 tables; both compile with zero Typst warnings. Deterministic
checks show no missing or added citation keys or labels in any unit; numbers
in five of six units match exactly; the Methods reductions are itemised in the
Sol candidate report and in `selection.md`, with supplementary locations.

Using the editorial brief's worksheet estimate: selected unit prose 4,581 +
fixed text (title/abstract/keywords, back matter, captions, references)
≈ 6,500 words; plus five-figure allowance ≈ 2,100 words; divide by 850
≈ **10.1 → about 10–11 printed pages**. The brief's nine-page target required
moving two figures and cutting Methods to 950. The author chose to keep the
five figures; the text compression still removed roughly 2,450 prose words
(35%) from the six units and reduced the reported estimate from 14–15 to
about 10–11 printed pages. The selected narrative units are essentially on
budget (5 non-Methods units: 3,277 vs 3,260 target); the entire overage is
Methods (1,304 vs 950), because several methodological details have no
supplementary home.

## Open items for the restructuring decision

1. **Methods / supplement split.** The judge's feasibility note: 950 words is
   not attainable while keeping all unsupplemented methods. Either accept
   the ~1,300-word Methods (≈10 printed pages), or move the genuinely
   unsupplemented details into `supplement.typ` and retarget Methods toward
   1,150–1,200 words (≈9 printed pages). The list of items to move is in the
   Methods judge report and `selection.md`.
2. **Whole-paper architecture.** The brief proposed keeping the current
   five-question sequence; the restructuring round should test whether the
   sections now read in the best order after compression and whether any
   subsection should merge or move.
3. **Pre-existing numerical discrepancy.** The linked text displays $+0.124$
   for the screened GC-conserving slope while
   `results/vgp500/v1/pgls/ws_stratified_core_results.tsv` gives $0.1249$
   (which rounds to $+0.125$). Kept unchanged here; flagged for author
   confirmation.
4. **Fringe threshold wording.** Sol's Methods report inherited "within
   0.05" while `analysis/two_compartment.R` / `core_mask.py` implement
   one-sided `ts >= ts0 - 0.05`; flagged for confirmation.
5. **Global British-English sweep** and bibliography orphan audit remain
   after the per-unit prose rewrites.
6. **Supplement.** Not compressed; moved-display numbering and main-text
   pointers are consistent, but the items above may require a short
   supplement addition if the nine-page target is enforced.

## Final integration after restructuring

The architecture decision (`restructuring.md`) kept the theory-before-data
order and five figures, re-headed §5, moved the single-site derivation into
§4, moved the C/G question to open §4, moved the draw-level pilot paragraph
to the supplement, and split the pedigree/model subsections.

Final prose counts after restructuring (same `slice.py` methodology):
intro_theory 474, empirical 493 (C/G question moved to §4), physical_model
814 (includes the single-site material; formerly spread over two units),
linked 900 (pilot moved to supplement), discussion 519, methods 1,304.
Unit total **4,504 words** (from 7,032; −36%). Main article retains five
figures and no tables; Table 1 is Supplementary Table S20. Both PDFs compile
with zero Typst warnings; `check_submission_render.py` reports 20 manuscript
pages, 5 figures, 0 tables and supplement 41 pages, 28 figures, 20 tables.
With the brief's five-figure allowance (~2,100–2,400 equivalent words) the
worksheet estimate is about **10–11 printed pages** (from the pre-compression
14–15), consistent with the author's choice to keep all five figures.
