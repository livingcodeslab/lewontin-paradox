All evidence is gathered. Here is the restructuring proposal.

---

# Restructuring proposal — *Lewontin's Plateau* (compressed draft @ `464c562`, 18 pp)

Evidence base: `slice.py` counts (intro+theory 474; empirical 553; physical-model unit 760; linked 971; discussion 519; methods 1,304), per-heading counts, both judge feasibility notes, supplement destinations verified.

## 1. Top-level order and headings

All current headings survive except one. New order:

1. **Introduction**
2. **The empirical plateau**
3. **What a diversity limit would require**
4. **A physical model of biased transmission**
5. **Linked variation: opportunity, phase and transmission** *(new; replaces "From one mismatch to linked variation", whose title stops matching its content after the moves below)*
6. **Discussion**
7. **Methods** (+ back matter unchanged)

The survey and its figure move to page 2; the theory-hinge (§2, 176 words, currently an awkward island of formalism between hook and payoff) becomes the hinge between the data half and the mechanism half, where its question — "What could slow the neutral rise…?" — lands after the reader has seen the plateau. The heading sequence alone now states the argument.

## 2. Subsection moves

**(a) §2/§3 swap.** "The empirical plateau" moves ahead of "What a diversity limit would require". The survey is self-contained (it glosses "GC-changing (W/S)" and "GC-conserving (A/T or C/G)" inline; the Fig. 1 caption carries the curve).

**(b) §4/§5 boundary: re-head the unit boundary.** Move `== From repair histories to the isolated-mismatch limit` (235 w) and `== How close is the single-site calculation?` (89 w) out of §5 into §4, after `== The persistence hypothesis`. The compression units already drew exactly this line (physical_model ends before "GC-changing and GC-conserving…"), so this is a re-heading, not a rewrite. §4 becomes mechanism → bound → data check (~780 w + one moved paragraph); the survival function $S(t|C)$ now flows directly into $w(H|C)$. §5 keeps four subsections (~1,010 w): components-rise-together (the opener — the first genuinely *linked* observation, ending on "genealogies of linked variants"), reach (opportunity), which-allele (phase), pedigrees (transmission). The new §5 title names the Discussion's three questions, which then recap the section verbatim.

**(c) Pedigree/model: no move.** Keep "Human pedigrees and finite models" as §5's final subsection and do not split it. Its arc — observation (co-transmission, not preferential), three-site simulation, two-locus coalescent — is the paper's existence proof and the direct antecedent of the Discussion's closing test. Moving pedigree content beside the phase analysis would break that arc for no gain.

**(d) Bridge paragraphs.** The compression left a doubled bridge: Introduction ¶4–5 and the survey's final paragraph both make the "C/G site has no direct advantage; could the surrounding sequence confer one?" move. Move the survey's copy ("At a C/G site, … the whole stretch that carries it?") to open §4, before the DSB-biology paragraph. The survey then ends on the "limit need not erase the initial rise" pivot, and §4's door states the question its persistence hypothesis answers. Every paragraph survives; the echo with the Introduction becomes roadmap-then-execution rather than near-duplicate.

## 3. Main versus supplement

**Methods (1,304 → ≈1,150–1,170).** Accept the judge's feasibility verdict: 950 is unreachable without losing unsupplemented content. Relocate pure procedure, keep every claim boundary in main:

- **Move, no supplement addition needed:** the FastGA/`-pafx`/SweepGA filtering sentence — the supplement's alignment-representations table already records all of it — replaced by a pointer.
- **Move, with a short supplement addition** (new "Tract-histogram construction" paragraph in Supplementary Methods): the `vc_count_tract.c` binning detail (24 logarithmic bins, edge bin, one/no-neighbour retention, `.complete.json` matching, regression test).
- **Move, one-line supplement addition:** the 16-attempt draw rule and the retention-fraction sentences (77%/16%/74%; 46%/53%). Main keeps "Complete sites require at least two accepted draws per positive-weight component (Supplementary Results)" and the *censoring-defines-the-estimand* boundary.
- **Move, one line:** ROADIES/ASTRAL-Pro construction numbers to "Census-size PGLS and height-budget details"; main keeps the 512/514 label-match sentence.
- **Keep in main:** product assumption; high-census "not an independent estimate" qualifier; $L=0.0165$ scope; per-species conserving-site-weighted $q(a,b)$; the four tract-model names; preregistration paragraph verbatim.

**Nothing else moves.** The pilot draw-level paragraph (31.0/14.7/27.3/72.1/70.1%), flagship sensitivities, and the multi-variant conversion literature stay in main — they carry claim boundaries and the three-question arc. No supplement display returns to main; S29/S30/S20 stay. Optional: the reach subsection's sensitivity sentence (0.110/0.375/0.190/0.241) duplicates `tab_both_flanks_models` verbatim and can compress to a pointer, keeping "sensitivities, not confidence intervals".

Page math: ≈4,440 prose words → ≈9 printed pages, inside the 9–10 target; the relocations are justified on readability first, length second.

## 4. Figures and captions

Figure numbering and reading order stay monotonic: Fig. 1 in §2 (`placement: top`, first-referenced in the section's opening sentence); Fig. 2 stays inline within "The persistence hypothesis", adjacent to its panel discussion; Fig. 3 stays `placement: top` in "The reach of a repair tract". **No caption text changes** — all three are already self-contained, and all cross-references are label-based, so no move breaks a reference. One consequence to check at QA: with the §2/§3 swap, "In @fig_pi_vs_nc we set $x = N_c$" becomes a backward reference.

## 5. Concrete edits, rationale, risks

1. **Swap §2 and §3.** Rationale: earliest payoff; theory lands on a vivid question. Risk: survey precedes formal W/S notation — mitigated by inline glosses.
2. **Split the curve paragraph** (the only sentence surgery): its first four sentences ($H(x)$ definition, asymptote, $x=N_c$ substitution, bend caveat) move to the survey just before the fitting paragraph; its last sentence ("The isolated-site bound does not predict this curve…") moves to the hinge section directly after the bound statement — the boundary sentence's best home. Risk: surgery on checked text → re-run `checks.py` on the whole document. Fallback (zero surgery): keep the paragraph whole in the hinge; tolerate one forward reference.
3. **Delete `= From one mismatch to linked variation`;** move its first two subsections under §4; insert `= Linked variation: opportunity, phase and transmission` before "GC-changing…". Risk: §4's title now shelters a data-check subsection (deliberate; subsection titles carry the meaning). "We derive the bound below" remains true and closer.
4. **Move the survey's C/G bridge paragraph to §4's opening.** Risk: planned echo with Introduction ¶4–5; alternative is cutting it with the claim surviving in the Introduction.
5. **Methods relocations** as in §3 above; three short verbatim supplement additions, no new results.
6. Update `slice.py` unit boundaries to the new order for the final QA pass.

**Residual pre-existing flags** (not caused by restructuring, for the QA pass): displayed $+0.124$ vs `ws_stratified_core_results.tsv` $0.1249$; fringe "within 0.05" vs one-sided implementation; and a **new finding** — Methods names the four tract models "short-only, long-shift, mean-only" while supplement `tab_both_flanks_models` labels them "short only, mean-matched, 2% long": reconcile wherever the names end up; "v2.0-biorxiv" wording in Data availability.

## 6. Reader journey

Abstract promises a plateau, a bound, and a question. §1 poses the puzzle and the two framing questions. §2 shows the phenomenon immediately — toad and lanternfish, the honest fit ("not a strict bound"), the rising median against a shallow edge, the preregistered history — and ends by asking what could cap a rise it could not erase. §3 answers in four lines: the $N_e$-independent bound, stated where the reader is ready for it. §4 earns that bound: molecular biology, the persistence hypothesis, the derivation, Lean verification, then the honest shortfall (0.71% vs 1.22%) — the single-site story closes without overclaiming. §5 opens by observing both components rising together, forcing the linked question, then answers it in the Discussion's own three steps: opportunity (49% vs 24%), phase (small reinforcement, no reversal), transmission (co-transmission observed, not preference; simulations prove the effect possible, ~20% shorter ancestry). §6 recap mirrors §5's structure one-to-one, so the reader leaves with one precise open problem. Every section is one job; no promissory note survives further than one section; the doubled bridge is gone; and the table of contents alone tells the paper's story.

---