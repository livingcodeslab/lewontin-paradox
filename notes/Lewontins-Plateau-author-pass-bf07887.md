# Lewontin’s Plateau | Author review, disclosure and production handoff

## Paste-ready instruction for the implementation agent

Prepare a final author-review candidate for *Lewontin’s Plateau* in `livingcodeslab/lewontin-paradox`. Work on a separate branch or worktree. Check the current HEAD and preserve work by other agents. Use the complete patch in this document only on the pinned base `bf07887238323817ab2bd04453420dc19400b876`. If the earlier review patch is already in the active tree, merge only the new changes. Never change the frozen data to satisfy a test.

1. Rebuild the main manuscript and supplement. Use the visual acceptance checks below. Fix all four supplemental em-dash spacing slips including spaces introduced by line wrapping. Prefer short, concrete biological sentences. Keep Figure 1 as a sketch of a possible diversity limit, Figure 2 as a testable mechanism after synthesis begins and Figure 5 as an analysis of haplotype phase.
2. Distinguish the original high-census slope prediction from the later binned 90th-percentile diagnostic. Preserve its positive result. Trace each estimator and alignment set to the actual script and input. Document how we went from public assembly accessions and raw PAFs to the two different filtering paths, the masked windows and the final tables.
3. Draft `docs/ai-use.md`, `docs/alignment-provenance.md`, a Methods paragraph, an AI declaration, and a data-availability statement. Distinguish the lab’s open-weight production workflow from OpenAI-assisted secondary review. Document actual contributions, including review code or graphics adopted downstream. Check tool IDs, months and validation records. Keep unverified details in a private author checklist and out of the release. Do not post prompts, transcripts or run logs containing private information.
4. Run the tests. Return both PDFs, source changes, reproducibility instructions, a list of all unresolved facts and a brief assessment for bioRxiv and *Proceedings B* separately. Flag any claim that would require a new result. Stop before publishing, pushing or submitting.

**If you received this as text without an attached file**, use the editorial, alignment and disclosure instructions directly. If the full diff is present, save the complete Markdown verbatim and set `GUIDE` to its absolute path. If the patch is missing or fails its digest, do not invent missing hunks. Continue the independent checks and report whether you used the verified patch.

**Use this version in place of the previous submission pass.** This is a complete proposal against [bf07887](https://github.com/livingcodeslab/lewontin-paradox/commit/bf07887238323817ab2bd04453420dc19400b876). If the earlier proposed patch is already in a working branch, compare the two resulting trees and port the differences. Applying both patches in sequence will fail. Leave the active checkout, long-running tasks and remote branches alone.

The next sections give the author-facing language and its rationale. The agent can extract the full patch below without reading the diff into context. **Keep any generated wording provisional.** The authors should write and approve the final argument in their own words. The patch deliberately leaves the author declaration out of the compiled text until the authors verify the roles, versions, dates and checks.

## Suggested disclosure

Use the following as a factual outline. Confirm the actual dates and model identifiers against session or deployment logs. Replace the brackets before submission. If different models ran in different months, give the months for each tool in the accompanying record.

> We used DeepSeek-V4.1-Flash, Amazon Ergo and GLM-5.3 [versions and months] to assist with implementing and running the computational analyses, testing code, preparing figures and editing the manuscript. These open-weight models supported the production workflow, including the final computational and editorial passes. We used OpenAI GPT-6.2 Astra and GPT-6.3 Astra [months and verified interface identifiers] for a separate review of the argument, analyses, code, figures and text. This review included checks of intermediate results, proposed code corrections and revisions to the figures and manuscript. [Specify any adopted contributions to the Figure 2 schematic and the phase-analysis corrections.] The authors [describe the checks they performed]. They determined the interpretation and take responsibility for the work. The analysis code, tests and supporting documentation are available at [versioned repository or archive].

**For Methods**, add a short description after the data-processing methods, once verified. A concrete account is more informative than a generic claim that AI increased efficiency.

> The authors directed the computational analyses. AI-assisted coding agents implemented and ran analysis scripts. We evaluated the local-phase permutation on synthetic data, tested the handling of alignment boundaries and repeated the affected analyses after correcting the code. The source, regression tests and summary tables are available in the versioned repository.

Only retain “we” for actions the authors can substantiate. If software ran the tests, distinguish the automated tests from the results a named author personally inspected. If models assisted with the choice of estimands, survey metadata, literature extraction, proofs or schematics, describe the actual contribution. For example, if an AI-generated abstraction of a census estimate entered a table, record the primary source and how the number and units were verified. Do not add speculative uses.

The [archived phase review](https://github.com/livingcodeslab/lewontin-paradox/tree/bf07887238323817ab2bd04453420dc19400b876/docs/phase2-review-82f8a21) and [correction commit](https://github.com/livingcodeslab/lewontin-paradox/commit/5ef98ae) document a real feedback path. If this was the OpenAI-assisted review, an accurate short sentence is “Secondary review identified errors in the local permutation and alignment-boundary handling. The production workflow incorporated the corrections and reran the analyses.” Note the histogram correction in the detailed log. If the reviewed SVG was used, name the schematic specifically. Describe review as a role. Avoid blanket claims that OpenAI only read prose or wrote no code.

### Model-use record for author verification

| Tool as identified by the authors | Role to verify against the logs | Month(s) and evidence to supply |
|---|---|---|
| DeepSeek-V4.1-Flash | Production analysis, code or editorial work as applicable | Deployment identifier, months, example run or file |
| Amazon Ergo | Production analysis, code or editorial work as applicable | Exact variant, months, example run or file |
| GLM-5.3 | Production analysis, code or editorial work as applicable | Exact variant, months, example run or file |
| OpenAI GPT-6.2 Astra | Secondary review | Interface label, months, review outputs actually used |
| OpenAI GPT-6.3 Astra | Secondary review | Interface label, months, review outputs actually used |

The names above are author supplied. Verify what “Astra” denotes in your interface and identify the tool as well as the model where possible. Use “open-weight” as the collective term. [Amazon’s description of Ergo](https://aws.amazon.com/products/ergo/) uses that term. The three licenses need not be identical. The [DeepSeek model card](https://huggingface.co/deepseek-ai/DeepSeek-V4.1-Flash) and [GLM model card](https://huggingface.co/zai-org/GLM-5.3) help resolve spelling. No claim about where the models were hosted is needed unless it influenced the analysis.

### What to put in the public record

Create `docs/ai-use.md` after checking the logs. Keep it short. In the Proceedings B portal, enter the declaration in Details & Comments. Assume supplied AI documentation will be visible to reviewers and published with an accepted article. A single row per tool or material contribution is enough. Record the actual model identifier and version, interface or agent software, months, purpose, retained artifact or commit, and the verification performed by an author. Distinguish production runs, manuscript drafting, the final agent editing pass and secondary review. Identify any substantive generated code or schematic that survives in the submitted version. A reproducible script, its inputs and the checks on its output are especially useful.

For *Proceedings B*, supply the declaration in the submission system and cover substantive use in the manuscript. Document research uses in Methods. Archive the relevant prompts, outputs and checks if needed to understand a decision or reproduce the work. The [Royal Society AI policy](https://royalsociety.org/journals/ethics-policies/artificial-intelligence/) does not call for a complete conversational history. It permits code-assisted plotting and disclosed, verified schematics. Retain and share the actual code, including code run by agents. The policy rules out submissions whose text was produced primarily by generative tools. A disclosure by itself cannot resolve that issue. If agents drafted most of the submitted prose, have the authors compose the substantive passages themselves and reconcile the paper with the evidence. Do not present AI-run editing as human editing.

For bioRxiv, see [openRxiv’s account of author responsibility](https://connect.biorxiv.org/news/2026/10/20/approach_to_ai). The authors need to be able to explain the interpretation, check the citations and stand behind the manuscript. Keep the same transparent account with the preprint. Do not imply journal-specific submission fields are bioRxiv requirements.

## Alignment provenance and reproducibility

The GitHub repository is public. A proof rebuild from retained summaries demonstrates a useful level of reproducibility. Give readers a second path from the source alignments. Distinguish these stages in a short `docs/alignment-provenance.md` and cite it in Methods.

| Stage | Verified evidence and remaining work |
|---|---|
| Source wave | [PROVENANCE.md](https://github.com/livingcodeslab/lewontin-paradox/blob/bf07887238323817ab2bd04453420dc19400b876/results/vgp500/v1/PROVENANCE.md) records a GenomeArk staging prefix and a 26 November 2026 sync. It explicitly leaves the generating aligner unconfirmed. Obtain the run record from Shuo Cao. Record the original aligner, version, command, assembly accessions and stable retrieval path. The PAF tags alone do not establish the program. |
| Census/core branch | The [filter audit](https://github.com/livingcodeslab/lewontin-paradox/blob/bf07887238323817ab2bd04453420dc19400b876/results/vgp500/v1/swdef_audit/AUDIT.md) identifies SweepGA `018e4ce` with defaults and `--num-mappings 1:1`. Identify the actual filtered file list and the 1-Mb window table used for Figures 1 and 3. |
| Tract/phase branch | `analysis/vgp500_pi.py` calls `enforce_exact_paf_multiplicity`. The exact one-to-one PAFs feed the tract windows and masks used for Figures 4 and 5. Verify the production paths against the job logs. Include scripts and a manifest for all raw and filtered inputs, not just local mount names. |
| Direction accounting | The provenance note records 1,058 synchronized files. The pair inventory lists 1,053 directions for 527 pairs. The quality-control and tract-direction tables contain 1,050 usable directions across 523 reciprocal and four single-direction pairs. Reconcile the sync with the inventory, then document why the second direction is absent from the processed tables for *Camelus dromedarius*, *Saccopteryx leptura* and *Patagioenas fasciata*. The inventory already lists one direction for *Pan paniscus*. These records alone do not establish the reasons for losses. |
| Survey estimator | The `pi_snv` column of `analysis_dataset_primary_swdef.tsv` combines core values for flagged entries, whole-alignment values for unflagged entries and four retained earlier estimates. The patch verifies that mapping against the component and primary tables. The 418-entry mass sample has 94 / 320 / 4 of those estimates, respectively. The 270-entry binned analysis has 81 / 185 / 4. S11 is a separate historical comparison. |
| Archive | Test external access to the inputs, provide checksums, name a frozen code release, give commands for a small example and for the full workflow, and state what requires additional storage or software. If source alignments are already publicly deposited, use persistent identifiers. Check the [Royal Society data policy](https://royalsociety.org/journals/ethics-policies/data-sharing-mining/). Access by request alone is insufficient. |

**Availability wording after verification**

> The analysis code, validation tests and summary tables are available at [release and persistent identifier]. The summary-level workflow regenerates [verified analyses and figures] from those tables. The alignment manifest at [identifier] lists source assembly accessions, the alignment release, input checksums, filtering commands and the derived windows and masks for each analysis. Instructions for reproducing the analyses from the alignment files are at [link].

Do not print this text while links or verification are missing. The revised Methods attributes the 2.92% median discrepancy to the exact-filter QC table. Separately confirm whether the earlier 1.2% belongs to another run. The core result should not inherit a QC value from another alignment set.

## One author-led English pass

Have a researcher explain the paper aloud in four sentences, then use those sentences to guide the opening and conclusion. A good sequence is the empirical puzzle, what happens to newly synthesized DNA, what a phase swap predicts and what evidence is missing. Keep the vivid toad and lanternfish comparison. Keep the distinction between an upper limit and a rising median. Spend the most time on the first page and the final two paragraphs of the Discussion.

- Prefer a physical subject and a verb. Instead of “the sequence dependence of recombination intermediate stability,” ask how long the newly synthesized strand stays paired with its template.
- When a phrase has three or more stacked modifiers, unpack it. “A site was eligible if at least two sampled tracts in each component fit within one callable interval” is easier to evaluate than “sampled-tract-complete site eligibility.”
- Let a paragraph deliver a result before interpreting it. State the phase effect in weighted bases, give the matched-site sensitivity and then explain why this cannot estimate a transmission coefficient.
- Reduce repeated defenses of the work. State each limitation where it changes the inference. Remove lab shorthand such as “flagships,” “compressor,” “the falsifier fired” and “the next module” from the submitted prose when it obscures the comparison.
- Preserve the authors’ voice. The last review should resolve any scientific disagreement and verify claims, sources and proof scope. A style pass cannot establish who wrote a passage.

**Dash audit.** On `bf07887` both main-text em dashes and the one in the cover letter are closed. Four supplemental slips were visible in the PDF on pages 15, 30, 33 and 49, at source lines 254, 888, 984 and 1926. Three came from soft wraps and one from two spaces after a dash. The earlier proposed patch left two. This patch resolves all four and checks whitespace including newlines in all three sources. Use `word—word` and wrap elsewhere. Preserve a standalone em dash that means a missing value in a table. Spell numeric ranges with Typst `--`.

## Scope and editorial verdict

**This file contains the full source patch.** Read down to “Embedded patch”, then extract the rest by script. There is no need to feed the diff through a language model or copy it line by line. Preserve this file as plain UTF-8 Markdown. The patch includes the figure code and a nonvisual verification script. It does not carry binary PDFs.

**Ready to circulate for scientific criticism. I would post a revised bioRxiv preprint after one bounded pass and author verification. I would hold the current journal submission.** The current manuscript has a coherent question, an interesting empirical observation and a falsifiable mechanistic proposal. No additional lineage survey or full genealogy model is necessary for that paper. Explaining the numerical height of a genome-wide diversity limit is a stronger, unfinished result.

Keep the central question visible. **Can diversity rise with population size and still approach a limit?** A positive conditional slope below that limit is compatible with it. A shallow conditional quantile is also compatible with several other mechanisms. The distinction is especially important because the survey’s binned 90th-percentile slope was positive (+0.0655 per decade, p = 0.006). This is the test reported in the amendment. The original plan specified a high-census segment slope. Do not describe the mixed survey series as whole-alignment or imply that the exact binned test was preregistered. The signed slope and p-value can be recovered by weighted regression on the 14 rows of `swdef_audit/envelope_census.tsv`, with bin counts as weights. The revised analysis should stand on its own exploratory merits.

The most interesting contribution of the paired assemblies is that **identical genotypes at identical positions can imply different passengers**. Local phase says which allele is linked to the GC-richer segment. Once synthesis has begun, more persistent donor–nascent DNA pairing could affect how much donor sequence survives repair. The competing donor duplex, disruption, mismatch processing and event ascertainment could change the sign. Assembly pairs measure none of those kinetics directly. Figure 2 now provides the clearest testable prediction in the paper. Keep all three panels and the “Hypothesis” label. In particular, distinguish stability after extension starts from a higher probability of initial invasion.

## What the paper should say

| Question | Evidence and limit |
|---|---|
| Does the upper edge flatten? | Across 256 census entries at or above 10⁴, free log–log slopes fall from 0.117 at the median to 0.003 at q99. Removing either influential taxon raises q99 to about 0.043. Across the 109 entries at or above 10⁷, the slopes are 0.104 and 0.095. The extreme tail is sparse. An asymptote is a hypothesis. |
| What is the black curve? | Figure 1 shows a one-parameter interpolation with a fixed low-size slope and fitted upper scale of 1.497%. It is a sketch of the transition. There are 39/275 observations above the curve, including all 19 below 10⁴. The separately defined 1.65% historical reference is a screened sample maximum plus a margin. Two screened fish without census estimates exceed even that reference. |
| What is established analytically? | With positive coverage times conditional bias, the stationary-mean bound at an isolated W/S polymorphism is μ(S→W)/(uδ). The human central scale of 0.71% is roughly 1.7-fold below the fitted 1.22% W/S scale. The interpolation, proof scope, effective-size axis and total-diversity hypothesis need separate labels. |
| Where can linkage matter? | In 514 entries the modeled median chance of reaching a GC-changing neighbor on both sides of a covered GC-conserving variant is 0.213 versus 0.088 under homogeneous spacing. This comparison establishes an opportunity for joint coverage under the assumed tract distribution. |
| What does phase add? | Against a different null that fixes local counts and positions, 112/125 labelled entries have a positive mean reinforcement contrast. The median excess is 0.00884 weighted GC bases per focal site. It falls to 0.00459 on matched complete sites, with 113/125 positive. The excess is larger where fewer sites qualify (Spearman −0.560). Reversals show no consistent enrichment. These quantities have no direct conversion to a percentage of transmissions or a selection coefficient. |

Keep the small reinforcement effect in the main text **beside its attenuation**. A useful intuition is one unit of focal GC contrast versus a median excess of about nine thousandths of a weighted neighboring base relative to randomized phase. A small positive shift need not flip the sign of a tract. The two findings make sense together. The strongest follow-up is direct transmission evidence stratified by phase in noncrossovers, with outer mismatch identities held fixed. The existing survey cannot establish a reduction in genome-wide coalescence times.

## If an earlier version is already installed

Use the clean worktree created below as the proposed reference. Compare the current branch to the proposed files before editing it. If the previous source patch (SHA-256 starting `d852aa12`) is available, apply that old diff to a *second* clean checkout of the same base. Compare that result to the new proof to identify only the additions. The source changes relative to the earlier patch are confined to `manuscript.typ`, `supplement.typ`, `README.md`, `cover-letter.md`, `analysis/figS_survey.R` and `analysis/check_submission_render.py`. Rerender the survey figures after merging. If any of these files has since evolved, preserve the newer science and port only relevant edits. Treat the article declaration and alignment run record as separate author-verified changes after the patched build.

## Apply and rebuild

All paths in the commands are relative to the actual checkout. Run this from the repository root, setting `GUIDE` to the absolute path of this Markdown file on the lab machine. If the active checkout has other edits or a later HEAD, keep those intact. Build the pinned proof first and then port the reviewed hunks to the current branch. Do not roll newer results back to this snapshot.

```bash
set -euo pipefail
: "${GUIDE:?Set GUIDE to the absolute path of this Markdown file}"
export GUIDE="$(realpath "$GUIDE")"
base=bf07887238323817ab2bd04453420dc19400b876
git cat-file -e "$base^{commit}"
out="$(mktemp -d)"
export out
git worktree add --detach "$out/review" "$base"
cd "$out/review"
python3 - <<'PY'
import os, hashlib, pathlib
s = pathlib.Path(os.environ["GUIDE"]).read_text(encoding="utf-8")
start = "\n" + chr(96)*5 + "diff\n"
end = "\n" + chr(96)*5 + "\n"
assert s.count(start) == 1, "Missing or duplicate patch"
body, sep, _ = s.split(start, 1)[1].partition(end)
assert sep and body.startswith("diff --git ")
b = (body+"\n").encode("utf-8")
assert hashlib.sha256(b).hexdigest() == "0a74e65114a17690f9dc20106b406919357bfe1a0f0a0440316690d0551ae946", "Use the unmodified Markdown file"
pathlib.Path(os.environ["out"],"source.diff").write_bytes(b)
PY
git apply --stat "$out/source.diff"
git apply --check "$out/source.diff"
git apply "$out/source.diff"
git add -N analysis/check_submission_render.py analysis/figS_survey.R
git diff --check
python3 analysis/phase2/test_reinforcement.py
python3 analysis/phase2/verify_reinforcement.py
for f in fig01_plateau fig03_ceiling_quantile_fit fig4_phase fig05_exposure \
         fig_s_upper_edge fig_s_single_site_diagnostics figS_reinforcement \
         fig18_tract_opportunity figS_survey fig03_mass fig04_remaining
do
  Rscript "analysis/$f.R" 2>&1 | tee "$out/$f.log"
done
git diff --exit-code -- '*.tsv'
python3 analysis/check_submission_render.py --out "$out/proofs" | tee "$out/verification.log"
git status --short
printf 'Review checkout and proof package in %s\n' "$out"
```

Tested with R 4.5.0, Cairo, ggplot2 3.5.1, patchwork 1.3.0, dplyr 1.1.4, scales 1.3.0, Python with typst 0.15.2, PyMuPDF 1.26.6, pandas 2.2.3 and NumPy 2.3.5. Use the lab environment if compatible. The Python verifier uses the Typst binding so it can inspect warnings. The repo’s standard Typst CLI build can also be run once the plots are generated. The existing Figure 2 vector and unchanged supplementary vectors are read from the checkout. The lab data volume is unnecessary for this proof build.

## Visual acceptance criteria for an agent without vision

The original render had 21 main and 49 supplementary pages. The proposed render has **21 main and 36 supplementary pages**, five main figures, one main table, 28 supplementary figures and 17 supplementary tables. The supplement is shorter because the old captions repeated analysis and the figures were poorly packed. Compare page numbers only when the fonts and compiler match. Inspect the page PNGs manually if local typography changes. Do not embed them in either document.

| Location in revised proof | What to preserve |
|---|---|
| Main p. 3, Figure 1 | One scatterplot and one dark rise-to-limit curve. The two taxon labels point to the actual rows. Do not add binned quantiles, alignment controls or a claim of hard coverage. The line is not a confidence interval. |
| Main p. 5, Figure 2 | Dedicated page. Keep the lower- and higher-GC examples, strand polarity, 3 versus 5 G·C pairs in 9 newly copied bases and the phase swap. The middle A/T passenger switches predicted advantage. Equal counts remove the direction from GC count alone. |
| Main pp. 8–9, Figures 3–4 | Figure 3 separates effective and census axes. The neutral label clears the curve. Figure 4’s dark line is explicitly keyed as random spacing. Compare the observed points to that line at fixed density. |
| Main p. 11, Figure 5 | A–C use blue and rust for observed and permuted phase. D shows both eligible sets for the same 125 entries. Hollow circles and bars are medians and interquartile ranges, without an inferential error-bar interpretation. The previous D is preserved as S28. Discussion starts on p. 12. |
| S1–S15 | New vector plots, regenerated from committed tables. S7 shows directional discrepancy, S8 a coverage association, S11 a within-estimator sensitivity overlay. The power-law and saturating Buffalo fits in S15 have similar support. |
| S17–S22 | S17B has equally spaced quantile categories and a leave-one-out range. S18C rotates the crowded ticks. S21 shows only the human mixture. S22 gives the two three-facet rows the entire page width and uses equal axes for the identity comparison. |
| Tables S11–S12 on p. S20 | All and complete sites occupy different rows. Keep entry summaries separate from direction-specific intervals. The 95 other-class pairs map to 91 labels. |
| S23–S28 | The 1.65% line is a historical reference. S27 uses the same 326 eligible pairs as the analysis. Its ordinary regression and band differ from the regression on 325 phylogenetic contrasts. S28 is the tract-model sensitivity for squared linear exposure. |

The checker verifies closed em dashes, the survey estimator sources and the original binned slope. It recomputes signed interval counts from the individual directions, verifies table-derived labels, checks caption sequences, external PDF widths, key tick separation, page margins and raster-image absence. It cannot see a label crossing a plotted line. Use the supplied coordinates when the same figures and data are present. A changed input merits a fresh visual review.

## Decisions and checks before release

1. **Confirm the QC source.** The committed `pi_per_pair_qc.tsv` gives 2.92% median absolute SNV difference divided by the pair mean among 523 reciprocal pairs. Four other pairs have one direction. The draft said 1.2%. If a newer run generated the latter number, supply its table and provenance and update Methods, S7 and the test together. Do not mix alignment generations.
2. **Sign off on the revised mass sample.** The legacy leading-number regex turned `3.88E+07` into 3.88 for the fin whale. Two legacy readers are fixed. Some range records have uncertain units, including `30000-100000` for *Bufo bufo*. The new descriptive plots accept positive scalar masses only, giving 418 entries, including 153 below 100 g. The historical triage comparison in S11 uses 418 primary and 42 set-aside entries. This is an explicit sample change. Verify the range sources or retain the documented restriction. Do not silently rescale them. The core mass plot uses 414 entries and its vertebrate tree regression uses 411. Audit other downstream uses of the old parsers before reusing historical mass slopes. The patch relabels the survey axes and leaves the separate S11 comparison on its original whole-alignment estimator. No new mass fit underlies Figure 1.
3. **Freeze the denominators.** The all-callable analysis has 101 positive, 5 negative and 19 unresolved pairs among 125. Matched complete sites give 97, 5 and 23. Intervals resample genomic blocks within each available direction. The earlier 101/106 conditions on already having a concordant result. No inference about independently replicated species follows from these counts. Both illustrative species are in the pseudohaplotype sensitivity, outside the 125.
4. **Verify the lab-only provenance.** Check the exact PAF, mask, tract-probe, block-table and census inventories with the run owners. Verify the older divergence input used for S27 or preserve its exploratory qualification. The public proof uses saved statistics. It does not rerun alignments, bootstrap draws, the phylogenetic fits or Lean. Run `(cd lean && ./ci.sh)` in the lab before certifying that build. Check the two illustrative census sources, species identities, grants, reference metadata, author order, contributions, conflicts and all coauthor approvals.
5. **Finish data availability with real identifiers.** The new availability paragraph is interim. Map every result to a tagged source version, input table, assembly accession or retrievable alignment, software version and run command. Supply the analysis-ready window counts and block summaries, or a verified route to reproduce them, with checksums. Test access from outside the lab. Replace the final sentence with the real archive and access instructions. Never invent a DOI, private-review link or completed deposit.
6. **Journal-specific preparation.** The cover letter targets *Proceedings B*. Follow the [Royal Society data and code policy](https://royalsociety.org/journals/ethics-policies/data-sharing-mining/) and [AI disclosure policy](https://royalsociety.org/journals/ethics-policies/artificial-intelligence/). Reviewers need access to the supporting materials at submission. An on-request statement is insufficient. Disclose substantive drafting, coding, analysis, figure work and schematic assistance as applicable, with the actual tool names, versions, dates and checks. Preserve the reproducible code. Authors must verify the claims and approve the disclosure. Check the journal’s current length and reference requirements separately. These journal items are distinct from the scientific preprint decision.

## Release decision

For bioRxiv, finish the author-led writing and source checks, add the accurate disclosure and a usable route to the data, reconcile provenance and get every author’s agreement. The work is reviewable as an exploratory survey plus a proposed mechanism. It would need additional evidence to support a causal claim about the genome-wide limit. For the journal, also check current article length, verify reviewer access to the reproduction package, finalize the supporting AI documentation and complete the submission fields. If the final prose remains chiefly model-generated, flag the journal eligibility issue explicitly. Do not attempt to disguise its origin through stylistic edits.

## Return to the authors

Report what changed, the test log and the exact proof paths. Identify any conflict with the active branch and unresolved data-access or provenance issues. If preparing a commit, include only the reviewed sources and the vector PDFs referenced by the documents, including the new survey PDFs and S28. Follow the repository’s conventions for tracked previews. Never stage the entire results tree. Keep this as a proposed change until the authors approve the interpretation and the revised sample definitions.

## Embedded patch

The 18-file patch below is relative to `bf07887238323817ab2bd04453420dc19400b876`. No changes to result tables are expected.

`````diff
diff --git a/README.md b/README.md
index ca21303..1279fa6 100644
--- a/README.md
+++ b/README.md
@@ -1,18 +1,17 @@
-# Lewontin's Paradox, gBGC, and the Recombination Requirement
-
-A research project investigating whether **GC-biased gene conversion (gBGC),
-maintained by the recombination requirement, flattens the diversity–population-size
-relationship** and thereby resolves **Lewontin's paradox of variation**.
-
-> Across metazoans, census population sizes span ~7 orders of magnitude, yet
-> neutral nucleotide diversity π varies by only ~2. The leading candidate
-> (linked selection) does not fully flatten the relationship
-> ([Buffalo 2021](https://doi.org/10.7554/eLife.67509)). We argue
-> that the standard **mutation–selection–drift balance at W/S sites under gBGC**
-> saturates to an Nₑ-independent floor `2μ/(uδ)` in large populations — the form
-> previously (and incorrectly) sought via "gene-conversion homogenization,"
-> here derived by the correct route, with the recombination requirement
-> explaining why the bias (δ>0) and conversion rate (u) are maintained.
+# Lewontin’s Plateau
+
+The [manuscript](manuscript.typ) and [supplement](supplement.typ)
+describe an exploratory upper edge of within-individual core
+heterozygosity in a survey of 275 vertebrate taxa with census estimates.
+Typical diversity rises with census size. The original plan predicted a flat
+high-census segment. A subsequent test of the survey's binned
+90th percentile instead gave a positive slope. The inferred upper edge depends on the sample,
+alignment compartment and choice of upper-tail statistic.
+
+We propose that the stability of a repair intermediate after synthesis
+begins could affect which haplotype is transmitted. The paired assemblies
+measure opportunities for linked variants to share a tract and the
+distribution of phase. The survey has no direct transmission observations.
 
 ## Contents
 
@@ -20,45 +19,25 @@ relationship** and thereby resolves **Lewontin's paradox of variation**.
 |---|---|
 | `manuscript.typ` / `manuscript.pdf` | the draft manuscript (Typst) with the math |
 | `review.md` | full literature review + mathematical analysis |
-| `lean/` | a 16-module **Lean 4** formalization (depends on Mathlib), machine-checked, no `sorry` |
+| `lean/` | Lean 4 algebra, assumptions and proof boundaries |
 | `main.md` / `main.pdf` | the original research document that motivated the project |
 
-## The argument, in one figure
-
-```
-unbiased conversion  →  martingale, marginal Kingman  →  π = 4Nₑμ  (c-independent)
-        add δ > 0 (gBGC, always on)  →  selection-like, γ = 4Nₑ·u·δ
-   + finite-N drift  →  mutation–selection–drift balance at W/S sites
-        strong gBGC (large Nₑ)  →  π_W/S saturates to  2μ/(u·δ)   (Nₑ-independent)
-   recombination requires homology  →  selection maintains δ>0 and u  (always on)
-```
+## The isolated-site result
 
-The destination `μ/(c·L)` (≈ `2μ/(uδ)`, Nₑ-independent) is real — but reached
-by **mutation–selection–drift balance at W/S sites**, not by the flawed
-"IBD-homogenization" drain. The floor magnitude matches observed π in large-Nₑ
-species for a plausible effective conversion rate `u_eff ~ 10⁻⁵`.
+Let `u` denote conversion coverage and `δ` the conditional excess
+probability of transmitting S. With positive `uδ` the genic coefficient
+is `2uδ`. In the isolated-site model the stationary-mean balance gives
+`E[2f(1−f)] ≤ μ(S→W)/(uδ)`. In the symmetric weak-bias approximation
+the crossover is near `1/(4uδ)`. Extending this bound to total diversity
+requires a model of linked genealogies.
 
 ## The Lean formalization
 
-16 modules, `lake build` clean, one labeled imported hypothesis
-(`E[T_MRCA] = 2Nₑ`, the Kingman mean); everything else is proven. Modules:
-
-- `Heterozygosity` — `H(p)=2p(1−p)`, `θ=4Nₑμ`
-- `ObservableFraction` — the *correct* "silent conversion" detection fact (`obsFrac ≤ L·h`)
-- `Transmission` — unbiased conversion is a martingale; gBGC directional
-- `DocumentModel` — the original §5.2, formalized verbatim (`H*=μ/(c·L)`)
-- `Coalescent` — marginal Kingman: `E[π]=4Nₑμ`, `c`-independent
-- `Refutation` — `master_refutation`, `doc_eq_coalescent_iff`
-- `Selection` — generic `γ=4Nₑs`, `R=exp(−γ)`, BGS Nₑ-independent
-- `GBGC` — `γ=4Nₑuδ`, linear in Nₑ, `=0 ⟺ δ=0`
-- `Composition` — `f*_AT=μ/(uδ)`: the real home of `μ/(c·L)` (GC composition)
-- `Saturation` — gBGC self-limiting: rate `∝f(1−f)`, vanishes at fixation
-- `Bounds` — `4Nₑuδ ≥ ln F` to compress diversity by F
-- `Repeats` — linkage: `π_within≈2μ/g` vs single-copy `4Nₑμ`
-- `GenomeMix` — partial repeat fraction: flat ⟺ X=1 or μ=0
-- `Drift` — finite-N: per-gamete var `1/4` both; tetrad var `0` vs `1`
-- `MutationSelectionDrift` — the saturation: weak `4Nₑμ` → strong `2μ/(uδ)`, crossover `1/(2uδ)`
-- `RecombinationHomology` — the feedback: conversion needs homology; selection maintains it
+The [root file](lean/src/LewontinParadox.lean) imports 18 modules.
+They check algebra under specified assumptions, including a per-mismatch
+orientation calculation. The stationary-mean argument is presented in
+the manuscript. Tract-level passenger bias and a genome-wide limit
+remain hypotheses. See Supplementary Methods for the proof inventory.
 
 ### Build
 
@@ -66,19 +45,20 @@ species for a plausible effective conversion rate `u_eff ~ 10⁻⁵`.
 cd lean && lake build      # fetches+builds the Mathlib slice once (~15 min first time)
 ```
 
-## Status
+## Comparative analyses
+
+The main assembly survey and phase analyses use [VGP tables](results/vgp500/v1).
+See the [phase analysis](analysis/phase2/README.md) for commands.
+The [original analysis plan](docs/vgp500_preregistration.md) and
+[amendment](docs/vgp500_preregistration_amendment_2026-12-12.md)
+record the changes in estimands and normalization. In the pairwise
+phylogenetic analysis, the historical count of 325 denotes independent
+contrasts from 326 pairs.
 
-Draft, with a first empirical pass against Buffalo's (2021) 172-taxon
-metazoan dataset (`analysis/extend_buffalo.py`). Findings:
+In Buffalo’s separate 172-taxon compilation, the power law and saturating
+power law have similar AIC. The map-length subset is inconclusive.
+The following earlier analysis concerns a different sample.
 
-- **Tier 1 (n=172):** the curve is a *rising-then-plateau* — low-Nc half
-  slope +0.118 (p=0.002), high-Nc half +0.018 (p=0.58, flat). AIC model
-  comparison: power law (slope 0.110, R²=0.264) ties a saturating power law
-  (ΔAIC≈0); pure Michaelis-Menten (X=1) is rejected (ΔAIC=+179). Total π is
-  *under-identified* for gBGC.
-- **Tier 2 (n=18–39):** recombination-residual sign test — BGS predicts +,
-  gBGC predicts −. Map-length partial r=−0.22 (ctrl Nc), genome-size
-  r=−0.23: the *gBGC direction*, not BGS (underpowered).
 - **Tier 3 (new exact-species run):** 135 checksum-validated assemblies have
   whole-genome GC and 90 have GC3 from annotation native to the exact
   accession. The class-fixed GC3 effect is +0.00892 per log census-size unit
diff --git a/analysis/check_submission_render.py b/analysis/check_submission_render.py
new file mode 100644
index 0000000..dc638e2
--- /dev/null
+++ b/analysis/check_submission_render.py
@@ -0,0 +1,214 @@
+#!/usr/bin/env python3
+"""Rebuild both Typst proofs and check the submitted figures against the frozen tables.
+
+Run at the repository root after the R scripts. No access to lab storage is needed.
+Counts are regression targets for the bf07887 analysis freeze. On a new data
+freeze inspect differences before updating these expectations.
+"""
+import argparse
+from pathlib import Path
+import re
+import ast
+import fitz
+import numpy as np
+import pandas as pd
+import typst
+
+ROOT = Path("results/vgp500/v1")
+FIG = ROOT / "figs"
+HAP = ROOT / "phase2_pilot/hap125"
+REINF = ROOT / "phase2_pilot/reinforcement"
+
+
+def tsv(path):
+    return pd.read_csv(path, sep="\t", keep_default_na=True)
+
+
+def check_style():
+    # \s includes newlines. A soft wrap immediately after an em dash
+    # can introduce a real space in Typst, even when the line looks tidy.
+    for path in ("manuscript.typ","supplement.typ","cover-letter.md"):
+        s = Path(path).read_text()
+        issues = [(s.count("\n",0,m.start())+1, repr(s[max(0,m.start()-18):m.end()+18]))
+                  for m in re.finditer(r"(?<=\s)—|—(?=\s)|(?<!-)---(?!-)",s)]
+        assert not issues, (path,issues)
+    print("PASS  Closed em dashes including soft wraps")
+
+
+def validate_tables():
+    check_style()
+    inv = tsv(ROOT/"pair_inventory_species.tsv")
+    assert len(inv)==527 and inv.n_dir.sum()==1053
+    tr = tsv(ROOT/"swdef_audit/tract_opportunity_by_direction.tsv")
+    assert len(tr)==1050 and tr.pair.nunique()==527
+    primary=tsv(ROOT/"dataset/analysis_dataset_primary_swdef.tsv")
+    survey=tsv(ROOT/"swdef_audit/species_survey_protocol.tsv")
+    old=tsv(ROOT/"analysis_dataset_primary.tsv")[["species","pi_snv"]].rename(columns={"pi_snv":"prior"})
+    a=primary.merge(survey,how="left",on="species",validate="1:1").merge(
+        old,how="left",on="species",validate="1:1")
+    mass=pd.to_numeric(a.body_mass_g,errors="coerce").fillna(
+        pd.to_numeric(a.myhrvold_body_mass_g,errors="coerce"))
+    a["basis"]=np.where(a.flag.isna(),"prior",np.where(a.flag==True,"core","whole"))
+    np.testing.assert_allclose(a.pi_snv,
+        np.select([a.basis=="core",a.basis=="whole"],[a.pi_c,a.pi_g],default=a.prior),
+        rtol=0,atol=1e-12)
+    m=a.loc[(mass>0)&(a.pi_snv>0)]
+    assert m.basis.value_counts().to_dict()==dict(whole=320,core=94,prior=4)
+    c=a.loc[(a.nc_value>0)&(a.pi_snv>0)].copy()
+    c["bin"]=np.ceil(2*np.log10(c.nc_value))
+    c=c.groupby("bin").filter(lambda z:len(z)>=4)
+    assert c.basis.value_counts().to_dict()==dict(whole=185,core=81,prior=4)
+    q=c.groupby("bin").agg(x=("nc_value",lambda x:np.log10(x).mean()),
+                            y=("pi_snv",lambda y:np.log10(y).quantile(.9)),n=("species","size"))
+    assert len(q)==14 and np.isclose(np.polyfit(q.x,q.y,1,w=np.sqrt(q.n))[0],.06553562697)
+    print("PASS  Survey sources, direction counts and 90th percentile slope")
+    qc = tsv(ROOT / "pi_per_pair_qc.tsv")
+    vals = qc.loc[qc.direction_coverage == "both", "direction_discrepancy_snv"].astype(float)
+    assert len(qc) == 527 and len(vals) == 523 and vals.notna().all()
+    assert round(100 * vals.median(), 2) == 2.92
+    d = tsv(ROOT / "swdef_audit/figure_data_species.tsv")
+    dc = d[d.has_census]
+    assert len(dc) == 275
+    a = tsv(ROOT / "swdef_audit/fig01_curve.tsv").iloc[0]
+    predicted = 4*a.mu*dc.nc/(1+4*a.mu*dc.nc/a.A)
+    assert sum(dc.pi_total > predicted) == 39 and round(a.A, 5) == .01497
+    assert (dc.nc >= 1e4).sum() == 256 and (dc.nc >= 1e7).sum() == 109
+    assert (dc.pi_ch > .0071).sum() == 23
+    assert (dc.pi_ch > 4e-8*dc.nc).sum() == 33
+    for name, pct in (("Coilia mystus", 1.954), ("Nannobrachium achirus", 1.757)):
+        r = d.loc[d.species_short == name].iloc[0]
+        assert not r.has_census and round(r.pi_total*100, 3) == pct
+    opp = tsv(ROOT / "swdef_audit/phase/both_flanks_by_entry.tsv")
+    assert len(opp) == 514
+    assert tuple(opp[["any_ws","ref_any","both_sides","ref_both"]].median().round(3)) == (
+        .490, .240, .213, .088)
+    # Use the combined A/T and C/G numerator and denominator within each entry.
+    e = tsv(HAP / "phase2_entries.tsv")
+    e = e[e.model == "human_2comp"]
+    gc = e[e.cat.isin([0, 1])].groupby("species").sum(numeric_only=True)
+    assert len(gc) == 125
+    assert round((gc.sign_sumB2 / gc.n_complete).median(), 4) == .1004
+    assert round((gc.null_sign_sumB2 / gc.n_complete).median(), 4) == .0999
+    ws = e.loc[e.cat == 2].set_index("species")
+    assert len(ws) == ws.index.nunique() == 125
+    for response, positive in (("sign",51), ("linear",44)):
+        col = "ws_" + response + "_opposes_single"
+        assert (ws[col] > ws["null_" + col]).sum() == positive
+    entries = tsv(REINF / "reinforcement_entries.tsv")
+    entries = entries[(entries.model == "human_2comp") &
+                      (entries.assembly_class == "haplotype_labelled")]
+    dirs = tsv(REINF / "reinforcement_bootstrap_directions.tsv")
+    dirs = dirs[dirs.model == "human_2comp"]
+    assert not dirs.duplicated(["assembly_class","pair","direction","eligibility"]).any()
+    assert (dirs.replicates == 1000).all() and (dirs.ci_low <= dirs.ci_high).all()
+    for elig, col, npos in (("all","lin",112), ("complete","lin_complete",113)):
+        ve = entries[entries.eligibility == elig].set_index("species")
+        assert ve.index.is_unique and set(ve.index) == set(ws.index)
+        observed = ws["null_" + col + "_meanB"] - ws[col + "_meanB"]
+        np.testing.assert_allclose(ve.delta.loc[ws.index], observed, atol=1e-12, rtol=0)
+        assert int((observed > 0).sum()) == npos
+    expected = {("hap125","all"):(101,5,19), ("hap125","complete"):(97,5,23),
+                ("pseudo","all"):(255,11,35), ("pseudo","complete"):(234,22,45),
+                ("other","all"):(79,7,9), ("other","complete"):(75,4,16)}
+    for key, v in dirs.groupby(["assembly_class","eligibility"]):
+        bounds = v.groupby("pair").agg(lo=("ci_low","min"),hi=("ci_high","max"))
+        pos = int((bounds.lo > 0).sum())
+        neg = int((bounds.hi < 0).sum())
+        result = (pos, neg, len(bounds)-pos-neg)
+        assert result == expected.pop(key), (key,result)
+        print("By interval sign", key, result)
+    assert not expected
+    # Exercise legacy parsers without importing modules with top-level pipeline actions.
+    for f in ["analysis/vgp500_figures.py", "analysis/vgp500_p1.py"]:
+        nodes = ast.parse(Path(f).read_text()).body
+        chosen = [n for n in nodes if (isinstance(n, ast.FunctionDef) and n.name == "parse_mass")
+                  or (isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "MASS_RE")]
+        env = {"re": re}
+        exec(compile(ast.Module(body=chosen, type_ignores=[]), f, "exec"), env)
+        assert env["parse_mass"]("3.88E+07") == 38800000
+        assert env["parse_mass"]("14-23.1") == 18.55
+    print("PASS  Summary tables and mass parsing")
+
+
+def check_figures():
+    must = {
+        "fig01_plateau": ("Spea bombifrons","Electrona antarctica","Fitted upper scale"),
+        "fig03_ceiling_quantile_fit": ("Neutral","upper fit 1.22%","0.71%"),
+        "fig4_phase": ("Random spacing","At least one","on each side"),
+        "fig05_exposure": ("112/125 positive","113/125 positive","local permutation",
+                           "Neighboring GC reinforcement","Complete sites"),
+        "fig_s_upper_edge": ("97.5%","99%","90%"),
+        "fig_s_single_site_diagnostics": ("95%","99%"),
+        "figS_reinforcement": ("112 / 125 positive","279 / 301 positive","82 / 91 positive",
+                              "Complete-site sensitivity"),
+        "figS_exposure_length": ("mean-matched","2% long","short only"),
+        "fig07_conversion": ("Pairwise GC asymmetry",),
+    }
+    for name, words in must.items():
+        with fitz.open(FIG / (name+".pdf")) as f:
+            pg = f[0]
+            assert len(f)==1 and abs(pg.rect.width - 180*72/25.4) < 1.2
+            txt = " ".join(pg.get_text().split())
+            for w in words:
+                assert w in txt, (name, w)
+            for x0,y0,x1,y1,string,*_ in pg.get_text("words"):
+                assert min(x0,y0,pg.rect.width-x1,pg.rect.height-y1)>-1.5, (name,string)
+            if name == "fig_s_upper_edge":
+                # The five labels in B must be separately searchable and disjoint.
+                boxes = [pg.search_for(t)[0] for t in ("50%","90%","95%","97.5%","99%")]
+                assert all(a.x1 < b.x0 for a,b in zip(boxes,boxes[1:])), boxes
+            if name == "figS_reinforcement":
+                labels = pg.search_for("0.02")
+                assert len(labels) >= 3
+                assert len({round(r.x0) for r in labels}) >= 3
+    print("PASS  Key figure labels, widths and tick spacing")
+
+
+def compile_proof(name, prefix, nf, nt, target, out):
+    src = Path(name+".typ")
+    paths = re.findall(r'image\("([^"]+)"',src.read_text())
+    assert len(paths) == nf and len(set(paths)) == nf
+    assert all(Path(p).is_file() and p.endswith(".pdf") for p in paths)
+    blob,warnings = typst.compile_with_warnings(str(src))
+    assert not warnings, warnings
+    (out/(name+".pdf")).write_bytes(blob)
+    doc = fitz.open(stream=blob, filetype="pdf")
+    content = []
+    for page in doc:
+        text = " ".join(page.get_text().split())
+        assert "\ufffd" not in text and text.endswith(prefix+str(page.number+1))
+        assert not page.get_images(full=True), (name, page.number+1, "raster")
+        assert len(text.split())>40, (name,page.number+1,"check page break")
+        for x0,y0,x1,y1,word,*_ in page.get_text("words"):
+            assert 60 <= x0 < x1 <= page.rect.width-60, (name,page.number+1,word)
+        content.append(text)
+        if re.search(r"(?:Figure|Table) "+prefix+r"\d+:", text):
+            page.get_pixmap(matrix=fitz.Matrix(1.2,1.2)).save(
+                str(out / f"{name}-{page.number+1:02d}.png"))
+    full = " ".join(content)
+    for kind,count in (("Figure",nf),("Table",nt)):
+        labels = re.findall(r"\b"+kind+" "+prefix+r"(\d+):",full)
+        assert labels == list(map(str,range(1,count+1))), (name,kind,labels)
+    if prefix:
+        assert not re.search(r"\bFigure (?:1[5-9]|2[0-8])\b",full)
+        assert "2.92%" in full
+    else:
+        assert "101 of 106" not in full and "2.92%" in full
+        assert "Random spacing" in full and "0.00459" in full
+    if len(doc)!=target:
+        print("REVIEW  Local font or version changed pagination",name,len(doc),target)
+    print("PASS ",name,len(doc),"pages,",nf,"figures,",nt,"tables, zero Typst warnings")
+    doc.close()
+
+
+if __name__ == "__main__":
+    if not __debug__:
+        raise RuntimeError("Enable Python assertions")
+    parser = argparse.ArgumentParser()
+    parser.add_argument("--out", type=Path, required=True)
+    dest = parser.parse_args().out
+    dest.mkdir(parents=True,exist_ok=True)
+    validate_tables()
+    check_figures()
+    compile_proof("manuscript","",5,1,21,dest)
+    compile_proof("supplement","S",28,17,36,dest)
diff --git a/analysis/fig01_plateau.R b/analysis/fig01_plateau.R
index 07c01c4..f0e793e 100644
--- a/analysis/fig01_plateau.R
+++ b/analysis/fig01_plateau.R
@@ -3,7 +3,6 @@
 # descriptive rising/saturating scale fitted to its upper conditional
 # quantile. One full-width panel; the molecular W/S model lives in Fig. 3.
 source("analysis/theme_lewontin.R")
-suppressPackageStartupMessages(library(ggrepel))
 
 d  <- read_fig_data()
 dc <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
@@ -44,39 +43,33 @@ write.table(data.frame(n = nrow(dc), mu = MU, A = A, u_delta = ud,
 
 xl <- 10^seq(log10(min(dc$nc)), log10(max(dc$nc)), length.out = 500)
 curve_d <- data.frame(nc = xl, y = curve(xl))
-lbl <- data.frame(
-  species_short = c("Spea bombifrons", "Electrona antarctica"),
-  nc = c(5.5e5, 8.83e12),
-  pi = c(0.016427, 0.014966),
-  census = c("550,000", "8.83 × 10¹²")
-)
-lbl$value <- sprintf("%.2f%% · %s", 100 * lbl$pi, lbl$census)
-lbl$label <- paste(lbl$species_short, lbl$value, sep = "\n")
-
+# Direct data anchors avoid shifts from the label repulsion algorithm.
+lab <- dc[match(c("Spea bombifrons","Electrona antarctica"), dc$species_short), ]
+stopifnot(nrow(dc)==275, all(is.finite(lab$nc)))
+lab$tx <- c(4e4, 1.3e12)
+lab$ty <- c(.031, .031)
+lab$value <- sprintf("%.2f%%", 100*lab$pi_total)
+lab$tag <- paste0(lab$species_short,"\n",lab$value, "   ·   ",
+                  c("550,000","8.83 × 10¹²"))
 p <- ggplot(dc, aes(nc, pi_total)) +
-  geom_line(data = curve_d, aes(nc, y), colour = "grey15",
-            linewidth = 0.9, inherit.aes = FALSE) +
-  geom_point(aes(colour = clade), size = 1.15, alpha = 0.58, stroke = 0) +
-  geom_text_repel(
-    data = lbl, aes(nc, pi, label = label),
-    nudge_x = c(-0.7, 0.7), nudge_y = 0.002,
-    size = 2.45, lineheight = 0.9, colour = "grey15",
-    segment.colour = "grey35", segment.size = 0.3,
-    min.segment.length = 0, box.padding = 0.45, point.padding = 0.3,
-    max.overlaps = Inf, seed = 42, show.legend = FALSE) +
-  annotate("text", x = 3e9, y = 0.0183,
-           label = "Fitted upper scale ≈ 1.5%", hjust = 0.5,
-           size = 2.5, colour = "grey15") +
-  scale_x_log10(labels = label_log(),
-                expand = expansion(mult = c(0.03, 0.12))) +
-  scale_y_log10(breaks = c(0.001, 0.002, 0.005, 0.01, 0.02),
-                labels = c("0.1%", "0.2%", "0.5%", "1%", "2%")) +
-  clade_scale +
-  coord_cartesian(clip = "off") +
-  labs(x = expression(paste("estimated census size ", italic(N)[c])),
-       y = "core heterozygosity (% of aligned columns)") +
-  theme_lewontin() +
-  theme(legend.position = "bottom", legend.direction = "horizontal")
+  geom_line(data=curve_d, aes(nc,y), linewidth=.82, colour="grey18") +
+  geom_point(aes(colour=clade), size=1.28, alpha=.68, stroke=0) +
+  geom_segment(data=lab,aes(x=tx, y=ty/1.32, xend=nc, yend=pi_total),
+               linewidth=.27,colour="grey30") +
+  geom_point(data=lab,aes(fill=clade), shape=21, size=2.25, stroke=.45,
+             colour="grey15",show.legend=FALSE) +
+  geom_text(data=lab,aes(tx,ty,label=tag),size=2.7,lineheight=.95) +
+  annotate("text", x=3e8, y=.021, label="Fitted upper scale ≈ 1.5%",
+           size=2.75, colour="grey15") +
+  scale_x_log10(breaks=10^seq(2,14,2), labels=label_log(),
+                expand=expansion(mult=c(.025,.065))) +
+  scale_y_log10(breaks=c(1e-5,1e-4,1e-3,.005,.01,.02),
+                labels=c("0.001%","0.01%","0.1%","0.5%","1%","2%"),
+                expand=expansion(mult=c(.04,.055))) +
+  clade_scale + clade_fill +
+  labs(x=expression(paste("Estimated census size ",italic(N)[c])),
+       y="Core heterozygosity (% of aligned columns)") +
+  theme_lewontin(9) + theme(legend.position="bottom")
 
 save_fig(p, "results/vgp500/v1/figs/fig01_plateau.pdf",
          width_mm = 180, height_mm = 105)
diff --git a/analysis/fig03_ceiling_quantile_fit.R b/analysis/fig03_ceiling_quantile_fit.R
index 802319c..40821ef 100644
--- a/analysis/fig03_ceiling_quantile_fit.R
+++ b/analysis/fig03_ceiling_quantile_fit.R
@@ -26,13 +26,13 @@ pA <- ggplot() +
              colour = "#0b6e62", linewidth = 0.55) +
   geom_vline(xintercept = NE_STAR, linetype = "dotted",
              colour = "grey35", linewidth = 0.45) +
-  annotate("text", x = 3.0e4, y = 0.0015, label = "neutral  4Nₑμ",
-           hjust = 0, size = 2.3, colour = "grey35") +
-  annotate("text", x = NE_STAR * 1.18, y = 0.00055,
-           label = "crossover ≈ 1.8 × 10⁵", hjust = 0, size = 2.2,
+  annotate("text", x = 1.7e4, y = 0.0035, label = "Neutral  4Nₑμ",
+           hjust = .5, size = 2.65, colour = "grey35") +
+  annotate("text", x = NE_STAR * 1.19, y = 0.00040,
+           label = "Half-height ≈ 1.8 × 10⁵", hjust = 0, size = 2.55,
            colour = "grey25") +
-  annotate("text", x = 7.5e6, y = BOUND * 1.25,
-           label = "central W/S scale 0.71%", hjust = 1, size = 2.3,
+  annotate("text", x = 7.5e6, y = BOUND * 1.5,
+           label = "central W/S scale 0.71%", hjust = 1, size = 2.55,
            colour = "#0b6e62") +
   scale_x_log10(labels = label_log()) +
   scale_y_log10(breaks = c(1e-4, 1e-3, 1e-2),
@@ -40,7 +40,7 @@ pA <- ggplot() +
   labs(x = expression(paste("effective population size ", italic(N)[e])),
        y = "expected W/S heterozygosity",
        title = "A  Isolated W/S site: limiting regimes") +
-  theme_lewontin()
+  theme_lewontin(9)
 
 ## B: the survey quantity, which remains on the census axis.
 d  <- read_fig_data()
@@ -57,21 +57,22 @@ pB <- ggplot(dc, aes(nc, pi_ch)) +
              linewidth = 0.5) +
   geom_point(data = spea, shape = 21, size = 2.7, stroke = 0.55,
              colour = "grey15", fill = NA) +
-  annotate("text", x = spea$nc, y = spea$pi_ch * 1.38,
-           label = "Spea: 1.27%", hjust = 0.5, size = 2.3) +
-  annotate("text", x = max(dc$nc), y = CEIL_FIT_WS * 1.10,
-           label = "upper fit 1.22%", hjust = 1, size = 2.2) +
-  annotate("text", x = max(dc$nc), y = BOUND * 0.78,
-           label = "central 0.71%", hjust = 1, size = 2.2,
+  annotate("text", x = spea$nc, y = spea$pi_ch * 1.78,
+           label = "Spea: 1.27%", hjust = 0.5, size = 2.55) +
+  annotate("text", x = max(dc$nc), y = CEIL_FIT_WS * 1.65,
+           label = "upper fit 1.22%", hjust = 1, size = 2.55) +
+  annotate("text", x = max(dc$nc), y = BOUND * 0.45,
+           label = "central 0.71%", hjust = 1, size = 2.55,
            colour = "#0b6e62") +
-  scale_x_log10(labels = label_log()) +
-  scale_y_log10(breaks = c(0.0005, 0.001, 0.002, 0.005, 0.01, 0.02),
-                labels = c("0.05%", "0.1%", "0.2%", "0.5%", "1%", "2%")) +
+  scale_x_log10(breaks=10^seq(2,12,2),labels=label_log()) +
+  scale_y_log10(breaks=c(1e-5,1e-4,1e-3,.005,.01,.02),
+                labels=c("0.001%","0.01%","0.1%","0.5%","1%","2%"),
+                expand=expansion(mult=c(.055,.08))) +
   clade_scale +
   labs(x = expression(paste("estimated census size ", italic(N)[c])),
        y = "GC-changing mismatches / aligned core column",
        title = "B  Measured GC-changing component: census-size axis") +
-  theme_lewontin() +
+  theme_lewontin(9) +
   theme(legend.position = "bottom", legend.direction = "horizontal")
 
 fig <- pA / pB + plot_layout(heights = c(1, 1.08))
diff --git a/analysis/fig03_mass.R b/analysis/fig03_mass.R
index 9f1d9f6..05ca635 100644
--- a/analysis/fig03_mass.R
+++ b/analysis/fig03_mass.R
@@ -1,7 +1,7 @@
 #!/usr/bin/env Rscript
 # Fig 3 -- body mass as a census proxy: three panels that make the proxy explicit.
 # A: pi vs adult body mass (the axis the survey is often read on)
-# B: body mass vs actual census size (what "inverse proxy" means, measured)
+# B: body mass vs estimated census size (what "inverse proxy" means, measured)
 # C: body mass vs derived coalescent Ne (the axis the theory would prefer)
 source("analysis/theme_lewontin.R")
 
@@ -10,13 +10,13 @@ dm <- subset(d, has_mass & !is.na(mass_g) & mass_g > 0)
 dc <- subset(dm, has_census & !is.na(pi_total) & pi_total > 0)
 L  <- 0.0165
 
-pc <- cor.test(log10(dc$mass_g), log10(dc$nc), method = "spearman")
-pn <- cor.test(log10(dm$mass_g), log10(dm$Ne_gc), method = "spearman")
+pc <- cor.test(log10(dc$mass_g), log10(dc$nc), method = "spearman", exact=FALSE)
+pn <- cor.test(log10(dm$mass_g), log10(dm$Ne_gc), method = "spearman", exact=FALSE)
 
 pa <- ggplot(dm, aes(mass_g, pi_total)) +
   geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.45) +
   geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0) +
-  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(0,9,3),labels=label_log()) + scale_y_log10(labels=label_log(),breaks=10^seq(-6,14,2)) +
   clade_scale +
   labs(x = "adult body mass (g)", y = expression(paste("core heterozygosity ", pi)),
        title = "A  Diversity vs body mass",) +
@@ -25,19 +25,19 @@ pa <- ggplot(dm, aes(mass_g, pi_total)) +
 pb <- ggplot(dc, aes(mass_g, nc)) +
   geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0,
              show.legend = FALSE) +
-  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(0,9,3),labels=label_log()) + scale_y_log10(labels=label_log(),breaks=10^seq(-6,14,2)) +
   clade_scale +
-  labs(x = "adult body mass (g)", y = expression(paste("actual census size ", italic(N)[c])),
+  labs(x = "adult body mass (g)", y = expression(paste("estimated census size ", italic(N)[c])),
        title = "B  Mass vs census size",) +
   theme_lewontin()
 
 pcn <- ggplot(subset(dm, !is.na(Ne_gc)), aes(mass_g, Ne_gc)) +
   geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0,
              show.legend = FALSE) +
-  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(0,9,3),labels=label_log()) + scale_y_log10(labels=label_log(),breaks=10^seq(-6,14,2)) +
   clade_scale +
   labs(x = "adult body mass (g)", y = expression(paste("derived ", italic(N)[e], " from GC-conserving ", pi)),
-       title = "C  Mass vs derived N\u2091",) +
+       title = "C  Derived effective size",) +
   theme_lewontin()
 
 fig <- (pa | pb | pcn) + plot_layout(guides = "collect") &
diff --git a/analysis/fig04_remaining.R b/analysis/fig04_remaining.R
index 3a61e2f..d188122 100644
--- a/analysis/fig04_remaining.R
+++ b/analysis/fig04_remaining.R
@@ -18,26 +18,26 @@ dc$rank <- seq_len(nrow(dc))
 p4a <- ggplot(dc, aes(rank, pi_total / L)) +
   geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.45) +
   geom_point(aes(colour = clade), size = 1.1, alpha = 0.7, stroke = 0) +
-  annotate("text", x = nrow(dc) * 0.55, y = 1.12, label = "the limit  L",
+  annotate("text", x = nrow(dc) * 0.55, y = 1.49, label = "Core reference L",
            size = 2.3, colour = "grey30") +
   scale_y_log10(labels = label_log()) +
   clade_scale +
   labs(x = "species rank (closest to the plateau first)",
        y = expression(paste("realised fraction of ", L)),
-       title = "A  Every species sits below the plateau",) +
+       title = "A  Screened census sample",) +
   theme_lewontin()
 
-cc <- cor.test(dc$nc, dc$deficit, method = "spearman")
+cc <- cor.test(dc$nc, dc$deficit, method = "spearman", exact=FALSE)
 p4b <- ggplot(dc, aes(nc, deficit)) +
   geom_point(aes(colour = clade), size = 1.1, alpha = 0.65, stroke = 0,
              show.legend = FALSE) +
   geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
               linewidth = 0.6) +
-  scale_x_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(2,14,2),labels = label_log()) +
   clade_scale +
-  labs(x = expression(paste("actual census size ", italic(N)[c])),
+  labs(x = expression(paste("estimated census size ", italic(N)[c])),
        y = expression(paste("deficit  ", -log[10](pi / L))),
-       title = "B  The distance below is structured",) +
+       title = "B  Distance from the reference",) +
   theme_lewontin()
 
 f4 <- (p4a | p4b) + plot_layout(guides = "collect") &
@@ -58,12 +58,12 @@ p5a <- ggplot(dm, aes(nc, f_fringe)) +
             inherit.aes = FALSE) +
   geom_point(data = med, aes(nc, f_fringe), colour = "black", size = 1.8,
              inherit.aes = FALSE) +
-  scale_x_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(2,14,2),labels = label_log()) +
   scale_y_continuous(labels = percent_format(accuracy = 1)) +
   clade_scale +
-  labs(x = expression(paste("actual census size ", italic(N)[c])),
+  labs(x = expression(paste("estimated census size ", italic(N)[c])),
        y = "fast fringe as a fraction of aligned sequence",
-       title = "A  The fringe shrinks as census grows",) +
+       title = "A  Fringe fraction by census size",) +
   theme_lewontin()
 
 cmp <- rbind(
@@ -76,12 +76,13 @@ cmp$comp <- factor(cmp$comp, levels = c("core", "fringe", "junk"))
 p5b <- ggplot(cmp, aes(comp, pi)) +
   geom_line(aes(group = species, colour = clade), alpha = 0.30,
             linewidth = 0.22, key_glyph = "point", show.legend = FALSE) +
+  scale_x_discrete(labels=c("Core","Fringe","High divergence")) +
   geom_boxplot(outlier.size = 0.4, width = 0.55, fill = NA,
                colour = "grey15", linewidth = 0.4, show.legend = FALSE) +
   clade_scale +
   scale_y_log10(labels = label_log()) +
   labs(x = NULL, y = expression(paste("heterozygosity ", pi, " within the compartment")),
-       title = "B  The same species, measured three ways",) +
+       title = "B  Matched compartments",) +
   theme_lewontin()
 
 f5 <- (p5a | p5b) + plot_layout(guides = "collect") &
@@ -90,24 +91,22 @@ save_fig(f5, "results/vgp500/v1/figs/fig05_two_speed.pdf", width_mm = 180, heigh
 
 ## =================== Fig 6: Ne against Nc ===============================
 dn <- subset(d, has_census & !is.na(Ne_gc) & Ne_gc > 0)
-rr <- cor.test(log10(dn$nc), log10(dn$Ne_gc), method = "spearman")
+rr <- cor.test(log10(dn$nc), log10(dn$Ne_gc), method = "spearman", exact=FALSE)
 ord <- which(dn$species_short %in% c("Electrona antarctica"))
 
 p6 <- ggplot(dn, aes(nc, Ne_gc)) +
   geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.45,
               colour = "grey40") +
-  annotate("text", x = 1e8, y = 1e8 * 30, label = "Nₑ = Nc",
-           size = 2.3, colour = "grey35", angle = 34) +
   geom_point(aes(colour = clade), size = 1.15, alpha = 0.68, stroke = 0) +
-  geom_text(data = dn[ord, ], aes(label = species_short), size = 2.1,
-            hjust = 1.10, colour = "grey15", show.legend = FALSE) +
-  scale_x_log10(labels = label_log(), expand = expansion(mult = c(0.03, 0.22))) +
-  scale_y_log10(labels = label_log()) +
+  geom_text(data = dn[ord, ], aes(label = species_short), size = 2.55,
+            hjust = 1.06, vjust = -0.9, colour = "grey15", show.legend = FALSE) +
+  scale_x_log10(breaks=10^seq(2,14,2),labels = label_log(), expand = expansion(mult = c(0.03, 0.22))) +
+  scale_y_log10(labels = label_log(), expand=expansion(mult=c(.055,.19))) +
   clade_scale +
   coord_cartesian(clip = "on") +
-  labs(x = expression(paste("actual census size ", italic(N)[c])),
+  labs(x = expression(paste("estimated census size ", italic(N)[c])),
        y = expression(paste("derived coalescent ", italic(N)[e])),
-       title = "The compression, on the derived axis",) +
+       title = "Effective size inferred from GC-conserving diversity",) +
   theme_lewontin() + theme(legend.position = "bottom", legend.direction = "horizontal")
 save_fig(p6, "results/vgp500/v1/figs/fig06_ne_vs_nc.pdf", width_mm = 180, height_mm = 100)
 
@@ -116,6 +115,15 @@ dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "",
                  stringsAsFactors = FALSE)
 ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t",
                  quote = "", fill = TRUE)
+# Apply the same eligibility filter before choosing the canonical row
+# as in pairwise_asym_pgls.R. All 326 retained query keys match distinct tips.
+ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",quote="")
+ds <- ds[ds$species!="?",]
+keys <- vapply(ds$species,function(x) {
+  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
+  paste(w[1],w[2],sep="_")
+}, "")
+dv <- dv[!is.na(ds$class[match(dv$key,keys)]),]
 dv$asym <- suppressWarnings(as.numeric(dv$asym_noncpg))
 dv$Ne_q <- ne$Ne_gc[match(dv$key, ne$key)]
 dv$Ne_o <- ne$Ne_gc[match(dv$out_key, ne$key)]
@@ -125,11 +133,13 @@ dv$dNe <- log10(dv$Ne_q) - log10(dv$Ne_o)
 dv$pid <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"), dv$key, dv$out_key)
 dv <- dv[order(dv$pid, dv$key), ]
 dv <- dv[!duplicated(dv$pid), ]
+ph <- read.delim("results/vgp500/v1/swdef_audit/pairwise_asym_pgls.tsv")
+n_contrasts <- subset(ph,version=="pgls_1row" & clade=="pooled")$n
+stopifnot(nrow(dv)==326,nrow(dv)==n_contrasts+1,!anyDuplicated(dv$key))
 binom <- function(s) tolower(paste(strsplit(trimws(s), " +")[[1]][1:2], collapse = " "))
 cmap  <- setNames(as.character(d$clade), vapply(d$species, binom, ""))
 dv$clade <- factor(unname(cmap[vapply(dv$species, binom, "")]), levels = CLADE_ORDER)
 dv$clade[is.na(dv$clade)] <- "Other"
-dv <- dv[dv$clade != "Other" | !is.na(dv$clade), ]
 lmfit <- lm(asym ~ dNe, data = dv)
 ss <- summary(lmfit)
 
@@ -142,7 +152,7 @@ p7 <- ggplot(dv, aes(dNe, asym)) +
   clade_scale +
   labs(x = expression(paste("difference in log", ""[10], " ", italic(N)[e], " (query - outgroup)")),
        y = "pairwise GC asymmetry (non-CpG)",
-       title = "Conversion intensity tracks the coalescent axis",) +
+       title = "Pairwise GC asymmetry and relative effective size",) +
   theme_lewontin() + theme(legend.position = "bottom", legend.direction = "horizontal")
 save_fig(p7, "results/vgp500/v1/figs/fig07_conversion.pdf", width_mm = 180, height_mm = 95)
 
diff --git a/analysis/fig05_exposure.R b/analysis/fig05_exposure.R
index f14f3b0..8740618 100644
--- a/analysis/fig05_exposure.R
+++ b/analysis/fig05_exposure.R
@@ -1,12 +1,12 @@
 #!/usr/bin/env Rscript
 # Fig 5 -- potential tract-mediated directional exposure of individual
 # alleles. Sign-response histograms, mean squared exposure, opposition to
-# the single-site direction, and tract-length sensitivity.
+# the single-site direction, and neighboring GC reinforcement.
 source("analysis/theme_lewontin.R")
 suppressPackageStartupMessages({library(dplyr)})
 
 args <- commandArgs(trailingOnly = TRUE)
-dir <- if (length(args)) args[1] else "results/vgp500/v1/phase2_pilot/final"
+dir <- if (length(args)) args[1] else "results/vgp500/v1/phase2_pilot/hap125"
 entries <- read.delim(file.path(dir, "phase2_entries.tsv"),
                       stringsAsFactors = FALSE)
 hist_sign <- read.delim(file.path(dir, "phase2_sign_hist.tsv"),
@@ -73,33 +73,34 @@ pa_dat <- rbind(pa_gc, pa_ws)
 pa_dat$class <- factor(pa_dat$class, levels = c("GC-conserving", "GC-changing"))
 pa <- ggplot(pa_dat, aes((bin + .5) / 20, mid, colour = factor(null),
                          fill = factor(null))) +
-  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .12, colour = NA) +
-  geom_line(linewidth = .65) +
+  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .10, colour = NA) +
+  geom_line(aes(linetype=factor(null)),linewidth=.56) +
+  scale_linetype_manual(values=c("0"="solid","1"="22"),guide="none") +
   facet_wrap(~class, scales = "free_y") +
-  scale_colour_manual(values = c("0" = "#162C3C", "1" = "grey55"),
+  scale_colour_manual(values = c("0" = "#145176", "1" = "#A45432"),
                       labels = c("observed", "local permutation")) +
-  scale_fill_manual(values = c("0" = "#162C3C", "1" = "grey55"),
+  scale_fill_manual(values = c("0" = "#145176", "1" = "#A45432"),
                     labels = c("observed", "local permutation")) +
   scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
   labs(x = expression(paste("per-site directional exposure  ", abs(B[i]))),
-       y = "fraction of sites", title = "A  Directional exposure") +
-  theme_lewontin() +
-  theme(legend.position = "bottom", strip.background = element_blank())
+       y = "fraction of sites", title = "A  Absolute exposure") +
+  theme_lewontin(8.6) +
+  theme(legend.position = "bottom", strip.background = element_blank(), plot.title=element_text(face="bold"))
 
-## B: W/S mean squared exposure against total core heterozygosity, with
+## B: Mean squared exposure against core W/S heterozygosity, with
 ## the local sign-permutation reference.
 pb <- ggplot(b_dat, aes(pi_total, sign_meanB2)) +
   geom_segment(aes(xend = pi_total, yend = null_sign_meanB2),
                colour = "grey80", linewidth = .25) +
-  geom_point(aes(y = null_sign_meanB2), colour = "grey65", size = .8,
+  geom_point(aes(y = null_sign_meanB2), colour = "#A45432", size = 1.1,
              alpha = .65, stroke = 0) +
-  geom_point(colour = CLADE_COL[["Fish"]], size = 1.1, alpha = .8, stroke = 0) +
+  geom_point(colour = "#145176", size = 1.05, alpha = .8, stroke = 0) +
   facet_wrap(~class, scales = "free_y", ncol = 1) +
-  scale_x_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^c(-6,-4,-2),labels=label_log()) +
   labs(x = "core GC-changing heterozygosity", y = expression(mean(B[i]^2)),
-       title = "B  Exposure against heterozygosity and local null") +
-  theme_lewontin() +
-  theme(strip.background = element_blank())
+       title = "B  Mean squared exposure") +
+  theme_lewontin(8.6) +
+  theme(strip.background = element_blank(), plot.title=element_text(face="bold"))
 
 ## C: the fraction of W/S variants whose local W allele sits on the
 ## GC-richer tract under the sign and linear responses.
@@ -121,17 +122,17 @@ ws_long$response <- factor(ws_long$response, levels = c("sign", "linear"))
 pc <- ggplot(ws_long, aes(pi_total, pct, colour = series)) +
   geom_point(size = .85, alpha = .55, stroke = 0) +
   facet_wrap(~response, scales = "free_y") +
-  scale_x_log10(labels = label_log()) +
-  scale_colour_manual(values = c(observed = "#162C3C",
-                                 `local permutation` = "grey60"),
+  scale_x_log10(breaks=10^c(-6,-4,-2),labels=label_log()) +
+  scale_colour_manual(values = c(observed = "#145176",
+                                 `local permutation` = "#A45432"),
                       guide = "none") +
   labs(x = "core GC-changing heterozygosity",
-       y = "W allele on the GC-richer tract (%)",
-       title = "C  Opposition to the single-site direction") +
-  theme_lewontin() +
-  theme(strip.background = element_blank())
+       y = "W/S sites with reversal (%)",
+       title = "C  Predicted reversals") +
+  theme_lewontin(8.6) +
+  theme(strip.background = element_blank(), plot.title=element_text(face="bold"))
 
-## D: exact run-local linear response under the four tract-length models.
+## S28: exact run-local linear response under the four tract-length models.
 lin <- entries[entries$cat %in% c(0,1,2), ]
 lin <- lin %>% group_by(species, model) %>%
   summarise(pi_total = first(pi_total),
@@ -144,28 +145,36 @@ lin$model <- factor(lin$model,
                     levels = c("short_only","mean_only","long_shift","human_2comp"),
                     labels = c("short only", "mean-matched", "2% long", "human mixture"))
 d_dat <- lin[lin$model != "human mixture", ]
-leg <- data.frame(
-  model = factor(c("short only", "mean-matched", "2% long"),
-                 levels = levels(lin$model)),
-  x = max(d_dat$pi_total, na.rm = TRUE),
-  y = max(d_dat$ratio, na.rm = TRUE) * c(.98, .88, .78)
-)
-pd <- ggplot(d_dat, aes(pi_total, ratio, colour = model)) +
-  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey45") +
-  geom_point(size = 1.0, alpha = .65, stroke = 0) +
-  geom_text(data = leg, aes(x = x, y = y, label = model),
-            hjust = 1, size = 2.1, show.legend = FALSE) +
-  scale_x_log10(labels = label_log()) +
-  scale_colour_manual(values = c("short only" = "#3288BD",
-                                 "mean-matched" = "#66C2A5",
-                                 "2% long" = "#D53E4F"),
-                      guide = "none") +
-  labs(x = "core GC-changing heterozygosity",
-       y = expression(paste("mean squared linear exposure / human mixture")),
-       title = "D  Tract-length sensitivity") +
-  theme_lewontin()
+# Keep the original tract-model comparison in the supplement.
+
+old <- ggplot(d_dat,aes(pi_total,ratio,colour=model)) +
+  geom_hline(yintercept=1,linetype="dotted") +
+  geom_point(size=1.35,alpha=.72,stroke=0) +
+  scale_x_log10(labels=label_log()) +
+  scale_colour_manual(values=c("short only"="#3288BD","mean-matched"="#23856A","2% long"="#B34236")) +
+  labs(x="Core GC-changing heterozygosity", y="Mean square relative to human model") +
+  theme_lewontin(10) + theme(legend.position="bottom")
+save_fig(old,"results/vgp500/v1/figs/figS_exposure_length.pdf",width_mm=180,height_mm=88)
 
+# Each point is an entry, not a focal site. Summarise within-entry differences.
+r <- read.delim(file.path(dirname(dir),"reinforcement","reinforcement_entries.tsv"))
+r <- subset(r,assembly_class=="haplotype_labelled" & model=="human_2comp")
+r$eligibility <- factor(r$eligibility, levels=c("all","complete"),
+                        labels=c("All callable","Complete sites"))
+stopifnot(all(table(r$eligibility)==125), !anyDuplicated(r[c("species","eligibility")]))
+s <- r %>% group_by(eligibility) %>% summarise(
+  mid=median(delta), q1=quantile(delta,.25), q3=quantile(delta,.75),
+  tag=sprintf("%d/%d positive",sum(delta>0),n()),.groups="drop")
+pd <- ggplot(r,aes(eligibility,delta)) +
+  geom_hline(yintercept=0,linetype="dashed",colour="grey40",linewidth=.36) +
+  geom_point(position=position_jitter(width=.22,height=0,seed=8),
+             colour="#145176",size=.88,alpha=.52,stroke=0) +
+  geom_linerange(data=s,aes(y=mid,ymin=q1,ymax=q3),colour="grey12",linewidth=.9) +
+  geom_point(data=s,aes(y=mid),shape=21,size=2.2,colour="grey12",fill="white",stroke=.5) +
+  geom_text(data=s,aes(y=.058,label=tag),size=2.48) +
+  labs(x=NULL,y="Excess (weighted GC bases)",title="D  Neighboring GC reinforcement") +
+  theme_lewontin(8.6) + theme(plot.title=element_text(face="bold"))
 fig <- (pa | pb) / (pc | pd)
 save_fig(fig, "results/vgp500/v1/figs/fig05_exposure.pdf",
-         width_mm = 180, height_mm = 150)
+         width_mm = 180, height_mm = 154)
 cat("wrote fig05_exposure\n")
diff --git a/analysis/fig18_tract_opportunity.R b/analysis/fig18_tract_opportunity.R
index 28ee8ad..7c0afd5 100644
--- a/analysis/fig18_tract_opportunity.R
+++ b/analysis/fig18_tract_opportunity.R
@@ -1,5 +1,5 @@
 #!/usr/bin/env Rscript
-# Fig 4 -- how often a tract covering a GC-conserving heterozygote also
+# Supplementary Fig. S21 -- how often a tract covering a GC-conserving heterozygote also
 # reaches a GC-changing mismatch. A: observed opportunity against the
 # like-for-like random-spacing reference; B: the core distribution.
 source("analysis/theme_lewontin.R")
@@ -13,11 +13,14 @@ random_opportunity <- function(rho, model) {
   f <- model$f; m <- model$m; EL <- sum(f * m)
   w <- f * m / EL; lq <- log1p(-1 / m)
   vapply(rho, function(r) {
-    z <- lq / (r - lq)
-    1 - sum(w * z^2)
+    z <- r / (r - lq)
+    sum(w * (2*z - z^2))
   }, 0)
 }
 q <- q[is.finite(q$core_human_2comp), ]
+# Union of left and right within a component, then mix by length.
+pred <- random_opportunity(q$pi_ch_core,tract_models$human_2comp)
+stopifnot(length(pred)==514, max(abs(pred-q$core_random_human_2comp)) < 1e-9)
 med <- median(q$core_human_2comp)
 ref_med <- median(q$core_random_human_2comp)
 
@@ -30,10 +33,10 @@ pa <- ggplot(q, aes(pi_ch_core, core_human_2comp)) +
   geom_point(aes(colour = clade), size = 1.05, alpha = 0.68, stroke = 0) +
   annotate("text", x = max(curve$pi_ch_core), y = 0.055,
            label = "homogeneous random-spacing reference", hjust = 1,
-           size = 2.2, colour = "grey20") +
+           size = 2.55, colour = "grey20") +
   annotate("text", x = min(curve$pi_ch_core) * 1.15, y = 0.93,
            label = sprintf("observed median %.3f", med), hjust = 0,
-           size = 2.3) +
+           size = 2.55) +
   scale_x_log10(labels = label_log()) +
   scale_y_continuous(limits = c(0, 1)) +
   clade_scale +
@@ -51,10 +54,11 @@ pb <- ggplot(q, aes(core_human_2comp)) +
              colour = "#3288BD") +
   annotate("text", x = med + 0.02, y = Inf,
            label = sprintf("observed median %.3f", med),
-           hjust = 0, vjust = 1.5, size = 2.2) +
+           hjust = 0, vjust = 1.5, size = 2.55) +
   annotate("text", x = ref_med - 0.02, y = Inf,
            label = sprintf("random median %.3f", ref_med),
-           hjust = 1, vjust = 1.5, size = 2.2, colour = "#3288BD") +
+           hjust = 1, vjust = 1.5, size = 2.55, colour = "#3288BD") +
+  scale_y_continuous(expand=expansion(mult=c(0,.15))) +
   scale_x_continuous(expand = c(0, 0)) +
   coord_cartesian(xlim = c(0, 1)) +
   labs(x = "core tract-sharing opportunity",
diff --git a/analysis/fig4_phase.R b/analysis/fig4_phase.R
index 6bc4b13..6d7538b 100644
--- a/analysis/fig4_phase.R
+++ b/analysis/fig4_phase.R
@@ -26,21 +26,24 @@ curves <- data.frame(
 
 panel <- function(y, title) {
   ggplot(z, aes(pi_ch_core, .data[[y]])) +
-    geom_line(data = curves, aes(pi_ch_core, .data[[y]]),
+    geom_line(data = curves, aes(pi_ch_core, .data[[y]], linetype="Random spacing"),
               linewidth = 0.55, colour = ink) +
     geom_point(aes(colour = clade), alpha = 0.72, size = 1.18, stroke = 0) +
     clade_scale +
+    scale_linetype_manual(values=c("Random spacing"="solid"), name=NULL) +
+    guides(colour=guide_legend(nrow=1,order=1),
+           linetype=guide_legend(order=2,keywidth=unit(9,"mm"))) +
     scale_y_continuous(limits = c(0, .85), breaks = (0:4) / 5,
                        labels = label_percent(accuracy = 1),
                        expand = c(.01, 0)) +
     scale_x_log10(breaks = 10^(-6:-2), labels = label_log()) +
     labs(title = title,
          x = expression(paste("core GC-changing heterozygosity ", pi[ch])),
-         y = "P(configuration | focal A/T or C/G site covered)") +
-    theme_lewontin(8.2) +
+         y = "Probability given focal-site coverage") +
+    theme_lewontin(9) +
     theme(plot.title = element_text(face = "bold", colour = ink, size = 9.1),
           legend.position = "bottom",
-          axis.title.y = element_text(margin = margin(r = 4)),
+          legend.box="horizontal", axis.title.y = element_text(margin = margin(r = 4)),
           axis.title.x = element_text(margin = margin(t = 4)))
 }
 
diff --git a/analysis/figS_reinforcement.R b/analysis/figS_reinforcement.R
index 91bec39..62506fb 100644
--- a/analysis/figS_reinforcement.R
+++ b/analysis/figS_reinforcement.R
@@ -4,7 +4,7 @@
 # response. Assembly-class distributions, heterozygosity trend,
 # tract-model sensitivity and complete-site eligibility.
 source("analysis/theme_lewontin.R")
-suppressPackageStartupMessages({library(dplyr); library(tidyr)})
+suppressPackageStartupMessages({library(dplyr)})
 
 dir <- "results/vgp500/v1/phase2_pilot/reinforcement"
 e <- read.delim(file.path(dir, "reinforcement_entries.tsv"),
@@ -13,9 +13,9 @@ s <- read.delim(file.path(dir, "reinforcement_summary.tsv"),
                 stringsAsFactors = FALSE)
 cls_levels <- c("haplotype_labelled", "pseudohaplotype", "other")
 cls_labels <- c("haplotype-labelled", "pseudohaplotype", "other")
-cls_cols <- c("haplotype-labelled" = "#3288BD",
-              "pseudohaplotype" = "#66C2A5",
-              "other" = "#D53E4F")
+cls_cols <- c("haplotype-labelled" = "#246A9C",
+              "pseudohaplotype" = "#147860",
+              "other" = "#BD4632")
 e$assembly_class <- factor(e$assembly_class, levels = cls_levels,
                            labels = cls_labels)
 s$assembly_class <- factor(s$assembly_class, levels = cls_levels,
@@ -30,25 +30,27 @@ pa <- ggplot(h, aes(delta, colour = assembly_class,
   geom_vline(xintercept = 0, linetype = "dotted", colour = "grey45") +
   geom_density(alpha = .14, linewidth = .6) +
   geom_text(data = counts, aes(x = Inf, y = Inf, label = label),
-            hjust = 1.08, vjust = 1.5, size = 2.2, show.legend = FALSE) +
-  facet_wrap(~assembly_class, scales = "free") +
+            hjust = 1.08, vjust = 1.5, size = 2.6, show.legend = FALSE) +
+  facet_wrap(~assembly_class, scales = "free_y") +
+  scale_x_continuous(breaks=seq(0,.08,.02),labels=label_number(accuracy=.01)) +
+  scale_y_continuous(expand=expansion(mult=c(0,.28))) +
   scale_colour_manual(values = cls_cols, guide = "none") +
   scale_fill_manual(values = cls_cols, guide = "none") +
   labs(x = "reinforcement contrast (weighted GC bases)",
        y = "density", title = "A  Paired reinforcement contrasts") +
-  theme_lewontin() +
+  theme_lewontin(9) +
   theme(strip.background = element_blank())
 
 hb <- h %>% filter(is.finite(pi_ch_core))
 pb <- ggplot(hb, aes(pi_ch_core, delta, colour = assembly_class)) +
   geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
   geom_point(size = .7, alpha = .45, stroke = 0) +
-  facet_wrap(~assembly_class, scales = "free_x") +
-  scale_x_log10(labels = label_log()) +
+  facet_wrap(~assembly_class) +
+  scale_x_log10(breaks=10^seq(-6,-2,2),labels = label_log()) +
   scale_colour_manual(values = cls_cols, guide = "none") +
   labs(x = "core GC-changing heterozygosity", y = "reinforcement contrast",
        title = "B  Reinforcement against heterozygosity") +
-  theme_lewontin() +
+  theme_lewontin(9) +
   theme(strip.background = element_blank())
 
 model_lab <- c(human_2comp = "human mixture", short_only = "short only",
@@ -65,28 +67,33 @@ pc <- ggplot(sc, aes(model, median_delta, colour = assembly_class,
                       labels = cls_labels, name = NULL) +
   labs(x = NULL, y = "median paired contrast",
        title = "C  Tract-length-model sensitivity") +
-  theme_lewontin() +
+  theme_lewontin(9) +
   theme(axis.text.x = element_text(angle = 25, hjust = 1),
         legend.position = "bottom")
 
-wide <- e %>% filter(model == "human_2comp") %>%
-  select(assembly_class, species, eligibility, delta) %>%
-  pivot_wider(names_from = eligibility, values_from = delta)
+keys <- c("assembly_class","species","delta")
+wide <- merge(h[keys],subset(e, model=="human_2comp" & eligibility=="complete")[keys],
+              by=keys[1:2],suffixes=c(".all",".complete"))
+stopifnot(nrow(h)==nrow(wide),!anyDuplicated(wide[keys[1:2]]))
+wide$all <- wide$delta.all
+wide$complete <- wide$delta.complete
+lim <- range(c(wide$all,wide$complete),finite=TRUE)
 pd <- ggplot(wide, aes(all, complete, colour = assembly_class)) +
   geom_abline(slope = 1, intercept = 0, linetype = "dotted",
               colour = "grey45") +
   geom_hline(yintercept = 0, linetype = "dotted", colour = "grey70") +
   geom_vline(xintercept = 0, linetype = "dotted", colour = "grey70") +
   geom_point(size = .75, alpha = .45, stroke = 0) +
-  facet_wrap(~assembly_class) +
+  coord_fixed(xlim=lim,ylim=lim) +
   scale_colour_manual(values = cls_cols, guide = "none") +
   labs(x = "all callable sites",
        y = "matched complete sites",
        title = "D  Complete-site sensitivity") +
-  theme_lewontin() +
+  theme_lewontin(9) +
   theme(strip.background = element_blank())
 
-fig <- (pa | pb) / (pc | pd)
+fig <- (pa / pb / (pc | pd)) + plot_layout(heights=c(1,1,1.3),guides="collect") &
+  theme(legend.position="bottom",plot.title=element_text(face="bold"))
 save_fig(fig, "results/vgp500/v1/figs/figS_reinforcement.pdf",
-         width_mm = 180, height_mm = 150)
+         width_mm = 180, height_mm = 200)
 cat("wrote figS_reinforcement\n")
diff --git a/analysis/figS_survey.R b/analysis/figS_survey.R
new file mode 100644
index 0000000..0d97e8a
--- /dev/null
+++ b/analysis/figS_survey.R
@@ -0,0 +1,154 @@
+#!/usr/bin/env Rscript
+# Rebuild S1-S15 from versioned inputs, in repository order.
+source("analysis/theme_lewontin.R")
+root <- "results/vgp500/v1"
+readtab <- function(p) read.delim(p,quote="",comment.char="",na.strings=c("NA","None",""),stringsAsFactors=FALSE)
+gettab <- function(p) readtab(file.path(root,p))
+emit <- function(i,p,h=88) {
+  save_fig(p,file.path(root,sprintf("figs/survey_s%02d.pdf",i)),180,h)
+  message("Rendered S",i)
+}
+th <- theme_lewontin(9.5) + theme(legend.position="bottom",strip.background=element_blank(),
+                                   plot.title=element_text(face="bold"))
+blue <- "#18587F"
+rust <- "#A44B32"
+dot <- geom_point(size=1.65,alpha=.74,stroke=0)
+trend <- geom_smooth(method="lm",formula=y~x,se=FALSE,linewidth=.5,colour="grey18")
+ly <- function() scale_y_log10(labels=c('0.0001%','0.001%','0.01%','0.1%','1%','10%','100%'),breaks=10^seq(-6,0))
+lx <- function() scale_x_log10(labels=label_log(),breaks=10^seq(-4,14,2))
+hy <- "Survey SNV heterozygosity"
+# Retain positive scalar gram values, including scientific notation.
+# Mixed-unit ranges need source verification. Do not guess a multiplier.
+parsemass <- function(v) {
+  x <- suppressWarnings(as.numeric(as.character(v)))
+  x[!is.finite(x) | x<=0] <- NA_real_
+  x
+}
+massset <- function(n) {
+  a <- gettab(paste0(if(n=="primary_swdef") "dataset/" else "", "analysis_dataset_",n,".tsv"))
+  a$mass <- coalesce(parsemass(a$body_mass_g),parsemass(a$myhrvold_body_mass_g))
+  a$group <- factor(case_when(
+    a$class=="Aves" ~ "Birds", a$class=="Mammalia" ~ "Mammals",
+    a$class %in% c("Actinopterygii","Teleostei","Actinopteri","Chondrostei","Holostei",
+                   "Elasmobranchii","Holocephali","Petromyzonti","Myxini","Sarcopterygii") ~ "Fish",
+    a$class %in% c("Reptilia","Squamata","Testudines","Lepidosauria") ~ "Reptiles",
+    a$class %in% c("Amphibia","Batrachia","Lissamphibia") ~ "Amphibians",
+    TRUE ~ "Other"),levels=CLADE_ORDER)
+  subset(a,mass>0 & pi_snv>0)
+}
+m <- massset("primary_swdef")
+bc <- subset(m,is.finite(buffalo_log10Nc))
+buf <- readtab("analysis/data/buffalo/combined_data.tsv")
+b <- subset(buf,is.finite(diversity) & is.finite(pred_log10_N) & diversity>0 & pred_log10_N>0)
+x <- b$pred_log10_N
+y <- log10(b$diversity)
+stopifnot(nrow(m)==418,nrow(bc)==30,nrow(b)==172)
+p <- ggplot(bc,aes(buffalo_log10Nc,log10(pi_snv)))+geom_point(colour=blue)+trend+
+  labs(x="log10 estimated census size",y="log10 SNV heterozygosity",title="A   Paired assemblies (30 entries)")+th
+q <- ggplot(b,aes(pred_log10_N,log10(diversity)))+geom_point(colour=blue,alpha=.65)+trend+
+  labs(x="log10 estimated census size",y="log10 published diversity",title="B   Buffalo compilation (172 taxa)")+th
+emit(1,p|q)
+m$rank <- rank(m$pi_snv,ties.method="first")
+emit(2,ggplot(m,aes(rank,pi_snv,colour=group))+dot+clade_scale+ly()+labs(x="Rank within the mass-annotated sample",y=hy)+th)
+g <- subset(m,group!="Other")
+boxes <- function(d,key) {
+  d$key <- droplevels(factor(key))
+  sizes <- table(d$key)
+  ggplot(d,aes(key,pi_snv))+
+    geom_boxplot(outlier.shape=NA,width=.5,fill="#E4EFF5",linewidth=.42)+
+    geom_point(position=position_jitter(width=.18,height=0,seed=14),colour=blue,alpha=.5,size=1.2,stroke=0)+
+    scale_x_discrete(labels=function(z) sprintf("%s (%s)",z,sizes[z]))+ly()+labs(x=NULL,y=hy)+th
+}
+emit(3,boxes(g,g$group))
+four <- subset(m,group %in% c("Mammals","Birds","Fish","Reptiles"))
+emit(4,ggplot(four,aes(mass,pi_snv))+geom_point(aes(colour=group),size=1.4,alpha=.75,show.legend=FALSE)+
+       trend+clade_scale+lx()+ly()+facet_wrap(~group,nrow=2)+labs(x="Body mass (g)",y=hy)+th,102)
+cats <- c("LC","NT","VU","EN","CR","DD","NE")
+ic <- subset(m,iucn_category %in% cats)
+emit(5,boxes(ic,factor(ic$iucn_category,levels=cats)))
+emit(6,ggplot(m,aes(mass,pi_snv/(4e-8),colour=group))+dot+clade_scale+lx()+
+       scale_y_log10(breaks=10^(3:7),labels=label_log())+labs(x="Body mass (g)",y="Diversity-derived effective size")+th)
+qc <- subset(gettab("pi_per_pair_qc.tsv"),direction_coverage=="both")
+med <- median(qc$direction_discrepancy_snv)
+stopifnot(nrow(qc)==523,round(100*med,2)==2.92)
+emit(7,ggplot(qc,aes(direction_discrepancy_snv))+stat_ecdf(geom="step",colour=blue,linewidth=.64)+
+       geom_vline(xintercept=med,colour=rust,linetype=2)+
+       scale_x_continuous(labels=label_percent(),breaks=c(0,.1,.2,.4,.6,1,1.5,2))+
+       scale_y_continuous(labels=label_percent())+labs(x="Absolute directional difference / pair mean",y="Cumulative fraction of pairs")+th)
+cov <- gettab("base_coverage_per_pair.tsv")
+stopifnot(nrow(cov)==527,round(cor(cov$mean_target_frac,cov$pi_snv_mean,method="spearman"),3)==-.356)
+emit(8,ggplot(cov,aes(mean_target_frac,pi_snv_mean))+geom_point(na.rm=FALSE,colour=blue,alpha=.58,size=1.35)+
+       scale_x_continuous(labels=label_percent())+ly()+labs(x="Mean fraction of target bases covered",y="Pair SNV heterozygosity")+th,78)
+o <- m %>% filter(!is.na(order)) %>% group_by(group,order) %>%
+  summarise(n=n(),mass=median(mass),h=median(pi_snv),.groups="drop") %>% filter(n>=4) %>% arrange(h)
+o$id <- factor(paste0(o$order," (",o$n,")"),levels=paste0(o$order," (",o$n,")"))
+a <- ggplot(o,aes(y=id))+th
+emit(9,(a+geom_point(aes(x=mass),size=2,colour=blue)+lx()+labs(x="Median body mass (g)",y=NULL))|
+       (a+geom_point(aes(x=h),size=2,colour=blue)+scale_x_log10(labels=label_percent(accuracy=.01))+
+          labs(x="Median SNV heterozygosity",y=NULL)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank())),max(108,3.9*nrow(o)+15))
+small <- subset(m,mass<100)
+stopifnot(nrow(small)==153,!any(grepl("^Balaenoptera |^Elephas ",small$species)))
+emit(10,ggplot(small,aes(pi_snv))+geom_histogram(bins=28,fill=blue,colour="white",linewidth=.2)+
+       geom_vline(xintercept=.0165,linetype=2,colour=rust)+scale_x_log10(labels=label_percent(accuracy=.001))+
+       labs(x=hy,y="Entries per log bin")+th)
+# The same processing generation is required for both groups.
+pri <- massset("primary")
+sen <- massset("sensitivity")
+stopifnot(nrow(pri)==418,nrow(sen)==42,sum(pri$pi_snv>.0165)==12,sum(sen$pi_snv>.0165)==16)
+rr <- rbind(data.frame(group="Primary (418)",pri[c("mass","pi_snv")]),
+            data.frame(group="Set aside (42)",sen[c("mass","pi_snv")]))
+emit(11,ggplot(rr,aes(mass,pi_snv,colour=group,shape=group))+dot+geom_hline(yintercept=.0165,linetype=2)+
+       scale_colour_manual(values=c(blue,rust))+lx()+ly()+
+       labs(x="Body mass (g)",y="Whole-alignment SNV heterozygosity")+th)
+dc <- subset(read_fig_data(),has_census)
+z <- 10^seq(log10(min(dc$nc)),log10(max(dc$nc)),length.out=500)
+fit <- gettab("swdef_audit/central_gbgc_fit.tsv")
+f <- subset(fit,subset=="all" & nc_min==1e7)
+u <- subset(fit,subset=="all_free_mu" & nc_min==0)
+stopifnot(nrow(dc)==275,nrow(f)==1,nrow(u)==1,sum(dc$pi_ch>4e-8*dc$nc)==33)
+fr <- data.frame(nc=z,ws=4*f$mu*z/(1+4*f$u_delta*z),neutral=4e-8*z,
+                 total=4*u$mu*z/(1+4*u$u_delta*z))
+core <- ggplot(dc,aes(x=nc))+lx()+ly()+labs(x="Estimated census size")+th
+p <- core+geom_point(aes(y=pi_ch,colour=pi_ch>4e-8*nc),size=1.1,alpha=.8,show.legend=FALSE)+
+  scale_colour_manual(values=c(blue,rust))+geom_line(data=fr,aes(y=neutral),linetype=2)+
+  geom_line(data=fr,aes(y=ws))+coord_cartesian(ylim=c(min(dc$pi_ch),.035))+
+  labs(title="A   Fixed mutation rate",y="GC-changing heterozygosity")
+q <- core+geom_point(aes(y=pi_total),size=1.1,colour=blue,alpha=.8)+
+  geom_line(data=fr,aes(y=total))+labs(title="B   Free mutation rate",y="Total core heterozygosity")
+emit(12,p|q,100)
+sf <- gettab("swdef_audit/central_gbgc_scaling_fit.tsv")
+sf <- sf[match(c("free","fixed_1","measured_slope"),sf$model),]
+ss <- do.call(rbind,lapply(1:3,function(i) data.frame(nc=z,ws=sf$A[i]/(1+(sf$K[i]/z)^sf$b[i]),
+              ne=sf$a[i]*z^sf$b[i],model=sprintf("b = %.3f",sf$b[i]))))
+cols <- scale_colour_manual(values=c("#24725B",blue,rust))
+p <- core+geom_point(aes(y=pi_ch),size=1,colour="grey55")+
+  geom_line(data=ss,aes(y=ws,colour=model),linewidth=.65)+cols+labs(y="GC-changing heterozygosity",title="A   Constrained fits")
+q <- ggplot(ss,aes(nc,ne,colour=model))+geom_line(linewidth=.65)+
+  geom_abline(linetype=2)+lx()+scale_y_log10(breaks=10^seq(0,25,5),labels=label_log())+
+  labs(x="Estimated census size",y="Implied effective size",title="B   Effective sizes implied by each fit")+cols+th
+emit(13,((p|q)+plot_layout(guides="collect")) & theme(legend.position="bottom"),105)
+dd <- dc[order(dc$pi_ch),]
+ed <- rbind(data.frame(x=dd$pi_ch,y=seq_len(nrow(dd))/nrow(dd),key="Equal weights"),
+            data.frame(x=dd$pi_ch,y=cumsum(log10(dd$nc))/sum(log10(dd$nc)),key="Log census weights"))
+cuts <- 10^(4:8)
+ee <- data.frame(cut=cuts,rate=sapply(cuts,function(k) mean(dd$pi_ch[dd$nc>=k]>.0071)))
+stopifnot(sum(dd$pi_ch>.0071)==23)
+p <- ggplot(ed,aes(x,y,colour=key))+geom_step(linewidth=.62)+geom_vline(xintercept=.0071,linetype=2)+
+  scale_x_log10(labels=label_percent(accuracy=.001))+scale_y_continuous(labels=label_percent())+cols+
+  labs(x="GC-changing heterozygosity",y="Cumulative share",title="A   Position of the central scale")+th
+q <- ggplot(ee,aes(cut,rate))+geom_col(fill=blue,width=.61)+scale_x_log10(breaks=cuts,labels=label_log())+
+  scale_y_continuous(labels=label_percent())+labs(x="Minimum estimated census size",y="Fraction above 0.71%",title="B   Nested census subsets")+th
+emit(14,p|q,100)
+sat <- function(par,v) par[1]+par[2]*v-log10(1+10^(par[2]*(v-par[3])))
+res <- optim(c(-4,.12,9),function(par) sum((y-sat(par,x))^2),method="L-BFGS-B",
+             lower=c(-12,0,2),upper=c(2,2,16))
+v <- seq(min(x),max(x),length.out=300)
+ml <- subset(b,is.finite(map_length))
+mr <- data.frame(x=resid(lm(map_length~pred_log10_N,ml)),y=resid(lm(log10(diversity)~pred_log10_N,ml)))
+stopifnot(res$convergence==0,round(res$par[2],2)==.16,nrow(mr)==39,round(cor(mr$x,mr$y),2)==-.22)
+p <- ggplot(data.frame(x,y),aes(x,y))+geom_point(size=1.2,colour=blue,alpha=.69)+trend+
+  geom_line(data=data.frame(x=v,y=sat(res$par,v)),linetype=2,colour=rust,linewidth=.75)+
+  labs(x="log10 estimated census size",y="log10 published diversity",title="A   Two fits to 172 taxa")+th
+q <- ggplot(mr,aes(x,y))+geom_point(size=1.65,colour=blue)+trend+
+  labs(x="Map length residual",y="log10 diversity residual",title="B   Map length subset (39 taxa)")+th
+emit(15,p|q,98)
diff --git a/analysis/fig_s_single_site_diagnostics.R b/analysis/fig_s_single_site_diagnostics.R
index a7f5321..782a276 100644
--- a/analysis/fig_s_single_site_diagnostics.R
+++ b/analysis/fig_s_single_site_diagnostics.R
@@ -62,7 +62,8 @@ pc <- ggplot(tau_tab, aes(tau, ceiling_ws)) +
   scale_y_log10(labels = label_log()) +
   labs(x = "conditional quantile", y = "fitted W/S scale",
        title = "C  Upper-quantile sweep") +
-  theme_lewontin()
+  theme_lewontin() +
+  theme(axis.text.x=element_text(angle=50,hjust=1))
 
 d <- read_fig_data(); dc <- subset(d, has_census)
 w <- log10(dc$nc); w <- w / sum(w); o <- order(dc$pi_ch)
diff --git a/analysis/fig_s_upper_edge.R b/analysis/fig_s_upper_edge.R
index 51e6e81..dfe5890 100644
--- a/analysis/fig_s_upper_edge.R
+++ b/analysis/fig_s_upper_edge.R
@@ -12,19 +12,16 @@ bins <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/half_decade_b
                    sep = "\t", stringsAsFactors = FALSE)
 bins <- bins[bins$sample == "screened_core_strict_above_1e4", ]
 bins$nc <- 10^bins$x; bins$pi_max <- 10^bins$mx
-bins$lab_y <- bins$pi_max * ifelse(seq_len(nrow(bins)) %% 2 == 0, 1.42, 1.15)
+bins$lab_y <- max(dc$pi_total) * ifelse(seq_len(nrow(bins)) %% 2 == 0, 2.8, 1.6)
 pa <- ggplot(dc, aes(nc, pi_total)) +
   geom_point(colour = "grey75", size = 0.7, alpha = 0.5, stroke = 0) +
   geom_point(data = bins, aes(nc, pi_max), shape = 23, size = 2,
              fill = "grey15", colour = "white", stroke = 0.25) +
   geom_text(data = bins, aes(nc, lab_y, label = n), vjust = 0,
-            size = 1.9, colour = "grey25") +
+            size = 2.3, colour = "grey25") +
   geom_hline(yintercept = 0.0165, linetype = "dashed", linewidth = 0.4,
              colour = "grey35") +
-  annotate("text", x = min(dc$nc), y = 0.0175,
-           label = "legacy maximum + margin", hjust = 0, size = 2.0,
-           colour = "grey25") +
-  scale_x_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(2,14,2),labels = label_log()) +
   scale_y_log10(labels = label_log()) +
   labs(x = expression(paste("estimated census size ", italic(N)[c])),
        y = "core heterozygosity", title = "A  Eligible half-decade maxima") +
@@ -33,38 +30,30 @@ pa <- ggplot(dc, aes(nc, pi_total)) +
 qs_all <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/quantile_slopes.tsv",
                      sep = "\t", stringsAsFactors = FALSE)
 qs <- qs_all[qs_all$sample %in% c("all", "screened"), ]
-qs$pct <- 100 * qs$quantile
+qs$pct <- match(qs$quantile,c(.5,.9,.95,.975,.99))
+stopifnot(!anyNA(qs$pct))
 loo <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/leave_one_out_q99.tsv",
                   sep = "\t", stringsAsFactors = FALSE)
 loo_range <- range(loo$slope)
 high_y <- qs_all$slope[qs_all$sample == "Nc>=1e7" &
                          abs(qs_all$quantile - 0.99) < 1e-8]
 stopifnot(length(high_y) == 1)
-lab_b <- data.frame(pct = 50, y = c(0.135, 0.125),
-                    txt = c("all census", "screened"))
 pb <- ggplot(qs, aes(pct, slope, linetype = sample)) +
   geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
   geom_line(colour = "grey20", linewidth = 0.55) +
   geom_point(size = 1.5, colour = "grey20") +
-  geom_errorbar(data = data.frame(pct = 99,
+  geom_errorbar(data = data.frame(pct = 5,
                                   ymin = loo_range[1], ymax = loo_range[2]),
                 aes(x = pct, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
                 width = 0.35, colour = "grey20", linewidth = 0.45) +
-  annotate("point", x = 99, y = high_y, size = 1.9, shape = 17) +
-  geom_text(data = lab_b, aes(pct, y, label = txt), inherit.aes = FALSE,
-            hjust = 0, size = 2.1, colour = "grey20") +
-  annotate("text", x = 98.7, y = 0.052, label = "leave-one-out sensitivity",
-           hjust = 1, size = 1.9, colour = "grey35") +
-  annotate("text", x = 98.7, y = 0.104,
-           label = ">= 1e7: q99", hjust = 1, size = 2.0) +
-  scale_x_continuous(breaks = c(50, 90, 95, 97.5, 99),
-                     labels = c("50%", "90%", "95%", "97.5%", "99%"),
-                     limits = c(47, 101)) +
+  annotate("point", x = 5, y = high_y, size = 1.9, shape = 17) +
+  scale_x_continuous(breaks=1:5,labels=c("50%","90%","95%","97.5%","99%"),
+                     limits=c(.65,5.4)) +
   scale_y_continuous(limits = c(-0.005, 0.15), breaks = seq(0, 0.15, 0.025)) +
   labs(x = "conditional quantile", y = "free log–log slope",
        title = "B  Slopes without an imposed asymptote") +
   theme_lewontin() +
-  theme(axis.text.x = element_text(angle = 25, hjust = 1))
+  theme(legend.position="bottom")
 
 fit <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/alignment_height_fits.tsv",
                   sep = "\t", stringsAsFactors = FALSE)
@@ -84,9 +73,10 @@ pc <- ggplot(long, aes(dataset, value, group = quantity)) +
   geom_line(colour = "grey60", linewidth = 0.4) +
   geom_point(aes(shape = quantity), size = 2) +
   geom_text(aes(label = sprintf("%.3f%%", 100 * value)),
-            vjust = -0.9, size = 1.85) +
+            vjust = -1.15, size = 2.15) +
   facet_wrap(~stratum, scales = "free_y") +
-  scale_y_log10(breaks = scales::breaks_log(n = 4),
+  scale_x_discrete(expand=expansion(add=.9)) +
+  scale_y_log10(expand=expansion(mult=c(.13,.26)), breaks = scales::breaks_log(n = 3),
                 labels = function(x) sprintf("%.2g%%", 100 * x)) +
   scale_shape_manual(values = c("fitted scale" = 16, "observed maximum" = 17)) +
   labs(x = NULL, y = "heterozygosity", title = "C  Same 274 species, two alignments") +
@@ -105,7 +95,7 @@ pd <- ggplot(thr, aes(cutoff, slope, colour = sample, linetype = quantile,
   geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
   geom_line(linewidth = 0.5) +
   geom_point(size = 1.1) +
-  scale_x_log10(labels = label_log()) +
+  scale_x_log10(breaks=10^seq(2,14,2),labels = label_log()) +
   scale_colour_manual(values = c(all = "grey20", screened = "#0b6e62")) +
   labs(x = expression(paste("census threshold ", italic(N)[c] >= x)),
        y = "free log–log slope", title = "D  Census-threshold sensitivity") +
diff --git a/analysis/vgp500_figures.py b/analysis/vgp500_figures.py
index be645d1..d00293d 100644
--- a/analysis/vgp500_figures.py
+++ b/analysis/vgp500_figures.py
@@ -36,7 +36,7 @@ def normalize_class(c: str) -> str:
     return "Other"
 
 def parse_mass(v):
-    m = re.match(r"^([\d.]+)(?:-([\d.]+))?", (v or "").strip())
+    m = re.match(r"^([\d.]+(?:[eE][+-]?\d+)?)(?:-([\d.]+(?:[eE][+-]?\d+)?))?", (v or "").strip())
     if not m: return None
     lo = float(m.group(1)); hi = float(m.group(2)) if m.group(2) else lo
     return (lo + hi) / 2
diff --git a/analysis/vgp500_p1.py b/analysis/vgp500_p1.py
index 69b7d8e..15fdfb3 100644
--- a/analysis/vgp500_p1.py
+++ b/analysis/vgp500_p1.py
@@ -41,7 +41,7 @@ from scipy import stats
 DATA_DIR = Path("/moosefs/erikg/vgp/pri_alt/results")
 OUT_DIR = Path("/moosefs/erikg/lewontin-paradox/results/vgp500/v1")
 
-MASS_RE = re.compile(r"^([\d.]+)(?:-([\d.]+))?")
+MASS_RE = re.compile(r"^([\d.]+(?:[eE][+-]?\d+)?)(?:-([\d.]+(?:[eE][+-]?\d+)?))?")
 
 
 def parse_mass(value: str) -> float | None:
diff --git a/cover-letter.md b/cover-letter.md
index e163fe6..6b5d30d 100644
--- a/cover-letter.md
+++ b/cover-letter.md
@@ -2,52 +2,34 @@
 
 Dear Editors,
 
-We are pleased to submit “Lewontin’s Plateau” for consideration as a
-research article in *Proceedings of the Royal Society B*.
-
-The plains spadefoot toad and the Antarctic lanternfish differ roughly
-sixteen-millionfold in estimated census size, yet their aligned-core
-heterozygosities are about 1.64% and 1.50%. Our survey of 275 vertebrate
-taxa with census estimates shows why this pair is informative: typical
-heterozygosity rises with census size, while the highest observed values
-change much less. We call the upper edge Lewontin’s Plateau and separate
-it from the distribution of diversity below it. This framing turns a
-long-standing argument about apparent constancy into a measurable
-question about the upper edge.
-
-We then propose a physical route to such an edge. During noncrossover
-repair, a GC-richer donor segment may support more persistent pairing
-with newly synthesized DNA after synthesis begins. Resistance to
-disruption could favor transmission of a contiguous haplotype.
-Single-site GC-biased gene conversion is the analytically tractable
-limit of that tract-level process. For an isolated GC-changing polymorphism,
-mutation opposing biased transmission bounds expected heterozygosity at
-stationarity. Across the genome, observed variant spacing and a human
-noncrossover tract-length distribution give a median 0.21 probability
-that a tract covering a GC-conserving site also reaches a GC-changing
-difference on each side, against 0.09 under random spacing. A signed
-per-allele analysis finds a minority of W/S variants whose local A/T
-allele is on the GC-richer tract, opposing the single-site direction,
-but their frequency is not elevated above a conditional local-phase
-null that preserves the focal genotype and regional GC structure.
-A complementary calculation finds a small excess of neighboring GC
-alleles reinforcing the focal S allele (median paired excess 0.0088
-weighted GC bases; 112/125 haplotype-labelled entries), distinct from
-the frequency of reversals. These are geometric and phase exposures,
-not measurements of transmission. We specify the phase- and background-controlled
-transmission observation that would test the proposed source of bias.
-The algebra is machine-checked in Lean 4 with its assumptions explicit;
-the stationary-mean argument and the open extension to total diversity
-are identified separately.
-
-The paper therefore provides a phenomenon, a physical hypothesis, a
-calculation whose limits are explicit, and a genome-wide measurement of
-where the proposed coupling could act. All analysis code, the
-formalization and per-species result tables are archived at
-github.com/livingcodeslab/lewontin-paradox with SHA-256 provenance. We
-believe the combination of comparative genomics, recombination
-mechanism and explicit proof boundaries fits the scope of
-*Proceedings of the Royal Society B*.
+Please consider “Lewontin’s Plateau” for *Proceedings of the Royal Society B*.
+
+The plains spadefoot toad and Antarctic lanternfish differ roughly
+sixteen-millionfold in estimated census size. Their aligned-core
+heterozygosities are 1.64% and 1.50%. Across 275 vertebrate taxa,
+typical heterozygosity rises with census size. An exploratory analysis
+suggests a much shallower upper edge. We report its sensitivity to
+individual taxa and the positive slope of the survey's binned 90th
+percentile. The original prediction of a flat high-census segment
+remains unconfirmed.
+
+We ask whether recombination could generate such a limit. Once DNA
+synthesis begins during noncrossover repair, a GC-richer donor might
+support longer-lived pairing and thereby favor linked alleles. An
+isolated-site calculation shows how mutation and biased transmission
+can bound expected heterozygosity at a GC-changing polymorphism.
+
+Paired assemblies let us examine which variants would share a tract.
+Under a human tract-length model, the median probability of spanning
+GC-changing differences on both sides of a GC-conserving variant was
+0.213 across 514 entries, compared with 0.088 under random spacing.
+Neighboring GC alleles showed modest excess reinforcement in 112 of
+125 haplotype-labelled entries. Reversals of the single-site prediction
+showed no consistent enrichment.
+
+These measurements characterize local haplotypes. We specify a
+transmission comparison that could test the proposed mechanism and
+explain what remains to be established for a limit on total diversity.
 
 Sincerely,
 
diff --git a/manuscript.typ b/manuscript.typ
index 0ef1c0b..3b2b5c9 100644
--- a/manuscript.typ
+++ b/manuscript.typ
@@ -40,27 +40,26 @@
 #v(0.6em)
 
 #block(inset: (x: 0.6em, y: 0.4em), stroke: (left: 1.5pt + luma(40)))[
-  *Abstract.* Census estimates for the plains spadefoot toad and
-  Antarctic lanternfish differ by over seven orders of magnitude, yet
-  both have about 1.5% heterozygosity in their aligned cores. Across
-  275 vertebrate taxa with census estimates, typical heterozygosity
-  rises while the upper edge changes much less. We call this pattern
-  Lewontin's Plateau. We propose that meiotic recombination could
-  generate a limit on diversity: a GC-rich donor segment may support
-  persistent pairing with newly synthesized DNA, favoring transmission
-  of a contiguous haplotype. Single-site GC-biased gene conversion is
-  its tractable limit; for an isolated polymorphism, mutation
-  replenishes the alleles that biased transmission removes. Can an
-  allele with no GC advantage of its own acquire a transmission bias
-  from its surrounding sequence? Using observed heterozygote spacing
-  and a human noncrossover tract distribution, we estimate that a
-  modeled tract covering a GC-conserving site reaches a GC-changing
-  difference on each side with median probability 0.21 across 514
-  survey entries, compared with 0.09 under homogeneous random spacing.
-  A minority of W/S variants have their local A/T allele on the
-  GC-richer tract, but their frequency is not elevated above a
-  conditional local-phase null. Whether repeated biased transmission
-  reduces total diversity enough to explain the plateau remains open.
+  *Abstract.* The plains spadefoot toad and Antarctic lanternfish differ
+  roughly sixteen-millionfold in estimated census size, yet both have
+  about 1.5% heterozygosity in their aligned cores. Across 275 vertebrate
+  taxa, typical heterozygosity rises with census size. Among 256 taxa
+  with at least 10,000 estimated individuals, exploratory log–log slopes
+  fell from 0.117 at the median to 0.003 at the 99th percentile, with
+  the latter sensitive to individual taxa. We call this shallow upper
+  edge Lewontin's Plateau. Could recombination impose a diversity limit?
+  During noncrossover repair, a GC-richer donor might sustain pairing
+  with newly synthesized DNA for longer, favoring transmission of linked
+  alleles. At an isolated GC-changing site, mutation opposing biased
+  transmission bounds expected heterozygosity at stationarity. Under a
+  human tract-length model, a tract covering a GC-conserving variant
+  reached GC-changing differences on both sides with median probability
+  0.213 across 514 survey entries, versus 0.088 under random spacing.
+  In 112 of 125 haplotype-labelled entries, neighboring GC alleles
+  showed a small excess on the focal GC allele's haplotype relative to
+  randomized phase. We found no consistent excess of cases in which
+  the local A or T allele occupied the GC-richer tract. Whether this organization affects transmission enough to
+  limit total diversity remains open.
 ]
 
 #text(size: 9pt, fill: luma(90))[Keywords: Lewontin's paradox of variation; nucleotide diversity; GC-biased gene conversion; effective population size; census size; vertebrate genomes; population genomics]
@@ -71,7 +70,7 @@ The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
 lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
 in estimated census size, yet both have about 1.5% heterozygosity in the
 aligned core of their genomes. Each value measures differences between
-the two phased assemblies of one individual. Their contrast poses the
+paired assemblies of one individual. Their contrast poses the
 question carried through this paper: how can typical diversity keep
 rising with population size when its highest observed values change so
 little?
@@ -80,9 +79,8 @@ The familiar neutral benchmark at low mutation-scaled diversity is
 $E[pi] approx 4 N_e mu$. It concerns effective population size, whereas
 the survey measures census size, $N_c$. Lewontin's question therefore
 contains two distinct objects: the height of the upper edge and the
-distribution of species below that height. We call the observed upper
-edge *Lewontin's Plateau*. It is not a claim that typical diversity is
-constant.
+distribution of species below that height. We call the shallow upper edge *Lewontin's Plateau*. We ask whether
+it reflects a limit approached as effective population size grows.
 
 Linked selection, reproductive skew, population structure and weak
 genetic draft can reduce $N_e$ below $N_c$ and lower diversity, with
@@ -103,14 +101,13 @@ the fate of a repair intermediate depends on that surrounding sequence,
 the two alleles may have different probabilities of transmission. We
 use paired vertebrate assemblies to ask how often nearby differences
 could participate in the same repair event and what additional
-information their phase would provide. Genotype positions suffice for
-spacing; local phase assigns neighboring GC alleles to the same or
-opposite paths. This is a local comparative-pangenomic question, not a
-requirement for a whole-genome graph or telomere-to-telomere
-completeness. The present resource is mostly one pair per entry, not a
-population pangenome for each species. The central question is whether
-an allele with no GC advantage of its own can acquire a transmission
-bias from the sequence surrounding it.
+information their phase would provide. Positions tell us how often variants can share a tract.
+Paired assemblies add the information that matters for transmission:
+which variants lie together on each homolog. This is the contribution
+of comparative pangenomics here. Even a single assembly pair per taxon
+can reveal the local configurations available to repair, although it
+cannot measure their frequencies in a population.
+
 
 = The empirical plateau
 
@@ -129,7 +126,7 @@ measurement.
   placement: top,
   image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
   caption: [Lewontin's Plateau. Points show core heterozygosity estimated
-  from phased assemblies of individual vertebrates, plotted against
+  from paired assemblies of individual vertebrates, plotted against
   estimated census size. A spadefoot toad and an Antarctic lanternfish
   lie near the same upper edge despite a difference of more than seven
   orders of magnitude in census size. The curve illustrates a candidate
@@ -140,33 +137,38 @@ measurement.
   of the transition.],
 ) <fig_pi_vs_nc>
 
-The descriptive curve in @fig_pi_vs_nc is
+The dark curve in @fig_pi_vs_nc illustrates a possible limit,
 $H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$, with $mu = 10^(-8)$ and
 $A = 0.01497$ estimated by a 99th-percentile fit weighted by
 $log_(10) N_c$ (Methods). It is not a strict bound or a calibrated
 prediction interval. Thirty-nine of 275 observations lie above it,
 including all 19 below $N_c = 10^4$ and none of the 109 at or above
 $10^7$. At _Spea_ it gives 0.89%, against the observed 1.64%; its
-half-height is at $N_c approx 374,000$. The descriptive $10^4$ scale in
-the binned analysis is a different quantity.
+half-height is at $N_c approx 374,000$. The $10^4$ cutoff used below defines a sample for
+comparing slopes. Outside the census sample, _Coilia mystus_ (1.954%)
+and _Nannobrachium achirus_ (1.757%) both exceed the fitted scale.
+The numerical height therefore depends on which taxa can be placed
+on the census axis.
 
 Typical diversity nevertheless continues to rise. The phylogenetic
-regression of core heterozygosity on $log N_c$ has slope $+0.217$
+regression of log core heterozygosity on $log N_c$ has slope $+0.217$
 ($p = 1.8 times 10^(-25)$, $n = 275$; Table 1). We then allowed the slope
 to vary across the distribution without imposing a plateau. Among the
 256 observations with $N_c >= 10^4$, the equal-weight log–log slope
 declines from $0.117$ at the median to $0.054$ at the 90th percentile
 and $0.003$ at the 99th. Omitting either _Spea bombifrons_ or
-_Tachyglossus aculeatus_ raises the last estimate to $0.043$. The pattern
-supports a much shallower upper edge, with limited precision about its
-exact slope; these exploratory regressions do not include phylogenetic
-covariance.
+_Tachyglossus aculeatus_ raises the last estimate to $0.043$. Among the 109 entries with $N_c >= 10^7$, the median and
+99th-percentile slopes are 0.104 and 0.095. Only about one observation
+lies in the top 1% of a sample that size. The upper edge looks shallow
+across the broader range, but its slope depends on a few entries and
+on the census range. These exploratory fits omit phylogenetic covariance.
+
 
 #figure(
   table(
     columns: (auto, auto, auto, auto),
     align: center,
-    table.header([*group*], [*n*], [*PGLS slope*], [*p*]),
+    table.header([*group*], [*n*], [*log–log slope*], [*p*]),
     [all vertebrates ($log N_c$)], [275], [$+0.217$], [$1.8 times 10^(-25)$],
     [all vertebrates (log mass)], [411], [$-0.164$], [$3.6 times 10^(-4)$],
     [birds ($log N_c$)], [118], [$+0.119$], [$5.7 times 10^(-11)$],
@@ -176,18 +178,17 @@ covariance.
     [ray-finned fishes ($log N_c$)], [31], [$+0.0829$], [$3.3 times 10^(-3)$],
     [ray-finned fishes (log mass)], [122], [$-0.0394$], [$0.177$],
   ),
-  caption: [Independent-contrasts regressions of core within-individual
-  heterozygosity on census size and body mass, on the official VGP Phase
-  1 tree. Vertebrate rows exclude non-vertebrate entries; ray-finned
+  caption: [Separate regressions of phylogenetic independent contrasts
+  in log core heterozygosity on contrasts in log census size or log body
+  mass, through the origin on the VGP Phase 1 tree. Vertebrate rows exclude non-vertebrate entries; ray-finned
   excludes elasmobranchs, chimaeras and jawless fishes.
   `analysis/pgls_census_core.R`.],
 ) <tab_pgls>
 
-The original pre-registered whole-alignment 90th-percentile test rose
-significantly ($+0.065$ per decade, $p = 0.006$). The core maximum
-analysis was exploratory. A rising quantile can remain below a slowly
-changing limit; a conditional quantile and an endpoint are different
-statistical objects.
+Our original plan predicted a flat high-census segment. A subsequent
+test of the survey's binned 90th percentile gave a positive slope
+($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
+exploratory. A rising quantile can approach a limit from below.
 
 A process that limits diversity can leave the initial rise intact. What
 could bring mutation and the loss of variation into balance at a level
@@ -211,7 +212,7 @@ tetrads support repeated invasion in both outcome classes (Ahuja et al.
 2021). The inherited tract is the surviving record of this potentially
 more complicated molecular history.
 
-== Sequence determines the lifetime of the interactions
+== Sequence can affect the lifetime of repair intermediates
 
 The sequence dependence of these interactions is experimentally
 accessible. The lifetime of short Rad51 recognition intermediates
@@ -233,30 +234,21 @@ relevant physical object.
 
 == The persistence hypothesis
 
-We hypothesize that the sequence dependence of recombination
-intermediate stability contributes to GC-biased gene conversion. Once an
-invading strand has begun synthesis, a GC-rich donor may support more
-persistent pairing between the newly synthesized strand and its
-template. Greater resistance to disruption could allow additional
-synthesis and increase the probability that donor-derived sequence
-survives subsequent repair. Under this mechanism, the transmission
-advantage arises from the physical properties of a contiguous sequence
-and can extend to variants of any nucleotide class carried within it.
-
-An individual SNP reports one coordinate of this larger event. A
-GC-conserving allele can travel with a favored tract. Even an allele
-that locally decreases GC can be favored when its haplotype has
-properties that favor transmission. Reversing its phase relative to
-those haplotypes reverses the predicted passenger advantage
-(@fig_repair). We write W for A or T and S for G or C, and call the
-observable preference GC-biased gene conversion (gBGC). The dashed line
-in panel B is a qualitative prediction
-for persistence at a fixed elapsed time after synthesis begins, with
-other determinants matched; it is neither a measurement nor a fitted
-function.
+What could give a GC-richer donor a transmission advantage? Once
+synthesis begins, the newly copied strand may remain paired longer
+with a GC-richer template. If that extra time allows further synthesis
+and more of the copied DNA survives repair, neighboring alleles can
+travel together. A variant that leaves GC content unchanged could
+then benefit from the sequence around it.
+
+Write W for A or T and S for G or C. GC-biased gene conversion
+(gBGC) describes preferential transmission of S at W/S differences.
+The persistence hypothesis predicts a further effect. Even an allele
+that decreases GC locally can travel with a favored tract. Changing its
+phase can change the predicted direction of transmission (@fig_repair).
+
 
 #figure(
-  placement: top,
   image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
   caption: [A physical hypothesis for tract-level GC-biased transmission.
   _A:_ resected-end invasion, synthesis, D-loop disassembly and
@@ -356,8 +348,8 @@ marker from a complete meiosis (Methods).
 If $f$ is the W-allele frequency, fixed rates give the mean update
 $ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
       - 2 u delta E[f(1-f)]. $
-At stationarity of the mean, with zero-mean sampling noise conditional
-on $f$,
+At stationarity of the mean, for $u delta > 0$ and zero-mean sampling
+noise conditional on $f$,
 $ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
       \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
 This is a bound on expected heterozygosity at a W/S site, not on every
@@ -379,7 +371,7 @@ diversity, remain to be established.
 
 Three scales summarize the comparison. The central human-parameter scale
 is 0.71%, the W/S upper-quantile fit is 1.22%, and the largest observed
-legacy W/S component is 1.27% (Spea). The fit is about 1.7 times the
+W/S component in the census sample is 1.27% (_Spea_). The fit is about 1.7 times the
 central scale. It falls inside the wider sensitivity interval
 0.4–1.8%, but outside the 0.635–0.812% interval obtained from the
 separate conversion and bias point estimates. That quantitative
@@ -396,7 +388,7 @@ of 275 species and is not itself an empirical bound
   parameter sensitivity range. _B:_ measured GC-changing mismatches per
   aligned core column against census size, not effective size. The dashed
   and dotted lines are the central 0.71% scale and the 1.22%
-  upper-quantile fit; Spea is the largest legacy W/S observation. With
+  upper-quantile fit. _Spea_ has the largest W/S value in this sample. With
   mutation and conversion rates expressed per aligned base, averaging
   $2f(1-f)$ over columns gives the surveyed mismatch density. The
   GC-changing share of observed diversity is not a site-density
@@ -436,9 +428,8 @@ once. For distances $a$ and $b$,
 $q_"any" = K(a) + K(b) - K(a+b)$, where
 $K(d) = E[(L-d)_+] \/ E[L]$ is the probability that a tract covering the
 focal site also reaches distance $d$. Under the human tract-length
-mixture, the median opportunity is 0.490 across 514 core survey
-entries, against 0.240 for the like-for-like homogeneous-random-spacing
-reference. In the 191 screened census-bearing entries the medians are
+mixture (@fig_tract_opportunity), the median opportunity is 0.490 across 514 core survey
+entries, against 0.240 for the reference with homogeneous random spacing. In the 191 screened census-bearing entries the medians are
 0.471 and 0.242.
 
 Two GC-changing differences can reinforce one another if their GC
@@ -455,10 +446,9 @@ entry-specific random reference. This is a lower bound on modeled
 multiple-W/S configurations because multiple differences on one side
 are missed, and it is a model-based estimate from binned distances.
 
-The two leading species also have frequent two-sided opportunities:
-0.277 for _Spea_ and 0.335 for _Electrona_, against entry-specific
-random references of 0.176 and 0.164. Their census contrast does not
-remove the local opportunity.
+The modeled probability of reaching both flanks was 0.277 in _Spea_
+and 0.335 in _Electrona_. Random spacing at the same densities gave
+0.176 and 0.164, respectively.
 
 #figure(
   placement: top,
@@ -470,8 +460,9 @@ remove the local opportunity.
   difference on each side; medians are 0.213 and 0.088. Each point is
   one of 514 core survey entries, including non-vertebrates and one
   unresolved entry; they are not 514 independently sampled vertebrate
-  species. Curves use each entry's core W/S mismatch density and the
-  human tract-length mixture. These are modeled co-coverage
+  species. Points use observed spacing. The dark curve in each panel gives
+  the homogeneous random-spacing prediction at the density on the
+  horizontal axis. Both use the same human tract-length mixture. These are modeled co-coverage
   probabilities, not transmission probabilities or estimates of lost
   diversity.],
 ) <fig_tract_opportunity>
@@ -493,149 +484,110 @@ correlation, so much of this trend is geometric. These are censored,
 model-based window fractions, not fractions of the genome under
 selection.
 
-== Directional exposure of individual alleles
-
-A nonzero $|D|$ says that a tract has a GC contrast; it does not say
-which allele benefits. For each heterozygous variant $i$, we therefore
-orient the contrast to one focal allele and estimate
-$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$. For an A/T or C/G
-variant the absolute value is independent of the chosen allele. For a
-W/S variant we orient to the local W allele, so $B_i > 0$ means that W sits on the GC-richer
-tract and the tract-level direction opposes the single-site direction.
-We also calculate the linear response
-$B_i^"lin" = sum_j s_(i j) K(|x_i-x_j|)$ and a bounded response
-$B_i^"sat" = D_i \/ (1+|D_i|)$ (Methods).
-
-The expanded local-exposure analysis covers 125 explicitly
-haplotype-labelled assembly pairs: 15 maternal/paternal and 110
-haplotype 1/2 entries. Pseudohaplotype and other assembly classes are
-not in this estimate; in particular, neither flagship species is in
-these 125 entries. Across the entries, the median per-entry mean
-absolute signed exposure for GC-conserving variants is 0.22. Their
-median mean-squared signed exposure is 0.1004, against 0.1000 under the
-conditional local null. That null preserves W/S positions, regional GC
-counts, variant density and the focal W/S genotype while permuting
-neighboring phase. Observed and null correlations with W/S density are
-nearly identical ($rho = 0.870$ and $0.859$), so most of this exposure
-is geometric. GC-conserving linear exposure is slightly higher than the
-null (median 0.846 versus 0.834; Supplementary Tables).
-
-The W/S response is not directional enrichment. The median sign
-mean square is 0.748, against 0.747 under the conditional null, and
-the linear mean square is 2.069, against 2.014. The W-on-GC-richer
-fraction is 2.30% against 2.27% for the sign response and 7.41% against
-7.34% for the linear response. Only 51 and 44 of the 125 entries have
-a positive point-estimate contrast. Direction-concordant intervals are
-negative more often than positive for both responses (Supplementary
-Tables). Mean-square contrasts are response-dependent, so this is not
-evidence for a GC transmission advantage.
-
-Both flagship species are in the separate pseudohaplotype sensitivity.
-Their W/S opposition fractions are slightly below their conditional
-nulls: sign opposition is 4.05% against 4.23% for _Spea_ and 3.17%
-against 3.27% for _Electrona_; their complete W/S fractions are 19.8%
-and 11.9%. The class-stratified sensitivity gives the same qualitative
-answer for 302 pseudohaplotype and 100 other pairs: median opposition
-fractions are at or below their conditional nulls, and
-direction-concordant intervals are negative more often than positive.
-One pseudohaplotype pair and five other-class pairs contribute no
-callable phase blocks. Assembly classes are not pooled.
-
-A complementary question is whether the sequence around a W/S variant
-reinforces the GC allele's local advantage even when it does not
-reverse it. Because $K(0)=1$, the focal W allele contributes $-1$ to
-its own linear response. Removing that contribution and orienting to
-the S-bearing homolog gives
-$R_i^"obs" = -1-B_i^"lin"$, with a matched null
-$R_i^"null" = -1-(B_i^"lin")^"null"$. Under the human tract model, the
-median paired excess $R_i^"obs"-R_i^"null"$ is positive in 112 of 125
-haplotype-labelled entries, 279 of 301 pseudohaplotypes and 82 of 91
-other-class entries. The median excess is 0.0088 weighted GC bases per
-focal site in the haplotype-labelled class, and 0.0046 under the
-matched complete-site restriction, where 113 entries are positive.
-The excess is positive under all four tract-length models in 107 of
-125 entries. Direction-concordant block-bootstrap intervals are
-positive in 101 of 106 haplotype-labelled entries, 255 of 266
-pseudohaplotypes and 79 of 86 other-class entries. This exploratory
-reinforcement is a property of local haplotype organization, distinct
-from reversal; shared ancestry, clustered mutation, regional GC
-structure and assembly errors remain alternative explanations.
+== Which allele shares the GC-richer tract?
+
+We compared two haplotypes over tracts containing a focal variant $i$.
+Write $D_i$ for the GC count on the focal allele's haplotype minus the
+count on the other haplotype. The sign response
+$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$
+measures how consistently the focal allele lies on the GC-richer
+tract. The linear response $B_i^"lin"$ instead measures the expected
+difference in GC counts within the callable run. Both describe sequence
+configurations. Transmission would have to be measured in repair products.
+
+We used 125 haplotype-labelled pairs (15 maternal/paternal and 110
+haplotype 1/2). Within each entry we compared observed phase with a
+local permutation that preserves variant positions, regional GC counts
+and the focal genotype. We report medians across entries
+(@fig_exposure). For GC-conserving variants, either allele can serve
+as the focal allele because swapping the orientation leaves $|B_i|$
+unchanged. The median entry mean of $|B_i|$ was 0.222. The mean square
+was 0.1004 versus 0.0999 under permutation. Both tracked local W/S
+density similarly (Spearman $rho = 0.870$ and $0.859$). Much of the
+modeled exposure therefore arises from the spacing of nearby differences.
+
+*Reversal.* At W/S sites we orient the contrast to W. A positive
+response favors W under the corresponding tract rule, opposing the
+single-site prediction. The median fraction with a positive sign
+response was 2.30% versus 2.27% under permutation. For the linear
+response it was 7.41% versus 7.34%. Only 51 and 44 of 125 entries,
+respectively, exceeded their own null. The two responses also use
+different sites. The sign calculation retained a median 53% of W/S
+sites after requiring sufficient complete tracts. The linear calculation
+used all callable W/S sites.
+
+*Reinforcement.* Do neighbors tend to add to the GC advantage of S?
+The focal W contributes exactly $-1$ to the linear response. Removing
+it and orienting to S gives $R_i = -1-B_i^"lin"$. We averaged the
+observed minus permuted $R_i$ over W/S sites within each entry. This
+excess was positive in 112 of 125 entries. The median was 0.00884
+weighted GC bases per focal site (interquartile range 0.00305--0.01739).
+In 107 entries the excess was positive under all four tract models.
+Of the 125 pairs, 101 had 95% genomic-block bootstrap intervals
+entirely above zero in every available alignment direction. Five had
+intervals entirely below zero and 19 were unresolved.
+
+The excess was larger where fewer sites passed the complete-tract
+criterion ($rho = -0.560$). Restricting both sides of the comparison to
+those sites reduced the median to 0.00459, with 113 of 125 entries
+positive. The positive direction persists even as the median nearly halves. Shared ancestry,
+clustered mutation, regional GC structure and assembly error could
+also generate this pattern.
+
+In separate sensitivity analyses the excess was positive for 279 of
+301 pseudohaplotype entries and 82 of 91 other entries. Both _Spea_
+and _Electrona_ are pseudohaplotypes. Their sign reversal fractions
+were slightly below their own nulls (4.05% versus 4.23% and 3.17%
+versus 3.27%), with only 19.8% and 11.9% of W/S sites retained.
 
 #figure(
-  placement: top,
   image("results/vgp500/v1/figs/fig05_exposure.pdf", width: 100%),
-  caption: [Potential tract-mediated directional exposure of individual
-  alleles. _A:_ distributions of per-site $|B_i|$ estimates for
-  GC-conserving and GC-changing variants, with the local sign-permutation
-  reference; bands are interquartile ranges across entries. _B:_ mean
-  squared signed exposure against core W/S density, with the local
-  permutation reference in grey. _C:_ the fraction of W/S variants whose
-  local A/T allele is on the GC-richer tract, for sign and linear
-  responses; this is the subset opposing the single-site direction.
-  The sign calculation uses sampled-tract-complete sites; the linear
-  calculation uses all callable core positions. The conditional null is
-  not systematically exceeded.
-  _D:_ sensitivity of the run-local linear response to the tract-length
-  model, relative to the human mixture. Each point is one tract-model
-  ratio for one of the 125 haplotype-labelled entries. Exposure is not a
-  transmission measurement.],
+  caption: [Local phase and modeled tract exposure in 125 haplotype-labelled
+  pairs under the human tract mixture. _A–C:_ blue shows observed phase,
+  rust the local permutation. _A:_ median fraction of eligible sites per
+  $|B_i|$ bin and interquartile range across entries. _B:_ mean squared
+  sign response by entry. _C:_ fractions of W/S variants with a positive
+  W-oriented response. Each facet has its own vertical scale. _D:_ each
+  point is an entry's mean excess reinforcement of S over its permutation
+  reference. Open circles and bars give medians and interquartile ranges.
+  The dashed line marks zero excess. Both columns use the same linear
+  response, first on all callable sites and then on sites eligible for
+  the sign calculation.],
 ) <fig_exposure>
 
+#pagebreak(weak: true)
 = Discussion
 
-If repair favors particular haplotypes, overlapping noncrossover tracts
-could expose every nucleotide class to biased transmission. A
-GC-conserving allele
-can change its genealogical fate without changing its own base, and
-repeated copying of local haplotypes could accumulate effects on
-pairwise diversity across the genome. That is the biological extension
-of the isolated-site calculation. The empirical plateau, the
-stationary W/S bound, this tract-level hypothesis and the measured
-opportunity for joint coverage are four distinct objects. A passenger
-can switch backgrounds, and opposing phases can cancel. Near-parallel
-class slopes are compatible with shared genealogies under several
-mechanisms, including shared demography and background selection. To
-explain the plateau, repeated biased transmission must ultimately limit
-the accumulation of pairwise differences across both classes as
-effective size grows. The opportunity and directional-exposure statistics measure the
-configurations in which a tract-level mechanism could act; neither
-quantifies transmission or the resulting reduction in diversity. The
-conditional null reproduces the observed frequency of W alleles on
-GC-richer tracts, so the present phase data do not supply positive
-evidence for the proposed directional bias. Even real passenger bias
-can cancel as linkage changes. Its long-term influence on genealogies
-and the height of a genome-wide diversity limit still needs
-quantitative explanation.
-
-Lesecque et al. (2013) provide the closest prior test. In yeast
-crossover tracts, the composition of terminal mismatches was more
-informative than aggregate GC richness. That is a substantive challenge
-to a simple total-GC rule, but it concerns crossovers rather than the
-noncrossover mechanism proposed here. A useful discriminator holds the
-outer mismatch types fixed and varies the internal GC contrast. A
-phase-dependent passenger effect would challenge a model in which the
-focal mismatch alone determines transmission. It would still be
-compatible with several forms of context-dependent repair, and it would
-not uniquely identify helicase-mediated D-loop stabilization.
-
-The decisive comparison is a phase-swap of otherwise identical
-backgrounds. An A/T polymorphism has two W alleles and a C/G
-polymorphism has two S alleles, so a simple GC-counting rule gives
-neither allele an intrinsic advantage. Under preferential tract
-transmission, however, the focal allele's transmission can depend on
-the GC contrast between the surrounding haplotypes. Reversing its phase
-relative to those haplotypes should reverse the predicted advantage.
-The strongest version places a W allele on the otherwise higher-GC
-haplotype at a W/S mismatch: the locally disfavored allele can then be
-transmitted as a passenger. The comparison must account for which
-homolog initiates the break, donor and recipient orientation, local
-mismatch identity, tract coverage and ascertainment, surrounding
-sequence and mismatch density, and recombination pathway and event
-class. This challenges models in which the focal mismatch alone
-determines transmission. It does not uniquely identify helicase-mediated
-D-loop stabilization among context-dependent mechanisms. Distinguishing
-them requires transmission observations that resolve the participating
-haplotypes.
+The empirical question is whether diversity approaches a limit as
+effective size grows. Our census survey shows a rising median and a
+shallow upper edge over a broad range. The isolated-site calculation
+shows how a fixed transmission bias can generate a limit for one class
+of variants. Extending that argument to total diversity requires an
+effect on the genealogies of linked variants that persists as
+recombination changes their backgrounds.
+
+The assembly comparisons separate three questions. Nearby variants
+share modeled tracts more often than homogeneous spacing predicts.
+Once their positions are fixed, local phase adds a small excess of
+reinforcement, with little evidence for excess reversals. Whether a
+GC-richer tract is actually transmitted more often remains unmeasured
+in this survey. A passenger can switch backgrounds, so even a
+transmission advantage in one event could average away across
+generations. Shared demography and background selection could also
+produce similar diversity slopes across nucleotide classes.
+
+A direct test follows from @fig_repair. In noncrossovers with the same
+unphased genotypes, spacing and terminal mismatch types, compare the
+transmission of a central A/T or C/G variant when its phase relative to
+the GC-richer background is reversed. Under preferential transmission
+of that tract the favored passenger should switch. The comparison must
+account for break initiation, donor orientation, mismatch context,
+coverage and event ascertainment. Terminal mismatch composition was
+more informative than total GC in yeast crossovers (Lesecque et al.
+2013), a challenge for a simple GC-count rule. A passenger switch
+would implicate haplotype context. Resolving whether D-loop persistence
+mediates it would require an independent measure of intermediate
+stability after synthesis begins.
 
 Multi-variant conversion measurements bear directly on this regime,
 but the observations are not uniform. A high-resolution mouse study
@@ -656,18 +608,14 @@ component with little evidence of GC bias, so these percentages cannot
 be inserted directly into the population-genetic calibration without
 matching event classes and conditioning.
 
-Lewontin's paradox asks why diversity varies so little across enormous
-differences in population size. Our survey suggests that the answer has
-two parts. Typical diversity continues to rise, while the highest values
-change much less. Sequence-dependent transmission during recombination
-offers one possible explanation. For an isolated GC-changing
-polymorphism, mutation opposing biased transmission gives a bound on
-expected heterozygosity. Across the genome, the spacing of variants
-gives frequent opportunities for this bias to affect neighboring
-alleles. The remaining question is whether repeated biased transmission
-shortens their shared genealogies enough to account for the height of
-Lewontin's Plateau.
+A diversity limit must explain both the initial rise and the eventual
+flattening. The isolated-site calculation supplies this behavior for
+GC-changing polymorphisms under a fixed bias. The assemblies show how
+often linked variants could share a tract. The quantitative challenge
+is to predict how much repeated biased transmission shortens their
+shared genealogies as effective population size grows.
 
+#pagebreak(weak: true)
 = Methods
 
 == Notation
@@ -689,32 +637,36 @@ units. The observed GC-changing *share of diversity* is not a W/S-site
 density and is not used to make that conversion. Every figure states
 whether its horizontal axis is census size or an effective-size proxy.
 
-== VGP-500: within-individual diversity from phased assemblies
-
-For each
-species we take the two haploid (primary/alternate) assemblies of the same
-individual and the precomputed whole-genome alignments
-(#link("https://genomeark.org")[GenomeArk] pri/alt wave; dv/cg
-PAFs), one file per direction. Each direction is reduced to a maximal
-one-to-one syntenic backbone by SweepGA's plane-sweep filter
-(#link("https://github.com/ekg/sweepga")[commit 018e4ce]; default
-log-length-ANI scoring, 0.95 overlap tolerance, block chaining enabled,
-`--num-mappings 1:1`), and the retained cg CIGARs
-are censused for matches, mismatches, and indels, and $pi$ is computed on
-target-consuming columns. Runs of $>= 20$ consecutive mismatches are
-masked from both numerator and denominator (counted, never silent); the
-median retained base coverage of each assembly is 69.7%. Both directions
-are processed and averaged; the per-pair forward/reverse discrepancy
-(median 1.2%) is reported as QC. Triage removes non-heterozygosity
-comparisons and sets aside segmental-duplication-screen candidates,
-biosample-unconfirmed pairs, and direction-inconsistent pairs to a
-sensitivity set. Pipeline:
-#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[analysis/vgp500\_pi.py];
-all per-pair artifacts carry SHA-256 provenance.
+== Within-individual diversity from paired assemblies
+
+We compared the two assemblies assigned to each individual using
+precomputed GenomeArk primary/alternate alignments in pairwise
+mapping format (PAF). The input inventory lists 1,053 directional
+files for 527 pairs. We used two ways of filtering these alignments.
+
+*Core diversity.* For the census analysis we used SweepGA
+(commit `018e4ce`, `--num-mappings 1:1`) with its default
+log-length-ANI scoring, 0.95 overlap tolerance and scaffolding.
+The resulting windows define the core used in Figures 1 and 3.
+
+*Tract analyses and quality control.* For Figures 4 and 5 we used
+the exact one-to-one filter (`enforce_exact_paf_multiplicity`)
+and rebuilt masks from its own alignments. The pair-level SNV
+quality-control table for this filter contains both directions for
+523 pairs and one direction for four. The median absolute difference
+between reciprocal estimates divided by their mean was 2.92%
+(Supplementary Fig. S7). Median target coverage was 69.7%.
+
+We counted substitutions from the alignment CIGAR strings and
+excluded runs of at least 20 consecutive mismatches from both the
+mismatch count and its denominator. The pair-level SNV estimate
+averages the available directions (`analysis/vgp500_pi.py`).
+The tract statistics instead weight directions by eligible focal
+sites. We separated comparisons flagged for potential duplication,
+uncertain sample identity or disagreement between directions.
 
 The 527 pairs give 515 survey entries: 503 named vertebrates, 11 named
-non-vertebrates and one unresolved entry. Both directions were processed
-for 523 pairs. The primary table has 463 rows (462 named plus the
+non-vertebrates and one unresolved entry. The primary table has 463 rows (462 named plus the
 unresolved entry); 52 named labels are outside it by triage. Its 279
 census-bearing rows reduce to 275 with legacy compartment estimates.
 Four named census-bearing species lacking those estimates are recovered
@@ -729,13 +681,13 @@ labels, not the short plotting name, are the join keys. Leave-one-out
 removes one full entry at a time, and a shared census estimate is not
 treated as a shared assembly.
 
-== Two-compartment partition
+== Classifying alignment windows
 
 Every 1 Mb window of every direction is
 classified, species-relative, into orthologous core (density at or below
 2× the species' median), fast fringe (density above that and transition
-fraction within 0.05 of the species' low-density baseline), or saturated
-junk (dense and transversion-heavy); 100 kb windows are computed as the
+fraction within 0.05 of the species' low-density baseline), or high divergence (dense and transversion-heavy, labelled
+`junk` in the tables); 100 kb windows are computed as the
 scale check and agree. Per species: compartment fractions of aligned
 sequence, per-compartment $pi$, transition fraction, and class ratio;
 per-compartment $N_e$ is derived from core GC-conserving $pi$. Code:
@@ -766,8 +718,10 @@ plus a margin, not a fitted limit. Fits and loss functions:
 The free conditional-quantile regressions have an intercept and no
 asymptote. They use equal observation weights and the full species label
 as the leave-one-out key. Half-decade bins have at least four species
-and are weighted by bin size; both the original whole-alignment series
-and the screened core series are reported separately. Census-threshold
+and are weighted by bin size. The survey series uses core estimates
+for flagged entries and whole-alignment estimates for the remaining
+entries with compartment data. Four entries without those data retain
+their original SNV estimates. We report the screened core series separately. Census-threshold
 slopes, matched-alignment fits and the proxy-crossover calculation are
 implemented in `analysis/edge_sensitivity.py`, with outputs in
 `results/vgp500/v1/swdef_audit/edge_sensitivity/`. The 99th-percentile
@@ -828,11 +782,10 @@ are retained in Supplementary Methods.
 
 == Tract-sharing opportunity
 
-The opportunity calculation repeats no
-alignment generation. It is a second, read-only pass over the same
-exact-1:1 PAFs and assemblies used for $pi$, implemented in
-`analysis/vc_count_tract.c`; a direction's histogram is accepted only
-if its `matches`, `mismatches` and `target_cols` reproduce the committed
+We calculated tract opportunity directly from the exact one-to-one
+alignments and assemblies (`analysis/vc_count_tract.c`). We accepted
+each directional histogram only
+if its `matches`, `mismatches` and `target_cols` reproduce the corresponding
 `.complete.json` counts. Within each query contig, sites are sorted in
 query-forward coordinates. For every GC-conserving heterozygote, the
 pass finds the nearest GC-changing heterozygote on each side and
@@ -892,39 +845,35 @@ mixtures, are sensitivity analyses, not confidence intervals.
 
 == Directional exposure and local phase
 
-The phase pilot reused the same one-to-one PAFs and current-PAF core
-masks without realignment. At each W/S difference $j$, $s_(i j) = +1$
-if the query carries G/C and $-1$ if the target does. A sampled tract
-containing focal variant $i$ has $D_i = sum_j s_(i j)$, the GC-count
-contrast between the two haplotypes. For a W/S focal variant we orient
-$D_i$ to the local W allele, written $D_i^W$, so a positive value puts
-W on the GC-richer tract. For A/T and C/G variants the homolog label is
-arbitrary and we use $|B_i|$.
-
-For the sign response, the directional exposure is
-$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$, or the corresponding
-W-oriented quantity for a W/S variant. We also report the saturated
-response $B_i^"sat" = D_i \/ (1+|D_i|)$ and the linear response
-$B_i^"lin" = sum_j s_(i j) K(|x_i - x_j|)$, where $K$ is the same tract
-kernel used for co-coverage. The linear sum uses callable core differences in the
-same PAF record, with no tract-span rejection; it is a run-local
-approximation because differences beyond a callable run and in masked
-sequence are not observed. Edge margins of 5 and 20 kb change it
-substantially and are reported as sensitivity analyses, not hidden.
+We reused the one-to-one PAFs and core masks. Let $s_j$ be $+1$ for
+a W/S difference with G/C on the query, $-1$ for G/C on the target,
+and zero for a GC-conserving site. For focal W/S sites set $a_i=-s_i$
+to orient the contrast to W. At GC-conserving sites set $a_i=1$ to
+orient to the query. The contrast over a tract $T$ is
+$ D_i(T) = a_i sum_(j in T) s_j. $
+We average the sign of this contrast or, for the bounded sensitivity,
+$D_i(T) \/ (1+|D_i(T)|)$ over eligible tracts covering $i$. For the
+linear response we compute
+$ B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i-x_j|). $
+This sum includes the focal position and all callable differences in
+the same contiguous run. It omits unseen sequence outside that run
+without rejecting kernel mass that extends beyond the run.
+The 5- and 20-kb margin analyses assess sensitivity to this truncation.
 For the sign and saturated responses, the full tract must lie in one
 contiguous, unmasked, ungapped core run of one record. Missing or
 ambiguous sequence, indels, non-core windows and record boundaries
 break a run.
 
-The sign and saturating responses are estimated from 16 independent
-draws per component per site, stratified by component and combined with
+For the sign and bounded responses we attempt 16 draws per component
+per site. A complete site has at least two accepted draws in each
+component of positive weight. We combine component means using
 the length-biased weights $f_j m_j \/ E[L]$. Their mean square is
 estimated from cross-products between distinct draws, avoiding the
 upward bias of squaring a one-draw mean. Per-site $|B_i|$ histograms
 remain finite-draw estimates and are described separately from the
 mean-square statistic. A fixed-site comparison of first-16 and all-64
-draws on 15 parent entries leaves the principal W/S sign-mean-square
-and both opposition contrast signs unchanged; two C/G sign-mean-square
+draws on 15 parent-labelled entries preserves the signs of the W/S
+mean-square and reversal contrasts for the sign response. Two C/G sign-mean-square
 contrasts change sign (Supplementary). This stability does not remove
 the threshold uncertainty of an individual near-zero $B_i$. The direct
 linear response needs no sampling and is evaluated on all callable
@@ -938,8 +887,10 @@ $Delta_i^R = R_i^"obs"-R_i^"null"$. A positive value means that the
 surrounding sequence carries more weighted GC contrast on the
 S-bearing homolog than expected under the conditional null. The same
 calculation uses complete-site responses and all four tract models.
-The quantity is computed from existing sufficient statistics, so it
-needs no new alignments or C-probe draws. Its block uncertainty uses
+The entry estimate is the sum of $Delta_i^R$ divided by the number of
+eligible W/S observations in that entry. Medians and quartiles summarize
+these entry estimates with equal weight. For reinforcement we use
+1,000 bootstrap replicates. Each replicate uses
 the raw observed and null block sums and resamples the same 5-Mb
 blocks within assembly pair and alignment direction. Null-block-size,
 edge-margin, clade and retention sensitivities are in the Supplement.
@@ -956,7 +907,7 @@ is 77% for the 16.9-bp component, 16% for the 724.7-bp component and
 74% for the 20.6-bp component. Complete two-draw site fractions are
 consequently model-dependent. The median human-model complete fraction
 is 46% for GC-conserving variants and 53% for W/S variants; ranges
-across entries are 7–77% and 9–81%. Censoring is part of the estimand,
+across entries are 7--77% and 9--81%. Censoring is part of the estimand,
 and inferred components are never silently reweighted after selection.
 
 The local-null model permutes the signs of W/S differences within blocks
@@ -967,11 +918,11 @@ independent fair-swap reference is retained for the earlier pair-sign
 summary. The conditional exchange returns the original focal label to
 its destination, including when the exchanged signs are equal.
 Null-block sizes 5, 20 and 100 give the same qualitative contrasts on
-the 15-entry pilot. Uncertainty is estimated by resampling 5-Mb blocks
+the 15-entry pilot. For the other exposure summaries we resample 5-Mb blocks
 within each assembly pair and alignment direction (200 replicates);
 reciprocal directions are not treated as independent biological blocks.
 We report entry-direction intervals and a conservative concordance
-count: every available direction for an entry must exclude zero with
+count: every available direction for a pair must exclude zero with
 the same sign. This is genomic-block uncertainty, not population,
 phylogenetic or assembly-class uncertainty. Source, tests and exact
 commands: `analysis/phase2/README.md`. Compact outputs:
@@ -985,7 +936,7 @@ commands: `analysis/phase2/README.md`. Compact outputs:
 == Census-axis substitution fit
 
 With $N_e := N_c$, the
-neutral-plus-gBGC expectation is the one-parameter W/S-stratum curve
+single-site interpolation gives the one-parameter W/S curve
 $H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$. For a
 chosen set of species, a one-sided fit requires $pi_(c h,i) <=
 H(N_(c,i))$ for every species; because $H$ decreases in $u delta$, the
@@ -995,12 +946,10 @@ $ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $
 
 and the optimum is the minimum right-hand side over the set. The
 all-census fit is infeasible: 33 species (20 screened) have
-$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. Dropping the
-33 witnesses does not restore a global fit—the tight fit over the
-remaining 242 species is $u delta = 3.35 times 10^(-7)$, with W/S
-ceiling 0.0298, $4.2 times$ *below*
-the measured central $u delta = 1.40 times 10^(-6)$ and $4.2 times$
-*above* the central ceiling 0.0071; mid-census species constrain it.
+$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. Removing these 33 entries
+gives a tight fit for the remaining 242 at $u delta=3.35 times 10^(-7)$.
+This is 4.2-fold below the central value, so the implied W/S scale of
+0.0298 is 4.2-fold above 0.0071.
 For the high-census regime the tight fit is $u delta = 8.23 times
 10^(-7)$ at $N_c >= 10^7$ (82 screened species; all 109 give the same
 value), binding on _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
@@ -1019,7 +968,7 @@ sensitivity table (thresholds, screened/all, nonviolators, free-$mu$):
 
 == Census sizes
 
-Actual $N_c$ values are compiled from global abundance
+Census estimates are compiled from global abundance
 models (birds: Callaghan et al. 2021; land mammals: Greenspoon et al.
 2023), stock-assessment total biomass (RAM Legacy v4.63) converted to
 individuals by adult body mass, and species-specific literature totals
@@ -1052,22 +1001,18 @@ The survey plan was pre-registered
 (#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[docs/vgp500_preregistration.md])
 and amended in a dated supersession packet
 (#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[docs/vgp500_preregistration_amendment_2026-12-12.md]);
-the original is not rewritten. The pre-registered flat-slope falsifier
-*fired* for the q90 estimand ($+0.065$ per decade, $p = 0.006$): the
-q90 envelope rises. The per-bin maxima and free-tail slopes are *post hoc*
-diagnostics, not confirmatory limit claims; both facts are stated and no
-confirmation is claimed. The amendment records the factor-2
-normalization restatement (with its height budget and the
-u-underestimation direction-of-effect warning), the pairwise-relative
-estimand, the post hoc declarations (including the two-compartment
-partition's supersession of the flag-and-exclude rule), P3 (the GC3 cut,
-superseded by the stratified framework) and P4 (the PSMC block), and the
-data-integrity records (row-eroded `all.tsv`; the exact named-label count
-of 503 vertebrates; and triage-not-junk-filter).
+the original plan remains available. It specified a test of the
+high-census segment slope. The amendment reports a separate test of
+the binned 90th percentile across the survey ($+0.0655$ per decade,
+$p=0.006$). The original prediction remains unconfirmed. The core partition, binned maxima
+and exploratory upper-tail fits address different questions. The
+amendment records the factor-of-two correction, the change to pairwise
+asymmetry, the revised handling of flagged alignments and the GC3 and
+PSMC analyses. The local-phase and reinforcement analyses are exploratory.
 
 == Formalization
 
-The 19-module Lean 4 library machine-checks the balance's algebra, the
+The Lean 4 library (18 modules and a root file) machine-checks the balance's algebra, the
 asymmetric-mutation bounds and a per-mismatch orientation-invariance
 result, with no `sorry` and one imported probabilistic hypothesis, the
 Kingman mean coalescence time. `PhaseReversal` stipulates a per-mismatch
@@ -1093,13 +1038,14 @@ within-genome diversity information is derived (the whole-genome
 assembly alignment pipeline). F.S. contributed the segmental-
 duplication exclusion methodology.
 
+// Before release, add the verified tool names, versions, dates, roles and
+// human checks from the disclosure handoff. Rebuild after the authors edit it.
 = Data availability
 
-All analysis code, the machine-checked Lean formalization, and per-species
-result tables are archived at
+The analysis scripts, Lean formalization and per-entry summary tables are in
 #link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
-(with SHA-256 provenance). The windowed class censuses and raw alignment
-data are available from the corresponding author on reasonable request.
+with checksums for tracked inputs where available. The raw alignments
+and window-level inputs used in this study require separate access.
 
 = References
 
diff --git a/supplement.typ b/supplement.typ
index b47267b..39a854b 100644
--- a/supplement.typ
+++ b/supplement.typ
@@ -1,272 +1,158 @@
 // Supplementary material for "Lewontin's Plateau"
 // Compile: typst compile supplement.typ
-// All figures generated from the committed scripts (see Methods for paths);
-// inputs ship in-repo. Captions state data source, axes, every element,
-// and which estimator is used.
-
-#set page(paper: "us-letter", margin: (x: 1.1in, y: 1.05in))
-#set text(font: "New Computer Modern", size: 11pt)
-#show figure.where(kind: image): set figure(supplement: [Figure])
-#show figure.where(kind: table): set figure(supplement: [Table])
-
+#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: "S1")
+#set text(font: "New Computer Modern", size: 10.5pt)
+#set par(leading: .62em)
+#set figure(numbering: n => [S#n])
+#show figure.where(kind: image): set figure(supplement: [Figure], numbering: n => [S#n])
+#show figure.where(kind: table): set figure(supplement: [Table], numbering: n => [S#n])
+#show figure.caption: set text(size: 9.5pt)
+#show figure.caption: set par(justify: false, leading: .52em)
+#show figure.caption: it => align(left, it)
+#set table(inset: (x: 4pt, y: 4pt), stroke: .35pt + luma(180))
+#show table: set text(size: 9pt)
 
 #align(center)[
   #text(size: 16pt, weight: "bold")[Supplementary material]
+  #v(.3em)
   #text(size: 11pt)[Garrison, Cao, Salehi—_Lewontin's Plateau_]
 ]
 
 = Supplementary figures
 
+Figures S1--S15 are regenerated by `analysis/figS_survey.R`.
+Figures S1A--S6, S9 and S10 use `analysis_dataset_primary_swdef.tsv`
+with positive SNV heterozygosity and positive scalar mass. We use the
+secondary mass field when the primary field has no usable scalar value.
+This excludes 16 range-valued entries whose units require verification.
+Of the 418 retained entries, 94 use core SNV heterozygosity after
+screening, 320 use the whole-alignment value and four without
+compartment estimates retain their original SNV values. We call this
+combination the survey estimate.
+Figures S7 and S8 use pair-level quality-control tables, S11 uses the
+original triage tables, S12--S14 use the census-bearing core sample,
+and S15 uses Buffalo's compilation.
+
 #figure(
-  image("results/vgp500/v1/figs/fig02_direct_nc_and_tier1.png", width: 100%),
-  caption: [Direct census-size axis (Buffalo et al. 2021 compiled values,
-    $n$ = species with a published estimate) alongside the Tier-1
-    catalog. #h(4pt) *Left:* log₁₀ within-individual π (SNV; primary/alternate
-    haplotype pairs, exact-1:1 alignment filter, per the Methods survey
-    protocol) against log₁₀ actual census size $N_c$. Points colored by
-    class. #h(4pt) *Right:* the Tier-1 catalog count by class—the
-    literature compilation that extends the direct-$N_c$ subset.
-    #h(4pt) Generated by `analysis/vgp500_figures.py` from
-    `results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv` and
-    `analysis/data/buffalo/combined_data.tsv`.],
+  image("results/vgp500/v1/figs/survey_s01.pdf", width: 100%),
+  caption: [Estimated census size and diversity. _A:_ the 30 mass-annotated survey entries
+  with a Buffalo census estimate. _B:_ 172 metazoan taxa in Buffalo (2021).
+  Lines are separate least-squares fits on log scales. The survey measures
+  within-individual SNV heterozygosity, whereas the compilation combines
+  published population estimates.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig03_pi_spectrum.png", width: 100%),
-  caption: [The diversity spectrum: every surveyed species as one bar,
-    ranked by within-individual π (SNV, same estimator as Suppl. Fig. 1).
-    Bar height is log₁₀ π; bar color is class (ColorBrewer Spectral palette:
-    Fishes, Mammalia, Aves, Reptilia, Amphibia, Other). The headline contrast is in the
-    title: π spans ~2 orders of magnitude while census sizes span ~7+.
-    The near-plateau of the sorted curve at its top—no bar rises far
-    above the rest regardless of class—is the plateau of the main
-    text, seen as a rank curve.],
+  image("results/vgp500/v1/figs/survey_s02.pdf", width: 100%),
+  caption: [Survey SNV heterozygosity ranked across 418 primary entries
+  with positive scalar mass estimates. Points include non-vertebrate entries.
+  The ranking uses the same sample as the subsequent mass plots.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig04_class_violins.png", width: 100%),
-  caption: [π distributions by class (primary set): one violin per class,
-    ordered Fishes, Amphibia, Reptilia, Aves, Mammalia. Violin fill is the
-    class color (same palette as Suppl. Fig. 2); the black line inside
-    each violin is the median log₁₀ π; the n under each label is the
-    number of species in that class. The distributional point: every
-    class's π overlaps the others almost entirely—the plateau is not
-    a property of one clade sitting high and another low, but of all
-    clades sharing a narrow band.],
+  image("results/vgp500/v1/figs/survey_s03.pdf", width: 100%),
+  caption: [Survey SNV heterozygosity by vertebrate group. Numbers in
+  parentheses give entry counts. Boxes span the middle half of values,
+  lines mark medians and whiskers end at the furthest values within
+  1.5 interquartile ranges. Points show all observations.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig05_within_class.png", width: 100%),
-  caption: [Within-class π vs adult body mass—a coarse phylogenetic
-    control. Four panels (Aves, Mammalia, Fishes, Reptilia): each point
-    one species (x = log₁₀ adult body mass in g, a census-size proxy that
-    needs no compilation; y = log₁₀ π, same estimator). The black line is
-    the within-class OLS fit; each panel's title gives the Spearman ρ and
-    its p-value. The point: even within a single class, mass (hence
-    census scale) explains very little of π—the flatness is not a
-    between-class artifact.],
+  image("results/vgp500/v1/figs/survey_s04.pdf", width: 100%),
+  caption: [Body mass and survey SNV heterozygosity in four vertebrate
+  groups. Lines are descriptive least-squares fits on log scales. These fits
+  omit phylogeny. See main Table 1 for phylogenetically adjusted estimates
+  using the core compartment.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig06_iucn_pi.png", width: 100%),
-  caption: [π by IUCN Red List category—a mass-independent ordinal
-    census proxy. One box per category (LC least-concern ~ abundant;
-    NT; VU vulnerable; EN endangered; CR critically endangered ~ small
-    census; DD data-deficient and NE not-evaluated shown for
-    completeness but uninformative as size proxies). Boxes show median
-    (line), quartiles (box), whiskers (range); boxes filled at 50% alpha; the label gives the count per category. The point: moving
-    from LC toward CR—a several-order drop in expected census—moves
-    the π distribution hardly at all.],
+  image("results/vgp500/v1/figs/survey_s05.pdf", width: 100%),
+  caption: [Survey SNV heterozygosity by recorded IUCN category, with entry
+  counts. Boxes and points follow Figure S3. DD and NE denote data deficient
+  and not evaluated. Categories do not measure census size.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig07_ne_compression.png", width: 100%),
-  caption: [The compression on the mass axis. Each point is one species:
-    x = log₁₀ adult body mass (g); y = log₁₀ derived
-    $N_e = π/(4μ)$ with μ = 10⁻⁸ per site per generation—a
-    monotone transform of the same within-individual π used throughout
-    (see main-text Notation: derived $N_e$ is a restatement of π, not an
-    independent demographic estimate). Colors are class (same palette).
-    Dotted horizontal lines mark the minimum and maximum of the derived
-    $N_e$ range; the annotation box gives the spans: derived $N_e$
-    covers ~1.7 orders while body mass covers ~7.7. The point: the
-    census proxy spans more than four decades more than the diversity
-    it is supposed to explain.],
+  image("results/vgp500/v1/figs/survey_s06.pdf", width: 100%),
+  caption: [Diversity-derived effective size $pi \/ (4 mu)$ against body mass
+  for $mu=10^(-8)$. This is an algebraic rescaling of SNV heterozygosity,
+  conditional on the neutral approximation.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig08_direction_consistency.png", width: 100%),
-  caption: [Survey quality control: forward/reverse direction
-    consistency. For each assembly pair, π was computed with each haplotype
-    as alignment query in turn; the scatter shows the two values against
-    each other (x = direction A, y = direction B, log₁₀ scale; identity
-    line black). The title gives n pairs and the median relative
-    difference (|Δ| / mean, ~1.2%): the two directions agree, so the
-    survey's π does not depend on which haplotype happened to be the
-    query.],
+  image("results/vgp500/v1/figs/survey_s07.pdf", width: 100%),
+  caption: [Reciprocal-alignment agreement for the 523 pairs with two directions.
+  The dashed line marks the median absolute difference in SNV
+  heterozygosity divided by the pair mean (2.92%). Four single-direction
+  pairs are excluded. Source `pi_per_pair_qc.tsv`.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig09_collapse_rate.png", width: 100%),
-  caption: [Survey quality control: base-level exact-1:1 coverage vs π.
-    x = fraction of the target assembly's bases inside the exact-1:1
-    alignment set (a base-level metric, replacing the earlier
-    record-count fraction); y = log₁₀ π. Each point is one assembly
-    pair. The point: π does not trend with alignment coverage—species
-    with more collapsed or repetitive sequence are not systematically
-    over- or under-called.],
+  image("results/vgp500/v1/figs/survey_s08.pdf", width: 100%),
+  caption: [Pair-level SNV heterozygosity against mean target coverage for all
+  527 pairs (Spearman $rho=-0.356$). These summaries covary. Coverage alone
+  cannot separate divergence from assembly or alignment effects.
+  Source `base_coverage_per_pair.tsv`.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig10_order_bubbles.png", width: 100%),
-  caption: [Order-level view: each bubble is one taxonomic order with
-    n ≥ 4 surveyed species (label gives the order and the count of
-    species; size scales with n). x = median log₁₀ mass (g);
-    y = median log₁₀ π; bubble color is the class of the order (same
-    palette). The point: aggregating to the order level and taking
-    medians—the coarsest phylogenetic smoothing available—the π
-    range stays narrow across the mass range; no order escapes the
-    plateau.],
+  image("results/vgp500/v1/figs/survey_s09.pdf", width: 100%),
+  caption: [Body mass and SNV heterozygosity summarized by order for orders with
+  at least four entries. Each row shows the two medians for the same
+  order, sorted by heterozygosity. Parentheses give sample sizes.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig11_floor_pileup.png", width: 100%),
-  caption: [The pile-up below the limit, small-bodied species only
-    (mass < 100 g—the high-census side of the mass proxy). Histogram
-    of log₁₀ π (36 bins). The dashed vertical line is the
-    measured core-strata limit π ≤ 0.0165 from the limit fit
-    (legacy reference $L = 0.0165$, not drawn in main Fig. 1;
-    `analysis/limit_fit.R`; the histogram shows survey π including
-    unclassified windows, so the line marks where the classifiable-strata
-    envelope sits). The distribution
-    packs against the region below the limit rather than spreading to
-    it—most species sit far below (only ~2% of the screened survey
-    within 10% of the cap), the selection gap of the main text.],
+  image("results/vgp500/v1/figs/survey_s10.pdf", width: 100%),
+  caption: [Survey SNV heterozygosity for the 153 mass-annotated primary
+  entries below 100 g. Bins are equally spaced on the log scale. The
+  dashed line is the historical core reference $L=0.0165$. The survey estimates can include sequence outside that compartment.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig12_sensitivity_overlay.png", width: 100%),
-  caption: [Sensitivity overlay: the primary set (grey points; each point
-    one species, x = log₁₀ mass, y = log₁₀ π) against the triage
-    sensitivity set (red diamonds with black outline)—the assemblies
-    flagged during screening for segmental-duplication or direction
-    anomalies and excluded from the primary set. The horizontal dashed
-    line is the measured core-strata limit π ≤ 0.0165 as in Suppl. Fig. 10. The
-    point: the excluded set sits inside the same envelope as the
-    primary cloud—nothing excluded was about to escape the limit; the
-    screen removed technical noise, not biology.],
+  image("results/vgp500/v1/figs/survey_s11.pdf", width: 100%),
+  caption: [Triage sensitivity. Both groups use the original whole-alignment
+  estimator (`analysis_dataset_primary.tsv` and `analysis_dataset_sensitivity.tsv`)
+  and the same positive scalar mass filter. Of 418 primary and 42 set-aside
+  entries, 12 and 16, respectively, exceed the dashed core reference
+  $L=0.0165$. These whole-alignment values cannot test a core limit.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig_central_gbgc_fit.png", width: 100%),
-  caption: [Central fit diagnostic: the neutral-plus-gBGC W/S expectation
-    against actual census size, under the explicit substitution
-    $N_e := N_c$ (Panel A) and the empirical total-$pi$ envelope with
-    free parameters (Panel B). Panel A: core $pi_(c h)$ (the
-    GC-changing stratum) against $N_c$ for all 275 species with strata
-    and census. For fixed $mu = 10^(-8)$, $H(N_c) = 4 N_c mu \/ (1 +
-    4 N_c u delta)$ is decreasing in $u delta$, so the tightest
-    one-sided envelope has the largest admissible $u delta$: $u delta
-    <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i))$ for every species in the
-    fitted set. The all-census fit is infeasible: 33 species (20
-    screened) have $pi_(c h) > 4 N_c mu$ (red circles; corroboree frog
-    is the extreme witness), so $N_e := N_c$ fails at low census and no
-    positive $u delta$ exists. For $N_c >= 10^7$ the tight fit is
-    $u delta = 8.23 times 10^(-7)$ (W/S ceiling 0.01215; total-$pi$
-    binding species' own total 0.01448), binding on _Peromyscus
-    maniculatus_ (0.012145 at $N_c = 4.0 times 10^8$); all 82 screened
-    species in the regime sit on or below it, and all 109 give the same
-    value. This is consistent with the height budget's cap-implied
-    $u delta = 7.9 times 10^(-7)$ and measured central $1.40 times
-    10^(-6)$, not an independent parameter estimate. Dropping the 33
-    witnesses does not restore a global fit: the tight fit over the
-    remaining 242 species is $u delta = 3.35 times 10^(-7)$, $4.2 times$
-    *below* the measured central $u delta = 1.40 times 10^(-6)$; the
-    implied W/S ceiling 0.0298 (total 0.0357) is $4.2 times$ *above*
-    the central ceiling 0.0071. Mid-census species constrain it. Panel B: the
-    free-$mu$, free-$u delta$ envelope of total core $pi$ recovers the
-    empirical limit ($A = 0.01646$, $K = 1.06 times 10^(3)$) only at
-    $mu = 3.87 times 10^(-6)$ and $u delta = 2.35 times 10^(-4)$, about
-    387 and 168 times the measured scales; the parameter cost is the
-    point, not support for the theory. `analysis/central_gbgc_fit.py`;
-    `results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv`.],
+  image("results/vgp500/v1/figs/survey_s12.pdf", width: 100%),
+  caption: [Sensitivity to substituting $N_c$ for $N_e$. _A:_ the dashed neutral
+  prediction $4 N_c mu$ with $mu=10^(-8)$ lies below 33 of 275 observations
+  (rust). No positive bias can bring this entire sample below the
+  interpolation. The solid curve is constrained only for $N_c >= 10^7$
+  ($u delta=8.23 times 10^(-7)$). _B:_ fitting total diversity with both
+  parameters free requires $mu=3.87 times 10^(-6)$ and
+  $u delta=2.35 times 10^(-4)$. This is a diagnostic of model mismatch.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig_central_gbgc_scaling_fit.png", width: 100%),
-  caption: [Power-law $N_e$–$N_c$ scaling sensitivity for the one-sided
-    census-axis fit. Substituting $N_e = a N_c^b$ into the
-    neutral-plus-gBGC W/S expectation gives $pi_(c h) = A (N_c \/ K)^b
-    \/ (1 + (N_c \/ K)^b)$ with $A = mu \/ (u delta)$, $K^b = 1 \/ (4
-    u delta a)$, and $mu = 10^(-8)$. _Panel A:_ core $pi_(c h)$ against
-    $N_c$ with three one-sided envelopes: free $b$ (black, $b = 2.276$),
-    $b = 1$ (red dashed; $N_e$ proportional to $N_c$), and $b = 0.087$ (green
-    dotted, the retired derived-$N_e$–census regression slope, used
-    illustratively only—that axis is circular for a $pi$ response);
-    all points are on or below by construction. _Panel B:_ the corresponding implied
-    $N_e = a N_c^b$ against $N_c$, with the identity line $N_e = N_c$.
-    The free fit needs $N_e = 1.8 times 10^(12)$ at $N_c = 10^6$ and
-    $8.0 times 10^(25)$ at $N_c = 10^(12)$—effective sizes orders of
-    magnitude above census, the opposite of the measured compression.
-    $b = 1$ requires $N_e = 2{,}479 N_c$ throughout. The measured-slope
-    fit drives $K$ to the lower boundary ($approx 0.01$), where the
-    curve is effectively flat and the scaling normalization is
-    unidentified. No physically meaningful single power-law scaling
-    rescues the global census-axis bound; the low-census points are the
-    binding constraint. `analysis/central_gbgc_scaling_fit.py`;
-    `results/vgp500/v1/swdef_audit/central_gbgc_scaling_fit.tsv`.],
+  image("results/vgp500/v1/figs/survey_s13.pdf", width: 100%),
+  caption: [Power-law effective-size sensitivity. _A:_ constrained fits of
+  $A \/ (1+(K \/ N_c)^b)$ to GC-changing heterozygosity for three
+  exponents. _B:_ the corresponding $N_e=a N_c^b$ compared with
+  $N_e=N_c$ (dashed). The unconstrained exponent implies implausibly
+  large effective sizes. The parameters come from `central_gbgc_scaling_fit.tsv`.],
 )
 
 #figure(
-  image("results/vgp500/v1/figs/fig_ceiling_percentile.png", width: 100%),
-  caption: [Where the measured-parameter central value falls in the
-  observed distribution of the W/S stratum—a percentile statement, not
-  a bound. _Panel A:_ core $pi_(c h)$ against actual $N_c$ for all 275
-  species with strata and census. The dashed line is the
-  measured-parameter central value $mu_(S arrow W) \/ (u delta) = 0.0071$
-  at $mu_(S arrow W) = 10^(-8)$ (midpoints of the cited conversion and
-  bias ranges: $u = 7.875 times 10^(-6)$, $delta = 0.178$); the teal band
-  is the wider sensitivity interval $[0.004, 0.018]$; the dotted line is the fitted
-  one-sided envelope $0.012155$. The 23 species above the central value
-  (red; 8.4%, 10.4% of the weighted mass) are the high-census ones.
-  _Panel B:_ cumulative distribution of $pi_(c h)$, unweighted (solid) and
-  weighted by $log_(10) N_c$ (dashed; effective sample size 257 of 275,
-  so a mild emphasis on equilibrated populations, not a concentration).
-  The central value sits near the 90th percentile (89.7% below it
-  weighted, 91.8% unweighted) and the envelope at the 99.6th; the two
-  weightings agree, so the statement does not depend on a weighting
-  choice. _Panel C:_ the fraction of species above the central value by
-  census tier, rising from 8.6% at $N_c >= 10^4$ to 9.7% at $>= 10^5$,
-  11.2% at $>= 10^6$, 15.6% at $>= 10^7$ and 24.4% at $>= 10^8$—the
-  upper tail crossing the central value at high census, i.e. a central
-  prediction set too low for large populations rather than one they
-  approach from below. Only one of 275 species (Spea) exceeds the fitted
-  envelope $0.012155$; the survey maximum is $0.012659$ and no species
-  exceeds it by construction. The ratio of envelope to central value,
-  $approx 1.7$--$1.8$, is numerically the height budget's own tension,
-  restated distributionally and not resolved. Computed by
-  `analysis/ceiling_percentile.py`;
-  `results/vgp500/v1/swdef_audit/ceiling_percentile.tsv`.],
-) <fig_ceiling_pct>
+  image("results/vgp500/v1/figs/survey_s14.pdf", width: 100%),
+  caption: [Location of the central W/S scale. _A:_ empirical distributions
+  with equal and log-census weights. Of 275 observations, 23 exceed
+  0.71% (dashed). _B:_ fractions above this scale in successively smaller
+  subsets defined by minimum census size. These subsets overlap.],
+)
 
 #figure(
-  image("analysis/fig_extend_buffalo.png", width: 100%),
-  caption: [Extending Buffalo (2021) on the compiled cross-species data—
-    a *different* dataset from the survey in the main text: 172 metazoan taxa
-    with census sizes inferred from body mass and range, and pairwise diversity
-    from Leffler et al. (2012), Corbett-Detig et al. (2015) and Romiguier et
-    al. (2014). _Left:_ $log_(10) pi$ vs $log_(10) N_c$ with the power-law fit
-    (dashed) and a saturating power law (solid). The relationship rises then
-    flattens: the low-$N_c$ half has slope $+0.118$ ($p = 0.002$), the
-    high-$N_c$ half $+0.018$ ($p = 0.58$). _Right:_ the $pi$ residual from the
-    power law against genetic map length, both residualised for $N_c$;
-    background selection predicts a positive residual, gBGC a negative one, and
-    the observed partial correlation is $-0.22$ ($n = 39$, $p = 0.17$,
-    underpowered). On these data the saturating model is statistically tied
-    with the power law ($Delta "AIC" approx 0$), which is the motivation for
-    the primary survey: total-$pi$ compiled data are under-identified for this
-    question. Code `analysis/extend_buffalo.py`; data
-    `vsbuffalo/paradox_variation`.],
+  image("results/vgp500/v1/figs/survey_s15.pdf", width: 100%),
+  caption: [Buffalo (2021) compilation. _A:_ the log–log power law (solid)
+  and saturating power law (dashed) have similar support over 172 taxa
+  ($Delta "AIC" approx 0$). _B:_ residuals of log diversity and map
+  length after separate regressions on log census size within the 39
+  taxa with map lengths. The partial correlation is $-0.22$.],
 ) <fig_buffalo_supp>
 
 #figure(
@@ -310,7 +196,7 @@
   caption: [Upper-edge robustness. _A:_ eligible screened half-decade maxima
   with species counts; the dashed line is the legacy maximum plus a margin,
   not an independently fitted limit. _B:_ free conditional-quantile slopes.
-  The vertical interval is leave-one-out sensitivity at the 99th percentile,
+  Quantile labels are equally spaced. The vertical interval is the range of leave-one-out estimates at the 99th percentile,
   with full species identities retained; the separate triangle is the
   $N_c >= 10^7$ subset ($n = 109$, slope $0.095$). _C:_ fitted scales and
   observed maxima on the same 274 species for both alignment sets. Total
@@ -385,7 +271,7 @@ the biological maintenance claim.
 
 The physical hypothesis does not require an equilibrium distribution
 over completed repair outcomes. If that additional assumption is made
-as a caricature, an outcome $H$ in context $C$ can be assigned the
+for illustration, an outcome $H$ in context $C$ can be assigned the
 Boltzmann weight
 
 $ w(H | C) prop exp[-G(H | C) \/ (k_B T)], $
@@ -401,18 +287,15 @@ specified sequence-order or kinetic asymmetry.
 
 = Supplementary results
 
-Secondary analyses and full sensitivity accounting. They qualify the
-main argument but are not required for its minimal arc.
-
 == Sensitivity map
 
 The upper-edge checks are collected in @fig_upper_edge_checks and the
 section "Independent checks on the upper edge". The single-site rate,
 mutation-spectrum, calibration and effective-size sensitivities are
-collected with @fig_single_site_diagnostics: the height budget, the
-CpG/mutation-spectrum checks, the census-substitution details and the
-high-census bat analysis. The last is sensitive to _Pipistrellus
-pipistrellus_: excluding it gives GC-changing and GC-conserving slopes
+summarized in @fig_single_site_diagnostics and the sections on
+calibration and census substitution. The high-census analysis is
+sensitive to _Pipistrellus pipistrellus_. Excluding this bat gives
+GC-changing and GC-conserving slopes
 $+0.135$ ($p = 0.204$) and $+0.140$ ($p = 0.157$) at $N_c > 10^7$, so
 significant continued growth is not the robust claim
 (`results/vgp500/v1/pgls/ws_core_high_census_sensitivity.tsv`).
@@ -546,11 +429,12 @@ replication.
 
 #figure(
   image("results/vgp500/v1/figs/fig18_tract_opportunity.pdf", width: 100%),
-  caption: [Baseline tract-opportunity figure retained as a sensitivity:
-  the core distribution, all four tract-length models in both
-  compartments, and observed core opportunity against the like-for-like
-  random reference. The new main Figure 4 adds the two-sided
-  intersection; it does not replace the original any-W/S calculation.
+  caption: [Probability of sharing a tract with at least one W/S
+  difference under the human mixture. _A:_ the black curve gives the
+  homogeneous random-spacing reference. _B:_ the histogram shows
+  entry-level opportunities for observed spacing. The dashed and dotted
+  lines mark the observed and reference medians. Figure S19 compares
+  four tract models. Main Figure 4B requires both flanks.
   `analysis/fig18_tract_opportunity.R`.],
 ) <fig_tract_baseline>
 
@@ -562,7 +446,7 @@ A/T or C/G variant the homolog label is arbitrary and absolute exposure
 is used. The sign and linear responses are distinct: the former is a
 probability difference in $\[-1,1\]$, while the latter is an expected
 GC-count contrast with the tract kernel and has units of GC bases. The
-saturated response $D \/ (1+|D|)$ is a bounded sensitivity.
+bounded sensitivity averages $D \/ (1+|D|)$ across eligible tracts.
 
 The archived review in `docs/phase2-review-82f8a21` identified two
 defects in the initial probe: the local null overwrote the focal W/S
@@ -606,8 +490,8 @@ are uncorrected and are not sources for this section.
   ),
   caption: [Exposure summaries over 125 haplotype-labelled entries, human
   tract mixture. Sign $|B|$ is the mean per-entry absolute signed
-  response. Squared responses are means of independent-draw U-statistics.
-  Linear values are run-local and are not on the sign response's scale.
+  response. The sign mean square uses independent-draw cross-products.
+  The linear mean square uses deterministic run-local sums.
   `analysis/phase2/key_metrics.py`;
   `results/vgp500/v1/phase2_pilot/hap125/phase2_response_summary.tsv`.],
 ) <tab_response_metrics>
@@ -698,8 +582,8 @@ counts are in `phase2_bootstrap.tsv` and `phase2_bootstrap_summary.tsv`.
 A fixed-site convergence check separates response thresholding from
 site eligibility. On the 15 maternal/paternal entries, a 64-draw run
 compares first-16 and all-64 responses on the same sites and tract
-spans. For the human model, the sign of the W/S sign-$B^2$ contrast
-and both opposition contrasts is unchanged in all 15 entries between
+spans. For the human model the W/S mean-square and opposition contrasts
+for the sign response retain their signs in all 15 entries between
 16 and 64 draws. The C/G sign-$B^2$ contrast changes sign in two
 entries, so the stability claim is specific to the principal W/S
 comparisons. The median absolute change in the sign-opposition
@@ -783,25 +667,27 @@ Removing it and orienting toward the S-bearing homolog gives
 $R_i^"obs" = -1-B_i^"lin"$, $R_i^"null" = -1-(B_i^"lin")^"null"$ and
 $Delta_i^R = R_i^"obs"-R_i^"null"$. A positive value is excess
 reinforcement relative to the conditional local null. The same
-calculation uses the complete-site linear response. No new alignments
-or C-probe draws are needed.
+calculation uses the complete-site linear response. We first average $Delta_i^R$ over eligible W/S observations
+in an entry, then summarize those entry means across each assembly class.
 
 #figure(
   table(
-    columns: (auto, auto, auto, auto, auto),
-    align: (left, right, right, right, right),
-    table.header([*assembly class*], [*all callable: positive / n*], [*median paired excess (IQR)*], [*complete sites: positive / n*], [*median paired excess (IQR)*]),
-    [haplotype-labelled], [112 / 125], [0.00884 (0.00305, 0.01739)], [113 / 125], [0.00459 (0.00225, 0.00903)],
-    [pseudohaplotype], [279 / 301], [0.01175 (0.00509, 0.01835)], [261 / 301], [0.00551 (0.00278, 0.01034)],
-    [other], [82 / 91], [0.00972 (0.00362, 0.01632)], [80 / 91], [0.00459 (0.00252, 0.00823)],
+    columns: (1.4fr,1fr,.95fr,.95fr,1.6fr),
+    align: (left,left,right,right,right),
+    table.header([*Assembly class*],[*Sites*],[*Positive / n*],[*Median*],[*IQR*]),
+    [Haplotype-labelled],[All],[112 / 125],[0.00884],[0.00305--0.01739],
+    [Haplotype-labelled],[Complete],[113 / 125],[0.00459],[0.00225--0.00903],
+    [Pseudohaplotype],[All],[279 / 301],[0.01175],[0.00509--0.01835],
+    [Pseudohaplotype],[Complete],[261 / 301],[0.00551],[0.00278--0.01034],
+    [Other],[All],[82 / 91],[0.00972],[0.00362--0.01632],
+    [Other],[Complete],[80 / 91],[0.00459],[0.00252--0.00823],
   ),
   caption: [Reinforcement of the focal GC allele by its surrounding
   sequence, human tract mixture. Positive entries have excess
   S-bearing-homolog GC contrast relative to the conditional local null.
   The tabled interval is the interquartile range across entries. The
-  matched complete-site set requires the sampled tract to be fully
-  contained; it has 113, 261 and 80 positive entries in the three
-  classes. `reinforcement_summary.tsv`.],
+  complete-site set requires at least two accepted draws in each
+  component with positive weight. Units are weighted GC bases per focal site. `reinforcement_summary.tsv`.],
 ) <tab_reinforcement>
 
 The excess is positive under all four tract-length models in 107/125
@@ -816,7 +702,7 @@ and more selected: the 5-kb and 20-kb margins give 14/15 and 11/15
 positive, with medians 0.00372 and 0.00941. These are not calibrations
 of the run-local linear statistic.
 
-The median reinforcement contrast is positively associated with core
+The entry-level reinforcement contrast is positively associated with core
 W/S heterozygosity in all three classes (Spearman 0.315, 0.226 and
 0.361 for haplotype-labelled, pseudohaplotype and other entries). It
 is negatively associated with the sampled-tract-complete fraction
@@ -829,24 +715,30 @@ local organization of variation, but shared ancestry, clustered
 mutation, regional GC structure and assembly artifacts are alternative
 explanations.
 
-Uncertainty uses 1,000 genomic-block bootstrap replicates within each
+We use 95% percentile intervals from 1,000 genomic-block bootstrap replicates within each
 assembly pair and alignment direction. The ratio estimator preserves
-callable W/S count weighting. Direction-concordant entries require all
-available directions to exclude zero with the same sign; the remaining
-entry-direction intervals are descriptive:
+callable W/S count weighting. A pair is positive or negative if every
+available direction excludes zero with that sign. Pairs with a
+direction spanning zero or with conflicting signs are unresolved.
+Entry summaries collapse repeated labels, so 95 other-class pairs
+contribute to 91 entry estimates.
 
 #figure(
   table(
-    columns: (auto, auto, auto, auto, auto),
-    align: (left, right, right, right, right),
-    table.header([*assembly class*], [*all sites: intervals + / - / 0*], [*all: concordant + / -*], [*complete: intervals + / - / 0*], [*complete: concordant + / -*]),
-    [haplotype-labelled], [204 / 13 / 31], [101 / 5], [197 / 12 / 39], [97 / 5],
-    [pseudohaplotype], [531 / 30 / 40], [255 / 11], [482 / 49 / 70], [234 / 22],
-    [other], [163 / 14 / 12], [79 / 7], [153 / 11 / 25], [75 / 4],
+    columns: (1.55fr,.85fr,1.4fr,.65fr,.65fr,.65fr,1fr),
+    align: (left,left,right,right,right,right,right),
+    table.header([*Assembly class*],[*Sites*],[*Directions*],[*Pairs*],[*Pos.*],[*Neg.*],[*Unresolved*]),
+    [Haplotype-labelled],[All],[204 / 13 / 31],[125],[101],[5],[19],
+    [Haplotype-labelled],[Complete],[197 / 12 / 39],[125],[97],[5],[23],
+    [Pseudohaplotype],[All],[531 / 30 / 40],[301],[255],[11],[35],
+    [Pseudohaplotype],[Complete],[482 / 49 / 70],[301],[234],[22],[45],
+    [Other],[All],[163 / 14 / 12],[95],[79],[7],[9],
+    [Other],[Complete],[153 / 11 / 25],[95],[75],[4],[16],
   ),
   caption: [Genomic-block uncertainty for haplotypic reinforcement
-  under the human tract mixture. Positive intervals have more
-  S-homolog GC contrast than the conditional null. “All sites” uses
+  under the human tract mixture. Directions list positive, negative
+  and zero-containing intervals, in that order. The final columns
+  count pairs across all available alignment directions. “All sites” uses
   every callable W/S position; “complete” uses matched complete sites.
   The other-class intervals cover 95 pairs with callable phase blocks
   and the pseudohaplotype intervals cover 301 pairs. Intervals measure
@@ -856,13 +748,13 @@ entry-direction intervals are descriptive:
 ) <tab_reinforcement_bootstrap>
 
 #figure(
-  placement: top,
   image("results/vgp500/v1/figs/figS_reinforcement.pdf", width: 100%),
   caption: [Haplotypic reinforcement by assembly class. _A:_ density of
   paired reinforcement contrasts; labels give positive counts. _B:_
   contrast against core GC-changing heterozygosity. _C:_ median
-  contrast under four tract-length models. _D:_ all-callable against
-  matched complete-site contrasts; the dotted line is identity.
+  contrast under four tract-length models. _D:_ matched complete-site
+  contrasts against all-callable contrasts for the same entries in A.
+  The colors match the assembly classes in A--C and the dotted line is identity.
   Positive values mean that neighboring GC alleles reinforce the focal
   S allele more strongly than the conditional local null. They do not
   measure transmission, D-loop persistence or a population-genetic
@@ -876,103 +768,50 @@ sizes $N_c$ estimated from body mass and range; pairwise diversity $pi$
 from #link("https://doi.org/10.1371/journal.pbio.1001388")[Leffler et al. 2012],
 #link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015],
 #link("https://doi.org/10.1038/nature13685")[Romiguier et al. 2014]), we extend
-Buffalo's own regression framework by adding a saturating model and a
-recombination-residual sign test that discriminates gBGC from background
-selection (BGS).
-
-
-*Model comparison (AIC).* On the 172 taxa:
-
-- Power law: $log_(10) pi = -3.24 + 0.110 dot log_(10) N_c$, $R^2 = 0.264$
-  (reproducing Buffalo's OLS, $b approx 0.13$).
-- Quadratic: weakly concave (negative coefficient), but $Delta "AIC" = +1.0$—  the curvature is not justified by the data.
-- Pure saturation (Michaelis--Menten, $pi = V_max N_c/(K+N_c)$, i.e. our
-  model at $X = 1$): *rejected*, $Delta "AIC" = +179$. It forces a neutral
-  slope of $1$ at low $N_c$, but the low-$N_c$ end is far shallower than
-  neutral, so it overshoots.
-- Saturating power law $pi = A N_c^gamma / (1 + (N_c/K)^gamma)$ (low-$N_c$
-  slope $gamma$, high-$N_c$ plateau): $gamma = 0.16$, plateau
-  $pi approx 0.026$ above $N_c approx 10^(12)$, $R^2 = 0.272$—but
-  $Delta "AIC" approx 0$, statistically *tied* with the flat power law.
-
-*The structure.* A descriptive split suggests a rising-then-flat pattern
-(Supplementary Fig. 15), but the saturating model is statistically tied with a power
-law. A high-$N_c$ plateau would be compatible with gBGC saturation if $B =
-4 N_e b$ grows with $N_e$; it is not specific evidence for that mechanism.
-Likewise the shallow low-$N_c$ rise is compatible with $N_e/N_c$ reduction
-(sweepstakes reproduction and demography), but this regression does not
-assign causal shares to those processes. The potential division of mechanisms
-along $N_c$ is therefore a hypothesis for discriminating observables, not a
-result of the Tier-1 fit.
-
-*Under-identification.* The between-species scatter is large ($R^2 = 0.27$),
-so the curvature does not beat a straight power law ($Delta "AIC" approx 0$),
-and pure saturation is rejected ($Delta "AIC" = +179$). Total-$pi$
-cross-species data therefore *cannot* statistically establish gBGC
-saturation—it is under-identified. This is precisely why Buffalo (and
-prior work) could not see gBGC in total $pi$, and it is why stratification
-is essential.
-
-*Recombination sign test.* BGS and gBGC make *opposite* predictions about
-recombination: BGS says high recombination $arrow$ *higher* $pi$ (it
-protects diversity); gBGC says high recombination $arrow$ *lower* $pi$
-(biased repair erodes it). Regressing the power-law residual on genetic map
-length, controlling for $N_c$, gives a *negative* partial correlation
-($r = -0.22$, $n = 39$, $p = 0.17$); genome size gives $r = -0.23$
-($p = 0.17$). The sign is in the gBGC direction, not the BGS direction
-(Buffalo's recombination column is sparse: the recombination-rate
-column has only $n = 18$ joint values).
-
-These sign checks are consistent with gBGC rather than BGS, but neither is
-significant and neither establishes gBGC over BGS. Total $pi$ remains
-under-identified: the essential, discriminating test is *W/S-stratified*
-$pi$ (the saturation should be sharp at W/S sites and absent at non-W/S
-sites, a qualitative prediction not defeated by scatter) together with
-*GC-content saturation* (gBGC's hallmark: equilibrium GC plateaus with
-$N_e$)—and both are what the primary survey below measures. (Code and fits: `analysis/extend_buffalo.py`; data
-from #link("https://github.com/vsbuffalo/paradox_variation")[`vsbuffalo/paradox_variation`].
-Fits and figure: Supplementary Fig. 15.)
-
-
+the analysis by comparing regressions on log census size and examining
+residuals for taxa with a genetic map (@fig_buffalo_supp).
+
+The power law has slope 0.110 and $R^2=0.264$. A saturating power law
+with low-census slope 0.16 and fitted asymptote near 0.026 gives
+$R^2=0.272$. Their AIC values are nearly identical. A quadratic adds
+little ($Delta "AIC" = +1.0$), and forcing a unit low-census slope in
+a simple saturating model fits poorly ($Delta "AIC"=+179$).
+
+Controlling for log census size, map length and log diversity have a
+partial correlation of $-0.22$ across 39 taxa. The scatter is too large
+to distinguish the proposed mechanisms. An isolated-site model permits
+a direct GC bias only at W/S differences. The tract hypothesis also
+permits effects at linked GC-conserving differences. A comparison of
+total diversity alone cannot distinguish these predictions.
+See `analysis/extend_buffalo.py` and Buffalo's
+#link("https://github.com/vsbuffalo/paradox_variation")[compilation].
 
 == The body-mass axis
 
-Adult body mass, an inverse census-size proxy, spans eight orders of
-magnitude across the 434 primary species with mass data. In the mass-axis
-figure below, $pi$ declines significantly with mass only at the large-mass
-(low-$N_c$) end (two-segment slope $-0.041$, $p = 6 times 10^(-4)$) and is
-statistically flat at the small-mass (high-$N_c$) end (slope $+0.060$,
-$p = 0.34$), with the flat segment sitting at $pi approx 0.007$. The AIC
-comparison between a single power law and the saturating two-segment model
-is not decisive (weights 0.71 vs 0.29), as expected for a proxy axis
-treated ordinally.
+Body mass is an imperfect proxy for census size. The 418 entries with
+a positive scalar mass and survey SNV estimate in Figure S2
+differ from the 414 entries with a positive scalar mass and core
+estimate in Figure S23. Main Table 1 uses the 411 vertebrates with
+a matched tree tip for the mass regression. The slopes differ across
+clades. A weak association within a clade cannot establish that its
+members have reached a common diversity limit.
 
 #figure(
-  placement: top,
   image("results/vgp500/v1/figs/fig03_mass.pdf", width: 100%),
-  caption: [Body mass as a census proxy. _A:_ core $pi$ against adult body
-  mass. _B:_ mass against measured census size. _C:_ mass against the derived
-  coalescent $N_e$.],
+  caption: [Body mass and estimated diversity. _A:_ core heterozygosity
+  with the historical core reference (dashed). _B:_ estimated census
+  size. _C:_ effective size inferred from GC-conserving diversity.
+  Each panel uses entries with both measurements.],
 )
 
-The strongest single piece of evidence is class-internal. Within fishes
-($n = 134$), $pi$ is unrelated to mass ($rho = -0.015$, $p = 0.86$) across a
-$10^6$-fold mass range, with median $pi = 0.008$—the pattern expected
-for a clade whose members are essentially all in the high-$N_c$
-regime: once every member is past the selection-efficiency threshold,
-census-size differences stop translating into $pi$ differences.
-Within mammals ($n = 119$) the high-$N_c$ segment is flat ($p = 0.13$) with
-a weakly declining low-$N_c$ arm.
 
+== Distance from the historical reference
 
-== Magnitude: the neutrality deficit
-
-The limit is the sample maximum of the census-bearing screened set
-plus a margin; the "pre-declaration" is a tolerance rule, so zero
-census-bearing overlap is definitional, and the non-tautological result
-is the exceedance on the screened vertebrate survey with core strata
-regardless of census ($2 slash 354 = 0.56%$, Coilia and Nannobrachium,
-both census-less). The committed set flow is 515 survey entries $arrow$ 463 primary rows
+The reference $L=0.0165$ is the maximum in the screened census sample
+plus a margin. Zero exceedances in that sample follow by construction.
+Two of the 354 screened vertebrates with core estimates exceed $L$,
+_Coilia mystus_ and _Nannobrachium achirus_. Both lack census estimates.
+The committed set flow is 515 survey entries $arrow$ 463 primary rows
 $arrow$ 279 census-bearing rows $arrow$ 275 with legacy strata and census
 $arrow$ 192 screened census-bearing core (the limit set; 192 with
 species-specific composition nulls). The caps themselves are $pi_"ch" approx 0.0127$ and
@@ -980,81 +819,60 @@ $pi_"co" approx 0.0038$, summing to the total cap $approx 0.0164$. Per-clade max
 maxima are fish 0.0112, mammalia 0.0122, aves 0.0095 (implied $u delta$
 at $mu = 10^(-8)$: $8.95 times 10^(-7)$, $8.23 times 10^(-7)$,
 $1.05 times 10^(-6)$). Frontier species individually sit 1.14--1.33 times their own
-species-specific composition nulls (median 1.21), and the CpG-free
-sensitivity drops frontier ratios 10--26% (Peromyscus 5.20 $arrow$ 3.90)—
-together consistent with CpG-inclusion inflation of $pi_"ch"$ (the null
-is CpG-excluded, as is the divergence asymmetry; $pi_"ch"$ is not).
-Every species therefore has a distance below the plateau: the neutrality
-deficit $D = -log_(10)(pi \/ L)$ (@fig_deficit). The median census-bearing screened species
-realizes $approx 19%$ of the limit (median deficit $0.72$ log units;
-1.0% of species sit within 10% of the cap—junk was masquerading as
-near-limit species on the whole-genome strata); the frontier species top
-the realized-fraction ranking (Spea first; Electrona second, realizing
-$approx 90%$ of the limit at $N_c approx 8.8 times 10^(12)$—the
-census-tail species is among the closest to neutral; Peromyscus,
-Tachyglossus, Mantella follow). The deficit is structured, not uniform:
-it falls with census size (Spearman $rho = -0.430$; maximum $2.96$ log
-units)—small-census species sit farthest below, and the compressor
-pulls high-census species up toward the plateau. Electrona sits
-$approx 0.05$ log units below the plateau yet orders of magnitude below
-census-neutrality ($pi = 4 N_c mu$): the plateau-deficit, not the census
-gap, is what needs explaining. The deficit decomposes into selection,
-demography, structure and census error—the catalog of Charlesworth &
-Jensen (2022), cited not measured—and it is the open-compressor
-question made quantitative.
+species-specific composition nulls (median 1.21). Excluding CpG sites
+reduced the ratios by 10--26%. In _Peromyscus_ the ratio fell from
+5.20 to 3.90. The composition null excludes CpG sites, whereas the
+standard polymorphism count includes them.
+
+For the 192 screened census entries, the distance from the historical
+reference is $D = -log_(10)(pi \/ L)$ (@fig_deficit). Median $D$ is
+0.72, corresponding to 19% of $L$. Distance declines with estimated
+census size (Spearman $rho=-0.430$). _Electrona_ falls about 0.05 log
+units below $L$. This distance says how close a value comes to the
+sample reference. It cannot assign contributions to selection,
+demography, population structure or census error.
+
 
 #figure(
   placement: top,
   image("results/vgp500/v1/figs/fig04_deficit.pdf", width: 100%),
-  caption: [Distance below the plateau. The 192 screened census-bearing
+  caption: [Distance below the historical core reference. The 192 screened census-bearing
   species with core strata. _A:_ species ranked by realised fraction of the
-  empirical limit $L$. _B:_ the deficit $-log_(10)(pi \/ L)$ against census
-  size.],
+  reference $L$. _B:_ the deficit $-log_(10)(pi \/ L)$ against census
+  size. The black line in B is a least-squares fit on log census size.],
 ) <fig_deficit>
 
-*Every genome is two-speed.* Rather than excluding suspect windows, we
-partition each species' one-to-one aligned sequence at 1 Mb resolution
-into three compartments, all reported: the *orthologous core* (the main
-low-density component), the *fast fringe* (high-density windows whose
-spectrum still looks like real polymorphism—transition-rich), and
-*saturated junk* (high-density, transversion-heavy windows: collapsed
-retained haplotigs and old paralog cross-pairings—assembly artifacts, not
-biology). Three findings follow. First, the partition validates against
-published values: the chimpanzee's core sits at 0.0013 against the
-published 0.00176, its saturated mode at ~0.15 being the retained-haplotig
-blocks that pass one-to-one filtering because the assemblies themselves
-carry the duplicates; the mouse's core recovers ordinary rodent
-$pi approx 0.008$ from an alignment whose raw density is dominated by
-paralog divergence. Second, the two-speed structure tracks population
-size: the fringe fraction of aligned sequence falls with census size
-(PGLS $-0.017$ per decade, $p = 1.2 times 10^(-5)$; mammal-driven at
-$-0.026$, $p = 0.002$)—selection tightens the genome in large
-populations—while saturated junk concentrates at *low* census sizes
-($-0.006$ per decade, $p = 0.003$; mammals $-0.014$, $p = 8 times
-10^(-4)$): contamination inflates the small-population species, and its
-removal steepens the compression honestly. Third, both compartments rise
-with $N_c$, the fringe roughly twice as fast per decade in every clade:
-high-census species have smaller but denser fringes. Species the earlier
-aggregate screen had flagged now resolve as median 11% junk (vs 4% in
-unflagged species) with *smaller* fringes—the old screen was catching
-junk, not fringe. Nothing is silently excluded: 52 named labels are set
-aside (46 vertebrates and six non-vertebrates), 106 are screen-flagged,
-non-vertebrate and unresolved rows are separated from vertebrate claims,
-the limit fit uses 192 species with strata and census, and the median
-survey $pi$ is 0.0049 over the primary set; every downstream regression
-states which compartment or set it uses.
+*Sequence compartments.* We partition the one-to-one alignment into
+1-Mb windows. The core supplies the primary comparison. The divergent
+fringe may include old polymorphism. The high-divergence,
+transversion-rich compartment (labelled “junk” in the source data)
+can include retained haplotigs and paralogous alignments. These labels
+are operational. Sequence divergence alone cannot establish the
+origin of every window.
+
+The chimpanzee core estimate is 0.0013, compared with a published
+estimate of 0.00176, whereas a second mode is near 0.15. The mouse
+core estimate is approximately 0.008. Across entries, both the fringe
+fraction and the high-divergence fraction decline with census size
+(phylogenetic slopes of $-0.017$ and $-0.006$ per decade,
+$p=1.2 times 10^(-5)$ and $0.003$). Flagged entries have a median
+high-divergence fraction of 11% versus 4% for unflagged entries.
+This difference makes the choice of compartment important for
+comparisons near the upper edge.
+
 
 #figure(
   placement: top,
   image("results/vgp500/v1/figs/fig05_two_speed.pdf", width: 100%),
-  caption: [The two-speed genome. _A:_ the fast fringe as a fraction of
-  aligned sequence against census size; black points are per-decade medians.
-  _B:_ heterozygosity within each species' own core, fringe and junk
-  compartments, one line per species, coloured by class.],
+  caption: [Heterogeneity across alignment compartments. _A:_ fringe
+  fraction against census size. Black points show medians for decades
+  with at least 20 entries. _B:_ within-entry heterozygosity in each
+  compartment with a positive estimate. Lines connect observations
+  within entries. Boxes summarize distributions on the log scale.],
 ) <fig_two_speed>
 
 
-== The compression on actual census sizes
+== Diversity-derived effective size and estimated census size
 
 Derived effective sizes $N_e = pi_(c o) slash (4 mu_(c o))$ span
 $approx 2.91$ orders of magnitude while the compiled census sizes span
@@ -1070,12 +888,12 @@ axis in the paper; every $N_e$ is derived from $pi$.
   placement: top,
   image("results/vgp500/v1/figs/fig06_ne_vs_nc.pdf", width: 100%),
   caption: [GC-conserving-derived coalescent $N_e = pi_(c o) slash (4 mu_(c o))$
-  against actual census size, with the identity line. The constant
+  against estimated census size, with the dashed identity line. The constant
   $mu_(c o) = 10^(-8)$ sets the vertical scale only.],
 ) <fig_ne_nc>
 
 
-== Conversion intensity against a coalescent effective size
+== Pairwise GC asymmetry and relative effective size
 
 The model's own prediction here is a *scaling* prediction: where conversion
 engages, GC-biased conversion intensity should rise with $N_e$. Testing
@@ -1105,36 +923,37 @@ $ "asym" = (n_"GCinc" - n_"GCdec") \/ (n_"GCinc" + n_"GCdec"), quad
 Delta log_(10) N_e = log_(10) N_e^("query") - log_(10) N_e^("outgroup"). $
 
 The pooled PGLS slope is $+0.0543$ per decade of $N_e$-difference
-($p = 3.7 times 10^(-9)$, $n = 325$ pairs); a clustered two-row
+($p = 3.65 times 10^(-9)$, 325 independent contrasts from 326 pairs). A clustered two-row
 sensitivity gives $+0.036$ ($p = 0.0018$). Reciprocal rows are symmetric
 in $Delta log_(10) N_e$ (mean 0.000); non-reciprocal rows average
-$+0.046$—a mild nearest-relative bias worth stating, not a
-retraction. Per-clade slopes are method-dependent and exploratory:
+$+0.046$—a modest asymmetry in the orientation of comparisons. Per-clade slopes are method-dependent and exploratory:
 canonical PGLS gives fish $+0.0745$ ($p = 0.002$), aves $+0.0498$
 ($p = 0.001$), mammalia n.s.; the clustered version gives fish $+0.050$
-($p = 0.044$), mammalia $+0.036$ ($p = 0.022$), aves n.s. Fish is the
-only clade that survives both versions, and no per-clade claim is made
-in the headline. The pooled association is the confirmatory result; no
-clade-uniform claim is made.
+($p = 0.044$), mammalia $+0.036$ ($p = 0.022$), aves n.s. Only the fish estimate is distinguishable from
+zero in both analyses. The association is sensitive to the treatment
+of species pairs and to the alignment set. The divergence counts
+predate the alignment correction used for the core analysis.
+
+A contamination calculation (`analysis/contamination_check.R`)
+estimates a median polymorphism contribution of 4% of observed
+asymmetry (maximum 6.7%) under its assumptions. Directly masking
+polymorphic sites would provide a stronger check.
 
-A bound-based contamination check (analysis/contamination_check.R)
-puts realistic polymorphism contamination at a median 4% of observed
-asymmetry (worst 6.7%), with the high-asymmetry species that drive the
-signal nearly untouched—a bound, not a masked re-count, which
-remains the definitive version on the limits list.
 
 #figure(
   placement: top,
   image("results/vgp500/v1/figs/fig07_conversion.pdf", width: 100%),
   caption: [Pairwise GC asymmetry against the difference in $N_e$ between the
-  paired species; dashed line, the no-bias null.],
+  paired species for 326 eligible pairs. The dashed line marks zero.
+  The solid line and shaded 95% band describe ordinary regression on
+  the plotted points. The phylogenetic slope reported in the text
+  uses 325 independent contrasts.],
 ) <fig_gbgc_ne>
 
 
-== Within-genome recombination gradients: the local face of both forces
+== Within-genome recombination gradients
 
-Within a single genome, recombination's local effects on diversity are
-the compressor's local face, and the three species for which a
+The three species for which a
 recombination map could be joined to our assemblies—zebra finch
 (_Taeniopygia guttata_; population LDhelmet maps,
 #link("https://doi.org/10.1126/science.aad0843")[Singhal et al. 2015]),
@@ -1154,87 +973,39 @@ backbone (SweepGA default filtering), evaluated pooled,
 within-chromosome centered, and centered with window GC content
 partialled out (analysis/f6b_within_genome_triad.R). A practical
 caution: the one-to-one blocks carry on the order of 1--3 Mb of
-ountable sequence per 3 Mb window, so windows cannot shrink much below
+countable sequence per 3 Mb window, so windows cannot shrink much below
 this scale without losing countable substitutions—and a small genome
 then yields few windows per chromosome.
 
-The decomposition runs on four findings. (1) Both strata rise with
-recombination in both GC classes: pooled partial-GC finch $pi_"ch"$ $+0.24$ /
-$pi_"co"$ $+0.22$ (both $p < 4 times 10^(-6)$); within-chromosome GC-
-adjusted finch $pi_"ch"$ $+0.3022$ / $pi_"co"$ $+0.3029$ ($p = 2.3
-times 10^(-7)$ and $1.3 times 10^(-7)$)—identical to three decimals;
-chicken pooled $+0.34$ / $+0.28$ (both $p < 3 times 10^(-6)$),
-within-chromosome $pi_"ch"$ $+0.12$ ($p = 0.046$), $pi_"co"$ $+0.05$
-n.s., ratio $+0.06$ n.s.; stickleback null/weak both ways (within-chr
-$pi_"ch"$ $+0.21$ $p = 0.06$). This is the relief of linked selection
-(a process affecting both classes) by recombination—the local face of the
-force the census-axis survey measures between species. (2) No local
-W/S magnitude suppression appears anywhere: the single-site gBGC local
-prediction ($pi_"ch"$ depletes where recombination is intense) is
-not supported in any of the three species. (3) The pooled class-ratio association
-that had read as a local gBGC footprint is GC-content covariance, not
-conversion: the finch's raw ratio-rho correlation ($-0.20$, $p = 5.8
-times 10^(-4)$) falls to $+0.002$ ($p = 0.97$) under the GC control;
-stickleback $-0.06$ ($p = 0.64$); chicken $+0.03$ ($p = 0.70$).
-(4) The within-chromosome ratio footprint is real in the finch:
-$-0.2289$ ($p = 4.3 times 10^(-4)$), GC-adjusted—a composition-level
-signature on top of the shared magnitude lift, which is exactly the
-tract-coupling reading: proportional suppression of both strata
-(magnitude) with a differential W/S residue (composition). The sign is
-robust to window coarsening (3 Mb $-0.229$, $p = 4.3 times 10^(-4)$;
-6 Mb $-0.360$, $p = 1.3 times 10^(-4)$); rank statistics are
-transform-invariant, and finer windows await the raw LDhelmet map.
-
-The finch now shows the cleanest local gBGC evidence in the paper, and
-it is a composition-level signature (the ratio) on top of a shared
-magnitude lift—both faces of the paper's two forces visible together
-in one species at fine scale, but it is one species: the stickleback
-($-0.123$, $p = 0.48$) and chicken ($+0.043$, $p = 0.66$) are null at
-the same 6 Mb scale, and the chicken's pooled signal is mostly
-between-chromosome. Tract coupling is a plausible interpretation of
-the finch, not a demonstrated one. The local scale leaves the
-quantitative integration of the compression open (Discussion and
-Limits).
-
-
-== Reference anchors: yeast and insects live in different regimes
-
-The ceiling is not a universal number: $mu slash (u delta)$ is built from
-lineage-specific parameters, and the theory therefore predicts that taxa
-with very different conversion or mutation regimes should sit in visibly
-different places. These anchors are consistency checks, not tests—the
-yeast ceiling is negligible by construction and no single _Drosophila_
-or _Anopheles_ observation could violate the framework—but they are where
-the framework says its exceptions should be. We measured the yeast universe directly: 21 triploid
-isolates from the 167-isolate / 235-haplotype panel, phased into three
-haplotypes each and aligned pairwise with the identical one-to-one
-pipeline. Within-individual $pi$ ranges from $2 times 10^(-4)$ to
-$3.2 times 10^(-3)$ (median $1.4 times 10^(-3)$), with per-strain values
-reproducible to within a few-fold across the three pairwise comparisons. In yeast, direct measurements place $u_"eff"
-approx 10^(-2)$ per site per meiosis—conversion touches ~1% of the
-genome every meiosis—so the gBGC ceiling collapses to $1.65 times
-10^(-8) slash delta$ ($approx 9 times 10^(-8)$ at $delta = 0.18$):
-negligible. Yeast diversity is predicted to be drift- and
-admixture-dominated, and it is.
-
-The dipteran anchor is sharper still. Drosophila mutation rates ($approx
-2.8$--$5.5 times 10^(-9)$) against directly measured non-crossover
-conversion rates ($approx 2.1 times 10^(-8)$ per site) leave selection
-against weak alleles ineffective ($4 N_e u delta < 1$): gBGC never engages,
-consistent with its published absence in _D. melanogaster_. Drosophilid
-and culicid literature $pi$ values ($0.001$--$0.033$) sit where the
-drift regime puts them, unconstrained by any ceiling. As a within-modality
-check we aligned the primary and alternate haplotype assemblies of a
-single _Anopheles coluzzii_ individual: $pi = 0.0128$, matching published
-population estimates ($0.017$) for the same species.
-
-
-The vertebrate ceiling is thus a prediction about a parameter regime, not a
-universal constant. Supplementary Fig. 16 compares observed diversity across
-lineages; it neither assigns conversion regimes nor tests the predicted W/S
-ceiling.
-
-
+In the zebra finch, within-chromosome correlations with
+recombination after GC adjustment were $+0.3022$ for GC-changing and
+$+0.3029$ for GC-conserving diversity ($p=2.3 times 10^(-7)$ and
+$1.3 times 10^(-7)$). Both classes also showed positive pooled
+correlations in chicken ($+0.34$ and $+0.28$), which weakened within
+chromosomes ($+0.12$ and $+0.05$). In stickleback, within-chromosome
+evidence was weak ($+0.21$, $p=0.06$ for GC-changing diversity).
+These patterns are compatible with relief of linked selection.
+
+The finch class ratio behaved differently across scales. The pooled
+correlation of $-0.20$ fell to $+0.002$ after controlling for GC content
+($p=0.97$). Within chromosomes, the adjusted correlation was $-0.229$
+at 3 Mb ($p=4.3 times 10^(-4)$) and $-0.360$ at 6 Mb
+($p=1.3 times 10^(-4)$). The 6-Mb result did not recur in stickleback
+($-0.123$, $p=0.48$) or chicken ($+0.043$, $p=0.66$). This local
+composition signal in one species cannot identify tract transmission.
+
+== Reference observations in yeast and insects
+
+Figure S16 compares diversity measures across lineages. In 21 triploid
+yeast isolates from a 235-haplotype panel, pairwise alignments within
+individuals gave heterozygosity from $2 times 10^(-4)$ to
+$3.2 times 10^(-3)$ (median $1.4 times 10^(-3)$). A single
+_Anopheles coluzzii_ primary/alternate pair gave 0.0128, compared
+with a published population estimate of 0.017. Published dipteran
+estimates range from 0.001 to 0.033. Differences in sampling, ploidy
+and genomic compartment limit these comparisons. Assigning a lineage
+to a conversion regime would also require comparable estimates of
+coverage, conditional bias and mutation per generation.
 
 == Supplementary limits and sensitivities
 
@@ -1253,25 +1024,17 @@ the same 515-entry dataset:
 - *Reproductive skew* (variance in offspring number) and metapopulation
   structure both compress $N_e$ against $N_c$ in both GC classes.
 
-- *Census measurement error* attenuates the $pi$–$N_c$ slope; abundance
-  models, stock assessments and literature totals carry order-of-
-  magnitude errors, and the extreme census tail (lanternfish,
-  $N_c approx 10^(12)$–$10^(13)$, from a single 2026 reference) anchors
-  the right end of the axis. A drop-tail sensitivity for the $pi$–$N_c$
-  regression is still required.
-
-- *The divergence axis* (substitution asymmetry) is still computed on
-  pre-correction alignments; all clean-set numbers here exclude
-  saturated-junk species, but the pipeline should be rebuilt on the
-  corrected backbone. Alignment retained fraction is currently reported
-  against $pi$; it should also be reported against $N_c$, since
-  high-diversity species losing more one-to-one sequence could let
-  alignability contribute to the compression. Within-individual
-  heterozygosity is not population $pi$: inbreeding and population
-  structure enter the mapping from one diploid to a species, and the
-  cap/plateau result should be shown robust on the published-$pi$
-  concordance subset and after excluding likely captive or inbred
-  individuals.
+- *Census uncertainty* can change the upper-tail slopes. The
+  sensitivity analysis varies the toad estimate and removes both
+  flagship entries (Table S15). It does not propagate uncertainty
+  through the entire census axis.
+
+- *Alignment and sampling.* The divergence counts use earlier alignments.
+  Figure S8 shows the association of retained coverage with whole-alignment
+  heterozygosity. If divergent sequence is preferentially lost, the
+  estimated edge may be compressed. Inbreeding and population structure
+  can also change the relationship between one individual's
+  heterozygosity and population diversity.
 
 - *The compartment thresholds* (1 Mb windows; species-relative density
   and spectrum cut-offs) are operational. The 100 kb census is computed
@@ -1280,18 +1043,17 @@ the same 515-entry dataset:
   (ancient saturated polymorphisms look like junk on the spectrum
   statistic).
 
-- *CpG asymmetry in the strata:* the polymorphism $pi_"ch"$ includes
-  CpG transitions (the fastest W→S class) while the divergence
-  asymmetry excludes CpG and the composition nulls are CpG-excluded
-  approximations; the measured cap_ch therefore carries CpG
-  hypermutability that the pure gBGC-tract theory object does not, and
-  the cap-vs-ceiling height comparison inherits a CpG-content caveat.
-
-- *Effective $u$* remains the one unmeasured parameter of the ceiling;
-  the core cap implies $u delta approx 7.9 times 10^(-7)$ at $mu =
-  10^(-8)$, a factor $approx 1.78$ below the measured central $1.40 times
-  10^(-6)$—yet inside the wider sensitivity interval $[0.004,
-  0.018]$. The implied crossover sits above most of the sampled
+- *CpG sites.* Polymorphism counts include CpG transitions, whereas
+  divergence asymmetry excludes CpGs and the composition nulls use
+  CpG-excluded approximations. This affects comparisons of the
+  GC-changing upper scale with the calculated bound.
+
+- *Effective coverage.* With $mu=10^(-8)$ the upper GC-changing
+  reference implies $u delta approx 7.9 times 10^(-7)$, about 1.78-fold
+  below the central $1.40 times 10^(-6)$. The corresponding
+  heterozygosity scale of 0.0127 falls inside the wider sensitivity
+  range $[0.004,0.018]$.
+  The implied crossover sits above most of the sampled
   derived-$N_e$ range ($N_e^* approx 1 \/ (4 u delta) approx 1.8 times
   10^(5)$ from the measured central parameters)—yet near-edge species
   exist at derived $N_e$ far below it (Mantella), so either their true
@@ -1310,7 +1072,7 @@ the same 515-entry dataset:
 - *The substitution-level association is relative and per-clade
   fragile.* On one row per pair, pairwise GC asymmetry rises with the
   coalescent-$N_e$ difference between the compared species (pooled PGLS
-  $+0.054$ per decade, $p = 3.7 times 10^(-9)$, $n = 325$ pairs;
+  $+0.054$ per decade, $p = 3.65 times 10^(-9)$, 325 contrasts from 326 pairs,
   clustered sensitivity $+0.036$, $p = 0.0018$). Per-clade slopes are
   method-dependent and exploratory; only fish survives both versions. No
   clade-uniform claim, and no per-species census-axis claim, is made from
@@ -1415,20 +1177,15 @@ fitted to total $pi$ is a *phenomenological envelope* sharing the functional
 form, not the prediction itself. Both are reported, and the face of each is
 stated.
 
-_On total core $pi$_ (main Fig. 1), the quantity the survey and the paradox are
-both about, we fit that form to an upper quantile rather than to the middle
-of the cloud (Methods); each species is weighted by $log_(10) N_c$, a mild
-preference for the more equilibrated large-census populations, which leaves
-257 of 275 species effectively in play. The fitted asymptote is $A = 0.015$,
-which is $0.91 L$: the envelope and the empirical limit are the same number
-to within one part in ten. Fitting to the median instead ($tau = 0.5$)
-returns $A = 0.0037$, far below the limit, because a bound fitted to a
-typical value tracks the typical value; the estimate converges as the
-quantile level rises (Supplementary Table 1).
-
-_On the theory's own stratum_, the same procedure returns the W/S ceiling
+For total core heterozygosity (main Fig. 1) each entry receives weight
+proportional to $log_(10) N_c$. The effective sample size under these
+weights is 257 of 275. The fitted asymptote is $A=0.015$, about 9%
+below the historical reference $L$. At the median the same functional
+form gives $A=0.0037$ (Table S1).
+
+_On the GC-changing stratum_, the same procedure returns the W/S ceiling
 $mu \/ (u delta) = 0.0122$, i.e. $u delta = 8.2 times 10^(-7)$ (Methods;
-Supplementary Fig. 12 and Fig. 3). Its total-$pi$ equivalent at the median
+Supplementary Fig. S18 and main Fig. 3). Its total-$pi$ equivalent at the median
 diversity share $f_("ch") = 0.835$ is $0.0146$—close to, but not
 identical with, the descriptive total-core asymptote of $0.015$, which is
 what one expects when a stratum prediction and a two-stratum envelope are
@@ -1444,8 +1201,8 @@ conversion strength about two-thirds of the measured central value. Three
 routes agree on that factor—the cap at the frontier ($u delta = 7.9 times
 10^(-7)$), the high-census one-sided envelope ($8.2 times 10^(-7)$) and this
 quantile fit ($8.2 times 10^(-7)$)—so the height budget is not an artifact
-of one estimator, and it does not close: the frontier sits a little above the
-central measured prediction, inside the measured uncertainty.
+of one estimator. The observed edge exceeds the central prediction by
+about 70% and lies inside the wider sensitivity range.
 
 
 
@@ -1481,16 +1238,12 @@ Methods and Supplementary Figs. 12--13.
 
 == Survey construction and published-pi concordance
 
-We constructed a uniform primary-data survey across the vertebrate tree:
-within-individual heterozygosity measured
-by a single modality for every species—phased diploid assemblies (haploid
-assembly 1 vs haploid assembly 2 of the same individual), aligned
-whole-genome and reduced to exact one-to-one syntenic blocks on both axes.
-The survey covers 527 primary/alternate assembly pairs and 515
-pair-derived labels (503 named vertebrates, 11 named non-vertebrates and
-one unresolved label); 523 pairs were processed in both alignment
-directions (median forward/reverse discrepancy 1.2%), with a median of
-69.7% of each assembly's bases retained in the one-to-one set. Triage
+The survey includes 527 pairs of assemblies assigned to 515 labels
+(503 named vertebrates, 11 named non-vertebrates and one unresolved
+label). For the exact one-to-one filter, 523 pairs had estimates in
+both directions. The median relative SNV discrepancy was 2.92%
+(Figure S7) and median target coverage was 69.7%. The core census
+analysis uses the separate SweepGA alignment set. Triage
 removed one non-heterozygosity comparison and set aside 52 named labels
 (segmental-duplication screen candidates, high-divergence pairs with
 unconfirmed biosample identity, and direction-inconsistent pairs) into a
@@ -1498,10 +1251,8 @@ sensitivity set; 463 primary rows remain (462 named plus the unresolved
 label). The primary table has five named non-vertebrates (four
 ascidiaceans and one asteroid) and the unresolved class-NA row; six
 additional named non-vertebrates are in the set-aside tract labels. All non-vertebrate and unresolved rows are excluded from vertebrate
-claims. The screen is a coarse triage, not a junk filter:
-retained-haplotig contamination can pass it (the great white shark at
-11.6% dirty, survey $pi = 0.07$); the compartment partition is what
-removes junk from the strata on which the limit and caps are defined.
+claims. The aggregate screen can retain divergent
+haplotigs. The compartment analysis assesses this source of heterogeneity.
 The estimand is within-individual heterozygosity between two haplotypes
 of one individual, not population $pi$. The mapping to the population
 quantity in Lewontin's paradox carries factor-$approx 2$ uncertainty:
@@ -1543,7 +1294,7 @@ envelope is $approx 1.8$ times higher—$0.012155$ from the
 high-census one-sided fit of the next section, and $0.012659$ as the
 survey maximum, which is fit-free; only _Spea bombifrons_ exceeds the
 fitted envelope—and the envelope stays inside the wider sensitivity interval
-$[0.004, 0.018]$ (Supplementary Fig. 14). The height budget
+$[0.004, 0.018]$ (Supplementary Fig. S18). The height budget
 below quantifies the factor: $approx 1.78$ before estimator
 calibration and $1.35$ after. The reading consistent with all of this
 is a plateau approached from below, with the envelope's owner open.
@@ -1675,12 +1426,13 @@ description, not a confidence interval, and does not propagate the
 lanternfish model's uncertainty or the other census errors.
 
 The binned check uses half-decade bins with at least four entries. On the
-original whole-alignment $pi_"snv"$ there are 14 eligible bins (270
-species), giving slopes $0.0655$ (q90) and $0.0391$ (maximum). On screened
-core values strictly above $10^4$ there are ten complete bins (167
-species), giving $0.0871$ (q90) and $0.0094$ (maximum). These are
-different responses and samples from the original q90 test; they are not
-interchangeable.
+survey SNV estimates there are 14 eligible bins (270 entries). Of
+these entries, 81 use core values, 185 use whole-alignment values and
+four retain original estimates. The slopes are 0.0655 for the 90th
+percentile and 0.0391 for the maximum. On screened core values strictly
+above $10^4$ there are ten eligible bins (167 entries), giving 0.0871
+and 0.0094, respectively. Both the sample and the diversity measure
+change between comparisons.
 
 The crossover calculation uses the proxy $N_(e,c o) = pi_(c o) \/
 (4 mu_(c o))$. With $mu_(c o) = 10^(-8)$, no screened species reaches
@@ -1796,7 +1548,7 @@ Script and full parameter table:
 #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_scaling_fit.tsv")[central_gbgc_scaling_fit.tsv].
 
 
-== Conversion intensity and coalescent effective size
+== Measuring pairwise GC asymmetry
 
 $N_e$ is estimated from
 heterozygosity at GC-conserving sites only,
@@ -1821,10 +1573,10 @@ no per-species census-axis claim is made from this statistic. Class
 labels are pooled before those exploratory fits (ray-finned,
 cartilaginous and jawless fishes to *fish*; Reptilia, Squamata and
 Testudines to *reptilia*; mammalia, aves and amphibia kept). Inputs and
-results: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/ne_gccons.tsv")[results/vgp500/v1/ne_gccons.tsv],
+results: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/ne_gccons_swdef.tsv")[results/vgp500/v1/ne_gccons_swdef.tsv],
 #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/divergence_v2.tsv")[results/vgp500/v1/divergence_v2.tsv];
 analysis scripts: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/pairwise_asym_pgls.R")[analysis/pairwise_asym_pgls.R],
-#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/fig20_ne_vs_gbgc.R")[analysis/fig20_ne_vs_gbgc.R].
+#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/fig04_remaining.R")[analysis/fig04_remaining.R].
 
 
 == Yeast and dipteran anchors
@@ -1893,8 +1645,8 @@ conclusion is unchanged: neither stratum saturates in the bulk.
 
 == Formalization
 
-The argument is machine-checked in a 19-module Lean 4 library (depending
-on Mathlib) at #link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/lean/src/LewontinParadox")[`lean/src/LewontinParadox`].
+The algebra is machine-checked in a Lean 4 library (18 modules and a root
+file, depending on Mathlib) at #link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/lean/src/LewontinParadox")[`lean/src/LewontinParadox`].
 It contains, with no `sorry`, the marginal-coalescent invariance
 (neutrality of unbiased conversion), the gBGC
 strength and its $N_e$-linearity, the composition equilibrium, the
@@ -1920,11 +1672,9 @@ and `AsymmetricMutation.heterozygosity_le_ceiling` proves the corrected
 bound $pi_(W/S) <= mu_(S arrow W) \/ (u delta)$. The Lean library does
 not establish sequence-dependent D-loop survival, preferential
 transmission of higher-GC haplotypes, passenger reversal under the
-physical model, or a genome-wide ceiling for every variant class. The
-joint-transmission
-program at coupled sites (the frequency of joint repair, the persistence
-of linkage, coalescence at coupled sites) remains the open next module—
-the seed of the extension, not the extension. The Kingman mean
+physical model, or a genome-wide ceiling for every variant class. We have yet to model how often
+linked sites undergo joint repair, how long their association persists
+and how both processes affect their genealogies. The Kingman mean
 $E[T_"MRCA"] = 2 N_e$ is the single imported probabilistic hypothesis.
 Alongside it stand the *modeling inputs* of the balance:
 `wsDiversityStrong`, `equilibriumAT` and `s_eff` are definitions in
@@ -1944,3 +1694,16 @@ declaration.
 ```sh
 cd lean && ./ci.sh
 ```
+
+== Tract-length sensitivity of linear exposure
+
+#figure(
+  image("results/vgp500/v1/figs/figS_exposure_length.pdf", width: 100%),
+  caption: [Sensitivity of the mean squared linear response to tract
+  length. For each haplotype-labelled entry we sum squared responses
+  over all callable variants, divide by their count, then normalize by
+  that entry's human-mixture estimate. The dotted line marks equal
+  estimates. This statistic combines nucleotide classes and differs
+  from the W/S reinforcement contrast in main Figure 5D.
+  `analysis/fig05_exposure.R`.],
+) <fig_length_linear>
`````
