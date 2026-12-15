# AI-assisted analysis: disclosure record

The authors checked the production model record against local session
metadata on 2026-12-14. This note also describes contributions from
external review. No prompts, transcripts or run logs are reproduced here.

## Roles

Erik Garrison, Shuo Cao and Farnaz Salehi designed the study and
directed the analyses. Erik Garrison led manuscript preparation.
The authors are responsible for the work.
The model identifiers below are from the original production record.
The separate review contributed proposed text, code and figure edits.
It also contributed the exploratory analysis of the Icelandic pedigree
tables and the component-specific upper-edge regressions.

**Production analyses used pi.dev.** The production analysis ran through the
pi coding-agent runtime on models served by LunaRoute. For these tools the
author's identification is the LunaRoute model identifier; no separate
deployment hash was recorded in the session metadata.

| LunaRoute model identifier | Author-facing name | Months observed |
|---|---|---:|
| `deepseek-4.1-flash`, `deepseek-4.1-flash-1214` | DeepSeek-V4.1-Flash (including a small amount of the 1214 build) | 2026-11, 2026-12 |
| `glm-5.3`, `glm-5.3-flash` | GLM-5.3 | 2026-11, 2026-12 |
| `ergo` | Amazon Ergo | 2026-12 |
| `muse-spark-open` | Muse-Spark-Open | 2026-12 |

Background-variant identifiers (`glm-5.3-background`, `ergo-background`)
appeared in the same sessions and are treated as the same models.

**Secondary review through the OpenAI web interface.** The authors
used GPT-6.3 Astra and GPT-6.2 Astra to review the argument, analyses,
code and figures. The review included numerical checks, sensitivity
analyses and suggested revisions to the text and figure design. The
abstract incorporates wording from the author-review patch in
`notes/Lewontins-Plateau-author-pass-bf07887.md`. The archived review
of the local phase permutation (`docs/phase2-review-82f8a21/`) was
prepared by the author using GPT-6.3 Astra.

## What the review changed

The review identified two real defects in the phase-analysis code: the
local sign permutation overwrote the focal W/S sign instead of
conditioning on it, and a match-only alignment record could carry a
valid length into the next record. The production workflow applied the
corrections in commit `5ef98ae`, fixed the related W/S histogram
normalisation, and regenerated all 527 pair outputs in commit `cbfddde`.
Regression tests and the independent null calibration are retained at
those commits and in `analysis/phase2/` and
`docs/phase2-review-82f8a21/`. The review also proposed figure-layout
changes, including the present arrangement of Figure 5 and the survey
supplementary figures.

## Methods passage (in the manuscript)

The manuscript carries this passage in Methods:

> AI coding agents implemented and ran analysis code under the authors’ direction. We tested the local-phase permutation on synthetic
> data, checked alignment-boundary handling, and repeated affected
> analyses after correcting the code. `docs/ai-use.md` records tool
> roles, versions and dates.

## Declaration for the submission system

> E.G., S.C. and F.S. designed the study and directed the analyses. AI coding agents in
> pi.dev, on LunaRoute-served models (DeepSeek-V4.1-Flash including the
> 1214 build, GLM-5.3 and GLM-5.3-Flash, Amazon Ergo, Muse-Spark-Open),
> helped implement and run analyses, test code, prepare figures and
> edit the manuscript in November–December 2026. We used the OpenAI
> web interface (GPT-6.3 Astra and GPT-6.2 Astra) for secondary review
> of the argument, code and results, numerical checks, proposed
> sensitivity analyses, figure design and revisions to the text,
> including the abstract. The review also contributed code and exploratory
> analyses of the Icelandic pedigree data and component-specific upper
> edges. This review identified errors in the local
> phase permutation and alignment-boundary handling. We corrected both
> and reran the affected analyses. The authors take responsibility for
> the manuscript and its conclusions.

For Philosophical Transactions B the same disclosure belongs in the
submission system and in the manuscript. For bioRxiv, retain the same account; the
journal-specific portal field is not a bioRxiv requirement.
