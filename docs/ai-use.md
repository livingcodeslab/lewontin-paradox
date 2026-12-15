# AI-assisted analysis: disclosure record

Verified against local session metadata on 2026-12-14 by the authors.
The roles below were confirmed by the author. No prompts, transcripts or
run logs are reproduced here.

## Roles

**The author wrote and owns the paper.** Erik Garrison designed the
study, wrote the manuscript and the figures, directed the analyses,
reviewed and managed the work, and takes responsibility for its content.
The submitted text was drafted by the author. AI systems were used for
the computational analysis and for a separate review of the argument,
analyses and text.

**Production analyses used pi.dev.** All analysis work ran through the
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

**One final review session used the OpenAI web interface.** The author
used **OpenAI GPT-6.3 Astra** — and **GPT-6.2 Astra** — through the
OpenAI web interface, not through pi, for final copy-editing guidance,
final editing guidance and design guidance, including a review of the
argument, analyses, code and figures. The archived review of the local
phase permutation (`docs/phase2-review-82f8a21/`) was prepared by the
author using GPT-6.3 Astra.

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

> AI coding agents implemented and ran the analysis code under the
> author's direction. We tested the local-phase permutation on synthetic
> data, checked alignment-boundary handling, and repeated affected
> analyses after correcting the code. `docs/ai-use.md` records tool
> roles, versions and dates.

## Declaration for the submission system

> E.G. designed the study, wrote the manuscript and figures, directed
> the analyses and takes responsibility for the work. AI coding agents in
> pi.dev, on LunaRoute-served models (DeepSeek-V4.1-Flash including the
> 1214 build, GLM-5.3 and GLM-5.3-Flash, Amazon Ergo, Muse-Spark-Open),
> implemented and ran the analyses, tests and figure preparation in
> November–December 2026. A separate OpenAI web-interface review
> (GPT-6.3 Astra, GPT-6.2 Astra) gave final copy-editing and design
> guidance and identified errors in the local phase permutation and
> alignment-boundary handling, which were corrected. The submitted text
> was drafted by the author. The analysis code, tests and supporting
> documentation are available at [release and persistent identifier].

For Proceedings B the same disclosure belongs in Details & Comments and
in the manuscript. For bioRxiv, retain the same account; the
journal-specific portal field is not a bioRxiv requirement.
