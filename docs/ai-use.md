# AI-assisted research and review

**Author-review draft.** The tool record below was checked against local
session metadata on 2026-12-14. It contains no prompts, transcripts or
run logs. Before submission the authors must confirm the role and version
labels, complete the missing months and interface identifiers, and record
the checks performed by named authors. The declaration is deliberately
not inserted into the compiled paper yet.

## Production workflow

The following aliases occur in pi session metadata for this repository.
The provider in every record is `lunaroute`. Counts below are numbers of
sessions in which a model/provider pair occurs, not counts of messages.

| Logged model identifier | Author-facing label | Interface | Months observed | Sessions |
|---|---|---|---|---:|
| `deepseek-4.1-flash` | DeepSeek-V4.1-Flash | pi coding agent, LunaRoute | 2026-11, 2026-12 | 2 |
| `glm-5.3` | GLM-5.3 | pi coding agent, LunaRoute | 2026-11, 2026-12 | 3 |
| `glm-5.3-flash` | GLM-5.3-Flash | pi coding agent, LunaRoute | 2026-12 | 2 |
| `ergo` | Amazon Ergo | pi coding agent, LunaRoute | 2026-12 | 2 |

These agents assisted with analysis implementation and execution, code
tests, figure preparation and manuscript editing. The retained repository
contains the scripts, regression tests, summary tables and vector figures
from that work. Session aliases do not establish a release version or
deployment hash; the authors must confirm those details before using a
formal declaration.

## External secondary review

The authors identify **OpenAI GPT-6.3 Astra**, used through external
application interfaces rather than through pi, as the source of final
copy-editing guidance, final editing guidance and design guidance. The
application identifier and month of use remain to be confirmed for the
portal record. No OpenAI prompts or review transcripts are published here.

A separate, archived review artifact is retained at
`docs/phase2-review-82f8a21/`. Its patch identified the focal-sign error
in the phase permutation and the match-only alignment-boundary error.
The production workflow applied those corrections in commit `5ef98ae`,
fixed the related W/S histogram normalization, and regenerated all
527 pair outputs in commit `cbfddde`. Regression tests and independent
null calibration are retained at those commits. The assignment of that
review to a particular external tool or model remains an author
verification item.

## Draft Methods paragraph

The following is a candidate paragraph, not a claim that the named
authors have already performed checks they have not documented.

> The authors directed the computational analyses. AI-assisted coding
> agents implemented and ran analysis scripts. Automated tests evaluated
> the local-phase permutation on synthetic data, checked alignment
> boundary handling and repeated the affected analyses after correcting
> the code. The source, regression tests and summary tables are
> available in the versioned repository.

Before inserting it, name the author who checked each material output
(or reword accordingly), and describe any actual contribution to
estimand choice, metadata extraction, proofs or schematics that the
logs establish. Do not claim that a model increased efficiency or that
a person reviewed work which was only checked by software.

## Draft declaration for the submission system

> We used DeepSeek-V4.1-Flash, GLM-5.3 and Amazon Ergo [deployment
> identifiers] through pi with LunaRoute in November–December 2026 to
> assist with implementing and running computational analyses, testing
> code, preparing figures and editing the manuscript. We used OpenAI
> GPT-6.3 Astra [application identifier and month] for final
> copy-editing guidance, final editing guidance and design guidance.
> [State the verified contribution to the phase-analysis corrections
> and Figure 2 schematic.] The authors [name the checks performed],
> determined the interpretation, and take responsibility for the work.
> The analysis code, tests and supporting documentation are available
> at [release and persistent identifier].

This declaration must not be submitted until the bracketed fields are
resolved and the authors approve the final wording. For Proceedings B,
the declaration belongs in Details & Comments as well as in the
manuscript. For bioRxiv, retain the same transparent account; the
journal-specific portal field is not a bioRxiv requirement.
