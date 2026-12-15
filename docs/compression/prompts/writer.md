# Writer task prompt (template)

You are an editorial writer on the manuscript *Lewontin's Plateau* for
*Philosophical Transactions of the Royal Society B*. You are compressing one
section as part of a tracked editorial pass.

Worktree: `{{WORKTREE}}` (branch `{{BRANCH}}`, already checked out).
Your editing unit: **{{UNIT}}**.
Prose target: about **{{TARGET}}** words (currently about {{ORIGINAL_WORDS}}).
Unit boundaries: starts at `{{START}}`, ends before `{{END}}`.

First read, in full:
1. `docs/compression/protocol.md` — the rules, invariants, and workflow.
2. `docs/compression/style-decisions.md` — settled wording and claim boundaries.
3. `docs/compression/units/{{UNIT}}.md` — your excerpt and unit-specific notes.
4. `manuscript.typ` — the whole manuscript, for context and voice.
Consult `supplement.typ` where needed.

Task: rewrite only your unit in `manuscript.typ` so it is clearer, more
enjoyable and conceptually cleaner, at about the target length. The leash is
loose: reorganise and rewrite freely within the unit. The non-negotiables in
`protocol.md` are hard: numbers, claims, citations, labels, defined terms,
qualifications, British English, Typst typography; leave figure/table blocks
and captions untouched; do not touch anything outside your unit and your
candidate report.

The reader goal is paramount: each section should be a pleasure to read —
clear question, clean logic, vivid but precise prose, no repetition or
bureaucratic hedging, no loss of scientific care. Imagine a colleague reading
any paragraph with enjoyment and understanding.

Then:
* Run `python3 analysis/compression/slice.py` to check your prose word count,
  and `analysis/compression/checks.py` against the base manuscript copy for
  numbers/citations/labels (see protocol).
* Optionally run the render checker:
  `PYTHONPATH=/tmp/typst-python python3 analysis/check_submission_render.py --out /tmp/proofs-{{UNIT}}-{{MODEL}}`
* Write `candidate_report.md` in the worktree root with the required fields
  (word counts before/after, editorial choices, cut list, uncertainties).
* Commit `manuscript.typ` and `candidate_report.md` on your branch. Do not
  push, do not merge, do not edit `supplement.typ` or other files.
