#!/usr/bin/env python3
"""Write deterministic Stage 1 evidence record."""
from __future__ import annotations
import hashlib, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DISC = REPO / ".pi/dialectic/runs/d-20270101T193035-3ff8dd96/discoveries/stage-1.md"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def jload(name):
    with open(HERE / name) as fh:
        return json.load(fh)


def main():
    outputs = [
        "README.md", "stage1_model_spec.json", "stage1_admissibility.tsv",
        "stage1_mutation_nesting.tsv", "stage1_limit_cases.tsv",
        "stage1_nesting_map.tsv", "stage1_class_autonomy.tsv",
        "stage1_generator_checks.tsv", "stage1_symmetry_checks.tsv",
        "stage1_identifiability.tsv", "stage1_identifiability.json",
        "stage1_boundary_cases.tsv", "stage1_switching_checks.tsv",
        "stage1_mixture_identifiability.tsv",
        "stage1_stationary_exponents.json", "stage1_analysis_summary.json",
        "stage1_validation.tsv", "stage1_validation.json",
        "stage1_checks.json", "stage1_source_manifest.json",
    ]
    code = ["model.py", "analysis.py", "validation.py", "checks.py",
            "render_stage1_report.py", "make_manifest.py", "make_evidence.py",
            "reproduce_all.sh"]
    assert all((HERE / f).is_file() for f in outputs + code)
    txt = DISC.read_text()
    for h in ("## Findings", "## Surprises", "## Open questions"):
        assert h in txt, h
    report = (REPO / "docs/four-base-plateau-stage1.md").read_text()
    readme = (HERE / "README.md").read_text()
    for phrase in ["A,T,G,C", "0.50109423393", "0.00328449977395", "1e-12",
                   "7.31679166072e-12", "624.580241886", "158/158", "21/21", "0.010837",
                   "M=4", "W/S-only", "Stage 6", "switching", "mixture", "p=0.0045", "1e11/1e13",
                   "mutation_linear_stationary", "p=0.995", "0.0045", "conditional-slice", "p_bg=0"]:
        assert phrase.lower() in report.lower() or phrase.lower() in readme.lower(), phrase
    val = jload("stage1_validation.json")
    chk = jload("stage1_checks.json")
    spec = jload("stage1_model_spec.json")
    man = jload("stage1_source_manifest.json")
    ev = dict(
        stage="four-base-plateau-stage1",
        dialectic_run="d-20270101T193035-3ff8dd96",
        goal="myde13vv-uhpgtu",
        discovery_note=".pi/dialectic/runs/d-20270101T193035-3ff8dd96/discoveries/stage-1.md",
        discovery_note_sha256=sha(DISC),
        discovery_headings=["## Findings", "## Surprises", "## Open questions"],
        base_branch_head="55fd072",
        commands=["bash analysis/four_base_plateau_stage1/reproduce_all.sh"],
        outputs={f: sha(HERE / f) for f in outputs},
        docs_report={ "docs/four-base-plateau-stage1.md": sha(REPO / "docs/four-base-plateau-stage1.md")},
        code={f: sha(HERE / f) for f in code},
        source_manifest="stage1_source_manifest.json",
        source_files_hashed=len(man["source_files"]),
        validation=dict(n_checks=val["n_checks"], n_passed=val["n_passed"],
                        all_validations_passed=val["all_validations_passed"]),
        checks=dict(n_checks=chk["n_checks"], n_passed=chk["n_passed"],
                    all_checks_passed=chk["all_checks_passed"]),
        scope=dict(
            historical_files_modified=False,
            manuscript_modified=False,
            empirical_validation_claimed=False,
            census_reclassification_performed=False,
            model=spec["copy_preference"]["definition"],
            mutation=spec["mutation"]["transition_matrix"],
            finite_population=spec["exact_finite_population"]["transition"]),
        clean_checkout_note="clean_checkout_evidence.json is added in an evidence-only follow-up naming the tested package commit.",
    )
    with open(HERE / "stage1_evidence.json", "w") as fh:
        json.dump(ev, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps({"evidence_written": "stage1_evidence.json",
                      "outputs_hashed": len(outputs),
                      "code_files_hashed": len(code),
                      "validation_checks": val["n_checks"],
                      "headline_checks": chk["n_checks"]}, indent=2))


if __name__ == "__main__":
    main()
