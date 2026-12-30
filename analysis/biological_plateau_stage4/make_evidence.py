#!/usr/bin/env python3
"""Create a deterministic short evidence record tying Stage 4 deliverables to paths, commands and measurements."""
from __future__ import annotations
import os, json, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S4 = HERE
DISC = os.path.join(REPO, ".pi", "dialectic", "runs", "d-20261229T121003-2056f532", "discoveries", "stage-4.md")

def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def main():
    outputs = [
        "stage4_benchmark_sensitivity.tsv", "stage4_benchmark_sensitivity.json",
        "stage4_site_set_observations.tsv", "stage4_site_set_thresholds.tsv",
        "stage4_site_set_extremes.tsv", "stage4_site_set_summary.json",
        "stage4_residual_bounds.tsv", "stage4_residual_bounds.json",
        "stage4_focal_bounds.tsv", "stage4_focal_bounds.json",
        "stage4_census_endpoint.tsv", "stage4_census_endpoint.json",
        "stage4_dispositions.tsv", "stage4_dispositions.json",
        "stage4_validation.tsv", "stage4_validation.json",
        "stage4_checks.json",
    ]
    code = ["stage4_stress.py", "validation.py", "checks.py", "make_evidence.py", "reproduce_all.sh"]
    bs = json.load(open(os.path.join(S4, "stage4_benchmark_sensitivity.json")))
    ss = json.load(open(os.path.join(S4, "stage4_site_set_summary.json")))
    rs = json.load(open(os.path.join(S4, "stage4_residual_bounds.json")))
    fs = json.load(open(os.path.join(S4, "stage4_focal_bounds.json")))
    es = json.load(open(os.path.join(S4, "stage4_census_endpoint.json")))
    disp = json.load(open(os.path.join(S4, "stage4_dispositions.json")))
    val = json.load(open(os.path.join(S4, "stage4_validation.json")))
    chk = json.load(open(os.path.join(S4, "stage4_checks.json")))
    ar = rs["scopes"][0]
    ev = dict(
        stage="biological_plateau_stage4",
        dialectic_run="d-20261229T121003-2056f532",
        discovery_note=os.path.relpath(DISC, REPO),
        discovery_note_present=os.path.isfile(DISC),
        commands=[
            "python3 analysis/biological_plateau_stage4/stage4_stress.py",
            "python3 analysis/biological_plateau_stage4/validation.py",
            "python3 analysis/biological_plateau_stage4/checks.py",
            "python3 analysis/biological_plateau_stage4/make_evidence.py",
            "bash analysis/biological_plateau_stage4/reproduce_all.sh"],
        code_files={f: sha(os.path.join(S4, f)) for f in code if os.path.isfile(os.path.join(S4, f))},
        output_files={f: sha(os.path.join(S4, f)) for f in outputs},
        deliverables={
            "D1_robustness_and_tension_disposition_work": {
                "code": ["stage4_stress.py", "validation.py", "checks.py"],
                "outputs": ["stage4_benchmark_sensitivity.tsv", "stage4_benchmark_sensitivity.json",
                            "stage4_site_set_thresholds.tsv", "stage4_site_set_summary.json",
                            "stage4_residual_bounds.tsv", "stage4_residual_bounds.json",
                            "stage4_focal_bounds.tsv", "stage4_focal_bounds.json",
                            "stage4_census_endpoint.tsv", "stage4_census_endpoint.json",
                            "stage4_dispositions.tsv", "stage4_dispositions.json"],
                "measurements": {
                    "benchmark_definitions": 4,
                    "benchmark_median_over_exact_range": [0.3992037369531553, 0.4124527187877961],
                    "benchmark_matched_below_counts": [85, 87, 89, 85],
                    "site_representative_envelope": ss["representative_envelope"],
                    "site_all_recovered_envelope": ss["all_recovered_envelope"],
                    "site_gap_representative": ss["gap_representative"],
                    "site_gap_all_recovered": ss["gap_all_recovered"],
                    "residual_all187_callable": ar["residual_callable"],
                    "residual_unmatched_combined_upper": ar["unmatched_combined_bound_hi"],
                    "residual_upper_below_required": ar["upper_below_required"],
                    "focal_f_min_representative": fs["f_min_to_exclude_required"]["representative"],
                    "focal_f_min_all_recovered": fs["f_min_to_exclude_required"]["all_recovered"],
                    "census_endpoint_shift": es["endpoint_minus_truncated"]}},
            "D2_short_evidence_record": {
                "path": "analysis/biological_plateau_stage4/stage4_evidence.json",
                "report": "docs/biological-plateau-stage4.md",
                "discovery_note": os.path.relpath(DISC, REPO),
                "validation_checks": val["n_checks"],
                "headline_checks": chk["n_checks"]},
            "D3_explicit_disposition_each_tension_or_open_question": [
                {"id": d["id"], "disposition": d["disposition"], "evidence": d["evidence"],
                 "finding": d["finding"], "remaining": d["remaining"]} for d in disp]},
        validation=dict(all_validations_passed=val["all_validations_passed"], n_checks=val["n_checks"]),
        checks=dict(all_checks_passed=chk["all_checks_passed"], n_checks=chk["n_checks"]))
    json.dump(ev, open(os.path.join(S4, "stage4_evidence.json"), "w"), indent=2)
    print(json.dumps({"evidence_written": "stage4_evidence.json", "discovery_note_present": ev["discovery_note_present"],
                      "outputs_hashed": len(outputs), "dispositions": len(disp)}, indent=2))

if __name__ == "__main__":
    main()
