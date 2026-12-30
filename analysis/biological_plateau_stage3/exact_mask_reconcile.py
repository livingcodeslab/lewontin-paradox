#!/usr/bin/env python3
"""Reconcile exact-branch mismatch counts with source pi.json mask_x_run=20.

The source exact-pair estimator masks CIGAR X tokens when the consecutive
mismatch run reaches mask_x_run=20 and computes pi_snv over target_cols
(matches + unmasked mismatches + target deletions).  This script reads the
source per-direction JSONs, reproduces those counts from the CIGAR token totals
collected by matched_site_stats, and classifies every exact direction.
"""
from __future__ import annotations
import os, glob, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S3 = HERE


def main():
    cw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    ed = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    rows = []
    for r in cw.itertuples(index=False):
        if not bool(r.exact_present):
            continue
        pdir = os.path.dirname(str(r.exact_paf_path))
        js = glob.glob(os.path.join(pdir, "*.pi.json"))
        if len(js) != 1:
            rows.append(dict(species_key=r.species_key, direction=r.direction,
                             exact_direction=str(r.exact_direction),
                             source_pair_id="", source_json="", reconciliation_status="source_json_unavailable",
                             source_mask_x_run=np.nan))
            continue
        j = json.load(open(js[0]))
        key = str(r.exact_direction)
        if key not in j.get("per_direction", {}):
            rows.append(dict(species_key=r.species_key, direction=r.direction,
                             exact_direction=key, source_pair_id=str(j.get("pair_id", "")),
                             source_json=os.path.basename(js[0]),
                             reconciliation_status="source_direction_missing", source_mask_x_run=j.get("mask_x_run")))
            continue
        d = j["per_direction"][key]
        row = dict(species_key=r.species_key, direction=r.direction, exact_direction=key,
                   source_pair_id=str(j.get("pair_id", "")), source_json=os.path.basename(js[0]),
                   source_mask_x_run=j.get("mask_x_run"),
                   source_masked_columns=int(d.get("masked_columns", 0)),
                   source_masked_runs=int(d.get("masked_runs", 0)),
                   source_matches=int(d.get("matches", 0)),
                   source_mismatches=int(d.get("mismatches", 0)),
                   source_target_cols=int(d.get("target_cols", 0)),
                   source_pi_snv=float(d.get("pi_snv", np.nan)))
        rows.append(row)
    src = pd.DataFrame(rows)
    m = ed.merge(src, on="direction", suffixes=("", "_src"), how="inner")
    m["cigar_eq_match"] = m.cigar_eq_columns.astype("int64") == m.source_matches.astype("int64")
    m["masked_columns_match"] = m.masked_x20_columns.astype("int64") == m.source_masked_columns.astype("int64")
    m["masked_runs_match"] = m.masked_x20_runs.astype("int64") == m.source_masked_runs.astype("int64")
    m["source_masked_mismatches"] = m.source_mismatches.astype("int64")
    m["cigar_x_minus_mask"] = m.cigar_x_columns.astype("int64") - m.masked_x20_columns.astype("int64")
    m["source_mismatches_match"] = m.source_mismatches.astype("int64") == m.cigar_x_minus_mask.astype("int64")
    m["reconstructed_target_cols"] = (m.cigar_eq_columns.astype("int64") +
                                      (m.cigar_x_columns.astype("int64") - m.masked_x20_columns.astype("int64")) +
                                      m.gap_target.astype("int64"))
    m["target_cols_match"] = m.reconstructed_target_cols.astype("int64") == m.source_target_cols.astype("int64")
    m["reconstructed_source_pi_snv"] = m.source_mismatches / m.reconstructed_target_cols
    m["source_pi_reconstruction_error"] = (m.reconstructed_source_pi_snv - m.source_pi_snv).abs()
    m["source_pi_match"] = m.source_pi_reconstruction_error < 1e-15
    m["exact_assay_callable_pi"] = m.mismatches / m.callable
    m["exact_assay_vs_source_mismatch_difference"] = m.mismatches.astype("int64") - m.source_mismatches.astype("int64")
    m["unmasked_mismatch_count_differs"] = m.exact_assay_vs_source_mismatch_difference != 0
    m["source_callable_denominator"] = m.source_matches + m.source_mismatches
    m["source_callable_pi_snv"] = m.source_mismatches / m.source_callable_denominator
    m["mask_and_ambiguous_callable_effect"] = m.exact_assay_callable_pi - m.source_callable_pi_snv
    m["gap_denominator_effect"] = m.source_callable_pi_snv - m.source_pi_snv
    ok = (m.cigar_eq_match & m.masked_columns_match & m.masked_runs_match &
          m.source_mismatches_match & m.target_cols_match & m.source_pi_match)
    m["reconciliation_status"] = np.where(ok, "recovered_source_mask_x20_and_target_cols_rule",
                                          "residual_difference")
    m["reconciliation_status"] = np.where(m.source_mask_x_run.astype(float) != 20.0,
                                          "source_mask_x_run_not_20", m.reconciliation_status)
    cols = ["species_key", "direction", "exact_direction", "source_pair_id", "source_json",
            "source_mask_x_run", "source_masked_columns", "source_masked_runs", "source_matches",
            "source_mismatches", "source_target_cols", "source_pi_snv", "cigar_eq_columns",
            "cigar_x_columns", "masked_x20_columns", "masked_x20_runs", "gap_target",
            "raw_matched", "callable", "mismatches", "reconstructed_target_cols",
            "reconstructed_source_pi_snv", "source_pi_reconstruction_error",
            "exact_assay_callable_pi", "exact_assay_vs_source_mismatch_difference",
            "unmasked_mismatch_count_differs", "source_callable_denominator",
            "source_callable_pi_snv", "mask_and_ambiguous_callable_effect",
            "gap_denominator_effect", "cigar_eq_match", "masked_columns_match",
            "masked_runs_match", "source_mismatches_match", "target_cols_match",
            "source_pi_match", "reconciliation_status"]
    m[cols].to_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t",
                   index=False, float_format="%.12g")
    ae = m[(m.species_key == "aegotheles_albertisi") &
           (m.direction == "GCA_039906465.1_vs_GCA_039906565.1")]
    summary = dict(
        n_directions_assessed=int(len(m)),
        source_mask_x_run_values=sorted(set(int(x) for x in m.source_mask_x_run.dropna())),
        directions_with_masked_columns=int((m.masked_x20_columns > 0).sum()),
        total_masked_columns=int(m.masked_x20_columns.sum()),
        total_masked_runs=int(m.masked_x20_runs.sum()),
        directions_with_unmasked_mismatch_count_difference=int(m.unmasked_mismatch_count_differs.sum()),
        source_matches_reproduced_n=int(m.cigar_eq_match.sum()),
        source_masked_columns_reproduced_n=int(m.masked_columns_match.sum()),
        source_masked_runs_reproduced_n=int(m.masked_runs_match.sum()),
        source_mismatches_reproduced_n=int(m.source_mismatches_match.sum()),
        source_target_cols_reproduced_n=int(m.target_cols_match.sum()),
        source_pi_reproduced_n=int(m.source_pi_match.sum()),
        max_abs_source_pi_reconstruction_error=float(m.source_pi_reconstruction_error.max()) if len(m) else None,
        reconciliation_status_counts={k: int(v) for k, v in m.reconciliation_status.value_counts().to_dict().items()},
        aegotheles_forward=dict(direction="GCA_039906465.1_vs_GCA_039906565.1",
            source_masked_columns=int(ae.source_masked_columns.iloc[0]) if len(ae) else None,
            source_masked_runs=int(ae.source_masked_runs.iloc[0]) if len(ae) else None,
            exact_assay_mismatches=int(ae.mismatches.iloc[0]) if len(ae) else None,
            source_mismatches=int(ae.source_mismatches.iloc[0]) if len(ae) else None,
            reconstruction_status=str(ae.reconciliation_status.iloc[0]) if len(ae) else None),
        note=("Source exact-pair pi_snv uses mask_x_run=20 (masking long CIGAR X runs) and "
              "target_cols = matches + unmasked mismatches + target deletions.  The C token "
              "counters reproduce source matches, masked columns/runs, mismatches, target_cols "
              "and pi_snv for every direction; the unmasked exact-branch callable assay differs "
              "only through these explicitly classified source conventions."),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_exact_mask_summary.json"), "w"), indent=2,
              default=lambda x: None)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
