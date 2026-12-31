#!/usr/bin/env python3
"""Create deterministic Stage 6 evidence record linking deliverables, commands and measurements."""
from __future__ import annotations
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
DISC_REL = '.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-6.md'
DISC = os.path.join(REPO, DISC_REL)

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()

def jload(p): return json.load(open(p))

def main():
    S6='analysis/biological_plateau_stage6'
    outputs = [
        f'{S6}/README.md', f'{S6}/stage6_source_manifest.json',
        f'{S6}/stage6_spectrum_bounds.tsv', f'{S6}/stage6_spectrum_bounds.json', f'{S6}/stage6_E25_targets.tsv',
        f'{S6}/stage6_q_grid_compact.tsv.gz',
        f'{S6}/stage6_williams_exact_qgrid_compact.tsv.gz',
        f'{S6}/stage6_williams_exact_results.tsv', f'{S6}/stage6_williams_exact_summary.json',
        f'{S6}/stage6_min_q_scan.tsv', f'{S6}/stage6_e04_continuous_minima.tsv',
        f'{S6}/stage6_e04_continuous_minima.json', f'{S6}/stage6_refined_min_q.tsv',
        f'{S6}/stage6_min_q_summary.tsv', f'{S6}/stage6_feasibility_classifications.tsv.gz',
        f'{S6}/stage6_reproduction_and_status.json', f'{S6}/stage6_predictions_vs_E25.tsv',
        f'{S6}/stage6_predictions_vs_E25.json', f'{S6}/stage6_direct_witness_checks.tsv',
        f'{S6}/stage6_direct_witness_checks.json', f'{S6}/stage6_audit_regressions.json', f'{S6}/stage6_coupling_sensitivity.tsv',
        f'{S6}/stage6_coupling_sensitivity_comparison.tsv', f'{S6}/stage6_coupling_sensitivity.json',
        f'{S6}/stage6_validation.tsv', f'{S6}/stage6_validation.json', f'{S6}/stage6_checks.json',
        'docs/biological-plateau-stage6.md',
    ]
    code = [
        f'{S6}/model_q.py', f'{S6}/compute_q_grid.py', f'{S6}/spectrum_bounds.py', f'{S6}/stage6_lib.py',
        f'{S6}/stage6_feasibility.py', f'{S6}/stage6_e04_continuous_min.py', f'{S6}/stage6_refine.py',
        f'{S6}/stage6_classify.py', f'{S6}/stage6_predictions.py', f'{S6}/stage6_coupling_sensitivity.py',
        f'{S6}/stage6_direct_checks.py', f'{S6}/stage6_audit_regressions.py',
        f'{S6}/stage6_make_compact.py', f'{S6}/stage6_rebuild_qgrid.py', f'{S6}/stage6_williams_exact.py',
        f'{S6}/validation.py', f'{S6}/checks.py',
        f'{S6}/render_stage6_report.py', f'{S6}/make_manifest.py', f'{S6}/make_evidence.py',
        f'{S6}/reproduce_all.sh',
    ]
    missing = [f for f in outputs + code if not os.path.isfile(os.path.join(REPO, f))]
    assert not missing, missing
    assert os.path.isfile(DISC), DISC
    dtxt = open(DISC).read()
    for h in ['## Findings', '## Surprises', '## Open questions']:
        assert h in dtxt, h
    report = open(os.path.join(REPO, 'docs/biological-plateau-stage6.md')).read()
    readme = open(os.path.join(REPO, f'{S6}/README.md')).read()
    report_norm = ' '.join(report.split()).lower()
    readme_norm = ' '.join(readme.split()).lower()
    for phrase in ['0.9853552148008142','2/3','520,763','407,157','4,002','1,618,744,682',
                   '12/12','unresolved','not independent validation','ordinary','suppressed',
                   'representative','uncalibrated','E25','E04','Williams','focal',
                   'unmatched residual','7,607,199,763','conditional-slice','0.01643',
                   '|beta| <= 0.1','row 8229','row 7529','row 8053','row 10627','q=0','absorbing',
                   'combo75','near-zero']:
        assert phrase.lower() in report_norm or phrase.lower().replace(' ', '') in report_norm.replace(' ', ''), phrase
    for phrase in ['0.9853552148008142','2/3','520,763','407,157','4,002','1,618,744,682',
                   '12 boundary','model-relative','uncalibrated','ordinary','suppressed',
                   'not independent validation','focal','7,607,199,763','0.01643',
                   'row 8229','row 7529','row 8053','row 10627']:
        assert phrase.lower() in readme_norm or phrase.lower().replace(' ', '') in readme_norm.replace(' ', ''), phrase

    sb = jload(os.path.join(HERE, 'stage6_spectrum_bounds.json'))
    rep = jload(os.path.join(HERE, 'stage6_reproduction_and_status.json'))
    val = jload(os.path.join(HERE, 'stage6_validation.json'))
    chk = jload(os.path.join(HERE, 'stage6_checks.json'))
    dc = jload(os.path.join(HERE, 'stage6_direct_witness_checks.json'))
    cs = jload(os.path.join(HERE, 'stage6_coupling_sensitivity.json'))
    man = jload(os.path.join(HERE, 'stage6_source_manifest.json'))
    long = pd.read_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv.gz'), sep='\t', low_memory=False)
    will = pd.read_csv(os.path.join(HERE, 'stage6_williams_exact_results.tsv'), sep='\t', low_memory=False)
    summ = pd.read_csv(os.path.join(HERE, 'stage6_min_q_summary.tsv'), sep='\t')
    def counts(t, pref):
        x = long[(long.target == t) & long[f'{pref}_{t}_min_q_refined'].notna()]
        return dict(n=int(len(x)), q_min=float(x[f'{pref}_{t}_min_q_refined'].min()) if len(x) else None,
                    q_max=float(x[f'{pref}_{t}_min_q_refined'].max()) if len(x) else None)
    ev = dict(
        stage='biological_plateau_stage6', dialectic_run='d-20261229T121003-2056f532',
        goal='myah7416-94fclo', discovery_note=DISC_REL, discovery_note_present=True,
        discovery_note_sha256=sha(DISC), discovery_headings=['## Findings', '## Surprises', '## Open questions'],
        commands=['bash analysis/biological_plateau_stage6/reproduce_all.sh',
                  'S6_REBUILD_GRID=1 bash analysis/biological_plateau_stage6/reproduce_all.sh',
                  'python3 analysis/biological_plateau_stage6/spectrum_bounds.py',
                  'python3 analysis/biological_plateau_stage6/validation.py',
                  'python3 analysis/biological_plateau_stage6/checks.py'],
        reproduction_scope=('Default reproduce_all.sh deletes and independently regenerates stage6_e04_continuous_minima.tsv from the generalized model (lower-crossing bisection of grid witnesses plus three-level targeted zoom over near-target non-witness candidates; about 8 minutes), then regenerates all downstream artifacts from the committed compact recomputed q-grid artifact stage6_q_grid_compact.tsv.gz (same values as full grid) and runs spectrum bounds, feasibility, Williams exact, continuous regeneration, refine, classification, predictions, coupling sensitivity, direct witness checks, audit regressions, validation, checks, render and evidence. Setting S6_REBUILD_GRID=1 also reruns the full coarse+fine grid computation (about 25 minutes) and rebuilds the compact artifact; the full working stage6_q_grid.tsv is deliberately not committed because it is 409 MB. The discovery note is static dialectic state verified by SHA-256 and headings. clean_checkout_evidence.json is added in an evidence-only follow-up naming the tested package commit.'),
        source_manifest=f'{S6}/stage6_source_manifest.json',
        source_files_hashed=len(man['source_files']),
        model_relative_scope=('All Stage 6 bounds and feasibility classifications are model-relative conditional on Stage 2/3 conservative envelopes, chosen p_bg roles, empirical envelope, background suppression scale, generalized-q hypothetical extension, and the uncalibrated conditional-slice coupling-transfer assumption; not a biological validation.'),
        historical_preservation=dict(stage2_rows=27360, stage5_rows=53504,
            focal_annotation_inferred=False, unmatched_residual_bases=7607199763,
            frozen_unmatched_residual_bases=7534432461, frozen_directions=177,
            source_files_unchanged_sha256=True),
        code_files={f: sha(os.path.join(REPO, f)) for f in code},
        output_files={f: sha(os.path.join(REPO, f)) for f in outputs},
        deliverables=dict(
            D1_spectrum_bounds=dict(files=[f'{S6}/stage6_spectrum_bounds.tsv', f'{S6}/stage6_spectrum_bounds.json',
                                          f'{S6}/stage6_E25_targets.tsv'],
                measurements=dict(targets=sb['targets'], numeric_verification=sb['numeric_verification'],
                                  formulas=sb['background_formulas'])),
            D2_nested_q_and_reproduction=dict(files=[f'{S6}/model_q.py', f'{S6}/compute_q_grid.py',
                                                    f'{S6}/stage6_q_grid_compact.tsv.gz',
        f'{S6}/stage6_williams_exact_qgrid_compact.tsv.gz',
        f'{S6}/stage6_williams_exact_results.tsv', f'{S6}/stage6_williams_exact_summary.json',
                                                    f'{S6}/stage6_min_q_scan.tsv',
                                                    f'{S6}/stage6_reproduction_and_status.json'],
                measurements=dict(qgrid_compact_rows=len(pd.read_csv(os.path.join(HERE, 'stage6_q_grid_compact.tsv.gz'), sep='\t')),
                                  spectrum_reproduction=rep['reproduction']['E04_screen_reproduction'],
                                  symmetric_recovery_validation_passed=val['all_validations_passed'])),
            D3_feasibility_classifications=dict(files=[f'{S6}/stage6_min_q_scan.tsv',
                                                      f'{S6}/stage6_optimistic_scan.tsv',
                                                      f'{S6}/stage6_refined_min_q.tsv',
                                                      f'{S6}/stage6_min_q_summary.tsv',
                                                      f'{S6}/stage6_feasibility_classifications.tsv.gz',
                                                      f'{S6}/stage6_predictions_vs_E25.tsv',
                                                      f'{S6}/stage6_coupling_sensitivity.tsv',
                                                      f'{S6}/stage6_coupling_sensitivity_comparison.tsv'],
                measurements=dict(classification_rows=len(long),
                    E25_all_e04_conservative=counts('E25_all_substitutions','e04_cons'),
                    E25_excl_e04_conservative=counts('E25_excluding_CpG_to_TpG','e04_cons'),
                    E25_all_williams_conservative=counts('E25_all_substitutions','will_cons'),
                    E25_excl_williams_conservative=counts('E25_excluding_CpG_to_TpG','will_cons'),
                    summary_rows=len(summ), coupling_scales=cs['scales'])),
            D5_auditor_regression=dict(files=[f'{S6}/stage6_williams_exact_results.tsv', f'{S6}/stage6_validation.json'], measurements=dict(row8229_row=long[(long.row_idx==8229)&(long.target=='E25_all_substitutions')].iloc[0][['e04_cons_E25_all_substitutions_status','e04_cons_E25_all_substitutions_min_q_refined','e04_cons_E25_all_substitutions_witness_f']].to_dict(), row7529_rows=will[will.row_idx==7529][['target','q_req','cons_feasible','cons_reason','central_max_T']].to_dict('records'))),
            D4_direct_validation_checks_report=dict(files=[f'{S6}/stage6_direct_witness_checks.tsv',
                                                          f'{S6}/stage6_validation.tsv', f'{S6}/stage6_validation.json',
                                                          f'{S6}/stage6_checks.json', 'docs/biological-plateau-stage6.md',
                                                          f'{S6}/README.md', DISC_REL],
                measurements=dict(direct_witness_checks=dc, validation_n=val['n_checks'],
                                  validation_passed=val['n_passed'], checks_n=chk['n_checks'],
                                  checks_passed=chk['n_passed']))),
        validation=dict(all_validations_passed=val['all_validations_passed'], n_checks=val['n_checks']),
        checks=dict(all_checks_passed=chk['all_checks_passed'], n_checks=chk['n_checks'])
    )
    with open(os.path.join(HERE, 'stage6_evidence.json'), 'w') as fh:
        json.dump(ev, fh, indent=2, allow_nan=False); fh.write('\n')
    print(json.dumps(dict(evidence_written='stage6_evidence.json', outputs_hashed=len(outputs),
                          code_files_hashed=len(code), validation_checks=val['n_checks'],
                          headline_checks=chk['n_checks']), indent=2))

if __name__ == '__main__':
    main()
