#!/usr/bin/env python3
"""Classify Stage 6 common-f/common-q feasibility and summarize minimum departures."""
from __future__ import annotations
import os, sys, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
PREF_SCREEN = {'e04_cons': ('E04_common_f_coverage', 'conservative'),
               'e04_nom': ('E04_common_f_coverage', 'nominal'),
               'e04_opt': ('E04_common_f_coverage', 'optimistic_full_envelope'),
               'will_cons': ('Williams_fixed_f_sensitivity', 'conservative'),
               'will_nom': ('Williams_fixed_f_sensitivity', 'nominal'),
               'will_opt': ('Williams_fixed_f_sensitivity', 'optimistic_full_envelope')}


def finite(x):
    try: return bool(np.isfinite(float(x)))
    except Exception: return False


def status_conservative(scan_row, refined_row, target, pref):
    qg = scan_row.get(f'{pref}_min_q_grid_{target}', np.nan)
    if finite(qg):
        return 'certified_conservative_witness'
    screen, _ = PREF_SCREEN[pref]
    other = 'e04' if pref.startswith('e04') else 'will'
    nmin = scan_row.get(f'{other}_nom_min_q_grid_{target}', np.nan)
    omin = scan_row.get(f'{other}_opt_min_q_grid_{target}', np.nan)
    if finite(nmin):
        return 'unresolved_conservative_non_certification_nominal_witness_exists'
    if finite(omin):
        return 'unresolved_conservative_non_certification_full_envelope_witness_exists'
    # no witness in any of conservative/nominal/optimistic
    sc = str(scan_row.get(f'{pref}_fail_stage_q1_{target}', ''))
    sn = str(scan_row.get(f'{other}_nom_fail_stage_q1_{target}', ''))
    so = str(scan_row.get(f'{other}_opt_fail_stage_q1_{target}', ''))
    fc = bool(scan_row.get(f'{pref}_feasible_q1_{target}', False))
    fn = bool(scan_row.get(f'{other}_nom_feasible_q1_{target}', False))
    fo = bool(scan_row.get(f'{other}_opt_feasible_q1_{target}', False))
    shc = scan_row.get(f'{pref}_share_q1_{target}', np.nan)
    shn = scan_row.get(f'{other}_nom_share_q1_{target}', np.nan)
    sho = scan_row.get(f'{other}_opt_share_q1_{target}', np.nan)
    tval = {'E25_all_substitutions': 520763.0 / 618192.0,
            'E25_excluding_CpG_to_TpG': 407157.0 / 504586.0}[target]
    # structural exclusions require agreement of all three documented envelopes
    cov_codes = {'e04_coverage_no_common_f', 'williams_f_outside_unit_interval'}
    e05_codes = {'e05_mu_aggregate_no_common_f', 'williams_e05_mu_aggregate_out_of_range'}
    if sc == sn == so and (sc in cov_codes or sc in e05_codes):
        return 'excluded_structural_' + sc
    if fc and fn and fo and all(finite(x) and x < tval - 1e-13 for x in [shc, shn, sho]):
        return 'excluded_target_above_max_share_at_q1_all_envelopes'
    return 'unresolved_no_witness_in_conservative_nominal_or_full_envelope'


def build_long(df, scan, refined):
    rows = []
    for i, r in df.iterrows():
        ridx = int(r['row_idx'])
        sr = scan.loc[ridx]; rr = refined.loc[ridx] if ridx in refined.index else pd.Series(dtype=float)
        for target in TARGETS:
            base = dict(
                row_idx=ridx, combo_idx=int(r['combo_idx']), scenario=r['scenario'], target=target,
                delta=float(r['delta']), mu=float(r['mu']), U=float(r['U']), g=float(r['g']),
                background_suppression_scale=float(r['background_suppression_scale']),
                background_suppression_label=r['background_suppression_label'], p_bg_label=r['p_bg_label'],
                p_bg=float(r['p_bg']), envelope=r['envelope'],
                stage5_status=r['configuration_status'],
                stage5_E04_screen=bool(r['coverage_common_f_exists']),
                stage5_Williams_screen=bool(r['williams_rate_accommodated']),
                stage5_joint_feasible=bool(r['joint_feasible']),
            )
            for pref, (screen, basis) in PREF_SCREEN.items():
                q_grid = sr.get(f'{pref}_min_q_grid_{target}', np.nan)
                q_ref = rr.get(f'{pref}_refined_q_{target}', np.nan)
                prefix = f'{pref}_{target}'
                base[f'{prefix}_min_q_grid'] = float(q_grid) if finite(q_grid) else np.nan
                base[f'{prefix}_min_q_refined'] = float(q_ref) if finite(q_ref) else np.nan
                base[f'{prefix}_bracket_lo'] = float(rr.get(f'{pref}_refined_bracket_lo_{target}', np.nan)) if finite(rr.get(f'{pref}_refined_bracket_lo_{target}', np.nan)) else np.nan
                base[f'{prefix}_bracket_hi'] = float(rr.get(f'{pref}_refined_bracket_hi_{target}', np.nan)) if finite(rr.get(f'{pref}_refined_bracket_hi_{target}', np.nan)) else np.nan
                base[f'{prefix}_witness_f'] = float(rr.get(f'{pref}_refined_witness_f_{target}', sr.get(f'{pref}_witness_f_{target}', np.nan))) if finite(rr.get(f'{pref}_refined_witness_f_{target}', np.nan)) else (float(sr.get(f'{pref}_witness_f_{target}')) if finite(sr.get(f'{pref}_witness_f_{target}', np.nan)) else np.nan)
                base[f'{prefix}_witness_share'] = float(rr.get(f'{pref}_refined_share_{target}', np.nan)) if finite(rr.get(f'{pref}_refined_share_{target}', np.nan)) else np.nan
                base[f'{prefix}_witness_q_req'] = float(rr.get(f'{pref}_refined_q_req_{target}', scan.get(f'{pref}_witness_q_req_{target}', np.nan))) if finite(rr.get(f'{pref}_refined_q_req_{target}', np.nan)) else np.nan
                base[f'{prefix}_fail_stage_q1'] = str(sr.get(f'{pref}_fail_stage_q1_{target}', ''))
                base[f'{prefix}_feasible_q1'] = bool(sr.get(f'{pref}_feasible_q1_{target}', False))
                base[f'{prefix}_share_q1'] = float(sr.get(f'{pref}_share_q1_{target}', np.nan)) if finite(sr.get(f'{pref}_share_q1_{target}', np.nan)) else np.nan
                if basis == 'conservative':
                    base[f'{prefix}_status'] = status_conservative(sr, rr, target, pref)
                elif basis == 'nominal':
                    base[f'{prefix}_status'] = 'nominal_central_witness' if finite(q_grid) else 'no_nominal_witness'
                else:
                    base[f'{prefix}_status'] = 'full_envelope_optimistic_witness' if finite(q_grid) else 'no_full_envelope_witness'
            rows.append(base)
    return pd.DataFrame(rows)


def main():
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t')
    opt_path = os.path.join(HERE, 'stage6_optimistic_scan.tsv')
    if os.path.exists(opt_path):
        opt = pd.read_csv(opt_path, sep='\t')
        scan = scan.merge(opt, on='row_idx', how='left', suffixes=('', '_optdup'))
        scan = scan.loc[:, ~scan.columns.str.endswith('_optdup')]
    refined = pd.read_csv(os.path.join(HERE, 'stage6_refined_min_q.tsv'), sep='\t')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    if len(scan) != len(s5) or not np.array_equal(scan.row_idx.to_numpy(), s5.row_idx.to_numpy()):
        scan = scan.sort_values('row_idx').reset_index(drop=True)
    refined = refined.sort_values('row_idx').set_index('row_idx', drop=False)
    long = build_long(s5, scan, refined)
    long.to_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv'), sep='\t', index=False, float_format='%.15g')

    # Reproduction comparison at q=2/3
    rep = {}
    rep['baseline_counts_vs_Stage5'] = {
        'model_feasible_stage6_q2over3': int(scan['base_cons_model_feasible'].sum()),
        'model_feasible_stage5': int(s5['joint_feasible'].sum()),
        'model_feasible_equal': bool(int(scan['base_cons_model_feasible'].sum()) == int(s5['joint_feasible'].sum())),
        'empirical_containment_stage6_q2over3': int(scan['base_cons_cont_ok'].sum()),
        'empirical_containment_stage5': int(s5['empirical_containment_witness_exists'].sum()),
        'empirical_containment_equal': bool(int(scan['base_cons_cont_ok'].sum()) == int(s5['empirical_containment_witness_exists'].sum())),
        'E04_common_noe05_stage6_q2over3': int(scan['base_cons_common_noe05_exists'].sum()),
        'E04_screen_stage5': int(s5['coverage_common_f_exists'].sum()),
        'E04_common_equal': bool(int(scan['base_cons_common_noe05_exists'].sum()) == int(s5['coverage_common_f_exists'].sum())),
        'williams_accommodated_stage6_q2over3': int(scan['base_williams_acc'].sum()),
        'williams_accommodated_stage5': int(s5['williams_rate_accommodated'].sum()),
    }
    e = scan[scan['base_cons_common_noe05_exists'] == True].copy()
    below = int(e['base_mu_agg_below_E05_lower'].sum())
    comp = e[e['base_mu_agg_below_E05_lower'] == False]
    rep['E04_screen_reproduction'] = {
        'n_common_no_e05': int(len(e)), 'n_mu_agg_below_E05_lower': below,
        'n_mu_agg_E05_compatible': int(len(comp)),
        'gc_mix_lower_min': float(comp['base_gc_mix_lo'].min()),
        'gc_mix_upper_max': float(comp['base_gc_mix_hi'].max()),
        'calibrated_delta_point_rows': int((s5.loc[e.index, 'delta_within_human_point_range'] == True).sum()),
        'by_suppression': e.groupby('background_suppression_scale').size().to_dict(),
        'by_envelope': e.groupby('envelope').size().to_dict(),
        'by_p_bg': e.groupby('p_bg_label').size().to_dict(),
    }
    # Status / minimum-q summaries
    summary_rows = []
    for target in TARGETS:
        for pref, (screen, basis) in PREF_SCREEN.items():
            cq = f'{pref}_{target}_min_q_refined'
            qg = f'{pref}_{target}_min_q_grid'
            st = f'{pref}_{target}_status'
            if st not in long.columns:
                continue
            for scope_name, mask_scope in [
                ('all_Stage5_parameter_design', np.ones(len(long), dtype=bool)),
                ('Stage5_E04_309_screen', long['stage5_E04_screen'].to_numpy(bool)),
                ('Stage5_Williams_3188_screen', long['stage5_Williams_screen'].to_numpy(bool)),
            ]:
                sub0 = long[long.target == target].copy()
                sub = sub0[mask_scope[long.target.to_numpy() == target]]
                if len(sub) == 0: continue
                for supp_class, mask_s in [('ordinary_s1', sub.background_suppression_scale == 1.0),
                                           ('suppressed_s_lt_1', sub.background_suppression_scale < 1.0)]:
                    for env in sorted(sub.envelope.unique()):
                        g = sub[mask_s & (sub.envelope == env)]
                        if len(g) == 0: continue
                        fin = g[np.isfinite(g[cq].astype(float))]
                        summary_rows.append(dict(
                            target=target, screen=screen, basis=basis, row_scope=scope_name,
                            suppression_class=supp_class, envelope=env,
                            n_rows=len(g), n_grid_witness=int(np.isfinite(g[qg].astype(float)).sum()),
                            n_refined_witness=len(fin),
                            min_q=float(fin[cq].min()) if len(fin) else np.nan,
                            median_q=float(fin[cq].median()) if len(fin) else np.nan,
                            max_q=float(fin[cq].max()) if len(fin) else np.nan,
                            min_departure_from_2over3=float(fin[cq].min() - 2.0 / 3.0) if len(fin) else np.nan,
                            median_departure_from_2over3=float(fin[cq].median() - 2.0 / 3.0) if len(fin) else np.nan,
                            max_departure_from_2over3=float(fin[cq].max() - 2.0 / 3.0) if len(fin) else np.nan,
                            status_counts=json.dumps(g[st].value_counts().sort_index().to_dict())
                        ))
    sdf = pd.DataFrame(summary_rows)
    sdf.to_csv(os.path.join(HERE, 'stage6_min_q_summary.tsv'), sep='\t', index=False, float_format='%.15g')

    # Headline aggregate statuses by target/screen/basis
    status_summary = {}
    for target in TARGETS:
        status_summary[target] = {}
        for pref, (screen, basis) in PREF_SCREEN.items():
            st = f'{pref}_{target}_status'
            if st in long.columns:
                status_summary[target][f'{screen}__{basis}'] = long[st].value_counts().sort_index().to_dict()
    with open(os.path.join(HERE, 'stage6_reproduction_and_status.json'), 'w') as fh:
        json.dump(dict(reproduction=rep, status_counts=status_summary), fh, indent=2, default=str)
        fh.write('\n')
    print(json.dumps(dict(rows_long=len(long), reproduction=rep,
                          status_targets=list(status_summary.keys())), indent=2, default=str))


if __name__ == '__main__':
    main()
