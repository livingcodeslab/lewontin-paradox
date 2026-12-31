#!/usr/bin/env python3
"""Classify exact-target Stage 6 E04 and exact-q Williams feasibility."""
from __future__ import annotations
import os, sys, json, math
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
TARGET_VALS = {'E25_all_substitutions': 520763.0/618192.0,
               'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
E04_PREFS = ['e04_cons','e04_nom','e04_opt']
WILL_PREFS = ['will_cons','will_nom','will_opt']

def finite(x):
    try: return bool(np.isfinite(float(x)))
    except Exception: return False

def clean_str(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return ''
    try:
        if pd.isna(x): return ''
    except Exception:
        pass
    s = str(x)
    return '' if s.lower() == 'nan' else s

def e04_status(scan_row, refined, target, pref):
    qg = getattr(scan_row, f'{pref}_min_q_grid_{target}')
    qref = refined.get(f'{pref}_refined_q_{target}', np.nan) if refined is not None else np.nan
    if finite(qg) or finite(qref):
        return 'certified_conservative_witness_exact_target' if pref == 'e04_cons' else (
               'nominal_central_witness_exact_target' if pref == 'e04_nom' else 'full_envelope_optimistic_witness_exact_target')
    if pref != 'e04_cons':
        return 'no_nominal_exact_target_witness' if pref == 'e04_nom' else 'no_full_envelope_exact_target_witness'
    struct = clean_str(getattr(scan_row, f'{pref}_structural_reason_{target}'))
    if struct:
        return struct
    if finite(getattr(scan_row, f'e04_nom_min_q_grid_{target}')) or (refined is not None and finite(refined.get(f'e04_nom_refined_q_{target}',np.nan))):
        return 'unresolved_conservative_non_certification_nominal_witness_exists'
    if finite(getattr(scan_row, f'e04_opt_min_q_grid_{target}')) or (refined is not None and finite(refined.get(f'e04_opt_refined_q_{target}',np.nan))):
        return 'unresolved_conservative_non_certification_full_envelope_witness_exists'
    return 'unresolved_no_exact_target_common_fq_witness_in_conservative_nominal_or_full_envelope'

def will_status(wr, pref):
    struct = clean_str(wr.struct_status)
    if struct:
        return struct
    if pref == 'will_cons':
        if bool(wr.cons_feasible): return 'certified_conservative_witness_exact_target_at_qreq'
        if bool(wr.nom_feasible): return 'unresolved_conservative_non_certification_nominal_witness_exists_at_qreq'
        if bool(wr.opt_feasible): return 'unresolved_conservative_non_certification_full_envelope_witness_exists_at_qreq'
        return 'unresolved_no_exact_target_witness_at_required_q_' + str(wr.cons_reason)
    if pref == 'will_nom':
        return 'nominal_central_witness_exact_target_at_qreq' if bool(wr.nom_feasible) else 'no_nominal_exact_target_witness_at_qreq'
    return 'full_envelope_optimistic_witness_exact_target_at_qreq' if bool(wr.opt_feasible) else 'no_full_envelope_exact_target_witness_at_qreq'

def main():
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t').sort_values('row_idx').reset_index(drop=True)
    will = pd.read_csv(os.path.join(HERE, 'stage6_williams_exact_results.tsv'), sep='\t')
    refined = pd.read_csv(os.path.join(HERE, 'stage6_refined_min_q.tsv'), sep='\t').sort_values('row_idx').set_index('row_idx',drop=False)
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    if len(scan) != len(s5):
        raise RuntimeError('scan length mismatch')
    will_idx = {(int(r.row_idx), r.target): r for r in will.itertuples(index=False)}
    rows = []
    for i, r in s5.iterrows():
        ridx = int(r.row_idx); sr = scan.iloc[ridx]
        rr = refined.loc[ridx] if ridx in refined.index else None
        for t in TARGETS:
            wr = will_idx[(ridx, t)]; target = TARGET_VALS[t]
            base = dict(row_idx=ridx, combo_idx=int(r.combo_idx), scenario=r.scenario, target=t,
                        delta=float(r.delta), mu=float(r.mu), U=float(r.U), g=float(r.g),
                        background_suppression_scale=float(r.background_suppression_scale),
                        background_suppression_label=r.background_suppression_label,
                        p_bg_label=r.p_bg_label, p_bg=float(r.p_bg), envelope=r.envelope,
                        stage5_status=r.configuration_status,
                        stage5_E04_screen=bool(r.coverage_common_f_exists),
                        stage5_Williams_screen=bool(r.williams_rate_accommodated),
                        stage5_joint_feasible=bool(r.joint_feasible))
            # E04 exact-target columns
            for pref in E04_PREFS:
                prefix=f'{pref}_{t}'
                qg = getattr(sr, f'{pref}_min_q_grid_{t}')
                base[f'{prefix}_min_q_grid'] = float(qg) if finite(qg) else np.nan
                base[f'{prefix}_min_q_refined'] = float(rr[f'{pref}_refined_q_{t}']) if (rr is not None and finite(rr.get(f'{pref}_refined_q_{t}',np.nan))) else np.nan
                for src,dst in [('bracket_lo','bracket_lo'),('bracket_hi','bracket_hi'),('witness_f','witness_f'),
                                ('interval_lo','interval_lo'),('interval_hi','interval_hi'),('share','witness_share'),
                                ('q_req','witness_q_req')]:
                    v = rr.get(f'{pref}_refined_{src}_{t}', np.nan) if rr is not None else np.nan
                    base[f'{prefix}_{dst}'] = float(v) if finite(v) else np.nan
                base[f'{prefix}_fail_stage_q1'] = clean_str(getattr(sr, f'{pref}_fail_stage_q1_{t}'))
                base[f'{prefix}_feasible_q1'] = bool(getattr(sr, f'{pref}_feasible_q1_{t}'))
                base[f'{prefix}_share_q1'] = float(getattr(sr, f'{pref}_share_q1_{t}')) if finite(getattr(sr, f'{pref}_share_q1_{t}')) else np.nan
                base[f'{prefix}_structural_reason'] = clean_str(getattr(sr, f'{pref}_structural_reason_{t}'))
                base[f'{prefix}_status'] = e04_status(sr, rr, t, pref)
            # Williams exact-q columns
            for pref in WILL_PREFS:
                prefix=f'{pref}_{t}'
                flag = {'will_cons':'cons_feasible','will_nom':'nom_feasible','will_opt':'opt_feasible'}[pref]
                feas = bool(getattr(wr, flag))
                base[f'{prefix}_min_q_grid'] = float(wr.q_req) if feas else np.nan
                qref = rr.get(f'{pref}_refined_q_{t}', np.nan) if rr is not None else np.nan
                base[f'{prefix}_min_q_refined'] = float(qref) if finite(qref) else np.nan
                dst_map = {'bracket_lo':'bracket_lo','bracket_hi':'bracket_hi','witness_f':'witness_f',
                           'interval_lo':'interval_lo','interval_hi':'interval_hi',
                           'witness_share':'share','witness_q_req':'q_req'}
                for dst, rkey in dst_map.items():
                    v = rr.get(f'{pref}_refined_{rkey}_{t}', np.nan) if rr is not None else np.nan
                    base[f'{prefix}_{dst}'] = float(v) if finite(v) else np.nan
                # exact-q Williams fields are explicitly labeled at_qreq, not q=1
                reason_col={'will_cons':'cons_reason','will_nom':'nom_reason','will_opt':'opt_reason'}[pref]
                st = clean_str(wr.struct_status)
                base[f'{prefix}_fail_reason_at_qreq'] = st if st else clean_str(getattr(wr, reason_col))
                base[f'{prefix}_feasible_at_qreq'] = bool(getattr(wr, flag))
                base[f'{prefix}_share_at_qreq'] = float(target) if feas else np.nan
                base[f'{prefix}_structural_reason'] = clean_str(wr.struct_status)
                base[f'{prefix}_status'] = will_status(wr, pref)
            rows.append(base)
    long = pd.DataFrame(rows)
    import gzip, io
    csv_text = long.to_csv(sep='\t', index=False, float_format='%.15g')
    with open(os.path.join(HERE, 'stage6_feasibility_classifications.tsv.gz'), 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
            gz.write(csv_text.encode('utf-8'))
    # reproduction comparison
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
    e = scan[scan['base_cons_common_noe05_exists'] == True]
    comp = e[e['base_mu_agg_below_E05_lower'] == False]
    rep['E04_screen_reproduction'] = {
        'n_common_no_e05': int(len(e)), 'n_mu_agg_below_E05_lower': int(e['base_mu_agg_below_E05_lower'].sum()),
        'n_mu_agg_E05_compatible': int(len(comp)),
        'gc_mix_lower_min': float(comp['base_gc_mix_lo'].min()) if len(comp) else np.nan,
        'gc_mix_upper_max': float(comp['base_gc_mix_hi'].max()) if len(comp) else np.nan,
        'calibrated_delta_point_rows': int((s5.loc[e.index, 'delta_within_human_point_range'] == True).sum()),
        'by_suppression': {str(k): int(v) for k,v in e.groupby('background_suppression_scale').size().items()},
        'by_envelope': {str(k): int(v) for k,v in e.groupby('envelope').size().items()},
        'by_p_bg': {str(k): int(v) for k,v in e.groupby('p_bg_label').size().items()},
    }
    # summary
    summary_rows=[]
    for t in TARGETS:
        for pref in E04_PREFS + WILL_PREFS:
            stcol=f'{pref}_{t}_status'; qcol=f'{pref}_{t}_min_q_refined'
            for scope_name, mask_scope in [('all_Stage5_parameter_design', np.ones(len(long),dtype=bool)),
                                           ('Stage5_E04_309_screen', long['stage5_E04_screen'].to_numpy(bool)),
                                           ('Stage5_Williams_3188_screen', long['stage5_Williams_screen'].to_numpy(bool))]:
                sub0=long[long.target==t].copy()
                sub=sub0[mask_scope[long.target.to_numpy()==t]]
                if len(sub)==0: continue
                for sc,ms in [('ordinary_s1',sub.background_suppression_scale==1.0),('suppressed_s_lt_1',sub.background_suppression_scale<1.0)]:
                    for env in sorted(sub.envelope.unique()):
                        g=sub[ms & (sub.envelope==env)]
                        if len(g)==0: continue
                        fin=g[np.isfinite(g[qcol].astype(float))]
                        summary_rows.append(dict(target=t, screen=pref, basis=('conservative' if pref.endswith('_cons') else ('nominal' if pref.endswith('_nom') else 'optimistic_full_envelope')),
                            row_scope=scope_name, suppression_class=sc, envelope=env, n_rows=len(g),
                            n_grid_witness=int(np.isfinite(g[f'{pref}_{t}_min_q_grid'].astype(float)).sum()),
                            n_refined_witness=len(fin),
                            min_q=float(fin[qcol].min()) if len(fin) else np.nan,
                            median_q=float(fin[qcol].median()) if len(fin) else np.nan,
                            max_q=float(fin[qcol].max()) if len(fin) else np.nan,
                            min_departure_from_2over3=float(fin[qcol].min()-2/3) if len(fin) else np.nan,
                            median_departure_from_2over3=float(fin[qcol].median()-2/3) if len(fin) else np.nan,
                            max_departure_from_2over3=float(fin[qcol].max()-2/3) if len(fin) else np.nan,
                            status_counts=json.dumps(g[stcol].value_counts().sort_index().to_dict())))
    sdf=pd.DataFrame(summary_rows)
    sdf.to_csv(os.path.join(HERE,'stage6_min_q_summary.tsv'),sep='\t',index=False,float_format='%.15g')
    status_summary={}
    for t in TARGETS:
        status_summary[t]={}
        for pref in E04_PREFS+WILL_PREFS:
            status_summary[t][pref]=long[long.target==t][f'{pref}_{t}_status'].value_counts().sort_index().to_dict()
    with open(os.path.join(HERE,'stage6_reproduction_and_status.json'),'w') as fh:
        json.dump(dict(reproduction=rep,status_counts=status_summary),fh,indent=2,default=str); fh.write('\n')
    print(json.dumps(dict(rows_long=len(long),reproduction=rep),indent=2,default=str))


if __name__ == '__main__': main()
