#!/usr/bin/env python3
"""Stage 5 joint feasibility, p_bg alternatives, focal boundary and endpoint checks."""
from __future__ import annotations
import os, sys, json, math, time, hashlib
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE
S1 = os.path.join(REPO, "analysis", "biological_plateau_stage1")
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = os.path.join(REPO, "analysis", "biological_plateau_stage3")
sys.path.insert(0, S2); sys.path.insert(0, S3)
import model as sm
import model_requirements as mr

BENCH = 0.9853552148008142
BENCH_STAGE3_EMP = 0.9840995559337952
TARGET = 0.01643


def safe(obj):
    if isinstance(obj, dict): return {str(k): safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)): return [safe(v) for v in obj]
    if isinstance(obj, (np.bool_,)): return bool(obj)
    if isinstance(obj, (np.integer,)): return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj


def write_json(rel, obj):
    path = os.path.join(REPO, rel) if not os.path.isabs(rel) else rel
    with open(path, "w") as f:
        json.dump(safe(obj), f, indent=2, allow_nan=False); f.write("\n")


def raw_f_bounds(a, Tb, Bb, Eb):
    """Exact common-f linear bound intersection (same three constraints as mr.eval_bounds), for exclusion certificates."""
    Tlo = a["Tlo"]; Thi = a["Thi"]; prod_lo = a["prod_lo"]; prod_hi = a["prod_hi"]
    cons = [
        (Thi - TARGET, Tb - TARGET),
        (prod_hi - mr.BETA_CAP * Tlo, Tb * (Bb + Eb - mr.BETA_CAP)),
        (-(prod_lo + mr.BETA_CAP * Tlo), -Tb * (Bb - Eb + mr.BETA_CAP)),
    ]
    lb = np.full(len(Tlo), -np.inf); ub = np.full(len(Tlo), np.inf); bad = False
    for A, C in cons:
        lb, ub, bd = mr.apply_le(A, C, lb, ub)
        bad = bad or bool(bd)
    raw_lo = float(np.max(lb)); raw_hi = float(np.min(ub))
    empty = bool(bad or not (raw_lo <= raw_hi + mr.TOL and raw_hi >= -mr.TOL and raw_lo <= 1.0 + mr.TOL))
    return raw_lo, raw_hi, bad, empty


def nominal_f_bounds(Tcopy, Bcopy, Tb, Bb, pb, supp, pc_min, pc_max, emp_lo, emp_hi):
    """Exact common-f interval using nominal central T/beta and empirical GC containment."""
    Tbg = supp * Tb
    cons = [
        (Tcopy - TARGET, Tbg - TARGET),
        (Tcopy * (Bcopy - mr.BETA_CAP), Tbg * (Bb - mr.BETA_CAP)),
        (-Tcopy * (Bcopy + mr.BETA_CAP), -Tbg * (Bb + mr.BETA_CAP)),
        (emp_lo - pc_min, emp_lo - pb),
        (pc_max - emp_hi, pb - emp_hi),
    ]
    lb = np.full(len(Tcopy), -np.inf); ub = np.full(len(Tcopy), np.inf); bad = False
    for A, C in cons:
        lb, ub, bd = mr.apply_le(A, C, lb, ub)
        bad = bad or bool(bd)
    raw_lo = float(np.max(lb)); raw_hi = float(np.min(ub))
    feasible = bool((not bad) and raw_lo <= raw_hi + mr.TOL and raw_hi >= -mr.TOL and raw_lo <= 1.0 + mr.TOL)
    if not feasible:
        return False, None, None, None, None, None
    fw = float(min(max(0.5 * (raw_lo + raw_hi), 0.0), 1.0))
    Tagg = fw * Tcopy + (1.0 - fw) * Tbg
    Bagg = (fw * Tcopy * Bcopy + (1.0 - fw) * Tbg * Bb) / Tagg
    # Also evaluate using the dense-copy p_mean range supplied via caller separately; return f raw bounds.
    return True, fw, float(Tagg.max()), float(np.max(np.abs(Bagg))), raw_lo, raw_hi


def optimistic_f_bounds(Tcopy, Bcopy, Tb, Bb, pb, supp, dT, pc_min, pc_max, emp_lo, emp_hi,
                        slope_margin_factor=2.0):
    """Optimistic uncertainty-aware feasibility relaxation.

    Grants the full permitted constant copying-component perturbation dT
    (within +/-3e-6) and an optimistic beta-slope margin of
    slope_margin_factor * 1e-6/(T ln10) (factor 2 is a deliberately generous
    stress relaxation so that failure of conservative certification is not
    converted to exclusion when permitted uncertainty may admit a solution).
    """
    a = float(slope_margin_factor) * 1.0e-6 / math.log(10.0)
    Tbg = supp * Tb
    Tcopy_pert = Tcopy + dT
    cons = [
        (Tcopy_pert - TARGET, Tbg - TARGET),
        (Tcopy * Bcopy - mr.BETA_CAP * Tcopy_pert - a,
         Tbg * Bb - mr.BETA_CAP * Tbg - a),
        (-Tcopy * Bcopy - mr.BETA_CAP * Tcopy_pert - a,
         -Tbg * Bb - mr.BETA_CAP * Tbg - a),
        (emp_lo - pc_min, emp_lo - pb),
        (pc_max - emp_hi, pb - emp_hi),
    ]
    lb = np.full(len(Tcopy), -np.inf); ub = np.full(len(Tcopy), np.inf); bad = False
    for A, C in cons:
        lb, ub, bd = mr.apply_le(A, C, lb, ub)
        bad = bad or bool(bd)
    raw_lo = float(np.max(lb)); raw_hi = float(np.min(ub))
    feas = bool((not bad) and raw_lo <= raw_hi + mr.TOL and raw_hi >= -mr.TOL and raw_lo <= 1.0 + mr.TOL)
    if not feas:
        return False, None, None, None, None, None
    fw = float(min(max(0.5 * (raw_lo + raw_hi), 0.0), 1.0))
    Tagg = fw * Tcopy_pert + (1.0 - fw) * Tbg
    Nagg = fw * Tcopy * Bcopy + (1.0 - fw) * Tbg * Bb
    Bagg = Nagg / Tagg
    return True, fw, float(Tagg.max()), float(np.max(np.abs(Bagg))), float(fw * pc_min + (1.0 - fw) * pb), float(fw * pc_max + (1.0 - fw) * pb)


def main():
    t0 = time.time()
    stat = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(S1, "stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    s3sum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    s3cases = pd.read_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t")
    wg = [float(x) for x in bsum["whole_genome_envelope"]]
    rep = [float(x) for x in bsum["representative_site_set_envelope"]]
    allr = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    assert abs(rep[0] - 0.3857109430713801) < 1e-12 and abs(allr[1] - 0.8433734939759037) < 1e-12
    assert abs(wg[0] - 0.38631) < 1e-12 and abs(wg[1] - 0.457133) < 1e-12

    def mid(x):
        return 0.5 * (x[0] + x[1])

    pbg_options = [
        ("p_bg_0_audited_baseline", 0.0, "model_parameter_baseline_audited_Stage3"),
        ("p_bg_0.5_symmetric_neutral", 0.5, "theoretical_symmetric_background_model"),
        ("measured_whole_genome_gc_low", wg[0], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_whole_genome_gc_mid", mid(wg), "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_whole_genome_gc_high", wg[1], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_representative_matched_gc_low", rep[0], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_representative_matched_gc_mid", mid(rep), "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_representative_matched_gc_high", rep[1], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_all_recovered_gc_low", allr[0], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_all_recovered_gc_mid", mid(allr), "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
        ("measured_all_recovered_gc_high", allr[1], "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate"),
    ]
    envelopes = [
        ("representative", rep[0], rep[1], "representative 28-site-set matched-core envelope"),
        ("all_recovered", allr[0], allr[1], "all-recovered 36-site-set envelope including sparse coordinate-only groups"),
    ]
    scenario_primary = {(int(r.combo_idx), str(r.scenario)): str(r.primary_status) for r in s3cases.itertuples(index=False)}
    assert len(scenario_primary) == 608 and set(scenario_primary.values()) == {"supported", "excluded", "unresolved"}
    suppression_options = [
        ("ordinary_neutral_unscaled", 1.0, "ordinary neutral background, s=1; audited unscaled baseline"),
        ("scaled_neutral_s0.1_uncalibrated", 0.1, "scaled-neutral background retaining elasticity; uncalibrated alternative, no independent s estimate"),
        ("scaled_neutral_s0.01_uncalibrated", 0.01, "scaled-neutral background retaining elasticity; uncalibrated alternative, auditor counterexample scale, no independent s estimate"),
        ("scaled_neutral_s0.001_uncalibrated", 0.001, "scaled-neutral background retaining elasticity; uncalibrated alternative, no independent s estimate"),
    ]
    focal_benchmark_scope = "Stage 3 aggregate mixture requirement gc_req_joint=min_f[f*max_x p_copy(x)+(1-f)*p_bg] at p_bg=0; NOT a focal-site composition requirement"
    focal_mixture_mapping = "Conditional benchmark only: E=f*p_f+(1-f)*P matches Stage 3 aggregate p_agg=f*p_copy+(1-f)*p_bg only under declared mapping p_f=p_copy, P=p_bg (or explicitly equivalent mixture-component mapping); otherwise numeric comparison only; strict exclusion requires p_f_hi < benchmark and f strictly above breakpoint under that mapping"
    focal_no_inference = "No focal annotation exists or is inferred from aggregate composition."

    # Background arrays cached per exact (mu, p_bg) on the audited dense 4002-point grid.
    mu_vals = sorted(set(float(x) for x in grid.mu))
    bg_cache = {}
    def get_bg(mu, pb):
        key = (float(mu), float(pb))
        if key not in bg_cache:
            T, b, e = mr.background_arrays(float(mu), float(pb))
            bg_cache[key] = (T, b, e)
        return bg_cache[key]

    rows = []
    pbg0_empcensus_gc = []
    n_cases = 0
    for idx, dcombo in stat.groupby("combo_idx", sort=True):
        gpar = grid.iloc[int(idx)]
        delta = float(gpar.delta); mu = float(gpar.mu); U = float(gpar.U)
        gm = sm.GeneralModel(mu, U, delta)
        for scenario, d in dcombo.groupby("scenario", sort=True):
            n_cases += 1
            a = mr.dense_case(d, gm, 1.0)
            x_s = d.log10Nc.to_numpy(float)
            logN_s = x_s * math.log(10.0)
            splT = CubicSpline(logN_s, d["T"].to_numpy(float), bc_type="not-a-knot")
            splB = CubicSpline(logN_s, d["beta"].to_numpy(float), bc_type="not-a-knot")
            Tcopy = splT(mr.XD * math.log(10.0)); Bcopy = splB(mr.XD * math.log(10.0))
            pc_min = float(a["pd"].min()); pc_max = float(a["pd"].max())
            scen_row = d.iloc[0]
            g = float(scen_row.g); factor = float(scen_row.factor)
            lam = float(scen_row.lambda_rate); kind = str(scen_row.kind)
            primary_status = scenario_primary[(int(idx), str(scenario))]
            for supp_label, supp_scale, supp_role in suppression_options:
                is_ordinary = bool(supp_scale == 1.0)
                bgm_type = "ordinary_neutral_unscaled" if is_ordinary else "scaled_neutral_uncalibrated_alternative"
                for pb_label, pb, pbg_role in pbg_options:
                    Tb, Bb, Eb = get_bg(mu, pb)
                    Tbs = supp_scale * Tb
                    m = mr.eval_bounds(a, Tbs[None, :], Bb[None, :], Eb[None, :], np.array([pb]), None, False)
                    feas = bool(m["joint_feasible"][0])
                    raw_lo, raw_hi, raw_bad, raw_empty = raw_f_bounds(a, Tbs, Bb, Eb)
                    assert raw_empty == (not feas), (idx, scenario, supp_scale, pb_label, raw_lo, raw_hi, raw_bad, raw_empty, feas)
                    flo = float(m["f_lo_joint"][0]); fhi = float(m["f_hi_joint"][0])
                    gcreq = float(m["gc_req_joint"][0]) if np.isfinite(m["gc_req_joint"][0]) else None
                    gcmin = float(m["joint_gc_min"][0]) if np.isfinite(m["joint_gc_min"][0]) else None
                    gcmax = float(m["joint_gc_max"][0]) if np.isfinite(m["joint_gc_max"][0]) else None
                    if feas:
                        g_flo = flo * pc_max + (1.0 - flo) * pb
                        g_fhi = fhi * pc_max + (1.0 - fhi) * pb
                        fw = flo if g_flo <= g_fhi else fhi
                        w_upper = fw * pc_max + (1.0 - fw) * pb
                        w_lower = fw * pc_min + (1.0 - fw) * pb
                    else:
                        fw = None; w_upper = None; w_lower = None
                    # Empirical-census subrange check for ordinary p_bg=0 baseline
                    if is_ordinary and pb_label == "p_bg_0_audited_baseline":
                        me = mr.eval_bounds(a, Tbs[None, :], Bb[None, :], Eb[None, :], np.array([pb]), mr.EMP_MASK, False)
                        if bool(me["joint_feasible"][0]) and np.isfinite(me["gc_req_joint"][0]):
                            pbg0_empcensus_gc.append(float(me["gc_req_joint"][0]))
                    for env_name, emp_lo, emp_hi, env_desc in envelopes:
                        nom_feas, nom_f, nom_T, nom_B, nom_lo, nom_hi = nominal_f_bounds(
                            Tcopy, Bcopy, Tb, Bb, pb, supp_scale, pc_min, pc_max, emp_lo, emp_hi)
                        if nom_feas:
                            nom_pagg = nom_f * a["pd"] + (1.0 - nom_f) * pb
                            nom_pmin = float(nom_pagg.min()); nom_pmax = float(nom_pagg.max())
                        else:
                            nom_pmin = None; nom_pmax = None
                        if feas:
                            gap = emp_hi - gcreq
                            cont_ok, cont_f, cont_lo, cont_hi = mr.scalar_interval_contains_witness(
                                pc_min, pc_max, pb, flo, fhi, emp_lo, emp_hi)
                        else:
                            gap = None; cont_ok = False; cont_f = None; cont_lo = None; cont_hi = None
                        opt_feas = False; opt_f = opt_T = opt_B = opt_pmin = opt_pmax = opt_dT = None
                        if (not cont_ok) and (not nom_feas):
                            for dT_try in (3.0e-6, -3.0e-6, 0.0):
                                ok, fw_o, Tm_o, Bm_o, pmin_o, pmax_o = optimistic_f_bounds(
                                    Tcopy, Bcopy, Tb, Bb, pb, supp_scale, dT_try, pc_min, pc_max, emp_lo, emp_hi)
                                if ok:
                                    opt_feas = True; opt_f = fw_o; opt_T = Tm_o; opt_B = Bm_o
                                    opt_pmin = pmin_o; opt_pmax = pmax_o; opt_dT = dT_try
                                    break
                        if feas and cont_ok:
                            status = "feasible_joint_witness_and_empirical_overlap"
                            exclusion_basis = "none: conservative model-feasible f_copy witness and full empirical aggregate composition containment"
                        elif nom_feas:
                            status = "unresolved_nominal_witness_conservative_uncertainty"
                            exclusion_basis = (f"conservative certification absent, but NOMINAL central criteria + empirical GC satisfied "
                                               f"at f_copy={nom_f:.12g} (nominal maxT={nom_T:.8g}, max|beta|={nom_B:.8g}); "
                                               f"conservative non-certification is NOT proof of infeasibility")
                        elif opt_feas:
                            status = "unresolved_optimistic_uncertainty_conservative_exclusion"
                            exclusion_basis = (f"conservative/nominal checks failed, but OPTIMISTIC uncertainty relaxation admits a solution "
                                               f"at f_copy={opt_f:.12g}, DeltaT_copy={opt_dT:.2e} "
                                               f"(optimistic maxT={opt_T:.8g}, max|beta|={opt_B:.8g}, GC={opt_pmin:.8g}--{opt_pmax:.8g}); "
                                               f"failure of conservative certification is not demonstrated incompatibility")
                        elif not feas:
                            if primary_status == "excluded":
                                status = "excluded_model_requirements"
                                exclusion_basis = (f"Stage2 primary status excluded; raw common-f intersection empty/outside [0,1] "
                                                   f"(raw_lower={raw_lo:.12g}, raw_upper={raw_hi:.12g}, bad_boundary={raw_bad}); "
                                                   f"nominal and optimistic joint criteria also infeasible")
                            elif primary_status == "unresolved":
                                status = "unresolved_uncertainty_not_certified"
                                exclusion_basis = (f"Stage2 primary status unresolved; conservative envelopes do not certify feasibility "
                                                   f"(raw_lower={raw_lo:.12g}, raw_upper={raw_hi:.12g}, bad_boundary={raw_bad}); "
                                                   f"nominal and optimistic joint witnesses unavailable; conservative non-certification is NOT proof of model infeasibility")
                            else:
                                status = "not_certified_feasible_conservative_envelopes"
                                exclusion_basis = (f"Stage2 primary status supported but selected background/suppression conservative interval empty "
                                                   f"(raw_lower={raw_lo:.12g}, raw_upper={raw_hi:.12g}); nominal and optimistic joint witnesses unavailable")
                        elif emp_hi < gcreq:
                            status = "excluded_empirical_gc_upper_gap_negative"
                            exclusion_basis = "conservative empirical envelope upper < minimum required common upper GC (gap <0) and nominal and optimistic joint constraints also fail; excluded under all three checks"
                        else:
                            status = "excluded_no_empirical_composition_witness"
                            exclusion_basis = "conservative model feasible and empirical upper >= required upper, but no common f_copy satisfies empirical containment and nominal/optimistic joint constraints also fail"
                        rows.append(dict(
                            combo_idx=int(idx), scenario=scenario, kind=kind, g=g, factor=factor, lambda_rate=lam,
                            delta=delta, mu=mu, U=U, stage2_primary_status=primary_status,
                            delta_within_human_point_range=bool(0.176 <= delta <= 0.18),
                            delta_within_human_CI_sensitivity=bool(0.08 <= delta <= 0.28),
                            U_within_empirical_range=bool(7.0e-6 <= U <= 8.75e-6),
                            mu_within_clade_range=bool(3.2532279809856056e-9 <= mu <= 1.17e-8),
                            parameter_region_all="all_90_grid_combinations",
                            parameter_region_calibrated_point=bool(0.176 <= delta <= 0.18 and 7.0e-6 <= U <= 8.75e-6 and 3.2532279809856056e-9 <= mu <= 1.17e-8),
                            background_suppression_label=supp_label,
                            background_suppression_scale=float(supp_scale),
                            background_model_type=bgm_type,
                            background_model_role=supp_role,
                            p_bg_label=pb_label, p_bg=pb, p_bg_role=pbg_role,
                            envelope=env_name, envelope_low=emp_lo, envelope_high=emp_hi, envelope_description=env_desc,
                            grid_points=int(len(mr.XD)), empirical_census_mask_points=int(mr.EMP_MASK.sum()),
                            exact_endpoint_in_grid=bool(np.any(mr.XD == mr.LOG10_EMP_MAX)),
                            joint_feasible=feas, f_copy_lo=flo, f_copy_hi=fhi,
                            f_copy_raw_lower_required=raw_lo, f_copy_raw_upper_required=raw_hi,
                            f_copy_raw_interval_empty=raw_empty, f_copy_raw_bad_boundary=raw_bad,
                            f_copy_witness=fw, witness_agg_gc_lower=w_lower, witness_agg_gc_upper=w_upper,
                            gc_required_upper_envelope=gcreq,
                            gc_min_over_census=gcmin, gc_max_over_census=gcmax,
                            p_copy_min=pc_min, p_copy_max=pc_max,
                            empirical_gap_upper_minus_required=gap,
                            empirical_containment_witness_exists=bool(cont_ok),
                            empirical_witness_f=cont_f, empirical_witness_f_lo=cont_lo, empirical_witness_f_hi=cont_hi,
                            nominal_joint_feasible=nom_feas, nominal_witness_f=nom_f,
                            nominal_max_T=nom_T, nominal_max_abs_beta=nom_B,
                            nominal_witness_f_lo_raw=nom_lo, nominal_witness_f_hi_raw=nom_hi,
                            nominal_p_agg_min=nom_pmin, nominal_p_agg_max=nom_pmax,
                            optimistic_joint_feasible=opt_feas, optimistic_witness_f=opt_f,
                            optimistic_delta_T_copy=opt_dT, optimistic_max_T=opt_T,
                            optimistic_max_abs_beta=opt_B, optimistic_p_agg_min=opt_pmin,
                            optimistic_p_agg_max=opt_pmax,
                            coverage_U_component_grid=float(U),
                            coverage_aggregate_if_U_component=(float(fw * U) if fw is not None else None),
                            coverage_in_aggregate_evidence_range=(bool(7.0e-6 <= fw * U <= 8.75e-6) if fw is not None else None),
                            coverage_component_if_grid_U_is_aggregate=(float(U / fw) if (fw is not None and fw > 0) else None),
                            coverage_mapping_status=("no_model_witness" if fw is None else
                                ("component_U_implies_aggregate_in_empirical_range" if 7.0e-6 <= fw * U <= 8.75e-6
                                 else "component_U_implies_aggregate_outside_empirical_range")),
                            configuration_status=status, exclusion_basis=exclusion_basis,
                            claim_scope=(f"model-relative conditional on Stage 2/3 conservative envelopes, selected p_bg role, selected empirical envelope, and background suppression scale s={supp_scale:g}; suppressed backgrounds s<1 are uncalibrated alternatives with no independent empirical estimate; not a biological validation")))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(S5, "stage5_joint_feasibility.tsv"), sep="\t", index=False, float_format="%.15g")
    nomw = df[df.configuration_status == "unresolved_nominal_witness_conservative_uncertainty"].copy()
    nomw.to_csv(os.path.join(S5, "stage5_nominal_witnesses.tsv"), sep="\t", index=False, float_format="%.15g")
    optw = df[df.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion"].copy()
    optw.to_csv(os.path.join(S5, "stage5_optimistic_witnesses.tsv"), sep="\t", index=False, float_format="%.15g")

    # Baseline p_bg=0 aggregate reproduction and Stage 3 cross-check (ordinary unscaled s=1 only)
    ordinary_df = df[df.background_suppression_scale == 1.0]
    b0 = ordinary_df[(ordinary_df.p_bg_label == "p_bg_0_audited_baseline") & (ordinary_df.envelope == "all_recovered")]
    b0_rep = ordinary_df[(ordinary_df.p_bg_label == "p_bg_0_audited_baseline") & (ordinary_df.envelope == "representative")]
    feas_b0 = b0[b0.joint_feasible]
    min_gc = float(feas_b0.gc_required_upper_envelope.min())
    min_row = feas_b0.loc[feas_b0.gc_required_upper_envelope.idxmin()]
    baseline_status = dict(
        p_bg=0.0, baseline_BENCH_from_Stage4=BENCH,
        recomputed_min_required_gc=min_gc,
        absolute_difference=abs(min_gc - BENCH),
        reproduced_to_reported_precision=bool(round(min_gc, 10) == round(BENCH, 10)),
        min_row=dict(combo_idx=int(min_row.combo_idx), scenario=min_row.scenario,
                     delta=float(min_row.delta), mu=float(min_row.mu), U=float(min_row.U),
                     g=float(min_row.g), f_copy_lo=float(min_row.f_copy_lo), f_copy_hi=float(min_row.f_copy_hi)),
        model_feasible_cases=int(b0.joint_feasible.sum()),
        stage3_asym_feasible_n=int(s3sum["asym_feasible_n"]),
        stage3_asym_gc_min_range=s3sum["asym_gc_min_range"],
        model_feasible_matches_stage3=bool(int(b0.joint_feasible.sum()) == int(s3sum["asym_feasible_n"])),
        stage3_status_counts=s3sum["stage2_primary_status_counts"],
        empirical_census_subrange_min_required_gc=float(min(pbg0_empcensus_gc)) if pbg0_empcensus_gc else None,
        stage3_empirical_census_gc_min_range=s3sum["asym_gc_min_empcensus_range"],
        empirical_census_reproduction_matches=bool(pbg0_empcensus_gc and abs(min(pbg0_empcensus_gc) - float(s3sum["asym_gc_min_empcensus_range"][0])) < 1e-10),
        stage3_cases_feasible_count_check=int(s3cases.asym_feasible.sum()) if "asym_feasible" in s3cases else None,
        exact_endpoint_in_grid=bool(np.any(mr.XD == mr.LOG10_EMP_MAX)),
        grid_points=int(len(mr.XD)), empirical_mask_points=int(mr.EMP_MASK.sum()),
        empirical_census_endpoint_nc=int(1618744682), empirical_census_endpoint_log10=float(mr.LOG10_EMP_MAX),
        empirical_census_endpoint_scope="maximum census in the 89-species frozen GC subset (Passer domesticus 1,618,744,682); seven screened diversity observations exceed it (max 8.83e12)")

    # Parameter-region summary table (including background suppression scale)
    reg_rows = []
    for reg_name, reg_mask in [
        ("all_90_grid_combinations", df.parameter_region_all.notna()),
        ("calibrated_delta_point_subset", df.parameter_region_calibrated_point.astype(bool))]:
        sub = df[reg_mask]
        for (supp_label, pb_label, env), g in sub.groupby(["background_suppression_label", "p_bg_label", "envelope"], sort=True):
            status_counts = g.configuration_status.value_counts().to_dict()
            gf = g[g.joint_feasible]
            ex = gf.sort_values("gc_required_upper_envelope").iloc[0] if len(gf) else None
            ew = g[g.empirical_containment_witness_exists.astype(bool)]
            exw = ew.sort_values("empirical_witness_f").iloc[0] if len(ew) else None
            reg_rows.append(dict(
                parameter_region=reg_name, background_suppression_label=supp_label,
                background_suppression_scale=float(g.background_suppression_scale.iloc[0]),
                background_model_type=str(g.background_model_type.iloc[0]),
                p_bg_label=pb_label, p_bg=float(g.p_bg.iloc[0]),
                p_bg_role=str(g.p_bg_role.iloc[0]), envelope=env,
                n_configurations=int(len(g)),
                model_feasible_n=int(g.joint_feasible.sum()),
                status_counts=json.dumps({str(k): int(v) for k, v in sorted(status_counts.items())}, sort_keys=True),
                empirical_overlap_witness_n=int(g.empirical_containment_witness_exists.sum()),
                empirical_gap_min=float(g.empirical_gap_upper_minus_required.min()) if g.empirical_gap_upper_minus_required.notna().any() else None,
                empirical_gap_median=float(g.empirical_gap_upper_minus_required.median()) if g.empirical_gap_upper_minus_required.notna().any() else None,
                empirical_gap_max=float(g.empirical_gap_upper_minus_required.max()) if g.empirical_gap_upper_minus_required.notna().any() else None,
                example_model_witness_combo_idx=int(ex.combo_idx) if ex is not None else None,
                example_model_witness_scenario=str(ex.scenario) if ex is not None else None,
                example_model_witness_f_copy=float(ex.f_copy_witness) if ex is not None else None,
                example_model_witness_gc_required=float(ex.gc_required_upper_envelope) if ex is not None else None,
                example_model_witness_empirical_gap=float(ex.empirical_gap_upper_minus_required) if ex is not None else None,
                example_empirical_witness_combo_idx=int(exw.combo_idx) if exw is not None else None,
                example_empirical_witness_scenario=str(exw.scenario) if exw is not None else None,
                example_empirical_witness_f=float(exw.empirical_witness_f) if exw is not None else None,
                example_exclusion_note=("no model-feasible row in this group" if ex is None else
                                        ("empirical containment witness present" if exw is not None else "model-feasible witness listed but empirically excluded by negative gap")),
                any_empirical_overlap_witness=bool(g.empirical_containment_witness_exists.any())))
    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="	", index=False, float_format="%.15g")
    # JSON-friendly region list with parsed status dicts
    reg_json = []
    for r in reg_rows:
        rr = dict(r); rr["status_counts"] = json.loads(r["status_counts"]); reg_json.append(rr)

    status_counts_all = df.configuration_status.value_counts().to_dict()
    ordinary_counts = ordinary_df.configuration_status.value_counts().to_dict()
    suppressed_df = df[df.background_suppression_scale < 1.0]
    supp_by_scale = []
    for supp_label, g in df.groupby("background_suppression_label", sort=True):
        supp_by_scale.append(dict(
            label=supp_label, scale=float(g.background_suppression_scale.iloc[0]),
            model_type=str(g.background_model_type.iloc[0]),
            n_rows=int(len(g)), model_feasible_rows=int(g.joint_feasible.sum()),
            empirical_witnesses_n=int(g.empirical_containment_witness_exists.sum()),
            status_counts={str(k): int(v) for k, v in sorted(g.configuration_status.value_counts().to_dict().items())},
            witnesses_by_envelope={str(e): int(gg.empirical_containment_witness_exists.sum()) for e, gg in g.groupby("envelope", sort=True)}))
    # Counterexample explicitly recomputed from Stage 2/3 equations: combo49 permanent g=.014 p_bg=0 s=.01 f=.45
    ci_ce, sc_ce = 49, "permanent_g0.014"
    dce = stat[(stat.combo_idx == ci_ce) & (stat.scenario == sc_ce)].sort_values("log10Nc")
    grow_ce = grid.iloc[ci_ce]
    gm_ce = sm.GeneralModel(float(grow_ce.mu), float(grow_ce.U), float(grow_ce.delta))
    ace = mr.dense_case(dce, gm_ce, 1.0)
    Tb_ce, Bb_ce, Eb_ce = mr.background_arrays(float(grow_ce.mu), 0.0)
    f_ce = 0.45; s_ce = 0.01
    Tlo_ce = ace["Tlo"]; Thi_ce = ace["Thi"]; prod_lo_ce = ace["prod_lo"]; prod_hi_ce = ace["prod_hi"]
    Tagg_hi_ce = f_ce * Thi_ce + (1.0 - f_ce) * s_ce * Tb_ce
    Tagg_lo_ce = f_ce * Tlo_ce + (1.0 - f_ce) * s_ce * Tb_ce
    Nlo_ce = f_ce * prod_lo_ce + (1.0 - f_ce) * s_ce * Tb_ce * Bb_ce
    Nhi_ce = f_ce * prod_hi_ce + (1.0 - f_ce) * s_ce * Tb_ce * Bb_ce
    beta_ratio_ce = np.vstack([Nlo_ce / Tagg_lo_ce, Nlo_ce / Tagg_hi_ce, Nhi_ce / Tagg_lo_ce, Nhi_ce / Tagg_hi_ce])
    p_ce = f_ce * ace["pd"] + (1.0 - f_ce) * 0.0
    counterexample = dict(
        combo_idx=ci_ce, scenario=sc_ce, p_bg=0.0, background_suppression_scale=s_ce, f_copy=f_ce,
        max_T_upper=float(Tagg_hi_ce.max()), min_T_lower=float(Tagg_lo_ce.min()),
        beta_lower=float(beta_ratio_ce.min()), beta_upper=float(beta_ratio_ce.max()),
        max_abs_beta=float(np.max(np.abs(beta_ratio_ce))),
        p_agg_min=float(p_ce.min()), p_agg_max=float(p_ce.max()),
        satisfies_T_cap=bool(float(Tagg_hi_ce.max()) <= TARGET),
        satisfies_beta_cap=bool(float(np.max(np.abs(beta_ratio_ce))) <= mr.BETA_CAP),
        satisfies_representative_envelope=bool(float(p_ce.min()) >= rep[0] and float(p_ce.max()) <= rep[1]),
        satisfies_all_recovered_envelope=bool(float(p_ce.min()) >= allr[0] and float(p_ce.max()) <= allr[1]),
        satisfies_both_envelopes=bool(float(p_ce.min()) >= rep[0] and float(p_ce.max()) <= rep[1] and
                                      float(p_ce.min()) >= allr[0] and float(p_ce.max()) <= allr[1]),
        model_relative_assessment="suppressed background s=0.01 is an uncalibrated alternative; witness is model-relative, not biological validation")
    # Unresolved example: combo60 sw_g0.05_half satisfies nominal criteria but unresolved under conservative uncertainty
    du_ex = stat[(stat.combo_idx == 60) & (stat.scenario == "sw_g0.05_half")].sort_values("log10Nc")
    ex_row = ordinary_df[(ordinary_df.combo_idx == 60) & (ordinary_df.scenario == "sw_g0.05_half") &
                         (ordinary_df.p_bg_label == "p_bg_0_audited_baseline") & (ordinary_df.envelope == "all_recovered")].iloc[0]
    unresolved_example = dict(
        combo_idx=60, scenario="sw_g0.05_half", primary_status="unresolved",
        nominal_T_max=float(du_ex["T"].max()), nominal_abs_beta_max=float(du_ex["beta"].abs().max()),
        nominal_satisfies_T_beta=bool(float(du_ex["T"].max()) <= TARGET and float(du_ex["beta"].abs().max()) <= mr.BETA_CAP),
        conservative_joint_feasible_pbg0_s1=bool(ex_row.joint_feasible),
        configuration_status_pbg0_all_recovered=str(ex_row.configuration_status),
        note="Nominal criteria can be met while conservative uncertainty envelopes prevent certification; unresolved is not proof of infeasibility.")
    # Empirical endpoint scope (frozen 89-species GC subset max; seven screened diversity species exceed)
    figd = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    scr_mask = (figd["has_census"] == True) & (figd["flag"] == 0)  # noqa: E712
    screened_exceed = int((pd.to_numeric(figd.loc[scr_mask, "nc"], errors="coerce") > 1618744682).sum())
    screened_max = float(pd.to_numeric(figd.loc[scr_mask, "nc"], errors="coerce").max())
    endpoint_scope = dict(
        endpoint_nc=1618744682,
        endpoint_role="maximum census in the 89-species frozen GC matched subset (Passer domesticus 1,618,744,682); endpoint of Stage 3 empirical census mask",
        not_global_empirical_max=True,
        screened_diversity_species_exceeding_endpoint=screened_exceed,
        screened_diversity_max_nc=screened_max,
        note="Seven screened diversity observations exceed the frozen-GC endpoint; do not describe it as the maximum empirical census globally.")
    combined = {
        "n_cases_per_pbg_envelope_suppression": int(n_cases),
        "n_p_bg_options": len(pbg_options), "n_envelopes": len(envelopes),
        "n_suppression_scales": len(suppression_options),
        "suppression_scales": [dict(label=l, scale=float(v), role=r) for l, v, r in suppression_options],
        "n_configuration_rows": int(len(df)),
        "dense_grid_points": int(len(mr.XD)), "dense_grid_log10_min": float(mr.XD.min()),
        "dense_grid_log10_max": float(mr.XD.max()),
        "empirical_census_endpoint_nc": int(1618744682),
        "empirical_census_endpoint_log10": float(mr.LOG10_EMP_MAX),
        "empirical_census_endpoint_in_grid": bool(np.any(mr.XD == mr.LOG10_EMP_MAX)),
        "empirical_census_mask_points": int(mr.EMP_MASK.sum()),
        "endpoint_scope": endpoint_scope,
        "p_bg_options": [dict(label=l, value=float(v), role=r) for l, v, r in pbg_options],
        "envelopes": [dict(id=e[0], low=float(e[1]), high=float(e[2]), description=e[3]) for e in envelopes],
        "baseline_p_bg_0": baseline_status,
        "status_counts_all_configurations": {str(k): int(v) for k, v in sorted(status_counts_all.items())},
        "ordinary_unscaled_neutral": dict(
            n_rows=int(len(ordinary_df)), model_feasible_rows=int(ordinary_df.joint_feasible.sum()),
            empirical_containment_witness_n=int(ordinary_df.empirical_containment_witness_exists.sum()),
            any_empirical_containment_witness=bool(ordinary_df.empirical_containment_witness_exists.any()),
            status_counts={str(k): int(v) for k, v in sorted(ordinary_counts.items())}),
        "suppressed_background_alternatives": dict(
            n_rows=int(len(suppressed_df)), model_feasible_rows=int(suppressed_df.joint_feasible.sum()),
            empirical_containment_witness_n=int(suppressed_df.empirical_containment_witness_exists.sum()),
            any_empirical_containment_witness=bool(suppressed_df.empirical_containment_witness_exists.any()),
            by_scale=supp_by_scale,
            assessment="Scaled-neutral backgrounds with s<1 are uncalibrated sensitivity alternatives: no independent empirical estimate of s exists (evidence register E15a/E15b are model-derived at p_bg=0 only). Some suppressed configurations satisfy conservative T/beta and empirical GC envelopes; this does NOT validate the mechanism biologically and does NOT create an ordinary-background witness."),
        "background_suppression_assessment": "Ordinary unscaled neutral backgrounds (s=1) have zero empirical containment witnesses; suppressed backgrounds (s<1) are uncalibrated alternatives. The zero-witness conclusion applies to ordinary neutral backgrounds only, not to uncalibrated suppressed alternatives.",
        "any_empirical_containment_witness": bool(df.empirical_containment_witness_exists.any()),
        "empirical_containment_witness_n": int(df.empirical_containment_witness_exists.sum()),
        "model_feasible_rows_n": int(df.joint_feasible.sum()),
        "counterexample_fixed_f": counterexample,
        "unresolved_example_combo60_sw_g0.05_half": unresolved_example,
        "status_by_pbg_envelope_suppression": {
            f"{supp}|{pb}|{env}": {str(k): int(v) for k, v in sorted(g.configuration_status.value_counts().to_dict().items())}
            for (supp, pb, env), g in df.groupby(["background_suppression_label", "p_bg_label", "envelope"], sort=True)},
        "parameter_region_summary": reg_json,
        "background_parameter_statement": "p_bg is a mutation-only background composition model parameter, not measured nonfocal GC. p_bg=0 is the audited Stage 3 optimum; p_bg=0.5 is a theoretical symmetric baseline; measured whole-genome/representative/all-recovered GC envelope values used as p_bg are sensitivity mappings only, not independent p_bg estimates.",
        "calibration_statement": "delta, U and mu grid values lie in the Stage 1 external calibration ranges; g and lambda are hypothetical exploratory scenarios with no direct persistent measurement; f_copy, focal fraction and focal GC are unmeasured; background suppression scale s<1 is uncalibrated.",
        "claim_scope": "Model-relative classification conditional on Stage 2/3 conservative finite-population and conditional-slice coupling envelopes, chosen p_bg role, empirical GC envelope and background suppression scale. Suppressed backgrounds are uncalibrated alternatives; no biological validation or historical classification change is claimed.",
        "plateau_criterion": {
            "T_ceiling_benchmark": 0.01643,
            "beta_definition": "d log T / d log Nc",
            "primary_criterion": "T <= 0.01643 and |beta| <= 0.1 over Nc=1e8..1e13 including uncertainty",
            "retained_diagnostics": ["original 0 <= beta <= 0.1 criterion", "finite-population correction sign", "uncertainty", "stage 7 historical classifications unchanged"],
            "scope_note": "T is the modeled total diversity; Nc is census population size used as a proxy for effective size; evidence thresholds remain model-relative, not biological validation."},
        "coupling_transfer_assumption": {
            "source": "conditional-slice coupling envelope transfer from Stage 7 used in Stage 1-4 conservative envelopes",
            "T_diversity_allowance": 3e-6,
            "T_slope_allowance_per_decade": 1e-6,
            "beta_allowance_formula": "1e-6/(T*ln(10))",
            "baseline_coupling_scale": 1.0,
            "calibrated": False,
            "note": "Conditional-slice coupling envelope transfer remains an assumption, not an empirically calibrated fact; all Stage 5 joint, nominal, uncertainty and focal classifications are conditional on it."},
        "unmatched_residual_limitation": "7,607,199,763 unmatched exact-core bases (all-187; frozen scope 7,534,432,461 across 177 available directions) have per-direction overlap bounds but no per-base coordinates; model-relative exclusions do not resolve their per-site composition."}
    # Nominal-witness configurations mislabeled as empirical exclusions previously: test and document explicitly
    nomw = df[df.configuration_status == "unresolved_nominal_witness_conservative_uncertainty"]
    # Fixed auditor example: combo31 permanent_g0.014 p_bg=0.38631 s=0.001 f_copy=0.11693
    d31 = stat[(stat.combo_idx == 31) & (stat.scenario == "permanent_g0.014")].sort_values("log10Nc")
    rp31 = grid.iloc[31]
    gm31 = sm.GeneralModel(float(rp31.mu), float(rp31.U), float(rp31.delta))
    a31 = mr.dense_case(d31, gm31, 1.0)
    Tb31, Bb31, Eb31 = mr.background_arrays(float(rp31.mu), 0.38631)
    x31 = d31.log10Nc.to_numpy(float)
    splT31 = CubicSpline(x31 * math.log(10.0), d31["T"].to_numpy(float), bc_type="not-a-knot")
    splB31 = CubicSpline(x31 * math.log(10.0), d31["beta"].to_numpy(float), bc_type="not-a-knot")
    Tc31 = splT31(mr.XD * math.log(10.0)); Bc31 = splB31(mr.XD * math.log(10.0))
    f31 = 0.11693; s31 = 0.001; pb31 = 0.38631
    Tagg31 = f31 * Tc31 + (1.0 - f31) * s31 * Tb31
    Nagg31 = f31 * Tc31 * Bc31 + (1.0 - f31) * s31 * Tb31 * Bb31
    Bagg31 = Nagg31 / Tagg31
    Tlo31 = f31 * a31["Tlo"] + (1.0 - f31) * s31 * Tb31
    Nhi31 = f31 * a31["prod_hi"] + (1.0 - f31) * s31 * Tb31 * (Bb31 + Eb31)
    cons_beta_upper31 = float(np.max(Nhi31 / Tlo31))
    pagg31 = f31 * a31["pd"] + (1.0 - f31) * pb31
    nom_example = dict(
        combo_idx=31, scenario="permanent_g0.014", p_bg=pb31, background_suppression_scale=s31,
        f_copy=f31, nominal_max_T=float(Tagg31.max()), nominal_max_abs_beta=float(np.max(np.abs(Bagg31))),
        conservative_beta_upper_bound=cons_beta_upper31,
        nominal_p_agg_min=float(pagg31.min()), nominal_p_agg_max=float(pagg31.max()),
        satisfies_nominal_T_beta=bool(float(Tagg31.max()) <= TARGET and float(np.max(np.abs(Bagg31))) <= mr.BETA_CAP),
        conservative_beta_exceeds_cap=bool(cons_beta_upper31 > mr.BETA_CAP),
        satisfies_representative_envelope=bool(float(pagg31.min()) >= rep[0] and float(pagg31.max()) <= rep[1]),
        satisfies_all_recovered_envelope=bool(float(pagg31.min()) >= allr[0] and float(pagg31.max()) <= allr[1]),
        note="Conservative |beta| upper bound slightly exceeds 0.1; nominal criteria and empirical GC envelope are met; this is unresolved conservative non-certification, not exclusion.")
    combined["nominal_witness_conservative_uncertainty"] = dict(
        n_rows=int(len(nomw)),
        by_envelope={str(k): int(v) for k, v in nomw.envelope.value_counts().to_dict().items()},
        by_suppression_scale={str(k): int(v) for k, v in nomw.background_suppression_scale.value_counts().to_dict().items()},
        by_p_bg={str(k): int(v) for k, v in nomw.p_bg_label.value_counts().to_dict().items()},
        table="stage5_nominal_witnesses.tsv",
        example_combo31=nom_example,
        statement=("Configurations with conservative-upper uncertainty exceeding a boundary but nominal central criteria plus empirical GC containment satisfied are explicitly classified unresolved_nominal_witness_conservative_uncertainty, not excluded. Failure of conservative certification is not proof of incompatibility."))
    combined["uncertainty_classification_statement"] = ("excluded_model_requirements is reserved for primary-status-excluded cases; unresolved_uncertainty_not_certified, unresolved_nominal_witness_conservative_uncertainty and unresolved_optimistic_uncertainty_conservative_exclusion are conservative non-certifications, not model-infeasibility proofs.")
    # Oracle optimistic uncertainty test summary and fixed auditor counterexample combo22
    optw = df[df.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion"]
    # Recompute combo22 fixed f=.117391 under DeltaT_copy=+3e-6 for traceability
    d22 = stat[(stat.combo_idx == 22) & (stat.scenario == "sw_g0.05_full")].sort_values("log10Nc")
    rp22 = grid.iloc[22]
    a22 = mr.dense_case(d22, sm.GeneralModel(float(rp22.mu), float(rp22.U), float(rp22.delta)), 1.0)
    Tb22, Bb22, Eb22 = mr.background_arrays(float(rp22.mu), 0.38631)
    x22 = d22.log10Nc.to_numpy(float)
    Tc22 = CubicSpline(x22 * math.log(10.0), d22["T"].to_numpy(float), bc_type="not-a-knot")(mr.XD * math.log(10.0))
    Bc22 = CubicSpline(x22 * math.log(10.0), d22["beta"].to_numpy(float), bc_type="not-a-knot")(mr.XD * math.log(10.0))
    f22 = 0.117391; s22 = 0.001; A22 = 3.0e-6
    T022 = f22 * (Tc22 + A22) + (1.0 - f22) * s22 * Tb22
    N022 = f22 * Tc22 * Bc22 + (1.0 - f22) * s22 * Tb22 * Bb22
    B022 = N022 / T022
    p022 = f22 * a22["pd"] + (1.0 - f22) * 0.38631
    combined["optimistic_uncertainty_analysis"] = dict(
        n_rows_reclassified=int(len(optw)),
        by_envelope={str(k): int(v) for k, v in optw.envelope.value_counts().to_dict().items()},
        by_suppression_scale={str(k): int(v) for k, v in optw.background_suppression_scale.value_counts().to_dict().items()},
        by_p_bg={str(k): int(v) for k, v in optw.p_bg_label.value_counts().to_dict().items()},
        table="stage5_optimistic_witnesses.tsv",
        copy_T_perturbation_window=[-3.0e-6, 3.0e-6],
        optimistic_slope_margin_factor=2.0,
        optimistic_slope_margin_formula="2 * 1e-6/(T ln 10)",
        example_combo22=dict(
            combo_idx=22, scenario="sw_g0.05_full", p_bg=0.38631, background_suppression_scale=0.001,
            f_copy=f22, delta_T_copy=A22, max_T=float(T022.max()), max_abs_beta=float(np.max(np.abs(B022))),
            p_agg_min=float(p022.min()), p_agg_max=float(p022.max()),
            satisfies_T_beta=bool(float(T022.max()) <= TARGET and float(np.max(np.abs(B022))) <= mr.BETA_CAP),
            satisfies_representative_envelope=bool(float(p022.min()) >= rep[0] and float(p022.max()) <= rep[1]),
            note="Constant copying-component perturbation +3e-6 satisfies nominal T/beta criteria and GC containment; conservative failure is NOT demonstrated incompatibility."),
        statement="Excluded rows are reclassified unresolved if an explicit optimistic uncertainty relaxation (copying T perturbation within +/-3e-6 and 2x Stage7 slope margin) permits a witness; no excluded row has a nonempty optimistic interval under this test.")
    # Coverage calibration mixture-denominator mapping
    mw = df[df.joint_feasible.astype(bool)]
    ew = df[df.empirical_containment_witness_exists.astype(bool)]
    Ulo, Uhi = 7.0e-6, 8.75e-6
    combo49_U = 7.87e-6
    combined["coverage_calibration_mapping"] = dict(
        human_marker_aggregate_coverage_range=[Ulo, Uhi],
        mapping_equation="U_aggregate = f_copy * U_component under equal site sampling and no background copying",
        e04_scope="E04 measures human marker-level aggregate conversion coverage; E23 component copying-coverage calibration is unidentified without independent f_copy",
        headline_combo49_fixed_f=0.45,
        headline_combo49_U_component_grid=combo49_U,
        headline_combo49_implied_aggregate_coverage=0.45 * combo49_U,
        headline_combo49_below_human_aggregate_range=bool(0.45 * combo49_U < Ulo),
        headline_combo49_implied_component_if_aggregate_range=[Ulo / 0.45, Uhi / 0.45],
        model_feasible_rows=int(len(mw)),
        model_feasible_witness_aggregate_in_range_n=int(mw.coverage_in_aggregate_evidence_range.fillna(False).astype(bool).sum()),
        empirical_witness_rows=int(len(ew)),
        empirical_witness_aggregate_in_range_n=int(ew.coverage_in_aggregate_evidence_range.fillna(False).astype(bool).sum()),
        component_calibration_status="unidentified_without_independent_f_copy",
        assessment="Human marker-level endpoints measure aggregate coverage. If Stage2 U is component coverage, implied aggregate is f_copy*U; at headline combo49 fixed f=.45 U=7.87e-6 gives 3.5415e-6, below the 7.0e-6-8.75e-6 evidence range. If observed aggregate 7.0e-6-8.75e-6 is mapped to component coverage, component is 15.56e-6-19.44e-6 at f=.45. Component U is not identified without measured f_copy; joint feasibility reports mapping outcomes separately rather than treating E04 as a direct component constraint.")
    write_json(os.path.join(S5, "stage5_joint_summary.json"), combined)

    # Stage 4 aggregate baseline endpoint check (exact endpoint 1,618,744,682)
    st60 = stat[(stat.combo_idx == 60) & (stat.scenario == "permanent_g0.014")].sort_values("log10Nc")
    prow = grid.iloc[60]
    gm60 = sm.GeneralModel(float(prow.mu), float(prow.U), float(prow.delta))
    L = mr.LOG10_EMP_MAX
    def bg_grid(mu, pb, X):
        Nc = 10.0 ** X
        T0 = mr.T_bg_vec(mu, pb, Nc=Nc)
        def beta_at(h):
            return (mr.T_bg_vec(mu, pb, Nc=Nc * math.exp(h)) - mr.T_bg_vec(mu, pb, Nc=Nc * math.exp(-h))) / (2.0 * h) / T0
        b1 = beta_at(5e-4); b2 = beta_at(1e-3)
        return T0, b1, np.abs(b1 - b2) + 1e-13
    orig_XD, orig_NC, orig_mask = mr.XD.copy(), mr.NC_D.copy(), mr.EMP_MASK.copy()
    base = np.linspace(8.0, 13.0, 4001)
    grids = [("truncated_4001", base),
             ("exact_endpoint_4002", np.unique(np.concatenate([base, [L]]))),
             ("refined_8002", np.unique(np.concatenate([np.linspace(8.0, 13.0, 8001), [L]])))]
    ep_rows = []
    for name, X in grids:
        mr.XD = X; mr.NC_D = 10.0 ** X; mr.EMP_MASK = X <= L + 1e-12
        a1 = mr.dense_case(st60, gm60, 1.0)
        Ts = []; Bs = []; Es = []
        for pb in mr.P_BG_GRID:
            T, b, e = bg_grid(float(prow.mu), float(pb), X); Ts.append(T); Bs.append(b); Es.append(e)
        me = mr.eval_bounds(a1, np.vstack(Ts), np.vstack(Bs), np.vstack(Es), mr.P_BG_GRID, mr.EMP_MASK, False)
        feas = me["joint_feasible"] & np.isfinite(me["gc_req_joint"])
        j = int(np.argmin(np.where(feas, me["gc_req_joint"], np.inf)))
        ep_rows.append(dict(grid=name, grid_points=int(len(X)), mask_points=int(mr.EMP_MASK.sum()),
                            contains_exact_endpoint=bool(np.any(X == L)),
                            last_mask_log10=float(X[mr.EMP_MASK][-1]),
                            threshold_empcensus_asym=float(me["gc_req_joint"][j]),
                            optimum_pbg=float(mr.P_BG_GRID[j]), feasible_pbg_points=int(feas.sum())))
    mr.XD, mr.NC_D, mr.EMP_MASK = orig_XD, orig_NC, orig_mask
    ep_df = pd.DataFrame(ep_rows)
    ep_df["delta_vs_exact"] = ep_df.threshold_empcensus_asym - float(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "threshold_empcensus_asym"].iloc[0])
    ep_df.to_csv(os.path.join(S5, "stage5_baseline_endpoint_check.tsv"), sep="\t", index=False, float_format="%.15g")
    exact_thr = float(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "threshold_empcensus_asym"].iloc[0])
    trunc_thr = float(ep_df.loc[ep_df.grid == "truncated_4001", "threshold_empcensus_asym"].iloc[0])
    endpoint_summary = dict(
        rows=ep_rows, endpoint_nc=1618744682, endpoint_log10=float(L),
        truncated_threshold=trunc_thr, exact_endpoint_threshold=exact_thr,
        endpoint_minus_truncated=exact_thr - trunc_thr,
        refined_minus_exact=float(ep_df.loc[ep_df.grid == "refined_8002", "threshold_empcensus_asym"].iloc[0]) - exact_thr,
        endpoint_grid_membership=[bool(ep_df.loc[ep_df.grid == "truncated_4001", "contains_exact_endpoint"].iloc[0]),
                                   bool(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
                                   bool(ep_df.loc[ep_df.grid == "refined_8002", "contains_exact_endpoint"].iloc[0])],
        exact_endpoint_shift_small=bool(abs(exact_thr - trunc_thr) < 1e-4),
        stage4_baseline_reproduced=bool(round(min_gc, 10) == round(BENCH, 10)),
        endpoint_scope=endpoint_scope)
    write_json(os.path.join(S5, "stage5_baseline_endpoint_check.json"), endpoint_summary)

    # Strict focal-boundary equality and constrained vs unconstrained nonfocal tests
    P_lo, P_hi = wg
    focal_rows = []
    for env_name, E_lo, E_hi in [("representative", rep[0], rep[1]), ("all_recovered", allr[0], allr[1])]:
        # constrained nonfocal in [P_lo,P_hi]
        bp_env = (E_hi - P_lo) / (BENCH - P_lo)
        up_env = min(max((E_hi - (1.0 - bp_env) * P_lo) / bp_env, 0.0), 1.0)
        f012_env = min(max((E_hi - (1.0 - 0.12) * P_lo) / 0.12, 0.0), 1.0)
        focal_rows.append(dict(envelope=env_name, nonfocal_model="constrained_whole_genome_envelope",
                               nonfocal_low=P_lo, nonfocal_high=P_hi, breakpoint_f=bp_env,
                               upper_at_breakpoint=up_env, benchmark=BENCH,
                               absolute_boundary_error=abs(up_env - BENCH),
                               boundary_equality_holds=bool(abs(up_env - BENCH) < 1e-12),
                               strict_exclusion_at_equality=bool(up_env < BENCH),
                               example_f=0.12, example_upper=f012_env,
                               example_strict_exclusion=bool(f012_env < BENCH),
                               example_unconstrained_interval_lo=0.0 if 0.12 > 0 else None,
                               example_unconstrained_interval_hi=min(1.0, E_hi / 0.12),
                               benchmark_scope=focal_benchmark_scope,
                               conditional_mixture_mapping=focal_mixture_mapping,
                               focal_annotation_inferred=False,
                               note="0.119718/0.762987 assume P constrained to observed whole-genome envelope [0.386310,0.457133]"))
        # unconstrained nonfocal P in [0,1]
        bp_unc = E_hi / BENCH
        hi_at_bp_unc = min(1.0, E_hi / bp_unc)
        f012_lo_unc = max(0.0, (E_lo - (1.0 - 0.12)) / 0.12)
        f012_hi_unc = min(1.0, E_hi / 0.12)
        focal_rows.append(dict(envelope=env_name, nonfocal_model="unconstrained_[0,1]",
                               nonfocal_low=0.0, nonfocal_high=1.0, breakpoint_f=bp_unc,
                               upper_at_breakpoint=hi_at_bp_unc, benchmark=BENCH,
                               absolute_boundary_error=abs(hi_at_bp_unc - BENCH),
                               boundary_equality_holds=bool(abs(hi_at_bp_unc - BENCH) < 1e-12),
                               strict_exclusion_at_equality=bool(hi_at_bp_unc < BENCH),
                               example_f=0.12, example_upper=min(1.0, E_hi / 0.12),
                               example_strict_exclusion=bool(min(1.0, E_hi / 0.12) < BENCH),
                               example_unconstrained_interval_lo=f012_lo_unc,
                               example_unconstrained_interval_hi=f012_hi_unc,
                               benchmark_scope=focal_benchmark_scope,
                               conditional_mixture_mapping=focal_mixture_mapping,
                               focal_annotation_inferred=False,
                               note="unconstrained nonfocal P in [0,1]: breakpoint E_hi/benchmark = 0.464834/0.855908; at f=0.12 focal interval is [0,1]"))
    fdf = pd.DataFrame(focal_rows)
    fdf.to_csv(os.path.join(S5, "stage5_focal_boundary_tests.tsv"), sep="\t", index=False, float_format="%.15g")
    focal_summary = dict(
        benchmark=BENCH, nonfocal_envelope=[P_lo, P_hi],
        constrained_breakpoints={"representative": float((rep[1] - P_lo) / (BENCH - P_lo)),
                                 "all_recovered": float((allr[1] - P_lo) / (BENCH - P_lo))},
        unconstrained_breakpoints={"representative": float(rep[1] / BENCH),
                                   "all_recovered": float(allr[1] / BENCH)},
        strict_boundary_equality_verified=bool(fdf.boundary_equality_holds.all()),
        strict_exclusion_at_equality_any=bool(fdf.strict_exclusion_at_equality.any()),
        constrained_vs_unconstrained_distinguished=True,
        at_f012_constrained_excludes=bool(fdf[(fdf.nonfocal_model == "constrained_whole_genome_envelope")].example_strict_exclusion.all()),
        at_f012_unconstrained_interval_includes_1=bool((fdf[fdf.nonfocal_model == "unconstrained_[0,1]"].example_unconstrained_interval_hi == 1.0).all()),
        at_f012_unconstrained_excludes_any=bool(fdf[fdf.nonfocal_model == "unconstrained_[0,1]"].example_strict_exclusion.any()),
        focal_composition_inferred_from_aggregate=False,
        benchmark_scope=focal_benchmark_scope,
        focal_mixture_mapping=focal_mixture_mapping,
        strict_inequality_note="Strict exclusion requires p_f_hi < benchmark and f strictly above breakpoint under the conditional mapping; equality never excludes.",
        focal_annotation_inferred=False,
        rows= focal_rows,
        note="Stage 4 aggregate requirement benchmark and focal decomposition reproduced; strict p_f_hi < benchmark excludes only strictly above relevant breakpoint; equality does not exclude. No focal annotation exists and none is inferred from aggregate composition.")
    write_json(os.path.join(S5, "stage5_focal_boundary_tests.json"), focal_summary)

    print(json.dumps(dict(
        n_cases=n_cases, n_rows=len(df), runtime_seconds=round(time.time() - t0, 2),
        baseline_min_gc=min_gc, baseline_gap=abs(min_gc - BENCH),
        reproduced_to_reported_precision=baseline_status["reproduced_to_reported_precision"],
        model_feasible_b0=baseline_status["model_feasible_cases"],
        any_empirical_witness=combined["any_empirical_containment_witness"],
        empirical_witness_n=combined["empirical_containment_witness_n"],
        ordinary_witness_n=combined["ordinary_unscaled_neutral"]["empirical_containment_witness_n"],
        suppressed_witness_n=combined["suppressed_background_alternatives"]["empirical_containment_witness_n"],
        status_counts=combined["status_counts_all_configurations"],
        focal_boundary_equality=focal_summary["strict_boundary_equality_verified"],
        focal_constrained_breakpoints=focal_summary["constrained_breakpoints"],
        focal_unconstrained_breakpoints=focal_summary["unconstrained_breakpoints"],
        endpoint_membership=endpoint_summary["endpoint_grid_membership"]), indent=2))


if __name__ == "__main__":
    main()
