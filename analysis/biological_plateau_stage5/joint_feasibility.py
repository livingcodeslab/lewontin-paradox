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
COVERAGE_AGG_LO = 7.0e-6
COVERAGE_AGG_HI = 8.75e-6
WILLIAMS_RATE = 5.9e-6
PALAMARA_RATE = 6.0e-6
E05_MU_LOW = 3.2532279809856056e-9
E05_MU_HIGH = 1.17e-8


def mu_aggregate_scalar(mu, f, p_bg):
    """Stage 2 aggregate mutation rate for mixture copying fraction f and background p_bg.

    From model.py asymmetric mutation-only background equations:
      mu_aggregate = mu * [1 - (1-f)*(2*p_bg-1)^2/3].
    At p_bg=0 this is mu*(2+f)/3.
    """
    return float(mu) * (1.0 - (1.0 - float(f)) * ((2.0 * float(p_bg) - 1.0) ** 2) / 3.0)


def gc_changing_fraction_mixture(f, p_bg):
    """Predicted GC-class-changing mutation fraction in the calibrated mixture.

    Copying component symmetric mutation has GC-changing fraction 2/3; mutation-only
    background at p_bg has event-rate factor r=1-(2p_bg-1)^2/3 and GC-changing
    fraction 4p(1-p)/(1+2p(1-p)) (zero at p=0 or 1).  Weighted by mutation events.
    """
    f = np.asarray(f, float); p = np.asarray(p_bg, float)
    r = 1.0 - ((2.0 * p - 1.0) ** 2) / 3.0
    bg = np.where((p > 0.0) & (p < 1.0), 4.0 * p * (1.0 - p) / (1.0 + 2.0 * p * (1.0 - p)), 0.0)
    return (f * (2.0 / 3.0) + (1.0 - f) * r * bg) / (f + (1.0 - f) * r)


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


def permissive_boundary_f_bounds(Tcopy, Bcopy, Tb, Bb, pb, supp, dT, pc_min, pc_max, emp_lo, emp_hi,
                                 slope_margin_factor=2.0):
    """Legacy permissive boundary-stress test (diagnostic only).

    This was the prior optimistic calculation.  It applies a constant copying-T
    shift dT within +/-3e-6 and adds a positive beta-slope relaxation
    slope_margin_factor*1e-6/ln10 to the numerator, which can allow a small
    violation of the beta cap.  It is retained solely to preserve prior
    unresolved-boundary flags; it is NOT used as a full-envelope witness and
    never supports an exclusion.  Full documented Stage 2 envelope witnesses
    use full_envelope_optimistic_f_bounds.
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
        return dict(feasible=False)
    fw = float(min(max(0.5 * (raw_lo + raw_hi), 0.0), 1.0))
    Tagg = fw * Tcopy_pert + (1.0 - fw) * Tbg
    Nagg = fw * Tcopy * Bcopy + (1.0 - fw) * Tbg * Bb
    Bagg = Nagg / Tagg
    return dict(feasible=True, f=float(fw), max_T=float(Tagg.max()),
                max_abs_beta=float(np.max(np.abs(Bagg))),
                p_agg_min=float(fw * pc_min + (1.0 - fw) * pb),
                p_agg_max=float(fw * pc_max + (1.0 - fw) * pb),
                delta_T_copy=float(dT), raw_lo=raw_lo, raw_hi=raw_hi,
                exceeds_beta_cap_under_stored_witness=bool(float(np.max(np.abs(Bagg))) > mr.BETA_CAP + 1e-12))


def full_envelope_optimistic_f_bounds(a, Tb, Bb, pb, supp, pc_min, pc_max, emp_lo, emp_hi):
    """Full documented Stage 2 envelope optimistic existence test for a common f.

    At each census point allow any copying T in [Tlo,Thi] and any copying beta
    in [Blo,Bhi] from mr.dense_case (these conservative bounds include Stage 2
    non-coupling T_err_base/beta_err_base and coupling T/slope allowances), plus
    empirical GC containment.  Let u=f*T_copy and S=(1-f)*supp*Tb.  For each x,
    T constraint is u <= TARGET-S and beta constraints are linear in u,b:
      u*b + S*Bb <= CAP*(u+S),  u*b + S*Bb >= -CAP*(u+S).
    For fixed f this gives lower/upper bounds on u of the form f*Tlo, f*Thi,
    S*K_low(x), TARGET-S, S*K_up(x).  Pairwise inequalities are linear in f;
    they are intersected exactly with mr.apply_le over all census points.
    This is deliberately generous: failure here is a strong exclusion witness.
    """
    Tlo = a["Tlo"]; Thi = a["Thi"]; Blo = a["Blo"]; Bhi = a["Bhi"]
    bgt = float(supp) * Tb
    K_low = np.full_like(bgt, -np.inf)
    K_up = np.full_like(bgt, np.inf)
    c1 = Bhi + mr.BETA_CAP
    r1 = -(mr.BETA_CAP + Bb)
    m = c1 > mr.TOL
    if np.any(m): K_low[m] = np.maximum(K_low[m], r1[m] / c1[m])
    m = c1 < -mr.TOL
    if np.any(m): K_up[m] = np.minimum(K_up[m], r1[m] / c1[m])
    c2 = Blo - mr.BETA_CAP
    r2 = mr.BETA_CAP - Bb
    m = c2 > mr.TOL
    if np.any(m): K_up[m] = np.minimum(K_up[m], r2[m] / c2[m])
    m = c2 < -mr.TOL
    if np.any(m): K_low[m] = np.maximum(K_low[m], r2[m] / c2[m])
    lb = 0.0; ub = 1.0; bad = False
    def add_le_arrays(A, C):
        nonlocal lb, ub, bad
        A = np.asarray(A, float); C = np.asarray(C, float)
        if A.size == 0: return
        d = A - C
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = -C / d
        pos = d > mr.TOL; neg = d < -mr.TOL; zer = ~(pos | neg)
        if np.any(pos): ub = min(ub, float(np.min(ratio[pos])))
        if np.any(neg): lb = max(lb, float(np.max(ratio[neg])))
        bad = bad or bool(np.any(zer & (C > mr.TOL)))
    # f*Tlo <= TARGET-S
    add_le_arrays(Tlo - TARGET, bgt - TARGET)
    # f*Tlo <= S*K_up where K_up finite
    fin_up = np.isfinite(K_up)
    if np.any(fin_up):
        add_le_arrays(Tlo[fin_up], -bgt[fin_up] * K_up[fin_up])
    # S*K_low <= f*Thi and S*(K_low+1) <= TARGET where K_low finite
    fin_lo = np.isfinite(K_low)
    if np.any(fin_lo):
        add_le_arrays(-Thi[fin_lo], bgt[fin_lo] * K_low[fin_lo])
        add_le_arrays(-TARGET, bgt[fin_lo] * (K_low[fin_lo] + 1.0) - TARGET)
    # S*K_low <= S*K_up (forces f=1 if violated at finite both)
    m = fin_lo & fin_up
    if np.any(m):
        add_le_arrays(np.zeros(np.sum(m)), bgt[m] * (K_low[m] - K_up[m]))
    # Degenerate zero-coefficient beta-bound cases, if any.
    z = np.abs(c1) <= mr.TOL
    if np.any(z): add_le_arrays(np.zeros(np.sum(z)), -bgt[z] * (mr.BETA_CAP + Bb[z]))
    z = np.abs(c2) <= mr.TOL
    if np.any(z): add_le_arrays(np.zeros(np.sum(z)), -bgt[z] * (mr.BETA_CAP - Bb[z]))
    # Empirical GC containment.
    add_le_arrays(pc_max - emp_hi, pb - emp_hi)
    add_le_arrays(emp_lo - pc_min, emp_lo - pb)
    raw_lo = float(lb); raw_hi = float(ub)
    feas = bool((not bad) and raw_lo <= raw_hi + mr.TOL and raw_hi >= -mr.TOL and raw_lo <= 1.0 + mr.TOL)
    if not feas:
        return dict(feasible=False, raw_lo=raw_lo, raw_hi=raw_hi)
    fw = float(min(max(0.5 * (raw_lo + raw_hi), 0.0), 1.0))
    S = (1.0 - fw) * bgt
    u = np.minimum(fw * Thi, TARGET - S)
    with np.errstate(divide="ignore", invalid="ignore"):
        b_req_lo = np.maximum(Blo, -mr.BETA_CAP - S * (mr.BETA_CAP + Bb) / u)
        b_req_hi = np.minimum(Bhi,  mr.BETA_CAP + S * (mr.BETA_CAP - Bb) / u)
    target_b = np.where(u > 0, -S * Bb / np.where(u > 0, u, 1.0), 0.0)
    b = np.clip(target_b, b_req_lo, b_req_hi)
    T_c_w = np.where(fw > 0, u / fw, Tlo)
    Tagg = u + S
    Bagg = (u * b + S * Bb) / Tagg
    pmin = fw * pc_min + (1.0 - fw) * pb
    pmax = fw * pc_max + (1.0 - fw) * pb
    max_T = float(np.max(Tagg)); max_B = float(np.max(np.abs(Bagg)))
    ok = bool(max_T <= TARGET + 1e-12 and max_B <= mr.BETA_CAP + 1e-12 and
              pmin >= emp_lo - mr.TOL and pmax <= emp_hi + mr.TOL and
              not bad and np.all(np.isfinite(b_req_lo)) and np.all(np.isfinite(b_req_hi)) and
              np.all(b_req_lo <= b_req_hi + 1e-11) and
              float(np.min(T_c_w)) >= float(np.min(Tlo)) - 1e-12 and
              float(np.max(T_c_w)) <= float(np.max(Thi)) + 1e-12 and
              float(np.min(b)) >= float(np.min(Blo)) - 1e-12 and
              float(np.max(b)) <= float(np.max(Bhi)) + 1e-12)
    return dict(feasible=ok, raw_lo=raw_lo, raw_hi=raw_hi, f=float(fw),
                max_T=max_T, max_abs_beta=max_B, p_agg_min=float(pmin), p_agg_max=float(pmax),
                Tc_min=float(np.min(T_c_w)), Tc_max=float(np.max(T_c_w)),
                beta_min=float(np.min(b)), beta_max=float(np.max(b)))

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
                        opt_full_feas = False; opt_perm_feas = False
                        opt_mode = None; opt_f = opt_T = opt_B = opt_pmin = opt_pmax = None
                        opt_lo = opt_hi = opt_Tcmin = opt_Tcmax = opt_bmin = opt_bmax = opt_dT = None
                        opt_perm_meta = None
                        if (not cont_ok) and (not nom_feas):
                            ores = full_envelope_optimistic_f_bounds(
                                a, Tb, Bb, pb, supp_scale, pc_min, pc_max, emp_lo, emp_hi)
                            if ores.get("feasible"):
                                opt_full_feas = True; opt_mode = "full_envelope_box_Tlo_Thi_Blo_Bhi_pointwise"
                                opt_f = ores["f"]; opt_T = ores["max_T"]; opt_B = ores["max_abs_beta"]
                                opt_pmin = ores["p_agg_min"]; opt_pmax = ores["p_agg_max"]
                                opt_lo = ores["raw_lo"]; opt_hi = ores["raw_hi"]
                                opt_Tcmin = ores["Tc_min"]; opt_Tcmax = ores["Tc_max"]
                                opt_bmin = ores["beta_min"]; opt_bmax = ores["beta_max"]
                            for dT_try in (3.0e-6, -3.0e-6, 0.0):
                                pres = permissive_boundary_f_bounds(
                                    Tcopy, Bcopy, Tb, Bb, pb, supp_scale, dT_try,
                                    pc_min, pc_max, emp_lo, emp_hi)
                                if pres.get("feasible"):
                                    opt_perm_feas = True; opt_perm_meta = pres
                                    if not opt_full_feas:
                                        opt_mode = "permissive_boundary_only_no_full_envelope_witness"
                                        opt_f = pres["f"]; opt_T = pres["max_T"]; opt_B = pres["max_abs_beta"]
                                        opt_pmin = pres["p_agg_min"]; opt_pmax = pres["p_agg_max"]
                                        opt_dT = pres["delta_T_copy"]
                                    break
                        opt_feas = bool(opt_full_feas or opt_perm_feas)
                        # Coverage calibration common-fraction analysis (not at the minimum-GC model fw)
                        cov_f_lo = COVERAGE_AGG_LO / U
                        cov_f_hi = min(1.0, COVERAGE_AGG_HI / U)
                        coverage_at_model_fw = (float(fw * U) if fw is not None else None)
                        model_fw_in_range = bool(fw is not None and COVERAGE_AGG_LO <= fw * U <= COVERAGE_AGG_HI)
                        coverage_at_emp_f = (float(cont_f * U) if cont_ok and cont_f is not None else None)
                        emp_mid_in_range = bool(cont_ok and cont_f is not None and
                                                COVERAGE_AGG_LO <= cont_f * U <= COVERAGE_AGG_HI)
                        if cont_ok and cont_lo is not None and cont_hi is not None:
                            common_lo = max(float(cont_lo), cov_f_lo)
                            common_hi = min(float(cont_hi), cov_f_hi)
                            common_exists = bool(common_lo <= common_hi + mr.TOL)
                            common_f = float(0.5 * (common_lo + common_hi)) if common_exists else None
                            common_lo_o = float(common_lo); common_hi_o = float(common_hi)
                        else:
                            common_exists = False; common_f = common_lo_o = common_hi_o = None
                        coverage_component_if_grid_U_is_aggregate_emp = (
                            float(U / cont_f) if cont_ok and cont_f else None)
                        coverage_component_if_grid_U_is_aggregate_common = (
                            float(U / common_f) if common_exists and common_f else None)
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
                            if opt_full_feas:
                                exclusion_basis = (f"conservative/nominal checks failed, but a FULL-ENVELOPE Stage 2 uncertainty witness exists "
                                                   f"at f_copy={opt_f:.12g} (T_copy and beta_copy inside [Tlo,Thi]x[Blo,Bhi]; "
                                                   f"maxT={opt_T:.8g}, max|beta|={opt_B:.8g}, GC={opt_pmin:.8g}--{opt_pmax:.8g}); "
                                                   f"not demonstrated incompatibility")
                            else:
                                exclusion_basis = (f"conservative/nominal checks failed; prior permissive constant-shift boundary flag retained as "
                                                   f"unresolved conservative non-certification (f_copy={opt_f:.12g}, DeltaT={opt_dT:.2e}, "
                                                   f"maxT={opt_T:.8g}, max|beta|={opt_B:.8g}); NOT a full-envelope witness and NOT an exclusion")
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
                        # Williams 2015 conversion-rate comparable-denominator sensitivity and mu aggregate mapping
                        williams_f_required = (WILLIAMS_RATE / U) if U > 0 else None
                        williams_accommodated = bool(
                            cont_ok and cont_lo is not None and cont_hi is not None and
                            williams_f_required is not None and 0.0 <= williams_f_required <= 1.0 and
                            float(cont_lo) - mr.TOL <= williams_f_required <= float(cont_hi) + mr.TOL)
                        williams_in_screen = bool(williams_accommodated and common_exists)
                        williams_outside_screen = bool(williams_accommodated and not common_exists)
                        if common_exists and abs(pb) <= 1e-15:
                            mu_agg_lo = float(mu * (2.0 + common_lo_o) / 3.0)
                            mu_agg_hi = float(mu * (2.0 + common_hi_o) / 3.0)
                            mu_agg_mid = float(mu * (2.0 + common_f) / 3.0)
                            mu_agg_below = bool(mu_agg_hi < E05_MU_LOW - mr.TOL)
                            mu_agg_compat = bool(mu_agg_hi >= E05_MU_LOW - mr.TOL and mu_agg_lo <= E05_MU_HIGH + mr.TOL)
                            mu_agg_status = ("aggregate_mu_below_E05_lower_at_pbg0_coverage_fraction" if mu_agg_below else
                                             ("aggregate_mu_within_E05_range_at_pbg0_coverage_fraction" if mu_agg_compat else
                                              "aggregate_mu_outside_E05_range_at_pbg0_coverage_fraction"))
                        else:
                            mu_agg_lo = mu_agg_hi = mu_agg_mid = None
                            mu_agg_below = mu_agg_compat = None
                            mu_agg_status = "not_applicable_no_pbg0_coverage_common_fraction"
                        # Williams joint mutation-scope classification (general p_bg formula) and mixture GC-changing predictions
                        williams_mu_aggregate = (mu_aggregate_scalar(mu, williams_f_required, pb)
                                                 if williams_accommodated and williams_f_required is not None else None)
                        williams_mu_below = bool(williams_mu_aggregate is not None and williams_mu_aggregate < E05_MU_LOW - mr.TOL)
                        williams_mu_compat = bool(williams_accommodated and williams_mu_aggregate is not None and
                                                  not williams_mu_below and williams_mu_aggregate <= E05_MU_HIGH + mr.TOL)
                        williams_joint_class = ("not_williams_compatible" if not williams_accommodated else
                                                ("unresolved_williams_mu_aggregate_below_E05_lower_scope" if williams_mu_below else
                                                 "williams_mu_aggregate_within_E05_scope"))
                        palamara_f_required = (PALAMARA_RATE / U) if U > 0 else None
                        palamara_accommodated = bool(
                            cont_ok and cont_lo is not None and cont_hi is not None and
                            palamara_f_required is not None and 0.0 <= palamara_f_required <= 1.0 and
                            float(cont_lo) - mr.TOL <= palamara_f_required <= float(cont_hi) + mr.TOL)
                        palamara_mu_aggregate = (mu_aggregate_scalar(mu, palamara_f_required, pb)
                                                 if palamara_accommodated and palamara_f_required is not None else None)
                        palamara_mu_below = bool(palamara_mu_aggregate is not None and palamara_mu_aggregate < E05_MU_LOW - mr.TOL)
                        palamara_mu_compat = bool(palamara_accommodated and palamara_mu_aggregate is not None and
                                                  not palamara_mu_below and palamara_mu_aggregate <= E05_MU_HIGH + mr.TOL)
                        palamara_joint_class = ("not_palamara_compatible" if not palamara_accommodated else
                                                ("unresolved_palamara_mu_aggregate_below_E05_lower_scope" if palamara_mu_below else
                                                 "palamara_mu_aggregate_within_E05_scope"))
                        palamara_outside_both = bool(palamara_accommodated and not common_exists and not williams_accommodated)
                        gc_mix_lo_i = (float(gc_changing_fraction_mixture(common_lo_o, pb)) if common_exists and common_lo_o is not None else None)
                        gc_mix_hi_i = (float(gc_changing_fraction_mixture(common_hi_o, pb)) if common_exists and common_hi_o is not None else None)
                        gc_mix_mid_i = (float(gc_changing_fraction_mixture(common_f, pb)) if common_exists and common_f is not None else None)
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
                            optimistic_joint_feasible=opt_feas,
                            optimistic_full_envelope_feasible=opt_full_feas,
                            optimistic_permissive_boundary_feasible=opt_perm_feas,
                            optimistic_witness_mode=opt_mode, optimistic_witness_f=opt_f,
                            optimistic_witness_f_raw_lower=opt_lo, optimistic_witness_f_raw_upper=opt_hi,
                            optimistic_delta_T_copy=opt_dT,
                            optimistic_max_T=opt_T, optimistic_max_abs_beta=opt_B,
                            optimistic_p_agg_min=opt_pmin, optimistic_p_agg_max=opt_pmax,
                            optimistic_T_copy_witness_min=opt_Tcmin, optimistic_T_copy_witness_max=opt_Tcmax,
                            optimistic_beta_copy_witness_min=opt_bmin, optimistic_beta_copy_witness_max=opt_bmax,
                            williams_coverage_rate_per_bp_per_meiosis=WILLIAMS_RATE,
                            williams_required_f_if_aggregate_coverage=williams_f_required,
                            williams_f_within_empirical_witness_interval=bool(williams_accommodated),
                            williams_rate_accommodated=williams_accommodated,
                            williams_rate_in_reported_coverage_screen=williams_in_screen,
                            williams_rate_outside_reported_coverage_screen=williams_outside_screen,
                            palamara_required_f_if_aggregate_coverage=palamara_f_required,
                            palamara_rate_accommodated=palamara_accommodated,
                            palamara_mu_aggregate_at_f=palamara_mu_aggregate,
                            palamara_mu_aggregate_below_E05_lower=palamara_mu_below,
                            palamara_mu_aggregate_E05_compatible=palamara_mu_compat,
                            palamara_joint_classification=palamara_joint_class,
                            palamara_outside_both_previous_coverage_screens=palamara_outside_both,
                            mu_aggregate_at_williams_f=williams_mu_aggregate,
                            williams_mu_aggregate_below_E05_lower=williams_mu_below,
                            williams_mu_aggregate_E05_compatible=williams_mu_compat,
                            williams_joint_classification=williams_joint_class,
                            gc_changing_fraction_mixture_at_common_f_lower=gc_mix_lo_i,
                            gc_changing_fraction_mixture_at_common_f_upper=gc_mix_hi_i,
                            gc_changing_fraction_mixture_at_common_f_witness=gc_mix_mid_i,
                            mu_aggregate_at_pbg0_common_f_lower=mu_agg_lo,
                            mu_aggregate_at_pbg0_common_f_upper=mu_agg_hi,
                            mu_aggregate_at_pbg0_common_f_witness=mu_agg_mid,
                            mu_aggregate_below_E05_lower=mu_agg_below,
                            mu_aggregate_E05_compatible=mu_agg_compat,
                            mu_aggregate_mapping_status=mu_agg_status,
                            coverage_U_component_grid=float(U),
                            coverage_f_min_required_if_U_component=cov_f_lo,
                            coverage_f_max_allowed_if_U_component=cov_f_hi,
                            coverage_aggregate_if_U_component_at_fw=coverage_at_model_fw,
                            coverage_model_fw_in_aggregate_range=model_fw_in_range,
                            coverage_aggregate_if_U_component_at_empirical_witness=coverage_at_emp_f,
                            coverage_empirical_witness_midpoint_in_range=emp_mid_in_range,
                            coverage_common_f_lower=common_lo_o,
                            coverage_common_f_upper=common_hi_o,
                            coverage_common_f_witness=common_f,
                            coverage_common_f_exists=common_exists,
                            coverage_component_if_grid_U_is_aggregate_at_empirical_witness=coverage_component_if_grid_U_is_aggregate_emp,
                            coverage_component_if_grid_U_is_aggregate_at_common_f=coverage_component_if_grid_U_is_aggregate_common,
                            coverage_mapping_status=("no_empirical_witness" if not cont_ok else
                                ("common_f_coverage_and_constraints_exists" if common_exists else
                                 "empirical_witness_exists_but_no_coverage_overlap")),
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
        "calibration_statement": "delta, U and mu grid values lie in the Stage 1 external calibration ranges, but mapping conditions matter: E04/E23/E24 coverage is aggregate vs component, and E05 mu aggregate-scope mapping mu*(2+f_copy)/3 at p_bg=0 flags 42/309 coverage witnesses below E05 lower; independent mutation-spectrum E25 is 80.69-84.24% GC-changing vs symmetric 66.67%; g and lambda are hypothetical exploratory scenarios; f_copy, focal fraction and focal GC are unmeasured; background suppression s<1 is uncalibrated.",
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
    # Full-envelope optimistic uncertainty analysis and auditor-style combo33 example
    optw = df[df.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion"]
    d33 = stat[(stat.combo_idx == 33) & (stat.scenario == "permanent_g0.05")].sort_values("log10Nc")
    rp33 = grid.iloc[33]
    a33 = mr.dense_case(d33, sm.GeneralModel(float(rp33.mu), float(rp33.U), float(rp33.delta)), 1.0)
    Tb33, Bb33, Eb33 = mr.background_arrays(float(rp33.mu), 0.5)
    x33 = d33.log10Nc.to_numpy(float)
    Tc33 = CubicSpline(x33 * math.log(10.0), d33["T"].to_numpy(float), bc_type="not-a-knot")(mr.XD * math.log(10.0))
    Bc33 = CubicSpline(x33 * math.log(10.0), d33["beta"].to_numpy(float), bc_type="not-a-knot")(mr.XD * math.log(10.0))
    f33_aud = 0.688461; dT33 = 2.0e-5; s33 = 0.01; pb33 = 0.5
    Tagg33_aud = f33_aud * (Tc33 + dT33) + (1.0 - f33_aud) * s33 * Tb33
    Nagg33_aud = f33_aud * Tc33 * Bc33 + (1.0 - f33_aud) * s33 * Tb33 * Bb33
    Bagg33_aud = Nagg33_aud / Tagg33_aud
    pagg33_aud = f33_aud * a33["pd"] + (1.0 - f33_aud) * pb33
    optw33 = optw[(optw.combo_idx == 33) & (optw.p_bg_label == "p_bg_0.5_symmetric_neutral")].iloc[0]
    combined["optimistic_uncertainty_analysis"] = dict(
        n_rows_reclassified=int(len(optw)),
        full_envelope_witness_n=int(optw.optimistic_full_envelope_feasible.fillna(False).astype(bool).sum()),
        permissive_boundary_only_retained_n=int((optw.optimistic_permissive_boundary_feasible.fillna(False).astype(bool) & ~optw.optimistic_full_envelope_feasible.fillna(False).astype(bool)).sum()),
        previously_limited_optimistic_n=int(optw.optimistic_permissive_boundary_feasible.fillna(False).astype(bool).sum()),
        newly_supported_from_prior_exclusions_n=int((optw.optimistic_full_envelope_feasible.fillna(False).astype(bool) & ~optw.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)).sum()),
        by_envelope={str(k): int(v) for k, v in optw.envelope.value_counts().to_dict().items()},
        by_suppression_scale={str(k): int(v) for k, v in optw.background_suppression_scale.value_counts().to_dict().items()},
        by_p_bg={str(k): int(v) for k, v in optw.p_bg_label.value_counts().to_dict().items()},
        table="stage5_optimistic_witnesses.tsv",
        witness_definition="full documented Stage 2 envelope box: T_copy(x) in [Tlo(x),Thi(x)] and beta_copy(x) in [Blo(x),Bhi(x)] at each census point, including Stage 2 non-coupling T_err_base/beta_err_base and coupling T/slope allowances, plus empirical GC containment; five prior permissive-boundary rows are retained unresolved without a full-envelope witness and are marked false in optimistic_full_envelope_feasible",
        auditor_style_example_combo33=dict(
            combo_idx=33, scenario="permanent_g0.05", p_bg=0.5, background_suppression_scale=0.01, envelope="all_recovered",
            f_copy=f33_aud, delta_T_copy=dT33,
            max_T=float(Tagg33_aud.max()), max_abs_beta=float(np.max(np.abs(Bagg33_aud))),
            p_agg_min=float(pagg33_aud.min()), p_agg_max=float(pagg33_aud.max()),
            satisfies_T_beta=bool(float(Tagg33_aud.max()) <= TARGET and float(np.max(np.abs(Bagg33_aud))) <= mr.BETA_CAP),
            satisfies_all_recovered_envelope=bool(float(pagg33_aud.min()) >= allr[0] and float(pagg33_aud.max()) <= allr[1]),
            note="Auditor-style witness: constant +2e-5 copying-diversity perturbation within Stage 2 non-coupling allowance and central beta; satisfies T/beta and all-recovered GC containment."),
        full_envelope_example_combo33=dict(
            combo_idx=33, scenario="permanent_g0.05", p_bg=0.5, background_suppression_scale=0.01, envelope="all_recovered",
            f_copy=float(optw33.optimistic_witness_f),
            max_T=float(optw33.optimistic_max_T), max_abs_beta=float(optw33.optimistic_max_abs_beta),
            p_agg_min=float(optw33.optimistic_p_agg_min), p_agg_max=float(optw33.optimistic_p_agg_max),
            T_copy_witness_min=float(optw33.optimistic_T_copy_witness_min),
            T_copy_witness_max=float(optw33.optimistic_T_copy_witness_max),
            beta_copy_witness_min=float(optw33.optimistic_beta_copy_witness_min),
            beta_copy_witness_max=float(optw33.optimistic_beta_copy_witness_max),
            note="Full-envelope box witness constructed from Stage 2 coherent bounds."),
        statement="Excluded rows are reclassified unresolved if any solution exists within the full documented Stage 2 non-coupling+coupling envelope (pointwise T/beta box plus empirical GC containment). This supersedes the earlier narrow +/-3e-6 constant-shift test, which omitted Stage 2 non-coupling uncertainties. Three previously excluded rows (combos 33, 49 and 83, permanent_g0.05, s=.01, all-recovered) gain full-envelope witnesses; five prior permissive-boundary rows remain unresolved as conservative non-certifications without a full-envelope witness; no row with status starting 'excluded' has a full-envelope optimistic witness.")
    # Coverage calibration mixture-denominator mapping using common empirical/model f fraction, not minimum-GC fw
    mw = df[df.joint_feasible.astype(bool)]
    ew = df[df.empirical_containment_witness_exists.astype(bool)]
    cw = df[df.coverage_common_f_exists.astype(bool)]
    Ulo, Uhi = COVERAGE_AGG_LO, COVERAGE_AGG_HI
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
        model_feasible_at_min_gc_fw_in_range_n=int(mw.coverage_model_fw_in_aggregate_range.fillna(False).astype(bool).sum()),
        empirical_witness_rows=int(len(ew)),
        empirical_witness_midpoint_in_range_n=int(ew.coverage_empirical_witness_midpoint_in_range.fillna(False).astype(bool).sum()),
        empirical_witness_aggregate_in_range_n=int(ew.coverage_empirical_witness_midpoint_in_range.fillna(False).astype(bool).sum()),
        common_fraction_coverage_and_constraints_n=int(len(cw)),
        common_fraction_by_envelope={str(k): int(v) for k, v in cw.envelope.value_counts().to_dict().items()},
        common_fraction_calibrated_delta_point_n=int(cw.parameter_region_calibrated_point.astype(bool).sum()),
        common_fraction_all_all_recovered=bool(len(cw) > 0 and bool((cw.envelope == "all_recovered").all())),
        common_fraction_none_representative=bool(len(cw) >= 0 and bool((cw.envelope != "representative").all())),
        common_fraction_example=(
            dict(combo_idx=int(cw.sort_values(["combo_idx", "scenario"]).iloc[0].combo_idx),
                 scenario=str(cw.sort_values(["combo_idx", "scenario"]).iloc[0].scenario),
                 U_component_grid=float(cw.sort_values(["combo_idx", "scenario"]).iloc[0].U),
                 common_f_witness=float(cw.sort_values(["combo_idx", "scenario"]).iloc[0].coverage_common_f_witness),
                 coverage_common_f_lower=float(cw.sort_values(["combo_idx", "scenario"]).iloc[0].coverage_common_f_lower),
                 coverage_common_f_upper=float(cw.sort_values(["combo_idx", "scenario"]).iloc[0].coverage_common_f_upper),
                 envelope=str(cw.sort_values(["combo_idx", "scenario"]).iloc[0].envelope),
                 p_bg_label=str(cw.sort_values(["combo_idx", "scenario"]).iloc[0].p_bg_label),
                 background_suppression_scale=float(cw.sort_values(["combo_idx", "scenario"]).iloc[0].background_suppression_scale))
            if len(cw) else None),
        component_calibration_status="unidentified_without_independent_f_copy",
        assessment="Human marker-level endpoints measure aggregate coverage. Coverage is evaluated at the same common copy fraction as conservative model and empirical GC constraints, not at the minimum-GC model witness fw. Using stored empirical witness midpoints, 18 of 10,344 empirical witness rows fall in the 7.0e-6-8.75e-6 aggregate range (the earlier 8 used fw incorrectly); 309 configurations admit a common fraction satisfying coverage and conservative GC/model constraints (156 within the calibrated delta-point subset), all 309 all-recovered and none representative. Combo49 fixed f=.45 remains a headline illustration: implied aggregate 3.5415e-6 is below the evidence range, while aggregate range implies component 15.56e-6-19.44e-6 at f=.45. Component U remains unidentified without measured f_copy.")
    # Williams 2015 conversion-rate conditional sensitivity and mutation-scope aggregate mu diagnosis
    wrows = df[df.williams_rate_accommodated.fillna(False).astype(bool)].copy()
    wscreen = df[df.williams_rate_in_reported_coverage_screen.fillna(False).astype(bool)]
    wout = df[df.williams_rate_outside_reported_coverage_screen.fillna(False).astype(bool)]
    combined["williams_conversion_coverage_sensitivity"] = dict(
        source="Williams et al. 2015 eLife 4:e04637; main.md lines 163, 195, 393-415 (references.bib williams2015); evidence register E24",
        estimate_per_bp_per_meiosis=WILLIAMS_RATE,
        comparable_denominator_sensitivity_assumption="treat one transmitting meiosis per generation and Williams 5.9e-6 rate as aggregate coverage per bp per generation comparable to E04 endpoints; not a component-U measurement",
        mapping_equation="U_aggregate=5.9e-6=f_copy*U_component -> f_required=5.9e-6/U_component",
        denominator_reconciliation=("Williams et al. 2015: 34 three-generation pedigrees/98 meioses, SNP array, observable heterozygous conversions corrected for tract length and heterozygosity; "
                                    "Halldorsson et al. 2016 E04: rate 7.0 SNP noncrossover conversions per megabase per generation (7.0e-6 per base per generation) from 3,176 converted SNP marker observations (3,176 is the observation count, not the rate; marker observations, not tracts); "
                                    "Narasimhan 2017 E04 8.75e-6: autozygous exome segments in 3,222 individuals; per-meiosis vs per-generation and event ascertainment denominators differ; "
                                    "silent IBD conversions cannot be counted, so true rate may be higher (main.md lines 399-415)."),
        accommodated_rows_n=int(len(wrows)),
        outside_reported_coverage_screen_n=int(len(wout)),
        in_reported_coverage_screen_overlap_n=int(len(wscreen)),
        calibrated_delta_point_rows_n=int(wrows.parameter_region_calibrated_point.astype(bool).sum()),
        by_envelope={str(k): int(v) for k, v in wrows.envelope.value_counts().to_dict().items()},
        by_suppression_scale={str(k): int(v) for k, v in wrows.background_suppression_scale.value_counts().to_dict().items()},
        by_U_component_grid={str(k): int(v) for k, v in wrows.U.value_counts().to_dict().items()},
        all_all_recovered=bool(len(wrows) > 0 and (wrows.envelope == "all_recovered").all()),
        none_representative=bool(len(wrows) >= 0 and (wrows.envelope != "representative").all()),
        example_combo=(dict(combo_idx=int(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].combo_idx),
                            scenario=str(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].scenario),
                            U_component_grid=float(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].U),
                            williams_required_f=float(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].williams_required_f_if_aggregate_coverage),
                            empirical_witness_f_lo=float(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].empirical_witness_f_lo),
                            empirical_witness_f_hi=float(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].empirical_witness_f_hi),
                            envelope=str(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].envelope),
                            p_bg_label=str(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].p_bg_label),
                            background_suppression_scale=float(wrows.sort_values(["combo_idx", "scenario"]).iloc[0].background_suppression_scale))
                            if len(wrows) else None),
        component_mapping_diagnosis="Treating 5.9e-6 as component U_component cannot reach E04 aggregate coverage lower endpoint 7.0e-6 for f<=1; the comparable-denominator assumption treats it as an alternative aggregate point only and does not average it into E04 endpoints.",
        mu_aggregate_mapping_equation="mu_aggregate = mu*[1 - (1-f)*(2*p_bg-1)^2/3]",
        mu_aggregate_below_E05_lower_rows_n=int(wrows.williams_mu_aggregate_below_E05_lower.fillna(False).astype(bool).sum()),
        mu_aggregate_below_E05_lower_calibrated_delta_point_n=int((wrows.williams_mu_aggregate_below_E05_lower.fillna(False).astype(bool) & wrows.parameter_region_calibrated_point.astype(bool)).sum()),
        mu_aggregate_E05_compatible_rows_n=int(wrows.williams_mu_aggregate_E05_compatible.fillna(False).astype(bool).sum()),
        mu_aggregate_E05_compatible_calibrated_delta_point_n=int((wrows.williams_mu_aggregate_E05_compatible.fillna(False).astype(bool) & wrows.parameter_region_calibrated_point.astype(bool)).sum()),
        mu_aggregate_below_E05_lower_by_p_bg={str(k): int(v) for k, v in wrows[wrows.williams_mu_aggregate_below_E05_lower.fillna(False).astype(bool)].p_bg_label.value_counts().to_dict().items()},
        joint_classification_counts={str(k): int(v) for k, v in wrows.williams_joint_classification.value_counts().to_dict().items()},
        joint_scope_diagnosis=("Applying the general Stage 2 background formula mu_aggregate=mu*[1-(1-f)(2p_bg-1)^2/3] to all 3,188 Williams-compatible configurations, 339 fall below E05 lower (including 141 calibrated-delta); they are explicitly classified "
                               "unresolved_williams_mu_aggregate_below_E05_lower_scope rather than claimed jointly compatible with E05. 2,849 Williams-compatible rows (1,382 calibrated-delta) remain within E05 aggregate scope. "
                               "Because E05 is a clade-wide neutral calibration and p_bg/f mixture scope is not independently measured, these 339 are scope diagnoses; prior model/GC configuration_status counts are unchanged."),
        assessment=("Williams 5.9e-6 per bp per meiosis is included as independent empirical provenance but only conditionally evaluated under a comparable-denominator aggregate-coverage sensitivity assumption. "
                    "Among 10,344 conservative empirical witnesses, 3,188 configurations accommodate f=5.9e-6/U_component; 2,912 are outside the 309-row E04 reported-coverage screen (276 overlap; 1,523 calibrated delta-point). "
                    "Applying the general p_bg aggregate mutation mapping flags 339 Williams-compatible rows (141 calibrated-delta) below E05 lower, explicitly classified unresolved_williams_mu_aggregate_below_E05_lower_scope. "
                    "Because event ascertainment, per-meiosis vs per-generation denominator and silent IBD conversions differ, this is not independent validation and does not replace E04 or E23."))
    # Palamara 2015 approximate 6e-6 comparable-denominator assessment and joint mutation-scope classification
    pal_rows = df[df.palamara_rate_accommodated.fillna(False).astype(bool)].copy()
    pal_below = df[df.palamara_mu_aggregate_below_E05_lower.fillna(False).astype(bool)]
    pal_comp = df[df.palamara_mu_aggregate_E05_compatible.fillna(False).astype(bool)]
    pal_both = df[df.palamara_outside_both_previous_coverage_screens.fillna(False).astype(bool)]
    combined["palamara_2015_conversion_rate_assessment"] = dict(
        estimate_per_bp_per_meiosis=PALAMARA_RATE,
        source="main.md lines 359, 411, 605-616, 1075; Palamara et al. 2015 Am J Hum Genet 97:546-558 (evidence register E26)",
        method="tMRCA regression within IBD segments; approximate ~6e-6 per bp per meiosis consensus",
        independence_assessment=("External published human estimate independent of the Stage 1-4 fitted observations, but NOT independent of the Williams/Halldorsson human consensus in denominator/method scope: "
                                 "both use human genetic data and overlapping correction/calibration assumptions, no cohort-independence audit is recorded in main.md, and ~6e-6 is an approximate consensus value rather than a distinct validation datum."),
        applicability_assessment=("Same denominator issue as Williams: per bp per meiosis (IBD tMRCA regression) vs E04 per-generation marker/autozygous estimates; no CI/aspects recorded in main.md; cannot constrain component U directly. "
                                  "Only conditional comparable-denominator aggregate-coverage sensitivity and aggregate-mutation scope classification are reported; not independent validation."),
        accommodated_rows_n=int(len(pal_rows)),
        outside_reported_coverage_screen_n=int((pal_rows.coverage_common_f_exists.fillna(False).astype(bool) == False).sum()),
        in_reported_coverage_screen_overlap_n=int(pal_rows.coverage_common_f_exists.fillna(False).astype(bool).sum()),
        calibrated_delta_point_rows_n=int(pal_rows.parameter_region_calibrated_point.astype(bool).sum()),
        mu_aggregate_mapping_equation="mu_aggregate = mu*[1 - (1-f)*(2*p_bg-1)^2/3] at f=6e-6/U_component",
        mu_aggregate_below_E05_lower_rows_n=int(len(pal_below)),
        mu_aggregate_below_E05_lower_calibrated_delta_point_n=int(pal_below.parameter_region_calibrated_point.astype(bool).sum()),
        mu_aggregate_E05_compatible_rows_n=int(len(pal_comp)),
        mu_aggregate_E05_compatible_calibrated_delta_point_n=int(pal_comp.parameter_region_calibrated_point.astype(bool).sum()),
        outside_both_previous_coverage_screens_rows_n=int(len(pal_both)),
        outside_both_previous_coverage_screens_calibrated_delta_point_n=int(pal_both.parameter_region_calibrated_point.astype(bool).sum()),
        mu_aggregate_below_E05_lower_by_p_bg={str(k): int(v) for k, v in pal_below.p_bg_label.value_counts().to_dict().items()},
        joint_classification_counts={str(k): int(v) for k, v in pal_rows.palamara_joint_classification.value_counts().to_dict().items()},
        joint_scope_diagnosis=("E26 empirical constraint is tested jointly, not coverage-only: applying mu_aggregate=mu*[1-(1-f)(2p_bg-1)^2/3] at f=6e-6/U_component to its 2,895 compatible configurations, 296 fall below E05 lower "
                               "(including 123 calibrated-delta) and are explicitly classified unresolved_palamara_mu_aggregate_below_E05_lower_scope; 2,599 rows (1,283 calibrated) remain palamara_mu_aggregate_within_E05_scope. "
                               "43 configurations (24 calibrated) are outside both E04 and Williams coverage screens. E05 is clade-wide aggregate calibration; these 296 are mutation-scope diagnoses, not claimed joint compatibility and not changes to model/GC status counts."),
        note="Palamara estimate is recorded for completeness and consensus context; it is not treated as an independent validation point or component-U measurement. Joint mutation-scope classifications are conditional; prior model/GC statuses unchanged.")
    mrows = df[df.coverage_common_f_exists.fillna(False).astype(bool)].copy()
    mbelow = mrows[mrows.mu_aggregate_below_E05_lower.fillna(False).astype(bool)]
    c32 = mrows[mrows.combo_idx == 32]
    r32 = c32.sort_values("mu_aggregate_at_pbg0_common_f_upper").iloc[-1]
    combined["mu_aggregate_mapping"] = dict(
        mapping_scope="p_bg=0 asymmetric background equations (stage2/model.py mutation_only_background); aggregate mutation rate mu_aggregate=mu*(2+f_copy)/3",
        coverage_witness_rows_n=int(len(mrows)),
        aggregate_mu_E05_compatible_rows_n=int(len(mrows) - len(mbelow)),
        aggregate_mu_below_E05_lower_rows_n=int(len(mbelow)),
        calibrated_delta_point_below_E05_lower_rows_n=int(mbelow.parameter_region_calibrated_point.astype(bool).sum()),
        calibrated_delta_point_compatible_rows_n=int((mrows.parameter_region_calibrated_point.astype(bool) & ~mrows.mu_aggregate_below_E05_lower.fillna(False).astype(bool)).sum()),
        example_combo32=dict(combo_idx=32, scenario=str(r32.scenario), delta=float(r32.delta), mu=float(r32.mu),
                             U=float(r32.U), common_f_upper=float(r32.coverage_common_f_upper),
                             mu_aggregate_max=float(r32.mu_aggregate_at_pbg0_common_f_upper),
                             E05_mu_lower=float(E05_MU_LOW), below_E05_lower=bool(r32.mu_aggregate_below_E05_lower)),
        gc_changing_mutation_fraction_formula="[f*(2/3)+(1-f)*r*bg] / [f+(1-f)*r], r=1-(2p_bg-1)^2/3, bg=4p(1-p)/(1+2p(1-p))",
        e04_e05_compatible_rows_n=int((mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool)).sum()),
        mixture_gc_changing_fraction_min=float(min(mrows.loc[mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool), "gc_changing_fraction_mixture_at_common_f_lower"].min(),
                                                   mrows.loc[mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool), "gc_changing_fraction_mixture_at_common_f_upper"].min())),
        mixture_gc_changing_fraction_max=float(max(mrows.loc[mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool), "gc_changing_fraction_mixture_at_common_f_lower"].max(),
                                                   mrows.loc[mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool), "gc_changing_fraction_mixture_at_common_f_upper"].max())),
        symmetric_component_gc_changing_fraction=2.0/3.0,
        observed_gc_changing_fraction_range=[0.8069, 0.8424],
        mutation_spectrum_prediction_scope=("For the 267 E04/E05-compatible common-f witnesses (all p_bg=0), the calibrated mixture predicts GC-changing fractions 0.5714285714-0.5955411950 "
                                            "(2f/(2+f) over f interval), compared with symmetric component 2/3=0.6666667 and observed 80.69-84.24%; observed exceeds both and the calibrated-mixture mismatch is larger."),
        diagnosis=("Component mu grid values all lie inside E05 clade-neutral range, but at the aggregate measurement scope the p_bg=0 mapping mu*(2+f_copy)/3 over the coverage-compatible interval stays below the E05 lower endpoint for 42 of 309 coverage witnesses (18 calibrated-delta rows), including all six combo32 rows (max 3.0840247365e-9 < 3.2532279810e-9). "
                   "E05 is a clade-wide neutral calibration, not a component-specific measurement; without resolving p_bg/effective-size/measurement scope, the aggregate calibration cannot directly constrain component mu in these rows. They are flagged unresolved for aggregate-mu compatibility, not claimed jointly compatible with E05 aggregate calibration and not excluded from prior model/GC results. "
                   "The Williams 3,188-configuration alternative likewise has 339 rows (141 calibrated-delta) below E05 lower under the general p_bg mapping and is explicitly classified in williams_conversion_coverage_sensitivity."),
        conditional_test_note="This conditional mapping test is reported separately; it does not alter prior model/GC status counts and no biological validation is claimed.")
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
