#!/usr/bin/env python3
"""Stage 1 four-base model analysis: specification, nesting, limits and identifiability."""
from __future__ import annotations

import csv
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import model as fm


def _load(name, rel):
    path = REPO / rel
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _sanitize(obj):
    if isinstance(obj, dict):
        return {str(k): _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize(v) for v in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    return obj


def dump_json(name, obj):
    p = HERE / name
    with open(p, "w") as fh:
        json.dump(_sanitize(obj), fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")


def fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        if not np.isfinite(float(v)):
            return "nan"
        return f"{float(v):.15g}"
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, sort_keys=True, separators=(",", ":"))
    return str(v)


def write_tsv(name, rows, fields=None):
    p = HERE / name
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k, "")) for k in fields})


def rank_nullspace(J, tol_rel=1e-9):
    J = np.asarray(J, float)
    if J.size == 0:
        return 0, [], np.zeros(0), []
    U, s, Vt = np.linalg.svd(J, full_matrices=True)
    tol = (s[0] * tol_rel) if len(s) and s[0] > 0 else tol_rel
    rank = int(np.sum(s > tol))
    null = Vt[rank:, :].copy() if Vt.shape[0] > rank else np.zeros((0, J.shape[1]))
    # keep null basis deterministic: make leading largest-magnitude entries positive
    for i in range(null.shape[0]):
        j = int(np.argmax(np.abs(null[i])))
        if null[i, j] < 0:
            null[i] *= -1.0
    return rank, [float(x) for x in s], np.zeros(len(s)), [list(map(float, r)) for r in null]


def reference_models():
    return (_load("stage5_ref", "analysis/molecular_origins_stage5/model.py"),
            _load("stage2_ref", "analysis/biological_plateau_stage2/model.py"))


# ---------------------------------------------------------------------------
# Model specification and parameter admissibility
# ---------------------------------------------------------------------------
def build_spec(s5, s2):
    spec = dict(
        stage="four-base-plateau-stage1",
        dialectic_run="d-20270101T193035-3ff8dd96",
        base_branch_head_at_creation="55fd072",
        basis_order=list(fm.BASES),
        class_map={"W": ["A", "T"], "S": ["G", "C"]},
        copy_preference=dict(
            definition="q(a,r)=1/2+B[a,r]",
            antisymmetry="B[r,a]=-B[a,r]",
            physical_bound="|B[a,r]|<=1/2",
            structured_parameters=["alpha=B[A,T] (A over T)",
                                   "gamma=B[G,C] (G over C)",
                                   "delta=B[S,W] for all four S/W pairs (GC over AT)"],
            general_parameters=["b_AT=B[A,T]", "b_AG=B[A,G]", "b_AC=B[A,C]",
                                "b_TG=B[T,G]", "b_TC=B[T,C]", "b_GC=B[G,C]"],
            event_map="M_i(x)=x_i*(1+2*(B x)_i)",
            copy_drift="U*(M_i(x)-x_i)=2 U x_i (B x)_i",
            coverage_semantics="U is per-generation conversion coverage; copying drift is first order in U."),
        mutation=dict(
            rate_matrix="R[target,source], off-diagonal rates per generation, R[i,i]=0, R[i,j]>=0",
            transition_matrix="P=I+R-diag(sum(R,axis=0)) (columns sum to one)",
            drift="m_i=(P-I)x_i=R x - out*x",
            jc="R[i,j]=mu/3 for i!=j (mu/3 to each other base)",
            stage6_q="R[target i, source j]=mu*(1-q) if class(i)=class(j), else mu*q/2; q=2/3 is JC",
            class_target="theta_S=2mu/3*p_bg, theta_W=2mu/3*(1-p_bg); R[i,j]=theta_class(i) for i!=j; p_bg=1/2 is JC",
            general="arbitrary nonnegative directed 4x4 off-diagonal rate matrix",
            asymmetric_mutation_distinct_from_copying=True),
        diffusion_generator=dict(
            M_definition="M=2Ne=0.2 Nc",
            drift="b_i(x)=2 U x_i (B x)_i + (R x - out*x)_i",
            covariance="a_ij(x)=(x_i delta_ij-x_i x_j)/M",
            generator="Lf=sum_i b_i df/dx_i + 1/2 sum_ij a_ij d2f/dx_i dx_j"),
        exact_finite_population=dict(
            state_space="integer compositions (n_A,n_T,n_G,n_C) with sum M",
            one_generation_map="F(x)=P @ ((1-U)x + U M(x))",
            transition="P_WF[from,to]=Multinomial(to; M, F(from/M))",
            stationary="pi=P_WF^T pi, sum pi=1"),
        temporal_switching=dict(
            process="shared two-state sign sigma(t) in {+1,-1} with flip rate lambda per generation",
            bias_pair="B_plus=structured(0,+g,delta), B_minus=structured(0,-g,delta); general optional alpha switch",
            generator="L_sw f(x,sigma)=L_{B_sigma} f(x,sigma)+lambda*(f(x,-sigma)-f(x,sigma))",
            flip_probability="(1-exp(-2 lambda))/2",
            class_result="copy class drift 2 U delta p(1-p) is independent of sign and lambda when cross entries equal; full lambda-independent class composition additionally requires mutation class drift independent of within-class coordinates (JC/q/class-target), because directional mutation can make mean GC depend on lambda",
            fixed_p_reduction="two-state telegraph diffusion for v_S; spectral Jacobi solution reproduces molecular-origins Stage 6 switching_Q, Stage 5 static Q, and biological Stage 6 q-spectrum switching/static at p=0.998, q=0.9, g=0.05, lambda=1e-8",
            limits=dict(lambda_zero="permanent sign sigma fixed", lambda_large="diffusion limit only: averaged bias B_plus+B_minus /2 (W/S-only at alpha=g=0); exact finite-M shared-sign discrete WF chains generally differ and retain finite-generation sign correlations (M=4,U=1,g=.5,JC mu=.01: Q=.012744 vs averaged .018545)")),
        admissibility=dict(
            bias_bound="|B[a,r]|<=1/2 is necessary and sufficient for q(a,r)=1/2+B[a,r] in [0,1]",
            coverage_bounds="0 <= U <= 1; values outside are rejected",
            mutation="R off-diagonal rates >=0, diagonal 0, and transition P=I+R-diag(col sums) nonnegative",
            boundary_notes="q=0 class mutation vanishes and p=0,1 are absorbing (non-unique class stationary measure); q=1 same-class mutation vanishes; class-target p_bg=0/1 can reach class boundaries"),
        observables=dict(
            p="GC class frequency x_G+x_C",
            H="2 p(1-p) (class-changing heterozygosity)",
            Q="2(x_A x_T+x_G x_C) (GC-conserving within-class diversity)",
            T="H+Q=1-sum_i x_i^2 (total heterozygosity)",
            u_W="x_A/(1-p)", v_S="x_G/p"),
        baseline_parameters=dict(mu=fm.MU, U=fm.U_COPY, delta=fm.DELTA,
                                 Ne_over_Nc=fm.NE_OVER_NC, M_over_Nc=fm.M_OVER_NC,
                                 target=fm.TARGET,
                                 source="molecular-origins Stage 5 and biological-plateau Stage 2 constants"),
        preserved_histories=["analysis/molecular_origins_stage1..7", "analysis/biological_plateau_stage1..6"],
        empirical_scope="Stage 1 is a model specification, nesting and identifiability stage; it makes no empirical calibration or biological validation claim.",
    )
    dump_json("stage1_model_spec.json", spec)


def build_admissibility():
    simplex = []
    for comp in fm.enumerate_compositions(8):
        simplex.append(np.asarray(comp, float) / 8.0)
    # structured corners
    rows = []
    worst_min = 1.0; worst_sum = 0.0
    for al in (-0.5, 0.0, 0.5):
        for ga in (-0.5, 0.0, 0.5):
            for de in (-0.5, 0.0, 0.5):
                B = fm.bias_matrix_structured(al, ga, de)
                val = fm.validate_bias_matrix(B)
                maps = np.array([fm.copy_event_map(x, B) for x in simplex])
                mn = float(maps.min()); se = float(np.max(np.abs(maps.sum(axis=1) - 1.0)))
                worst_min = min(worst_min, mn); worst_sum = max(worst_sum, se)
                rows.append(dict(family="structured_corner", parameters=dict(alpha=al, gamma=ga, delta=de),
                                 max_abs_bias=val["max_abs_bias"], min_copy_prob=val["min_copy_prob"],
                                 max_copy_prob=val["max_copy_prob"], min_event_frequency=mn,
                                 max_sum_error=se, valid=True))
    # general six-entry corners (fixed deterministic sample of all 64)
    for bits in range(64):
        vals = [(-0.5 if ((bits >> i) & 1) == 0 else 0.5) for i in range(6)]
        B = fm.bias_matrix_general(*vals)
        val = fm.validate_bias_matrix(B)
        maps = np.array([fm.copy_event_map(x, B) for x in simplex])
        mn = float(maps.min()); se = float(np.max(np.abs(maps.sum(axis=1) - 1.0)))
        worst_min = min(worst_min, mn); worst_sum = max(worst_sum, se)
        rows.append(dict(family="general_corner",
                         parameters=dict(b_AT=vals[0], b_AG=vals[1], b_AC=vals[2],
                                         b_TG=vals[3], b_TC=vals[4], b_GC=vals[5]),
                         max_abs_bias=val["max_abs_bias"], min_copy_prob=val["min_copy_prob"],
                         max_copy_prob=val["max_copy_prob"], min_event_frequency=mn,
                         max_sum_error=se, valid=True))
    write_tsv("stage1_admissibility.tsv", rows)
    # boundary necessity checks
    invalid_rejected = {}
    for label, maker in [
        ("structured_alpha_gt_half", lambda: fm.bias_matrix_structured(alpha=0.5000001)),
        ("structured_gamma_gt_half", lambda: fm.bias_matrix_structured(gamma=-0.5000001)),
        ("structured_delta_gt_half", lambda: fm.bias_matrix_structured(delta=0.5000001)),
        ("general_ATC_gt_half", lambda: fm.bias_matrix_general(b_AC=0.5000001)),
    ]:
        try:
            maker(); invalid_rejected[label] = False
        except ValueError:
            invalid_rejected[label] = True
    return dict(stage1_corner_rows=len(rows), min_event_frequency=worst_min,
                max_event_sum_error=worst_sum,
                invalid_gt_half_rejected=invalid_rejected,
                all_invalid_gt_half_rejected=all(invalid_rejected.values()),
                structured_corner_count=27, general_corner_count=64,
                simplex_grid_points=len(simplex))


def build_mutation_table():
    rows = []
    x = np.array([0.11, 0.23, 0.31, 0.35])
    p = x[2] + x[3]
    cases = [
        ("jc", fm.mutation_matrix_jc(fm.MU), None),
        ("q_2of3", fm.mutation_matrix_q(fm.MU, 2.0 / 3.0), ("q", 2.0 / 3.0)),
        ("q_0.5", fm.mutation_matrix_q(fm.MU, 0.5), ("q", 0.5)),
        ("q_1", fm.mutation_matrix_q(fm.MU, 1.0), ("q", 1.0)),
        ("class_target_pbg0.5", fm.mutation_matrix_class_target(fm.MU, 0.5), ("p_bg", 0.5)),
        ("class_target_pbg0.4215", fm.mutation_matrix_class_target(fm.MU, 0.4215), ("p_bg", 0.4215)),
    ]
    jc = fm.mutation_matrix_jc(fm.MU)
    for name, R, tag in cases:
        Drift = fm.mutation_drift(R, x)
        out = fm.mutation_total_rates(R)
        cdrift = float(Drift[2] + Drift[3])
        if name == "jc":
            closed = float((2.0 * fm.MU / 3.0) * (1.0 - 2.0 * p))
        elif tag and tag[0] == "q":
            closed = float(fm.MU * tag[1] * (1.0 - 2.0 * p))
        else:
            pb = tag[1] if tag else 0.5
            closed = float((4.0 * fm.MU / 3.0) * (pb - p) + 0.0)
        rows.append(dict(mutation_case=name, matrix=R.tolist(), min_rate=float(R.min()),
                         max_column_sum=float(out.max()), min_column_sum=float(out.min()),
                         max_abs_diff_from_jc=float(np.max(np.abs(R - jc))),
                         class_drift_at_x=cdrift, class_drift_closed=closed,
                         class_drift_error=abs(cdrift - closed)))
    write_tsv("stage1_mutation_nesting.tsv", rows)
    return rows


# ---------------------------------------------------------------------------
# Deterministic equilibria and nesting comparisons
# ---------------------------------------------------------------------------
def build_limit_cases(s5, s2):
    cases = []
    def add(case_id, desc, B, R, reference=None, meta=None):
        res = fm.deterministic_fixed_point(B, R, fm.U_COPY)
        m = fm.diversity_metrics(res["x"])
        ref_err_x = ref_err_T = np.nan
        if reference is not None:
            rp = reference()
            r5x = np.asarray(rp["freqs"], float)
            ref_err_x = float(np.max(np.abs(res["x"] - r5x)))
            ref_err_T = abs(float(m["T"]) - float(rp["total"]))
        row = dict(case_id=case_id, description=desc,
                   p=m["p"], u_W=m["u_W"], v_S=m["v_S"], H=m["H"], Q=m["Q"], T=m["T"],
                   drift_residual=res["residual"], converged=res["converged"],
                   method=res["method"], reference_error_x=ref_err_x,
                   reference_error_T=ref_err_T,
                   notes=json.dumps(meta or {}, sort_keys=True))
        cases.append(row)
        return res, m

    add("neutral_jc", "structured 0,0,0 + symmetric JC", fm.bias_matrix_structured(0, 0, 0),
        fm.mutation_matrix_jc(fm.MU),
        lambda: s5.deterministic_fixed_point(0.0, 0.0, 0.0))
    add("ws_only_jc", "delta=.178, alpha=gamma=0 + JC", fm.bias_matrix_structured(0, 0, fm.DELTA),
        fm.mutation_matrix_jc(fm.MU),
        lambda: s5.deterministic_fixed_point(0.0, 0.0, fm.DELTA))
    add("within_S_jc", "delta=.178, alpha=0, gamma=.178 + JC", fm.bias_matrix_structured(0, fm.DELTA, fm.DELTA),
        fm.mutation_matrix_jc(fm.MU),
        lambda: s5.deterministic_fixed_point(0.0, fm.DELTA, fm.DELTA))
    add("within_WS_jc", "delta=.178, alpha=.05, gamma=.178 + JC",
        fm.bias_matrix_structured(0.05, fm.DELTA, fm.DELTA), fm.mutation_matrix_jc(fm.MU),
        lambda: s5.deterministic_fixed_point(0.05, fm.DELTA, fm.DELTA))
    add("stage6_q_2of3_g", "q=2/3 q-spectrum equals JC; gamma=.05",
        fm.bias_matrix_structured(0, 0.05, fm.DELTA), fm.mutation_matrix_q(fm.MU, 2.0/3.0),
        lambda: s5.deterministic_fixed_point(0.0, 0.05, fm.DELTA))
    add("stage6_q_0.5_g", "q=0.5 mutation spectrum; gamma=.05",
        fm.bias_matrix_structured(0, 0.05, fm.DELTA), fm.mutation_matrix_q(fm.MU, 0.5))
    add("class_target_pbg0.5", "class-target mutation p_bg=.5 equals JC; delta=.178",
        fm.bias_matrix_structured(0, 0, fm.DELTA), fm.mutation_matrix_class_target(fm.MU, 0.5),
        lambda: s5.deterministic_fixed_point(0.0, 0.0, fm.DELTA))
    add("mutation_only_pbg0.4215", "mutation-only class-target p_bg=.4215",
        fm.bias_matrix_structured(0, 0, 0), fm.mutation_matrix_class_target(fm.MU, 0.4215))
    add("class_target_copying", "class-target mutation p_bg=.4215 with W/S delta=.178 and biases",
        fm.bias_matrix_structured(0.05, 0.05, fm.DELTA),
        fm.mutation_matrix_class_target(fm.MU, 0.4215))
    # general unequal-cross example
    Bg = fm.bias_matrix_general(b_AT=0.05, b_AG=-0.08, b_AC=-0.12,
                                b_TG=-0.12, b_TC=-0.08, b_GC=0.178)
    add("general_unequal_cross", "general six-contrast bias with unequal cross-class entries",
        Bg, fm.mutation_matrix_jc(fm.MU))
    write_tsv("stage1_limit_cases.tsv", cases)
    # staging exponents at one census size
    Nc = 1.0e8; M = fm.M_OVER_NC * Nc
    q_exp = fm.q_class_stationary_exponents(M, fm.MU, 2.0/3.0, fm.U_COPY, fm.DELTA)
    c_exp = fm.class_target_stationary_exponents(M, fm.MU, 0.5, fm.U_COPY, fm.DELTA)
    exp = dict(Nc=Nc, M=M,
               stage6_q2of3=dict(beta=q_exp["beta"], c=q_exp["c"],
                                 beta_stage2_expected=4.0 * M * fm.MU / 3.0,
                                 beta_error=abs(q_exp["beta"] - 4.0 * M * fm.MU / 3.0)),
               **{"class_target_pbg0.5": dict(a_S=c_exp["a_S"], a_W=c_exp["a_W"],
                                             a_S_expected=8.0 * M * fm.MU / 3.0 * 0.5,
                                             a_W_expected=8.0 * M * fm.MU / 3.0 * 0.5,
                                             error=abs(c_exp["a_S"] - 8.0 * M * fm.MU / 3.0 * 0.5))},
               q2of3_equals_jc=bool(np.max(np.abs(
                   fm.mutation_matrix_q(fm.MU, 2.0/3.0) - fm.mutation_matrix_jc(fm.MU))) < 1e-24))
    dump_json("stage1_stationary_exponents.json", exp)
    return cases, exp


def build_autonomy(s5):
    rows = []
    for name, B, R in [
        ("structured_jc", fm.bias_matrix_structured(0.05, 0.178, 0.178), fm.mutation_matrix_jc(fm.MU)),
        ("structured_q", fm.bias_matrix_structured(0.0, 0.05, 0.178), fm.mutation_matrix_q(fm.MU, 0.5)),
        ("structured_class_target", fm.bias_matrix_structured(0.05, 0.05, 0.178),
         fm.mutation_matrix_class_target(fm.MU, 0.4215)),
        ("general_unequal_cross", fm.bias_matrix_general(0.05, -0.08, -0.12, -0.12, -0.08, 0.178),
         fm.mutation_matrix_jc(fm.MU)),
    ]:
        for p in (0.2, 0.5, 0.8):
            vals = [fm.class_drift(fm.x_from_coords(p, u, v), B, R, fm.U_COPY)
                    for (u, v) in ((0.2, 0.2), (0.8, 0.8), (0.3, 0.7))]
            rows.append(dict(case=name, p=p, drift_u02_v02=vals[0], drift_u08_v08=vals[1],
                             drift_u03_v07=vals[2], variation=max(vals) - min(vals),
                             autonomous=bool(max(vals) - min(vals) < 1e-15),
                             structured_bias=fm.is_structured_bias(B)))
    write_tsv("stage1_class_autonomy.tsv", rows)
    # Verify general copy-class formula equals direct sum over S bases.
    errs = []
    for B, R in [(fm.bias_matrix_structured(0.05, 0.17, 0.11), fm.mutation_matrix_jc(fm.MU)),
                 (fm.bias_matrix_general(0.05, -0.08, -0.12, -0.12, -0.08, 0.17),
                  fm.mutation_matrix_jc(fm.MU))]:
        for x in (np.array([0.1, 0.2, 0.3, 0.4]), np.array([0.05, 0.15, 0.35, 0.45])):
            direct = float(sum(fm.copy_drift(x, B, fm.U_COPY)[i] for i in fm.S_INDICES))
            errs.append(abs(direct - fm.class_drift_copy(x, B, fm.U_COPY)))
    return dict(max_class_copy_formula_error=max(errs))


# ---------------------------------------------------------------------------
# Generator identities, boundary checks and exact small-M WF chain
# ---------------------------------------------------------------------------
def build_generator_checks(s5):
    rows = []
    x = np.array([0.11, 0.23, 0.31, 0.35])
    M = 2.0e7
    B = fm.bias_matrix_structured(0.05, 0.178, 0.178)
    Rjc = fm.mutation_matrix_jc(fm.MU)
    Bg = fm.bias_matrix_general(b_AT=0.05, b_AG=-0.08, b_AC=-0.12,
                                b_TG=-0.12, b_TC=-0.08, b_GC=0.178)
    # LQ identity vs Stage 5 for structured JC
    q = fm.diversity_metrics(x)["Q"]
    comp = fm.generator_Q_components(x, B, Rjc, fm.U_COPY, M)
    stage5_copy = 4.0 * fm.U_COPY * (
        0.05 * x[0] * x[1] * (x[1] - x[0]) +
        0.178 * x[2] * x[3] * (x[3] - x[2]) +
        2.0 * 0.178 * ((1.0 - (x[2] + x[3])) * x[2] * x[3] -
                       (x[2] + x[3]) * x[0] * x[1]))
    stage5_mut = 2.0 * fm.MU / 3.0 - (8.0 * fm.MU / 3.0) * q
    rows.append(dict(check="LQ_copy_matches_molecular_stage5", value=comp["copy"],
                     reference=stage5_copy, abs_error=abs(comp["copy"] - stage5_copy)))
    rows.append(dict(check="LQ_JC_mutation_matches_stage5", value=comp["mutation"],
                     reference=stage5_mut, abs_error=abs(comp["mutation"] - stage5_mut)))
    # q mutation closed form for several q
    errs = []
    for qv in (0.5, 2.0/3.0, 0.9, 1.0):
        Rq = fm.mutation_matrix_q(fm.MU, qv)
        got = fm.generator_Q_components(x, B, Rq, fm.U_COPY, M)["mutation"]
        exp = fm.generator_Q_q_mutation_closed(x, qv, fm.MU, M)
        errs.append(abs(got - exp))
    rows.append(dict(check="LQ_q_mutation_closed_form", value=max(errs),
                     reference=0.0, abs_error=max(errs)))
    # class-target closed form
    errs = []
    for pb in (0.2, 0.4215, 0.5, 0.8):
        Rb = fm.mutation_matrix_class_target(fm.MU, pb)
        got = fm.generator_Q_components(x, B, Rb, fm.U_COPY, M)["mutation"]
        exp = fm.generator_Q_class_target_closed(x, fm.MU, pb, M)
        errs.append(abs(got - exp))
    rows.append(dict(check="LQ_class_target_mutation_closed_form", value=max(errs),
                     reference=0.0, abs_error=max(errs)))
    # general discrepancy nonautonomy and copy formula
    rows.append(dict(check="general_class_copy_vs_direct_sum", value=fm.class_drift_copy(x, Bg, fm.U_COPY),
                     reference=float(sum(fm.copy_drift(x, Bg, fm.U_COPY)[i] for i in fm.S_INDICES)),
                     abs_error=abs(fm.class_drift_copy(x, Bg, fm.U_COPY) -
                                   sum(fm.copy_drift(x, Bg, fm.U_COPY)[i] for i in fm.S_INDICES))))
    # sampling term matches -Q/M
    samp = fm.generator_Q_components(x, B, Rjc, fm.U_COPY, M)["sampling"]
    rows.append(dict(check="LQ_sampling_term_minus_Q_over_M", value=samp,
                     reference=-q / M, abs_error=abs(samp - (-q / M))))
    # first-order map versus drift (deliberately scaled rates for conditioning)
    U_fd = 0.02; mu_fd = 0.01; B_fd = fm.bias_matrix_structured(0.05, 0.05, 0.1)
    for eps in (1e-1, 1e-2, 1e-3):
        R = fm.mutation_matrix_jc(mu_fd * eps)
        step = fm.deterministic_map(x, B_fd, R, U_fd * eps)
        d = fm.drift(x, B_fd, fm.mutation_matrix_jc(mu_fd), U_fd) * eps
        err = float(np.max(np.abs(step - x - d)))
        rows.append(dict(check=f"map_first_order_eps_{eps:g}", value=err,
                         reference=eps * eps, abs_error=err))
    # stationary density exponents
    for family in ("jc", "q_2of3", "q_0.8", "class_target_0.4215"):
        if family == "jc":
            R = Rjc; expfun = lambda p: fm.class_drift(fm.x_from_coords(p), fm.bias_matrix_structured(0, 0, fm.DELTA), R, fm.U_COPY)
            beta = 2.0 * M * fm.MU * (2.0/3.0); c = 4.0 * M * fm.U_COPY * fm.DELTA
            logder = lambda p: (beta - 1.0) / p - (beta - 1.0) / (1.0 - p) + c
            B0 = fm.bias_matrix_structured(0, 0, fm.DELTA)
        elif family.startswith("q_2of3"):
            qv = 2.0/3.0; R = fm.mutation_matrix_q(fm.MU, qv); B0 = fm.bias_matrix_structured(0, 0, fm.DELTA)
            expfun = lambda p: fm.class_drift(fm.x_from_coords(p), B0, R, fm.U_COPY)
            beta = 2.0 * M * fm.MU * qv; c = 4.0 * M * fm.U_COPY * fm.DELTA
            logder = lambda p: (beta - 1.0) / p - (beta - 1.0) / (1.0 - p) + c
        elif family.startswith("q_0.8"):
            qv = 0.8; R = fm.mutation_matrix_q(fm.MU, qv); B0 = fm.bias_matrix_structured(0, 0, fm.DELTA)
            expfun = lambda p: fm.class_drift(fm.x_from_coords(p), B0, R, fm.U_COPY)
            beta = 2.0 * M * fm.MU * qv; c = 4.0 * M * fm.U_COPY * fm.DELTA
            logder = lambda p: (beta - 1.0) / p - (beta - 1.0) / (1.0 - p) + c
        else:
            pb = 0.4215; R = fm.mutation_matrix_class_target(fm.MU, pb); B0 = fm.bias_matrix_structured(0, 0, fm.DELTA)
            expfun = lambda p: fm.class_drift(fm.x_from_coords(p), B0, R, fm.U_COPY)
            aS = 8.0 * M * fm.MU / 3.0 * pb; aW = 8.0 * M * fm.MU / 3.0 * (1.0 - pb)
            c = 4.0 * M * fm.U_COPY * fm.DELTA
            logder = lambda p: (aS - 1.0) / p - (aW - 1.0) / (1.0 - p) + c
        errs = []
        for p in np.linspace(0.02, 0.98, 49):
            pf = float(p)
            num = (2.0 * M * expfun(pf) - (1.0 - 2.0 * pf)) / (pf * (1.0 - pf))
            errs.append(abs(num - logder(pf)))
        rows.append(dict(check=f"class_zero_flux_density_{family}", value=max(errs),
                         reference=0.0, abs_error=max(errs)))
    # exact WF small-M chain validation (scaled rates for conditioning)
    B_s = fm.bias_matrix_structured(0.05, 0.05, 0.1)
    R_s = fm.mutation_matrix_jc(0.01)
    states, P = fm.exact_wf_transition(4, B_s, R_s, 0.02)
    pi = fm.stationary_distribution(P)
    exp_p = sum(prob * (s[2] + s[3]) / 4.0 for s, prob in zip(states, pi))
    exp_H = sum(prob * fm.diversity_metrics(np.asarray(s, float) / 4.0)["H"] for s, prob in zip(states, pi))
    exp_Q = sum(prob * fm.diversity_metrics(np.asarray(s, float) / 4.0)["Q"] for s, prob in zip(states, pi))
    exp_T = exp_H + exp_Q
    rows.append(dict(check="exact_wf_row_sum_error", value=float(np.max(np.abs(P.sum(axis=1) - 1.0))),
                     reference=0.0, abs_error=float(np.max(np.abs(P.sum(axis=1) - 1.0)))))
    rows.append(dict(check="exact_wf_stationary_residual", value=float(np.max(np.abs(P.T @ pi - pi))),
                     reference=0.0, abs_error=float(np.max(np.abs(P.T @ pi - pi)))))
    rows.append(dict(check="exact_wf_min_probability", value=float(np.min(P)),
                     reference=0.0, abs_error=0.0 if np.min(P) >= -1e-15 else abs(float(np.min(P)))))
    # exact neutral chain symmetry check
    states0, P0 = fm.exact_wf_transition(4, fm.bias_matrix_structured(0, 0, 0),
                                         fm.mutation_matrix_jc(0.01), 0.02)
    pi0 = fm.stationary_distribution(P0)
    means = [sum(prob * s[i] / 4.0 for s, prob in zip(states0, pi0)) for i in range(4)]
    rows.append(dict(check="exact_wf_neutral_base_mean_spread",
                     value=float(max(means) - min(means)), reference=0.0,
                     abs_error=float(max(means) - min(means))))
    write_tsv("stage1_generator_checks.tsv", rows)
    return dict(rows=rows, exact_wf=dict(M=4, n_states=len(states),
                                        row_sum_error=float(np.max(np.abs(P.sum(axis=1) - 1.0))),
                                        stationary_residual=float(np.max(np.abs(P.T @ pi - pi))),
                                        min_probability=float(np.min(P)),
                                        exp_p=float(exp_p), exp_H=float(exp_H),
                                        exp_Q=float(exp_Q), exp_T=float(exp_T),
                                        min_pi=float(np.min(pi)), max_pi=float(np.max(pi)),
                                        neutral_base_means=means,
                                        neutral_base_mean_spread=float(max(means) - min(means))),
                map_first_order=[r for r in rows if r["check"].startswith("map_first_order")])


# ---------------------------------------------------------------------------
# Symmetry and orientation checks
# ---------------------------------------------------------------------------
def build_symmetry():
    rows = []
    def fp(alpha, gamma, delta):
        r = fm.deterministic_fixed_point(fm.bias_matrix_structured(alpha, gamma, delta),
                                         fm.mutation_matrix_jc(fm.MU), fm.U_COPY)
        m = fm.diversity_metrics(r["x"])
        return r["x"], m

    x, m = fp(0.05, 0.178, fm.DELTA)
    xt, mt = fp(-0.05, 0.178, fm.DELTA)
    swap_AT = x[[1, 0, 2, 3]]
    rows.append(dict(symmetry="A<->T", max_x_error=float(np.max(np.abs(xt - swap_AT))),
                     H_error=abs(mt["H"] - m["H"]), Q_error=abs(mt["Q"] - m["Q"]),
                     T_error=abs(mt["T"] - m["T"])))
    xg, mg = fp(0.05, -0.178, fm.DELTA)
    swap_GC = x[[0, 1, 3, 2]]
    rows.append(dict(symmetry="G<->C", max_x_error=float(np.max(np.abs(xg - swap_GC))),
                     H_error=abs(mg["H"] - m["H"]), Q_error=abs(mg["Q"] - m["Q"]),
                     T_error=abs(mg["T"] - m["T"])))
    xrc, mrc = fp(-0.05, -0.178, fm.DELTA)
    rc = x[[1, 0, 3, 2]]
    rows.append(dict(symmetry="reverse_complement", max_x_error=float(np.max(np.abs(xrc - rc))),
                     H_error=abs(mrc["H"] - m["H"]), Q_error=abs(mrc["Q"] - m["Q"]),
                     T_error=abs(mrc["T"] - m["T"])))
    B = fm.bias_matrix_structured(0.05, 0.178, fm.DELTA)
    Bavg = fm.orientation_event_average(B)
    Bref = fm.bias_matrix_structured(0.0, 0.0, fm.DELTA)
    rows.append(dict(symmetry="eventwise_orientation_average",
                     max_x_error=float(np.max(np.abs(Bavg - Bref))),
                     H_error=0.0, Q_error=0.0, T_error=0.0))
    op = fm.orientation_persistent_vs_event(B, fm.mutation_matrix_jc(fm.MU), fm.U_COPY, x)
    rows.append(dict(symmetry="persistent_vs_event_and_pooled",
                     max_x_error=abs(op["T_persistent_within_site_avg"] - m["T"]),
                     H_error=0.0,
                     Q_error=abs(op["Q_persistent_within_site_avg"] - m["Q"]),
                     T_error=abs(op["T_eventwise"] - op["T_persistent_within_site_avg"]),
                     T_eventwise=op["T_eventwise"],
                     T_persistent=op["T_persistent_within_site_avg"],
                     T_pooled=op["T_pooled_frequencies"],
                     Q_eventwise=op["Q_eventwise"],
                     Q_persistent=op["Q_persistent_within_site_avg"],
                     Q_pooled=op["Q_pooled_frequencies"]))
    write_tsv("stage1_symmetry_checks.tsv", rows,
              fields=["symmetry", "max_x_error", "H_error", "Q_error", "T_error",
                      "T_eventwise", "T_persistent", "T_pooled",
                      "Q_eventwise", "Q_persistent", "Q_pooled"])
    return dict(rows=rows, orientation=op,
                event_average_matrix=Bavg.tolist(),
                structured_event_equals_ws_only=bool(np.max(np.abs(Bavg - Bref)) < 1e-15))


# ---------------------------------------------------------------------------
# Boundary regression cases and temporal switching checks
# ---------------------------------------------------------------------------
def build_boundary_checks():
    cases = []
    def add(name, B, R, U, expect_boundary=None):
        r = fm.deterministic_fixed_point(B, R, U)
        m = fm.diversity_metrics(r["x"]) if np.all(np.isfinite(r["x"])) else {}
        return dict(case=name, U_test=U, p=r["p"], u_W=r["u_W"], v_S=r["v_S"],
                    H=float(m.get("H", np.nan)), Q=float(m.get("Q", np.nan)),
                    T=float(m.get("T", np.nan)), relative_residual=r["relative_residual"],
                    converged=r["converged"], method=r["method"],
                    flags=json.dumps(r["flags"], sort_keys=True))
    cases.append(add("q=0_delta=.178", fm.bias_matrix_structured(0, 0, fm.DELTA),
                     fm.mutation_matrix_q(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("q=1e-9_delta=.178", fm.bias_matrix_structured(0, 0, fm.DELTA),
                     fm.mutation_matrix_q(fm.MU, 1e-9), fm.U_COPY))
    cases.append(add("q=1e-7_delta=.178", fm.bias_matrix_structured(0, 0, fm.DELTA),
                     fm.mutation_matrix_q(fm.MU, 1e-7), fm.U_COPY))
    cases.append(add("q=0_delta=0", fm.bias_matrix_structured(0, 0, 0),
                     fm.mutation_matrix_q(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("class_target_pbg=0_delta=.178", fm.bias_matrix_structured(0, 0, fm.DELTA),
                     fm.mutation_matrix_class_target(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("class_target_pbg=1_delta=.178", fm.bias_matrix_structured(0, 0, fm.DELTA),
                     fm.mutation_matrix_class_target(fm.MU, 1.0), fm.U_COPY))
    cases.append(add("class_target_pbg=0_delta=0", fm.bias_matrix_structured(0, 0, 0),
                     fm.mutation_matrix_class_target(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("class_target_pbg=1_delta=0", fm.bias_matrix_structured(0, 0, 0),
                     fm.mutation_matrix_class_target(fm.MU, 1.0), fm.U_COPY))
    cases.append(add("class_target_pbg0_gamma.05_scalar_root_on_grid",
                     fm.bias_matrix_structured(0.0, 0.05, 0.07808051989088483),
                     fm.mutation_matrix_class_target(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("class_target_pbg0_alpha_gamma.05_boundary_adjacent",
                     fm.bias_matrix_structured(0.05, 0.05, 0.00039216735254085834),
                     fm.mutation_matrix_class_target(fm.MU, 0.0), fm.U_COPY))
    cases.append(add("class_target_pbg1e-14_delta=.178_symmetric",
                     fm.bias_matrix_structured(0.0, 0.0, 0.178),
                     fm.mutation_matrix_class_target(fm.MU, 1e-14), fm.U_COPY))
    cases.append(add("class_target_pbg1e-14_gamma1e-15_delta=.178",
                     fm.bias_matrix_structured(0.0, 1e-15, 0.178),
                     fm.mutation_matrix_class_target(fm.MU, 1e-14), fm.U_COPY))
    write_tsv("stage1_boundary_cases.tsv", cases)
    # invalid coverage rejection tests
    reject = {}
    B0 = fm.bias_matrix_structured(0, 0, fm.DELTA)
    R0 = fm.mutation_matrix_jc(fm.MU)
    for name, fn in [
        ("drift_U=-0.1", lambda: fm.drift([0.25] * 4, B0, R0, -0.1)),
        ("drift_U=1.1", lambda: fm.drift([0.25] * 4, B0, R0, 1.1)),
        ("fixed_point_U=-0.1", lambda: fm.deterministic_fixed_point(B0, R0, -0.1)),
        ("fixed_point_U=1.1", lambda: fm.deterministic_fixed_point(B0, R0, 1.1)),
        ("map_U=-0.1", lambda: fm.deterministic_map([0.25] * 4, B0, R0, -0.1)),
        ("map_U=1.1", lambda: fm.deterministic_map([0.25] * 4, B0, R0, 1.1)),
        ("generator_Q_U=-0.1", lambda: fm.generator_Q([0.25] * 4, B0, R0, -0.1, 1e7)),
        ("generator_Q_U=1.1", lambda: fm.generator_Q([0.25] * 4, B0, R0, 1.1, 1e7)),
        ("q_class_exponents_U=-0.1", lambda: fm.q_class_stationary_exponents(1e7, fm.MU, 0.8, -0.1, 0.1)),
        ("q_class_exponents_U=1.1", lambda: fm.q_class_stationary_exponents(1e7, fm.MU, 0.8, 1.1, 0.1)),
        ("class_target_exponents_U=-0.1", lambda: fm.class_target_stationary_exponents(1e7, fm.MU, 0.3, -0.1, 0.1)),
        ("class_target_exponents_U=1.1", lambda: fm.class_target_stationary_exponents(1e7, fm.MU, 0.3, 1.1, 0.1)),
        ("spectral_zero_U=-0.1", lambda: fm.reduced_p1_switching_Q_spectral(1e8, 0.05, 0.0, p=1.0, U=-0.1, q=0.9)),
        ("spectral_zero_U=1.1", lambda: fm.reduced_p1_switching_Q_spectral(1e8, 0.05, 0.0, p=1.0, U=1.1, q=0.9)),
        ("jc_mu_1.5_fixed_point", lambda: fm.deterministic_fixed_point(B0, fm.mutation_matrix_jc(1.5), fm.U_COPY)),
        ("q_mu_1.5_matrix", lambda: fm.mutation_matrix_q(1.5, 0.9)),
        ("q_stationary_exponents_negative_q", lambda: fm.q_class_stationary_exponents(1e7, fm.MU, -0.1)),
        ("class_target_exponents_pbg_gt1", lambda: fm.class_target_stationary_exponents(1e7, fm.MU, 1.1)),
        ("map_out_of_bound_bias", lambda: fm.deterministic_map([0.25]*4, fm.bias_matrix_structured(0.6, 0.1, 0.1),
                                                              fm.mutation_matrix_jc(fm.MU), fm.U_COPY)),
    ]:
        try:
            fn(); reject[name] = False
        except ValueError:
            reject[name] = True
    return dict(cases=cases, invalid_U_rejected=reject, all_invalid_U_rejected=all(reject.values()),
                all_boundary_finite=all(all(math.isfinite(float(c[k])) for k in ("p", "u_W", "v_S", "H", "Q", "T"))
                                        for c in cases))


def _independent_logit_fv_q(Nc, U, ce, ge, le, N=16384, Y=30.0):
    """Independent stationary telegraph solver in logit(y) finite volumes.

    Uses y=logit(v), flux (b/g) pi - D_y pi' with D_y=1/(2 M g), and
    exponential fitting on a uniform y grid.  This differs from the adaptive
    v-grid banded FVM in both coordinate and discretization.  The logit domain
    Y=30 contains the stable-root layer; negative roundoff mass is clipped only
    after checking it is <=1e-12.
    """
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    M = 0.2 * float(Nc)
    edges = np.linspace(-float(Y), float(Y), int(N) + 1)
    cent = 0.5 * (edges[:-1] + edges[1:])
    h = edges[1] - edges[0]
    v = 1.0 / (1.0 + np.exp(-cent))
    xf = edges[1:-1]
    vf = 1.0 / (1.0 + np.exp(-xf))
    gf = vf * (1.0 - vf)
    Dy = 1.0 / (2.0 * M * gf)
    rows = []; cols = []; data = []
    for si, sg in enumerate((1.0, -1.0)):
        bf = 2.0 * U * ge * sg * vf * (1.0 - vf) + ce * (1.0 - 2.0 * vf)
        c = bf / gf
        pe = c * h / Dy
        jl = np.empty_like(c); jr = np.empty_like(c)
        small = np.abs(pe) < 1e-8
        jl[small] = c[small] / 2.0 + Dy[small] / h
        jr[small] = c[small] / 2.0 - Dy[small] / h
        pc = np.clip(pe[~small], -700.0, 700.0)
        den = 1.0 - np.exp(-pc)
        jl[~small] = c[~small] / den
        jr[~small] = -c[~small] * np.exp(-pc) / den
        for j in range(int(N)):
            gi = si * int(N) + j
            if j < int(N) - 1:
                rows += [gi, gi]; cols += [si * int(N) + j, si * int(N) + j + 1]
                data += [-jl[j] / h, -jr[j] / h]
            if j > 0:
                rows += [gi, gi]; cols += [si * int(N) + j - 1, si * int(N) + j]
                data += [jl[j - 1] / h, jr[j - 1] / h]
            rows += [gi, gi]; cols += [gi, (1 - si) * int(N) + j]; data += [-le, le]
    A = sparse.csr_matrix((data, (rows, cols)), shape=(2 * int(N), 2 * int(N)))
    kfix = int(N) // 2
    A = A.tolil(); A[kfix, :] = 0.0
    for i in range(int(N)):
        A[kfix, i] = 1.0; A[kfix, int(N) + i] = 1.0
    rhs = np.zeros(2 * int(N)); rhs[kfix] = 1.0
    sol = spsolve(A.tocsr(), rhs)
    if not np.all(np.isfinite(sol)):
        raise RuntimeError("independent logit solver non-finite")
    pi = sol.reshape(2, int(N))
    neg = float(-np.sum(pi[pi < 0.0])) if np.any(pi < 0.0) else 0.0
    if neg > 1e-10:
        raise RuntimeError(f"independent logit solver negative mass {neg}")
    pi = np.maximum(pi, 0.0)
    Z = float(pi.sum())
    if Z <= 0:
        raise RuntimeError("independent logit solver normalization")
    return float(2.0 * np.sum(pi.sum(axis=0) * v * (1.0 - v)) / Z)


def build_switching_checks(s5):
    s6 = _load("stage6_ref_for_switching", "analysis/molecular_origins_stage6/model.py")
    rows = []
    g = 0.05; Nc = 1.0e8; delta = fm.DELTA
    Bp, Bm = fm.switching_bias_pair_stage6(g, delta=delta)
    Bp5 = s5.bias_matrix(alpha=0.0, gamma=g, delta=delta)
    Bm5 = s5.bias_matrix(alpha=0.0, gamma=-g, delta=delta)
    pair_err = max(float(np.max(np.abs(Bp - Bp5))), float(np.max(np.abs(Bm - Bm5))))
    rows.append(dict(check="switching_bias_pair_matches_stage5", value=pair_err,
                     reference=0.0, abs_error=pair_err, passed=bool(pair_err < 1e-15),
                     detail="B_plus/B_minus = structured(0, +/-g, delta)"))
    # class drift independent of sign and lambda-compatible
    cdiffs = []
    for p in (0.1, 0.5, 0.9):
        for u, v in ((0.2, 0.3), (0.8, 0.7)):
            R = fm.mutation_matrix_jc(fm.MU)
            x = fm.x_from_coords(p, u, v)
            cdiffs.append(abs(fm.class_drift(x, Bp, R, fm.U_COPY) - fm.class_drift(x, Bm, R, fm.U_COPY)))
    rows.append(dict(check="class_drift_independent_of_sign", value=max(cdiffs), reference=0.0,
                     abs_error=max(cdiffs), passed=bool(max(cdiffs) < 1e-20),
                     detail="sign flip affects only within-class gamma; class drift unchanged"))
    # spectral solver matches molecular-origins Stage 6 reference
    errs = []
    lams = (1e-8, 1e-6, 1e-4, 1.0)
    q_details = []
    for lam in lams:
        info = fm._reduced_p1_switching_Q_detailed(Nc, g, lam, N=128)
        q = float(info["Q"])
        q6 = s6.reduced_p1_switching_Q(Nc, g, lam)
        errs.append(abs(q - q6))
        q_details.append(dict(lambda_rate=lam, N=int(info["N"]), method=info["method"]))
    rows.append(dict(check="fixed_p_switching_spectral_matches_molecular_stage6", value=max(errs),
                     reference=0.0, abs_error=max(errs), passed=bool(max(errs) < 1e-9),
                     detail=json.dumps(dict(lambdas=lams, orders=q_details, Nc=Nc, g=g),
                                       sort_keys=True)))
    # static limit matches molecular Stage 5
    q_low = fm.reduced_p1_switching_Q_spectral(Nc, g, 0.0, N=128)
    q_static = s5.q_s_exact_1d(fm.M_OVER_NC * Nc, g)
    err_static = abs(q_low - q_static)
    rows.append(dict(check="switching_slow_limit_matches_molecular_stage5", value=err_static,
                     reference=0.0, abs_error=err_static, passed=bool(err_static < 1e-12),
                     detail=f"lambda=0 Q={q_low:.15g}, stage5={q_static:.15g}"))
    # historical biological Stage 6 q-spectrum switching/static nesting at auditor point
    mqref = _load("biological_stage6_q_ref", "analysis/biological_plateau_stage6/model_q.py")
    Nc_q = 1.0e8; p_q = 0.998; q_q = 0.9; g_q = 0.05; lam_q = 1.0e-8
    M_q = fm.M_OVER_NC * Nc_q
    bS_q = M_q * fm.MU * (2.0 * p_q * (1.0 - q_q) + q_q * (1.0 - p_q))
    c_eff_q = bS_q / (2.0 * M_q)
    ref_q = float(mqref.switching_Q(Nc_q, fm.U_COPY, c_eff_q, g_q * p_q * p_q,
                                    lam_q * p_q, basis_cache={}, symmetric=False))
    Bpq, Bmq = fm.switching_bias_pair_stage6(g_q, delta=fm.DELTA)
    Rq = fm.mutation_matrix_q(fm.MU, q_q)
    ours_q = fm.reduced_fixed_p_telegraph_Q(Nc_q, Bpq, Bmq, Rq, fm.U_COPY,
                                            p=p_q, lam=lam_q, Nseg=128)["Q"]
    err_q = abs(ours_q - ref_q)
    rows.append(dict(check="q_spectrum_switching_matches_biological_stage6", value=ours_q,
                     reference=ref_q, abs_error=err_q, passed=bool(err_q < 1e-9),
                     detail=json.dumps(dict(Nc=Nc_q, p=p_q, q=q_q, g=g_q, lambda_rate=lam_q,
                                            stage6_ref=ref_q, our_q=ours_q), sort_keys=True)))
    ref_qs = float(mqref.qs_exact_b(bS_q, 4.0 * M_q * fm.U_COPY * g_q * p_q * p_q))
    ours_qs = fm.reduced_fixed_p_telegraph_Q(Nc_q, Bpq, Bmq, Rq, fm.U_COPY,
                                             p=p_q, lam=0.0, Nseg=128)["Q"]
    err_qs = abs(ours_qs - ref_qs)
    rows.append(dict(check="q_spectrum_static_matches_biological_stage6", value=ours_qs,
                     reference=ref_qs, abs_error=err_qs, passed=bool(err_qs < 1e-9),
                     detail=json.dumps(dict(Nc=Nc_q, p=p_q, q=q_q, g=g_q,
                                            stage6_static_ref=ref_qs, our_static=ours_qs), sort_keys=True)))
    # JC static p=1 exact match to Stage 5 q_s_exact
    ours_jcs = fm.reduced_p1_switching_Q_spectral(Nc_q, g_q, 0.0, p=1.0,
                                                  mu=fm.MU, U=fm.U_COPY, q=2.0/3.0)
    ref_jcs = float(s5.q_s_exact_1d(M_q, g_q))
    err_jcs = abs(ours_jcs - ref_jcs)
    rows.append(dict(check="jc_static_p1_matches_molecular_stage5", value=ours_jcs,
                     reference=ref_jcs, abs_error=err_jcs, passed=bool(err_jcs < 1e-12),
                     detail=f"our_static={ours_jcs:.15g}, stage5={ref_jcs:.15g}"))
    # fast limit matches neutral W/S-only exact Beta expectation
    q_fast = fm.reduced_p1_switching_Q_spectral(Nc, g, 1.0, N=128)
    beta = 2.0 * fm.M_OVER_NC * Nc * fm.MU / 3.0
    q_neutral = float(beta / (2.0 * beta + 1.0))
    err_fast = abs(q_fast - q_neutral)
    rows.append(dict(check="switching_fast_limit_matches_neutral_W_S_only", value=err_fast,
                     reference=0.0, abs_error=err_fast, passed=bool(err_fast < 1e-7),
                     detail=f"lambda=1 Q={q_fast:.15g}, neutral={q_neutral:.15g}"))
    # flip probability limits
    p0 = fm.switching_transition_probability(0.0)
    pbig = fm.switching_transition_probability(100.0)
    rows.append(dict(check="switching_flip_probability_limits", value=abs(pbig - 0.5),
                     reference=0.0, abs_error=abs(pbig - 0.5),
                     passed=bool(p0 == 0.0 and abs(pbig - 0.5) < 1e-30),
                     detail=f"Pflip(0)={p0}, Pflip(100)={pbig}"))
    # full four-base switching generator Q switching term vanishes
    Rct = fm.mutation_matrix_class_target(fm.MU, 0.4215)
    x = np.array([0.11, 0.23, 0.31, 0.35]); M = 2.0e7
    for sign, B in ((1, Bp), (-1, Bm)):
        qs = fm.switching_generator_Q(x, sign, Bp, Bm, Rct, fm.U_COPY, M, 1e-6)
        qg = fm.generator_Q(x, B, Rct, fm.U_COPY, M)
        rows.append(dict(check=f"switching_generator_Q_sign_{sign}", value=abs(qs - qg),
                         reference=0.0, abs_error=abs(qs - qg), passed=bool(abs(qs - qg) < 1e-22),
                         detail="Q is sign-independent; switching commutator term vanishes"))
    # exact two-layer small-M WF switching chain
    Bs_p, Bs_m = fm.switching_bias_pair_stage6(0.05, delta=0.1)
    states, Psw = fm.exact_wf_switching_transition(4, Bs_p, Bs_m,
                                                   fm.mutation_matrix_jc(0.01), 0.02, 1e-3)
    pi = fm.stationary_distribution(Psw)
    row_sum = float(np.max(np.abs(Psw.sum(axis=1) - 1.0)))
    stat_res = float(np.max(np.abs(Psw.T @ pi - pi)))
    minp = float(np.min(Psw))
    rows.append(dict(check="exact_wf_switching_chain_stochastic_stationary", value=max(row_sum, stat_res),
                     reference=0.0, abs_error=max(row_sum, stat_res),
                     passed=bool(row_sum < 1e-12 and stat_res < 1e-12 and minp >= 0.0),
                     detail=json.dumps(dict(n_states=len(states), matrix_dim=Psw.shape[0],
                                            row_sum_error=row_sum, stationary_residual=stat_res,
                                            min_probability=minp), sort_keys=True)))
    _, P0 = fm.exact_wf_switching_transition(4, Bs_p, Bs_m, fm.mutation_matrix_jc(0.01), 0.02, 0.0)
    cross = float(np.max(np.abs(P0[:len(states), len(states):])) + np.max(np.abs(P0[len(states):, :len(states)])))
    rows.append(dict(check="exact_wf_switching_chain_lambda_zero_blocks", value=cross,
                     reference=0.0, abs_error=cross, passed=bool(cross == 0.0),
                     detail="lambda=0 disconnects the two persistent-sign layers"))
    # high-Nc q-spectrum check with genuinely independent logit-grid FVM
    errs_hi = {}; vals_hi = {}
    for Nc_hi in (1.0e11, 1.0e13):
        M_hi = fm.M_OVER_NC * Nc_hi
        bS_hi = M_hi * fm.MU * (2.0 * p_q * (1.0 - q_q) + q_q * (1.0 - p_q))
        ce_hi = bS_hi / (2.0 * M_hi)
        our_hi = fm.reduced_fixed_p_telegraph_Q(Nc_hi, Bpq, Bmq, Rq, fm.U_COPY,
                                                p=p_q, lam=lam_q, Nseg=128)["Q"]
        if Nc_hi <= 1.1e11:
            ind_hi = _independent_logit_fv_q(Nc_hi, fm.U_COPY, ce_hi,
                                             g_q * p_q * p_q, lam_q * p_q,
                                             N=16384, Y=30.0)
        else:
            ind_hi = _independent_logit_fv_q(Nc_hi, fm.U_COPY, ce_hi,
                                             g_q * p_q * p_q, lam_q * p_q,
                                             N=16384, Y=30.0)
        errs_hi[str(int(Nc_hi))] = abs(our_hi - ind_hi)
        vals_hi[str(int(Nc_hi))] = dict(independent=ind_hi, ours=our_hi)
    rows.append(dict(check="q_spectrum_switching_high_Nc_independent",
                     value=max(errs_hi.values()),
                     reference=0.0, abs_error=max(errs_hi.values()),
                     passed=bool(max(errs_hi.values()) < 1e-5),
                     detail=json.dumps(vals_hi, sort_keys=True)))
    # equal-sign bias matrices are static, not opposite-sign switching
    eq_val = fm.reduced_fixed_p_telegraph_Q(Nc_q, Bpq, Bpq, Rq, fm.U_COPY,
                                            p=p_q, lam=lam_q, Nseg=128)["Q"]
    eq_ref = fm.static_fixed_p_q_Q_exact(Nc_q, g_q, p_q, q_q, mu=fm.MU, U=fm.U_COPY)
    rows.append(dict(check="switching_equal_sign_matrices_are_static", value=eq_val,
                     reference=eq_ref, abs_error=abs(eq_val - eq_ref),
                     passed=bool(abs(eq_val - eq_ref) < 1e-12),
                     detail="equal B_plus/B_minus returns static q fixed-p Q independent of lambda"))
    # zero coverage static limit no overflow
    u0_val = fm.reduced_fixed_p_telegraph_Q(Nc_q, Bpq, Bmq, Rq, 0.0,
                                            p=p_q, lam=lam_q, Nseg=128)["Q"]
    u0_ref = fm.static_fixed_p_q_Q_exact(Nc_q, g_q, p_q, q_q, mu=fm.MU, U=0.0)
    rows.append(dict(check="switching_zero_coverage_static_limit_finite", value=u0_val,
                     reference=u0_ref, abs_error=abs(u0_val - u0_ref),
                     passed=bool(abs(u0_val - u0_ref) < 1e-12),
                     detail="U=0 static limit returns neutral Beta expectation without overflow"))
    write_tsv("stage1_switching_checks.tsv", rows,
              fields=["check", "value", "reference", "abs_error", "passed", "detail"])
    return dict(rows=rows, max_error=max(float(r["abs_error"]) for r in rows),
                all_passed=all(bool(r["passed"]) for r in rows),
                spectral_stage6_max_error=max(errs),
                static_stage5_error=float(err_static),
                fast_neutral_error=float(err_fast),
                exact_wf_states=len(states), exact_wf_matrix_dim=int(Psw.shape[0]),
                q_stage6_switching_error=float(err_q),
                q_stage6_static_error=float(err_qs),
                jc_static_stage5_error=float(err_jcs),
                q_stage6_high_Nc_error=float(max(errs_hi.values())),
                equal_sign_static_error=float(abs(eq_val - eq_ref)),
                zero_coverage_static_error=float(abs(u0_val - u0_ref)))


# ---------------------------------------------------------------------------
# Identifiability and degeneracy diagnostics
# ---------------------------------------------------------------------------
def build_identifiability(s5):
    out = dict(regimes={}, degeneracies={},
               dimensions={
                   "state_constraints": 3,
                   "structured_bias_parameters": 3,
                   "general_copying_bias_parameters": 6,
                   "general_mutation_offdiagonal_rates": 12,
                   "target_rate_mutation_parameters": 4,
                   "mixture_parameters": 6,
                   "aggregate_equilibrium_observables_independent": 2,
                   "mixture_parameter_names": ["delta", "alpha", "gamma", "f", "p_bg", "s"],
                   "note": "On the 3-simplex deterministic equilibrium state has at most 3 independent coordinates; equilibrium aggregate observables p and T/H/Q give at most 2 independent functions of state. Mixture constraints add nuisance fraction f, background p_bg and suppression s."})
    tsv_rows = []

    def summarize(regime, J, row_names, col_names, params, method):
        J = np.asarray(J, float)
        rank_state, sv_state, _, null_state = rank_nullspace(J[:3, :])
        if len(row_names) == 6:
            rank_agg, sv_agg, _, null_agg = rank_nullspace(J[[0, 3, 4, 5], :])
        else:
            rank_agg, sv_agg, null_agg = None, [], []
        out["regimes"][regime] = dict(
            parameters=dict(zip(col_names, map(float, params))),
            derivative_method=method,
            jacobian_rows=row_names,
            jacobian_columns=col_names,
            jacobian=J.tolist(),
            singular_values_state=sv_state,
            rank_state=rank_state,
            nullspace_state=null_state,
            singular_values_aggregate=sv_agg,
            rank_aggregate=rank_agg,
            nullspace_aggregate=null_agg)
        for j, nm in enumerate(col_names):
            for i, lab in enumerate(row_names):
                tsv_rows.append(dict(regime=regime, parameter=nm, observable=lab,
                                     derivative=float(J[i, j])))

    implicit_results = {}
    for regime, mutation, p_bg, params in (
        ("high_gc_structured_jc", "jc", 0.5, [fm.DELTA, 0.05, 0.05]),
        ("observed_gc_within_biases", "class_target", 0.4215, [0.0, 0.05, 0.05]),
        ("observed_gc_mutation_only", "class_target", 0.4215, [0.0, 0.0, 0.0]),
    ):
        res = fm.structured_implicit_jacobian(delta=params[0], alpha=params[1],
                                              gamma=params[2], mutation=mutation,
                                              p_bg=p_bg)
        implicit_results[regime] = res
        J_state = res["J_state"]
        J_agg = res["J_agg"]
        J_full = np.vstack([J_state, J_agg[1:, :]])  # p,u,v,H,Q,T
        summarize(regime, J_full, ["p", "u_W", "v_S", "H", "Q", "T"],
                  ["delta", "alpha", "gamma"], params, "implicit_chain_rule")
        dT = J_agg[3, :]
        out["regimes"][regime]["T_sensitivity_alpha"] = float(dT[1])
        out["regimes"][regime]["T_sensitivity_gamma"] = float(dT[2])
        if abs(dT[2]) > 1e-300:
            ratio = float(abs(dT[1]) / abs(dT[2]))
        else:
            ratio = None
        out["regimes"][regime]["T_alpha_over_gamma_abs_ratio"] = ratio

    # general six-contrast bias at all-zero base with observed-GC mutation background
    Rb = fm.mutation_matrix_class_target(fm.MU, 0.4215)
    def general_obs(vals):
        B = fm.bias_matrix_general(*vals)
        r = fm.deterministic_fixed_point(B, Rb, fm.U_COPY)
        m = fm.diversity_metrics(r["x"])
        return np.array([m["p"], m["u_W"], m["v_S"]], float)
    Jg = fm.numeric_jacobian(general_obs, np.zeros(6), rel_step=1e-5)
    summarize("general_six_bias_observed_gc", Jg, ["p", "u_W", "v_S"],
              ["b_AT", "b_AG", "b_AC", "b_TG", "b_TC", "b_GC"], np.zeros(6),
              "finite_difference_central")

    # four target-rate mutation parameters at B=0 with class bias p_bg=0.4215
    theta_W0 = 2.0 * fm.MU / 3.0 * (1.0 - 0.4215)
    theta_S0 = 2.0 * fm.MU / 3.0 * 0.4215
    theta0 = np.array([theta_W0, theta_W0, theta_S0, theta_S0])
    def target_obs(th):
        R = fm.mutation_matrix_target_rates(th)
        r = fm.deterministic_fixed_point(fm.bias_matrix_general(), R, fm.U_COPY)
        m = fm.diversity_metrics(r["x"])
        return np.array([m["p"], m["u_W"], m["v_S"]], float)
    Jt = fm.numeric_jacobian(target_obs, theta0, rel_step=1e-5)
    summarize("general_target_rates_observed_gc", Jt, ["p", "u_W", "v_S"],
              ["theta_A", "theta_T", "theta_G", "theta_C"], theta0,
              "finite_difference_central")

    # delta versus p_bg degeneracy at fixed class p for class-target mutation
    p = 0.4215
    dpbg_ddelta = -(3.0 * fm.U_COPY * p * (1.0 - p)) / (2.0 * fm.MU)
    out["degeneracies"]["class_p_delta_pbg"] = dict(
        p=p, dp_bg_ddelta_at_fixed_p=float(dpbg_ddelta),
        formula="dp_bg/ddelta|_p = -(3 U p (1-p))/(2 mu)",
        note="At fixed aggregate GC frequency p, W/S copying delta and mutation class-target bias p_bg are exactly degenerate in the deterministic class equilibrium.")
    def class_p(params):
        delta, pb = params
        B = fm.bias_matrix_structured(0, 0, delta)
        R = fm.mutation_matrix_class_target(fm.MU, pb)
        return np.array([fm.deterministic_fixed_point(B, R, fm.U_COPY)["p"]], float)
    Jp = fm.numeric_jacobian(class_p, np.array([0.0, p]), rel_step=1e-6)
    out["degeneracies"]["class_p_delta_pbg"].update(
        numeric_jacobian=Jp.tolist(),
        numeric_dp_bg_ddelta=float(-Jp[0, 0] / Jp[0, 1]),
        analytic_error=float(abs(dpbg_ddelta - (-Jp[0, 0] / Jp[0, 1]))))

    # Mixture constraints: focal high-GC four-base site + neutral mutation-only background.
    jh = implicit_results["high_gc_structured_jc"]
    mf = fm.diversity_metrics(fm.x_from_coords(jh["p"], jh["u_W"], jh["v_S"]))
    pb = 0.4215; f = 0.4; s_scale = 0.5
    wb = 1.0 - pb
    Hbg = 2.0 * pb * wb
    Qbg = 0.5 * (wb * wb + pb * pb)
    Tbg = Hbg + Qbg
    dHbg = 2.0 * (1.0 - 2.0 * pb)
    dQbg = 2.0 * pb - 1.0
    dTbg = dHbg + dQbg
    pagg = f * mf["p"] + (1.0 - f) * pb
    Hagg = f * mf["H"] + (1.0 - f) * s_scale * Hbg
    Qagg = f * mf["Q"] + (1.0 - f) * s_scale * Qbg
    Tagg = Hagg + Qagg
    Jf = jh["J_agg"]  # rows p,H,Q,T x cols delta,alpha,gamma
    Jmix = np.zeros((4, 6), float)
    # columns: delta, alpha, gamma, f, p_bg, s
    Jmix[0, :3] = f * Jf[0, :3]
    Jmix[0, 3] = mf["p"] - pb
    Jmix[0, 4] = 1.0 - f
    Jmix[1, :3] = f * Jf[1, :3]
    Jmix[1, 3] = mf["H"] - s_scale * Hbg
    Jmix[1, 4] = (1.0 - f) * s_scale * dHbg
    Jmix[1, 5] = (1.0 - f) * Hbg
    Jmix[2, :3] = f * Jf[2, :3]
    Jmix[2, 3] = mf["Q"] - s_scale * Qbg
    Jmix[2, 4] = (1.0 - f) * s_scale * dQbg
    Jmix[2, 5] = (1.0 - f) * Qbg
    Jmix[3, :] = Jmix[1, :] + Jmix[2, :]
    col_names = ["delta", "alpha", "gamma", "f", "p_bg", "s"]
    row_names = ["p_agg", "H_agg", "Q_agg", "T_agg"]
    subsets = {
        "p_agg_only": [0],
        "p_agg_and_T_agg": [0, 3],
        "p_agg_H_agg_T_agg": [0, 1, 3],
        "p_agg_H_agg_Q_agg_T_agg": [0, 1, 2, 3],
    }
    mix_out = dict(parameters=dict(delta=fm.DELTA, alpha=0.05, gamma=0.05,
                                    f=f, p_bg=pb, s=s_scale),
                   focals=dict(p=mf["p"], H=mf["H"], Q=mf["Q"], T=mf["T"]),
                   background=dict(p=pb, H=Hbg, Q=Qbg, T=Tbg),
                   aggregate=dict(p=pagg, H=Hagg, Q=Qagg, T=Tagg),
                   jacobian_columns=col_names, jacobian_rows=row_names,
                   jacobian=Jmix.tolist(), observable_subsets={})
    for label, idx in subsets.items():
        Js = Jmix[idx, :]
        rnk, sv, _, null = rank_nullspace(Js)
        mix_out["observable_subsets"][label] = dict(
            rows=[row_names[i] for i in idx], rank=rnk,
            nullity=int(len(col_names) - rnk),
            singular_values=sv, nullspace_basis=null)
    out["mixture_constraints"] = mix_out
    # write mixture derivative table
    mix_rows = []
    for j, nm in enumerate(col_names):
        for i, lab in enumerate(row_names):
            mix_rows.append(dict(parameter=nm, observable=lab, derivative=float(Jmix[i, j])))
    write_tsv("stage1_mixture_identifiability.tsv", mix_rows)
    write_tsv("stage1_identifiability.tsv", tsv_rows)
    dump_json("stage1_identifiability.json", out)
    return out


def main():
    s5, s2 = reference_models()
    build_spec(s5, s2)
    adm = build_admissibility()
    mut = build_mutation_table()
    cases, exp = build_limit_cases(s5, s2)
    auto = build_autonomy(s5)
    gen = build_generator_checks(s5)
    sym = build_symmetry()
    ident = build_identifiability(s5)
    boundary = build_boundary_checks()
    switching = build_switching_checks(s5)
    # nesting map summary table
    nested = [
        dict(model_case="neutral_jc", bias="structured 0,0,0", mutation="JC",
             class_autonomous=True, reduced_equivalent="Stage2 neutral / Stage5 neutral",
             reference="analysis/molecular_origins_stage5/model.py",
             verified_metric="reference_error_x", verified_value=next(c["reference_error_x"] for c in cases if c["case_id"] == "neutral_jc")),
        dict(model_case="ws_only_jc", bias="structured 0,0,delta", mutation="JC",
             class_autonomous=True, reduced_equivalent="Stage2/6 W/S-only (g=0); Stage5 alpha=gamma=0",
             reference="analysis/molecular_origins_stage5/model.py; biological_plateau_stage2/model.py",
             verified_metric="reference_error_x", verified_value=next(c["reference_error_x"] for c in cases if c["case_id"] == "ws_only_jc")),
        dict(model_case="within_S_jc", bias="structured 0,gamma,delta", mutation="JC",
             class_autonomous=True, reduced_equivalent="Stage2/6 permanent within-S g=gamma",
             reference="analysis/molecular_origins_stage5/model.py",
             verified_metric="reference_error_x", verified_value=next(c["reference_error_x"] for c in cases if c["case_id"] == "within_S_jc")),
        dict(model_case="within_WS_jc", bias="structured alpha,gamma,delta", mutation="JC",
             class_autonomous=True, reduced_equivalent="molecular-origins Stage5 persistent within-class model",
             reference="analysis/molecular_origins_stage5/model.py",
             verified_metric="reference_error_x", verified_value=next(c["reference_error_x"] for c in cases if c["case_id"] == "within_WS_jc")),
        dict(model_case="stage6_q_2of3", bias="structured 0,gamma,delta", mutation="q-spectrum q=2/3 (=JC)",
             class_autonomous=True, reduced_equivalent="Stage2/6 symmetric mutation baseline",
             reference="biological_plateau_stage6/model_q.py formula + Stage5 deterministic",
             verified_metric="reference_error_x", verified_value=next(c["reference_error_x"] for c in cases if c["case_id"] == "stage6_q_2of3_g")),
        dict(model_case="stage6_q_general", bias="structured alpha=0,gamma,delta", mutation="q-spectrum q in [0,1]",
             class_autonomous=True, reduced_equivalent="Stage6 nested q mutation extension with alpha=0",
             reference="biological_plateau_stage6/model_q.py",
             verified_metric="class_drift_error", verified_value=max(r["class_drift_error"] for r in mut if r["mutation_case"].startswith("q_"))),
        dict(model_case="class_target_mutation", bias="structured any", mutation="class-target p_bg",
             class_autonomous=True, reduced_equivalent="delta=0 suffices for class-marginal agreement with the Stage2 mutation-only background regardless of alpha/gamma; full four-base mutation-only equivalence requires inactive within-class biases alpha=gamma=0; at p_bg=.4215 alpha=gamma=.05 gives T=.495363 vs mutation-only .743838; p_bg=.5 gives JC",
             reference="biological_plateau_stage2/model.py",
             verified_metric="class_drift_error", verified_value=max(r["class_drift_error"] for r in mut if r["mutation_case"].startswith("class_target"))),
        dict(model_case="general_six_bias", bias="general six contrasts", mutation="JC",
             class_autonomous=False, reduced_equivalent="strict generalization of Stage5 structured matrix",
             reference="four_base_plateau_stage1/model.py",
             verified_metric="drift_residual", verified_value=next(c["drift_residual"] for c in cases if c["case_id"] == "general_unequal_cross")),
        dict(model_case="general_directed_mutation", bias="structured or general", mutation="arbitrary 4x4 R",
             class_autonomous=False, reduced_equivalent="strict generalization of JC/q/class-target mutation",
             reference="four_base_plateau_stage1/model.py",
             verified_metric="target_rate_rank", verified_value=ident["regimes"]["general_target_rates_observed_gc"]["rank_state"]),
        dict(model_case="switching_molecular_stage6_7", bias="structured 0,g*sigma(t),delta",
             mutation="JC", class_autonomous=True,
             reduced_equivalent="molecular-origins Stages 6-7 finite-rate telegraph switching",
             reference="analysis/molecular_origins_stage6/model.py; molecular_origins_stage7/model.py",
             verified_metric="spectral_vs_stage6_error", verified_value=switching["spectral_stage6_max_error"]),
        dict(model_case="switching_biological_stage6_q", bias="structured 0,g*sigma(t),delta",
             mutation="q-spectrum with alpha=0", class_autonomous=True,
             reduced_equivalent="biological-plateau Stage 6 finite-rate switching q extension",
             reference="analysis/biological_plateau_stage6/model_q.py; model.py",
             verified_metric="q_stage6_switching_error", verified_value=switching["q_stage6_switching_error"]),
    ]
    write_tsv("stage1_nesting_map.tsv", nested,
              fields=["model_case", "bias", "mutation", "class_autonomous", "reduced_equivalent",
                      "reference", "verified_metric", "verified_value"])
    summary = dict(
        admissibility=adm,
        identity_checks=dict(
            max_mutation_class_drift_error=max(r["class_drift_error"] for r in mut),
            generator_max_error=max(r["abs_error"] for r in gen["rows"] if r["check"] in (
                "LQ_copy_matches_molecular_stage5", "LQ_JC_mutation_matches_stage5",
                "LQ_q_mutation_closed_form", "LQ_class_target_mutation_closed_form",
                "LQ_sampling_term_minus_Q_over_M")),
            map_first_order=gen["map_first_order"],
            exact_wf=gen["exact_wf"],
            class_copy_formula_error=auto["max_class_copy_formula_error"]),
        symmetry=sym,
        identifiability=ident,
        boundary_checks=boundary,
        switching_checks=switching,
        stationary_exponents=exp,
        limit_cases=cases,
        verification_note="All numerical comparisons are deterministic; no random simulations are used; JSON outputs contain no NaN/Infinity.")
    dump_json("stage1_analysis_summary.json", summary)
    print(json.dumps(dict(cases=len(cases), admissibility_rows=adm["stage1_corner_rows"],
                          identifiability_regimes=len(ident["regimes"]),
                          exact_wf_states=gen["exact_wf"]["n_states"],
                          boundary_cases=len(boundary["cases"]),
                          switching_checks=len(switching["rows"]),
                          switching_all_passed=switching["all_passed"]), indent=2))


if __name__ == "__main__":
    main()
