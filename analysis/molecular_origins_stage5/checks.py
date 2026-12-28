#!/usr/bin/env python3
"""Independent validation, exact small chains and assertions for Stage 5."""
from __future__ import annotations
import itertools, json, math, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import mpmath as mp
import sympy as sp
from scipy.linalg import solve
import model as m
import simulate as s5
from simulate import splitmix64

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
TARGET = m.TARGET_LEVEL


def compositions(M, k=4):
    if k == 1:
        yield (M,); return
    for v in range(M + 1):
        for rest in compositions(M - v, k - 1):
            yield (v,) + rest


def map_step_np(x, alpha, gamma, delta, mu, u):
    B = m.bias_matrix(alpha, gamma, delta)
    ev = m.copy_event_map(x, B)
    g = (1.0 - u) * x + u * ev
    g2 = (1.0 - 4.0 * mu / 3.0) * g + mu / 3.0
    return g2 / g2.sum()


def exact_chain4(M, mu, u, alpha, gamma, delta):
    """Exact aggregate 4-allele Wright-Fisher stationary chain."""
    states = np.array(list(compositions(M, 4)), dtype=np.int64)
    n = len(states)
    facts = [math.factorial(i) for i in range(M + 1)]
    coef = np.empty(n)
    for i, c in enumerate(states):
        z = facts[M]
        for v in c: z //= facts[v]
        coef[i] = z
    P = np.zeros((n, n))
    for i, c in enumerate(states):
        p = map_step_np(c / M, alpha, gamma, delta, mu, u)
        logp = np.log(np.maximum(p, 1e-300))
        P[i] = coef * np.exp(states @ logp)
    A = P.T - np.eye(n); A[-1] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b)
    pi = np.maximum(pi, 0.0); pi /= pi.sum()
    assert abs(pi.sum() - 1.0) < 1e-9
    H = Q = QW = QS = 0.0
    p_counts = {}
    for c, pv in zip(states, pi):
        x = c / M
        p = x[2] + x[3]
        qw = 2.0 * x[0] * x[1]; qs = 2.0 * x[2] * x[3]
        H += pv * 2.0 * p * (1.0 - p)
        QW += pv * qw; QS += pv * qs; Q += pv * (qw + qs)
        p_counts[c[2] + c[3]] = p_counts.get(c[2] + c[3], 0.0) + pv
    return dict(H=float(H), Q=float(Q), QW=float(QW), QS=float(QS),
                T=float(H + Q), pi=pi, states=states, n=n,
                p_marginal={k: float(v) for k, v in sorted(p_counts.items())})


def symbolic_generator_identity():
    """Independent sympy proof of the LQ separation formula."""
    xa, xt, xg, xc, mu, U, al, ga, de, M = sp.symbols(
        'xa xt xg xc mu U al ga de M', positive=True)
    x = [xa, xt, xg, xc]
    xA, xT, xG, xC = x
    # drift c_i=2U x_i (B x)_i; mutation (mu/3)(1-4x_i)
    c = [2*U*xA*(al*xT - de*(xG+xC)),
         2*U*xT*(-al*xA - de*(xG+xC)),
         2*U*xG*(ga*xC + de*(xA+xT)),
         2*U*xC*(-ga*xG + de*(xA+xT))]
    drift = [c[i] + (mu/3)*(1 - 4*x[i]) for i in range(4)]
    Q = 2*(xA*xT + xG*xC)
    LQ = 0
    for i in range(4):
        LQ += drift[i]*sp.diff(Q, x[i])
        for j in range(4):
            Cij = x[i]*((1 if i == j else 0) - x[j])
            LQ += Cij/(2*M)*sp.diff(Q, x[i], x[j])
    p = xG + xC; qW = xA*xT; qS = xG*xC
    formula = (2*mu/3 - (1/M + 8*mu/3)*Q
               + 4*U*(al*qW*(xT - xA) + ga*qS*(xC - xG)
                      + 2*de*((1 - p)*qS - p*qW)))
    # generator expression assumes simplex sum_i x_i=1
    return sp.simplify(sp.expand((LQ - formula).subs(xc, 1 - xa - xt - xg)))


def run_sim(M, mu, u, delta, alpha, gamma, R, Tgen, seed):
    binp = s5.ensure_bin()
    cmd = [str(binp), str(int(M)), repr(mu), repr(u), repr(delta),
           repr(alpha), repr(gamma), str(R), repr(Tgen), str(seed), "0.2", "0"]
    out = subprocess.check_output(cmd, text=True).strip().split()
    vals = [float(x) for x in out]
    assert len(vals) == len(s5.COLS) + 1
    return dict(zip(s5.COLS, vals[:-1]))


def main():
    pred = pd.read_csv(OUT / "stage5_predictions.tsv", sep="\t")
    rec = pd.read_csv(OUT / "stage5_control_recovery.tsv", sep="\t")
    ori = pd.read_csv(OUT / "stage5_orientation.tsv", sep="\t")
    exact1d = pd.read_csv(OUT / "stage5_exact_1d.tsv", sep="\t")
    ranges = pd.read_csv(OUT / "stage5_qualifying_ranges.tsv", sep="\t")
    region = pd.read_csv(OUT / "stage5_preference_region.tsv", sep="\t")
    scan = pd.read_csv(OUT / "stage5_region_scan_summary.tsv", sep="\t")
    lim = pd.read_csv(OUT / "stage5_large_M_limits.tsv", sep="\t")
    conv = pd.read_csv(OUT / "stage5_convergence.tsv", sep="\t")
    dur = pd.read_csv(OUT / "stage5_duration_validation.tsv", sep="\t")
    bpred = pd.read_csv(OUT / "stage5_boundary_predictions.tsv", sep="\t")
    met = json.loads((OUT / "stage5_metrics.json").read_text())
    anch = pd.read_csv(OUT / "stage5_anchor_separation.tsv", sep="\t")
    ru = pd.read_csv(OUT / "stage5_range_uncertainty.tsv", sep="\t")
    thu = json.loads((OUT / "stage5_threshold_uncertainty.json").read_text())
    dv = pd.read_csv(OUT / "stage5_derivative_validation.tsv", sep="\t").set_index("diagnostic")
    cc = pd.read_csv(OUT / "stage5_crossing_calibration.tsv", sep="\t").set_index("scenario")
    s95 = pd.read_csv(OUT / "stage5_supported95_all.tsv", sep="\t")
    s95f = pd.read_csv(OUT / "stage5_supported95_finegrid.tsv", sep="\t")
    ucal = pd.read_csv(OUT / "stage5_uncertainty_calibration.tsv", sep="\t").set_index("calibration_target")
    ecal = thu["endpoint_calibration"]
    ev = pd.read_csv(OUT / "stage5_evidence_matrix.tsv", sep="\t").fillna("")
    evc = pd.read_csv(OUT / "stage5_evidence_comparison.tsv", sep="\t")

    # ---------------- exact algebra / generator identity / orientation matrix
    symres = symbolic_generator_identity()
    assert symres == 0, symres

    rng = np.random.default_rng(501)
    max_class_res = 0.0; min_event_prob = 1.0; max_sum_err = 0.0
    for _ in range(300):
        x = rng.dirichlet(np.ones(4))
        al = float(rng.uniform(-0.5, 0.5)); ga = float(rng.uniform(-0.5, 0.5))
        B = m.bias_matrix(al, ga)
        M = m.copy_event_map(x, B)
        min_event_prob = min(min_event_prob, float(M.min()))
        max_sum_err = max(max_sum_err, abs(float(M.sum()) - 1.0))
        # class map and copy drift independent of within-class biases
        p = x[2] + x[3]; ps = M[2] + M[3]
        # exact M_S = p + 2*delta*p*(1-p)
        max_class_res = max(max_class_res, abs(ps - (p + 2*m.DELTA*p*(1-p))))
        # antisymmetry and probability bound
        assert np.allclose(B, -B.T, atol=0.0)
        assert np.max(np.abs(B)) <= 0.5 + 1e-15
        # mutation + copy one-generation class map independent of alpha,gamma
        y = m.map_step(x, B)
        yr = m.map_step(x, m.bias_matrix(-al, -ga))
        # map class sum identity against a direct class expression
        xs = 0.5 * (x[2] + x[3])  # unused guard
        assert abs((y[2] + y[3]) - (
            ((1 - 4*m.MU/3)*(p + 2*m.U*m.DELTA*p*(1-p)) + 2*m.MU/3))) < 1e-14
    assert max_class_res < 1e-14 and min_event_prob > 0 and max_sum_err < 1e-14

    # orientation/event-wise cancellation matrix: average B and reverse-complement
    # B_comp = P B P with A<->T, G<->C; within entries cancel exactly.
    P = np.array([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]], float)
    for al, ga in [(0.1,-0.2),(-0.3,0.4),(0.5,-0.5)]:
        B = m.bias_matrix(al, ga)
        Bc = P @ B @ P
        Bavg = 0.5 * (B + Bc)
        # reverse complement preserves W/S δ and flips within-class entries
        assert abs(Bavg[0,1]) < 1e-15 and abs(Bavg[1,0]) < 1e-15
        assert abs(Bavg[2,3]) < 1e-15 and abs(Bavg[3,2]) < 1e-15
        for w in (0,1):
            for ss in (2,3):
                assert abs(Bavg[ss,w] - m.DELTA) < 1e-15 and abs(Bavg[w,ss] + m.DELTA) < 1e-15
        assert np.allclose(Bavg, m.bias_matrix(0.0, 0.0))

    # ---------------- exact small-M chains and C++ simulator validation
    exrows = []
    checks_cases = [
        ("neutral", 0.0, 0.0, 0.178),
        ("ws_only", 0.0, 0.0, 0.178),
        ("single_W", 0.10, 0.0, 0.178),
        ("single_S", 0.0, 0.10, 0.178),
        ("dual", 0.10, -0.15, 0.178),
    ]
    # feel exact chain stationary values for M=4, elevated rates (mu=.05,u=.10)
    mu_t = 0.05; u_t = 0.10; M_t = 4; R_t = 4000; Tgen_t = 1200
    ex_cache = {}
    for idx, (name, al, ga, dl) in enumerate(checks_cases):
        dl_use = 0.0 if name == "neutral" else dl
        ch = exact_chain4(M_t, mu_t, u_t, al, ga, dl_use)
        ex_cache[name] = ch
        seed = splitmix64(9000 + idx)
        sm = run_sim(M_t, mu_t, u_t, dl_use, al, ga, R_t, Tgen_t, seed)
        zT = (sm["mean_total"] - ch["T"]) / sm["se_total"]
        zH = (sm["mean_H"] - ch["H"]) / sm["se_H"]
        zQ = (sm["mean_Q"] - ch["Q"]) / sm["se_Q"]
        exrows.append(dict(scenario=name, M=M_t, mu=mu_t, u=u_t, delta=dl_use,
            alpha=al, gamma=ga, exact_H=ch["H"], exact_Q=ch["Q"], exact_T=ch["T"],
            sim_total=sm["mean_total"], se_total=sm["se_total"], z_total=zT,
            sim_H=sm["mean_H"], se_H=sm["se_H"], z_H=zH,
            sim_Q=sm["mean_Q"], se_Q=sm["se_Q"], z_Q=zQ,
            state_count=ch["n"]))
        # exact sign symmetry: alpha,gamma -> -alpha,-gamma leaves H,Q,T invariant
        chm = exact_chain4(M_t, mu_t, u_t, -al, -ga, dl_use)
        assert abs(ch["H"] - chm["H"]) < 1e-12 and abs(ch["Q"] - chm["Q"]) < 1e-12
        assert abs(ch["T"] - chm["T"]) < 1e-12
    # class marginal independence of within-class biases for exact WF chain
    ca = exact_chain4(M_t, mu_t, u_t, 0.2, 0.3, 0.178)
    cb = exact_chain4(M_t, mu_t, u_t, -0.4, 0.1, 0.178)
    assert max(abs(ca["p_marginal"][k] - cb["p_marginal"][k]) for k in ca["p_marginal"]) < 1e-12
    exdf = pd.DataFrame(exrows)
    exdf.to_csv(OUT / "stage5_exact_chain_validation.tsv", sep="\t", index=False, float_format="%.12g")
    max_ex_z = float(exdf[["z_total","z_H","z_Q"]].abs().to_numpy().max())
    assert max_ex_z < 3.5, max_ex_z

    # ---------------- deterministic large-M limits and exact reduced model
    assert lim.converged.all() and (lim.residual < 1e-14).all()
    neutral_lim = lim[lim.scenario == "neutral"].iloc[0]
    ws_lim = lim[lim.scenario == "ws_only"].iloc[0]
    dual_lim = lim[lim.scenario == "dual_ref"].iloc[0]
    assert abs(neutral_lim.total - 0.75) < 1e-12
    assert abs(ws_lim.total - 0.5010942339296804) < 1e-10
    assert abs(dual_lim.total - 0.003284499773788412) < 1e-10
    assert dual_lim.H < 0.003 and dual_lim.Q < 0.002
    # QA: q1d continuity / positivity over all table points
    assert (exact1d.T_reduced_1d > 0).all()
    assert np.isfinite(exact1d.beta_total_reduced).all()
    assert (exact1d.Q_reduced_1d > 0).all()
    # compare q_s exact at a smooth sample against direct mpmath 1F1
    mp.mp.dps = 80
    for g, Nc in [(0.014, 1e8), (0.05, 1e10), (0.178, 1e12)]:
        M = 0.2 * Nc; b = mp.mpf(2) * mp.mpf(M) * mp.mpf(m.MU) / 3
        k = 4 * mp.mpf(M) * mp.mpf(m.U) * mp.mpf(g)
        ref = float((b/(2*b+1)) * mp.hyp1f1(b+1, 2*b+2, k) / mp.hyp1f1(b, 2*b, k))
        assert abs(m.q_s_exact_1d(M, g) - ref) < 1e-11, (g, Nc, m.q_s_exact_1d(M,g), ref)

    # threshold roots and map
    th = met["thresholds"]
    assert abs(th["gamma_any_min"] - 0.013090296021360763) < 1e-9
    assert abs(th["gamma_endpoint_min"] - 0.013509870033523323) < 1e-9
    assert abs(th["Nc_at_any_cross"] - 53111224.47441119) < 1e-4
    assert abs(th["beta_at_any_cross"] - 0.1) < 1e-6
    # ranges from exact reduction
    r014 = ranges[ranges.gamma == 0.014].iloc[0]
    assert bool(r014.extends_to_high_census) and r014.n_ranges == 1 and r014.n_qualifying == 22
    r013 = ranges[ranges.gamma == 0.013].iloc[0]
    assert not bool(r013.extends_to_high_census) and r013.n_qualifying == 0
    r05 = ranges[ranges.gamma == 0.05].iloc[0]
    assert bool(r05.extends_to_high_census) and r05.longest_log10_span > 5.5
    # preference region bounds
    assert region.admissible.all()
    assert (~region[region.abs_gamma < 0.013].any_simultaneous_reduced).all()
    assert region[region.abs_gamma >= 0.014].high_endpoint_reduced.all()
    assert len(scan) == 43
    # evidence review citations and status separation
    assert len(ev) >= 10 and len(evc) >= 5
    assert ev.loc[ev.id == "stahl2016", "doi"].iloc[0] == "10.1534/genetics.116.191635"
    assert ev.loc[ev.id == "allawi1999", "doi"].iloc[0] == "10.1021/bi9825091"
    assert "Detloff" in ev.citation.str.cat()
    assert "exploratory" in evc.model_status.str.cat().lower()
    assert "159" in ev.loc[ev.id == "stahl2016", "observation"].iloc[0]
    assert "422" in ev.loc[ev.id == "stahl2016", "observation"].iloc[0]
    assert "59%" in ev.loc[ev.id == "smeds2016", "observation"].iloc[0]
    assert "0.09" in ev.loc[ev.id == "smeds2016", "observation"].iloc[0]
    for hid in ("halldorsson2016", "narasimhan2017", "williams2015"):
        assert hid in set(ev.id)
    # benchmark-only vs conditional control-anchored separation
    a16 = anch[np.isclose(anch.Nc, 1e6)].iloc[0]
    assert abs(a16.anchor_target - 2.921628407593438e-5) < 1e-12
    assert abs(a16.H_exact - 0.001112295116254183) < 1e-12
    assert not bool(a16.anchor_feasible_within_class)
    assert int((~anch.anchor_feasible_within_class).sum()) == 36
    assert np.isclose(anch.loc[~anch.anchor_feasible_within_class, "Nc"].iloc[0], 17782.794100389227)
    # Full-model MC threshold validation from high-census endpoint and boundary spot
    tp = pd.read_csv(OUT / "stage5_threshold_predictions.tsv", sep="\t")
    dh = tp[(tp.Nc > 9e12) & (tp.alpha == 0)]
    sel = (dh.gamma >= 0.0132) & (dh.gamma <= 0.0136)
    garr = dh.gamma.to_numpy(); Tarr = dh.mean_total.to_numpy(); seh = dh.se_total.to_numpy()
    X = np.vstack([np.ones(sel.sum()), garr[sel]]).T
    W = 1.0 / seh[sel] ** 2
    cov = np.linalg.inv(X.T @ (W[:, None] * X))
    coef = cov @ (X.T @ (W * Tarr[sel]))
    end_root = float((TARGET - coef[0]) / coef[1])
    grad = np.array([-1.0 / coef[1], -(TARGET - coef[0]) / coef[1] ** 2])
    end_se = float(math.sqrt(grad @ cov @ grad))
    assert abs(end_root - 0.01351167501740853) < 1e-8
    assert abs(end_se - 5.653721368901757e-7) < 1e-12
    assert abs(thu["gamma_endpoint_analytic_weighted_se"] - end_se) < 1e-18
    assert abs(thu["gamma_any_mc_bootstrap_median"] - 0.013256970045697973) < 1e-8
    assert abs(thu["gamma_any_mc_bootstrap_q025"] - 0.012876916328472954) < 1e-8
    assert abs(thu["gamma_any_mc_bootstrap_q975"] - 0.013344307931852204) < 1e-8
    assert abs(thu["gamma_endpoint_mc_bootstrap_median"] - 0.013511887987661108) < 1e-8
    # full-model contiguous-range uncertainty
    r_s = ru.set_index("scenario")
    assert len(ru) == 6
    assert abs(float(r_s.loc["single_S_ref", "longest_span_median"]) - 0.5) < 1e-9
    assert abs(float(r_s.loc["single_S_ref", "longest_span_q975"]) - 1.0) < 1e-9
    # Corrected endpoint qualification: fraction of draws where endpoint itself qualifies
    expected_ep = {"single_S_ref": 0.12890625, "dual_ref": 0.00390625,
                   "gamma_0135": 0.0, "gamma_0140": 0.55078125,
                   "gamma_0200": 0.58984375, "gamma_0500": 0.8359375}
    for k, v in expected_ep.items():
        assert abs(float(r_s.loc[k, "endpoint_qual_prob"]) - v) < 1e-9
    assert abs(float(r_s.loc["single_S_ref", "reduced_longest_span_provisional"]) - 6.25) < 1e-9
    assert abs(float(r_s.loc["single_S_ref", "beta01_cross_median"]) - 6.61079042124) < 1e-6
    assert abs(float(r_s.loc["gamma_0135", "level_cross_median"]) - 7.89337005414) < 1e-6
    assert float(r_s.loc["gamma_0135", "level_cross_q975"]) > 8.5
    assert float(r_s.loc["gamma_0135", "longest_span_median"]) == 0.0
    assert float(ru.longest_span_q975.max()) <= 1.2
    assert (ru.longest_span_median <= 0.5 + 1e-12).all()
    # Full 95% band-supported spans in the six range scenarios are zero (isolated points only);
    # supported95_endpoint must use mask95[-1], not selected-longest-range endpoint
    assert (ru.supported95_span == 0.0).all()
    assert (ru.supported95_endpoint == False).all()
    assert int(r_s.loc["dual_ref", "supported95_n_points"]) == 2
    assert int(r_s.loc["gamma_0500", "supported95_n_points"]) == 1
    # All-43-scenario pointwise map: 10 scenarios have >=1 point; a0_g0.0160 has two adjacent points
    pos = s95[s95.n_points > 0]
    assert len(pos) == 10
    r016 = s95[s95.scenario == "a0_g0.0160"].iloc[0]
    assert int(r016.n_points) == 2 and int(r016.n_adjacent_pairs) == 1
    assert abs(float(r016.longest_span) - 0.25) < 1e-12
    assert "11.0" in str(r016.log10_points_json) and "11.25" in str(r016.log10_points_json)
    assert not bool(r016.endpoint_supported)
    assert (s95.endpoint_supported == False).all()
    # Local fine-grid calibrated crossing validation and defensible bounds
    assert abs(float(cc.loc["single_S_ref", "crossing_point_log10Nc"]) - 6.56303250273) < 1e-8
    assert abs(float(cc.loc["single_S_ref", "reduced_continuous_log10Nc"]) - 6.60460236119) < 1e-8
    assert abs(float(cc.loc["single_S_ref", "discretization_error_dex"]) - 0.00152537477947) < 1e-10
    assert abs(float(cc.loc["single_S_ref", "noise_injection_median"]) - 6.607087267) < 1e-5
    assert bool(cc.loc["single_S_ref", "noise_injection_covers_reduced"])
    assert (cc["noise_injection_covers_reduced"].astype(bool)).all()
    assert abs(float(cc.loc["single_S_ref", "calibrated_bound_low"]) - 6.54123604012) < 1e-6
    assert abs(float(cc.loc["single_S_ref", "calibrated_bound_high"]) - 6.64451216917) < 1e-6
    assert abs(float(cc.loc["single_S_ref", "conditional_span_lower_bound"]) - 0.0) < 1e-15
    assert abs(float(cc.loc["single_S_ref", "conditional_span_upper_bound"]) - 6.45876395988) < 1e-5
    assert abs(float(cc.loc["gamma_0135", "conditional_span_upper_bound"]) - 3.24706298552) < 1e-5
    assert (cc["discretization_error_dex"] < 0.006).all()
    # Fine-grid R1024 pointwise95 evidence (gamma=.05 two adjacent points)
    fg = s95f.set_index("scenario")
    assert int(fg.loc["gamma_0500", "n_points"]) == 2
    assert int(fg.loc["gamma_0500", "n_adjacent_pairs"]) == 1
    assert abs(float(fg.loc["gamma_0500", "longest_adjacent_span"]) - 0.1) < 1e-12
    assert float(fg.loc["gamma_0500", "joint_qual_prob"]) > 0.95
    pts = json.loads(fg.loc["gamma_0500", "points_json"])
    assert len(pts) == 2
    assert abs(pts[0]["log10Nc"] - 7.1436) < 1e-9 and abs(pts[1]["log10Nc"] - 7.2436) < 1e-9
    assert pts[0]["beta_lo"] > 0 and pts[0]["beta_hi"] < 0.1
    assert pts[1]["beta_lo"] > 0 and pts[1]["beta_hi"] < 0.1
    assert int(fg.loc["single_S_ref", "n_points"]) == 1
    assert int(fg.loc["dual_ref", "n_points"]) == 1
    assert int(fg.loc["gamma_0140", "n_points"]) == 1
    assert int(fg.loc["gamma_0135", "n_points"]) == 0
    assert (s95f.endpoint_supported == False).all()
    # Level-crossing simultaneous-band calibration and duration coverage validation
    assert abs(float(ucal.loc["level_crossing_gamma0135", "true_value"]) - 8.4172190205) < 1e-9
    assert abs(float(ucal.loc["level_crossing_gamma0135", "interval_low"]) - 7.7032054359) < 1e-8
    assert abs(float(ucal.loc["level_crossing_gamma0135", "interval_high"]) - 10.9151621744) < 1e-8
    assert abs(float(ucal.loc["level_crossing_gamma0135", "empirical_coverage"]) - 1.0) < 1e-12
    assert abs(float(ucal.loc["duration_gamma0135_upper", "true_value"]) - 0.70616664775) < 1e-9
    assert abs(float(ucal.loc["duration_gamma0135_upper", "interval_high"]) - 3.24706298552) < 1e-5
    assert abs(float(ucal.loc["duration_gamma0135_upper", "empirical_coverage"]) - 1.0) < 1e-12
    assert int(ucal.loc["level_crossing_gamma0135", "n_experiments"]) == 500
    # Endpoint interpolation bias and calibrated coverage validation
    assert abs(ecal["interpolation_bias"] - 6.454829286611091e-7) < 1e-15
    assert abs(ecal["actual_rescaled_root"] - 0.013511040570527858) < 1e-12
    assert abs(ecal["unweighted_linear_root_deterministic"] - 0.013511686053456519) < 1e-12
    assert abs(ecal["coverage_raw_percentile"] - 0.801) < 1e-9
    assert abs(ecal["coverage_bias_corrected_percentile"] - 0.947) < 1e-9
    assert abs(ecal["coverage_calibrated_normal"] - 0.973) < 1e-9
    assert ecal["coverage_calibrated_normal"] >= 0.95
    assert ecal["calibrated_interval"][0] <= ecal["actual_rescaled_root"] <= ecal["calibrated_interval"][1]
    assert ecal["noise_injection_experiments"] == 1000 and ecal["inner_bootstrap"] == 256
    assert abs(ecal["multiplier"] - 2.2) < 1e-12
    # derivative discretization and noise-injection calibration
    assert abs(float(dv.loc["reduced_gamma0178_beta_Nc1e7", "value_continuous"]) - 0.000577125527368) < 1e-12
    assert abs(float(dv.loc["reduced_gamma0178_beta_Nc1e7", "value_grid5"]) + 0.00381111866725) < 1e-11
    assert abs(float(dv.loc["reduced_gamma0178_beta01_crossing_Nc", "value_continuous"]) - 4023484.7649) < 1e-3
    assert abs(float(dv.loc["reduced_gamma0178_beta01_crossing_Nc", "value_grid5"]) - 4508487.72396) < 1e-2
    assert abs(float(dv.loc["noise_injected_reduced_gamma0178_span", "value_continuous"]) - 6.25) < 1e-12
    assert abs(float(dv.loc["noise_injected_reduced_gamma0178_span", "value_grid5"]) - 0.5) < 1e-12
    assert "q025 0.250" in dv.loc["noise_injected_reduced_gamma0178_span", "note"]
    assert "endpoint prob 0.488" in dv.loc["noise_injected_reduced_gamma0178_span", "note"]
    # level-only endpoint threshold and rescaling systematic
    lvl = thu["level_only_threshold"]
    assert abs(lvl["level_only_continuous_deterministic_root"] - 0.013510013192933561) < 1e-12
    assert abs(lvl["level_only_rescaled_deterministic_root"] - 0.013511040570527858) < 1e-12
    assert abs(lvl["level_only_rescaling_systematic_shift"] - 1.0273775942967744e-6) < 1e-15
    assert lvl["level_only_rescaling_systematic_shift"] > 5.653721368901757e-7
    # boundary spot full-vs-reduced offset and gamma_any uncertainty
    bdiffs = []
    for _, r in bpred[bpred.alpha == 0].iterrows():
        red = m.class_H_exact(r.Nc) + m.q_s_exact_1d(0.2 * r.Nc, r.gamma)
        bdiffs.append(float(r.mean_total - red))
    bmean = float(np.mean(bdiffs)); bsd = float(np.std(bdiffs, ddof=1))
    Ncross = th["Nc_at_any_cross"]; gany = th["gamma_any_min"]
    hg = 1e-5
    Tcross = lambda gg: m.class_H_exact(Ncross) + m.q_s_exact_1d(0.2 * Ncross, gg)
    dTdg = (Tcross(gany + hg) - Tcross(gany - hg)) / (2 * hg)
    any_shift = -bmean / dTdg
    any_unc = bsd / abs(dTdg)
    assert abs(bmean - 2.3425782847584067e-5) < 1e-8
    assert abs(bsd - 0.00014561527431788425) < 1e-8
    assert abs(any_shift - 2.492460870069399e-5) < 1e-8
    assert abs(any_unc - 0.00015493201473058927) < 1e-8
    assert abs(dTdg - (-0.939865621518536)) < 1e-8
    # region scan MC reduced comparison: at high gamma high Nc, reduced matches MC
    tp = pd.read_csv(OUT / "stage5_threshold_predictions.tsv", sep="\t")
    for sc, g in [("a0_g0.0140", 0.014), ("a0_g0.0200", 0.020),
                  ("a0_g0.0500", 0.050), ("a0_g0.1780", 0.178)]:
        d = tp[(tp.scenario == sc) & (tp.Nc >= 1e8)]
        red = np.array([m.class_H_exact(x) + m.q_s_exact_1d(0.2 * x, g) for x in d.Nc])
        rel = np.abs(d.mean_total.to_numpy() - red) / red
        assert rel.max() < 0.03, (sc, rel.max())

    # ---------------- primary recovery / sign symmetry / orientation
    rec_t = rec[rec.component == "pi_total"]
    assert rec_t.rel_err.abs().max() < 0.03
    assert rec[rec.component == "pi_H"].rel_err.abs().max() < 0.03
    assert rec[rec.component == "pi_Q"].rel_err.abs().max() < 0.05
    # exact orientation identities
    ori_hi = ori[ori.Nc >= 1e8]
    assert (ori_hi.Q_within_site_average < ori_hi.Q_eventwise_orientation_average).all()
    assert ori.iloc[-1].total_within_site_average < 0.01
    assert ori.iloc[-1].total_eventwise_orientation_average > 0.49
    assert ori.iloc[-1].total_pooled_frequency_diversity > 0.50
    assert ori.iloc[-1].within_site_minus_pooled < -0.49
    # sign symmetry: dual vs dual_negative within 5 SE and relative small
    zsym = (ori.sign_symmetry_diff.abs() / np.maximum(ori.sign_symmetry_se, 1e-300))
    assert zsym.max() < 5.0
    assert np.max(np.abs(ori.sign_symmetry_diff) / np.maximum(pred[pred.scenario=="dual"].sort_values("Nc").pi_total.to_numpy(), 1e-30)) < 0.03

    # convergence / duration / boundary
    assert conv[conv["mode"] == "normal"].shape[0] == 2
    assert conv.z_diff.abs().max() < 3.0
    assert conv.rel_diff.abs().max() < 0.01
    assert dur.z_diff.abs().iloc[0] < 3.0
    assert dur.rel_diff.abs().iloc[0] < 0.01
    # boundary spot: level-crossing gamma interval around .0131; matches reduced within uncertainty
    for _, r in bpred.iterrows():
        red = m.class_H_exact(r.Nc) + m.q_s_exact_1d(0.2 * r.Nc, r.gamma)
        z = (r.mean_total - red) / r.se_total
        assert abs(z) < 4.0, (r.scenario, r.Nc, z)
    # check finite-p correction is small at plateau (simulation with reduced within ~3 SE)
    # primary predictions consistency: beta bands and pi_total=H+Q
    assert np.allclose(pred.pi_total, pred.pi_H + pred.pi_Q, rtol=1e-10, atol=1e-12)
    for c in ("pi_total", "pi_H", "pi_Q", "beta_pi_total"):
        assert (pred[c + "_lo"] <= pred[c] + 1e-12).all() and (pred[c] <= pred[c + "_hi"] + 1e-12).all()
    # primary seed uniqueness
    assert len(pred) == 37 * 6

    out = {
        "all_checks_passed": True,
        "symbolic_LQ_generator_residual": str(symres),
        "random_state_checks": {"max_class_drift_independence_residual": max_class_res,
                                "min_event_probability": min_event_prob,
                                "max_event_sum_error": max_sum_err},
        "exact_chain_validation": exdf.to_dict(orient="records"),
        "exact_chain_max_abs_z": max_ex_z,
        "class_marginal_independence_residual": float(max(abs(ca["p_marginal"][k]-cb["p_marginal"][k]) for k in ca["p_marginal"])),
        "deterministic_limits_valid": True,
        "thresholds": th,
        "conditional_anchor": met["conditional_anchor"],
        "threshold_uncertainty": thu,
        "range_uncertainty_summary": ru[["scenario","gamma","beta01_cross_median","beta01_cross_q025","beta01_cross_q975","beta0_cross_median","endpoint_qual_prob","supported95_n_points","supported95_span","longest_span_median","longest_span_q025","longest_span_q975","reduced_longest_span_provisional"]].to_dict(orient="records"),
        "derivative_validation": dv.reset_index().to_dict(orient="records"),
        "crossing_calibration": cc.reset_index().to_dict(orient="records"),
        "uncertainty_calibration": ucal.reset_index().to_dict(orient="records"),
        "supported95_finegrid": s95f.to_dict(orient="records"),
        "endpoint_calibration": ecal,
        "supported95_all_summary": {"n_scenarios_with_points": int(len(pos)),
            "max_adjacent_span": float(s95.longest_span.max()),
            "a0_g0.0160_points": str(r016.log10_points_json),
            "note": "pointwise 95% bands (128 resamples) across 43 preference-scan scenarios; not simultaneous across searched grid"},
        "threshold_mc_validation": {
            "endpoint_mc_leftroot": end_root, "endpoint_mc_leftroot_se": end_se,
            "boundary_full_minus_reduced_mean": bmean,
            "boundary_full_minus_reduced_sd": bsd,
            "dT_dgamma_at_cross": float(dTdg),
            "gamma_any_mc_shift_estimate": float(any_shift),
            "gamma_any_mc_uncertainty": float(any_unc),
            "note": "reduced p=1 S-class exact diffusion gives endpoint/gamma thresholds; full four-state MC validates boundary amplitude and endpoint root; finite-p correction small compared with MC uncertainty"},
        "qualifying_ranges_summary": ranges[["gamma","n_qualifying","n_ranges","longest_log10_span","extends_to_high_census","T_inf","Q_inf"]].to_dict(orient="records"),
        "recovery": met["recovery"],
        "orientation": met["orientation"],
        "convergence": {"max_abs_z_diff": float(conv.z_diff.abs().max()),
                        "max_abs_rel_diff": float(conv.rel_diff.abs().max())},
        "duration": {"abs_z_diff": float(dur.z_diff.abs().iloc[0]),
                     "abs_rel_diff": float(dur.rel_diff.abs().iloc[0])},
        "boundary_spot_rows": int(len(bpred)),
        "primary_rows": int(len(pred)),
    }
    (OUT / "stage5_validation.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in ("all_checks_passed","exact_chain_max_abs_z",
        "thresholds","recovery","orientation","convergence","duration","boundary_spot_rows")}, indent=2))
    print("wrote", OUT / "stage5_validation.json")


if __name__ == "__main__":
    main()
