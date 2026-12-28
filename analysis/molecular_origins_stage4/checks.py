#!/usr/bin/env python3
"""Independent checks, exact small chains and assertions for Stage 4."""
from __future__ import annotations
import itertools, json, math, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import mpmath as mp
from scipy.linalg import solve
import sympy as sp
import model as m
from simulate import ensure_bin, splitmix64, SC_FLAGS, params_for

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)


def independent_H_logit_quad(M, s_eff):
    alpha = 4.0 * float(M) * m.MU / 3.0; g = 2.0 * float(M) * float(s_eff)
    if g == 0.0: return float(alpha / (2.0 * alpha + 1.0))
    with mp.workdps(30):
        a = mp.mpf(alpha); gg = mp.mpf(g); Z = mp.mpf(50)
        def pfun(z): return 1 / (1 + mp.e ** (-z))
        def w0(z):
            p = pfun(z); return mp.e ** (a * (mp.log(p) + mp.log(1 - p)) + gg * (p - 1))
        def w1(z):
            p = pfun(z); return w0(z) * p * (1 - p)
        br = [-Z, Z]
        if a > mp.mpf('0.1'):
            sa = 1 / mp.sqrt(a); z0 = mp.log(gg / a) if gg > 1 else mp.mpf(0)
            for k in [-12, -4, -1, 0, 1, 4, 12]: br.append(max(-Z, min(Z, z0 + k * sa)))
        else:
            for k in [-10, -1, 0, 1, 10]:
                if -Z < k < Z: br.append(mp.mpf(k))
        br = sorted(set(br))
        I0 = mp.quad(w0, br) + mp.e ** (-gg) * mp.e ** (-a * Z) / a + mp.e ** (-a * Z) / a
        I1 = mp.quad(w1, br) + mp.e ** (-gg) * mp.e ** (-(a + 1) * Z) / (a + 1) + mp.e ** (-(a + 1) * Z) / (a + 1)
        return float(2 * I1 / I0)


def map_step_py(f, kmax, mu, u, delta, r):
    """Exact deterministic map identical to C++ map_step (f array K)."""
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    arr = np.asarray(f, float).reshape(4, NB)
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    Cs = np.bincount(scores, weights=arr.reshape(K), minlength=ns)
    phi = np.zeros(ns)
    for s in range(ns):
        phi[s] = Cs[:s].sum() - Cs[s+1:].sum()
    g = arr.reshape(K) * (1.0 + 2.0 * u * delta * phi[scores])
    g = np.maximum(g, 0.0); g /= g.sum()
    # focal JC
    g2 = np.zeros(K)
    ga = g.reshape(4, NB)
    for mask in range(NB):
        blk = ga[:, mask]
        for b in range(4):
            g2[b * NB + mask] = (1.0 - 4.0 * mu / 3.0) * blk[b] + (mu / 3.0) * blk.sum()
    # neighbor flips
    a = 2.0 * mu / 3.0
    Tn = np.zeros((NB, NB))
    for q in range(NB):
        for qp in range(NB):
            diff = bin(q ^ qp).count('1')
            Tn[q, qp] = a ** diff * (1.0 - a) ** (kmax - diff)
    g3 = np.zeros(K)
    for b in range(4):
        for qp in range(NB):
            g3[b * NB + qp] = sum(g2[b * NB + q] * Tn[q, qp] for q in range(NB))
    # recombination
    if kmax == 0 or r <= 0.0:
        out = g3
    else:
        arr3 = g3.reshape(4, NB); xb = arr3.sum(axis=1); q = np.zeros(kmax)
        for j in range(kmax):
            q[j] = sum(arr3[:, qmask].sum() for qmask in range(NB) if qmask & (1 << j))
        if kmax == 1:
            q1 = q[0]; out = np.zeros(K)
            for b in range(4):
                for mask in range(2):
                    prod = xb[b] * (q1 if mask & 1 else 1.0 - q1)
                    out[b*NB+mask] = (1.0-r)*g3[b*NB+mask] + r*prod
        else:
            q1, q2 = q
            out = (1.0 - r) ** 2 * g3.copy()
            for b in range(4):
                for y2 in range(2):
                    joint = sum(g3[b*NB + (y1 | (y2 << 1))] for y1 in range(2))
                    for y1 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*(1-r)*(q1 if y1 else 1-q1)*joint
                for y1 in range(2):
                    joint = sum(g3[b*NB + (y1 | (y2 << 1))] for y2 in range(2))
                    for y2 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*(1-r)*(q2 if y2 else 1-q2)*joint
                for y1 in range(2):
                    for y2 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*r*xb[b]*(q1 if y1 else 1-q1)*(q2 if y2 else 1-q2)
    out = np.maximum(out, 0.0); order = np.argsort(out)[::-1]  # sort desc not needed
    # keep canonical index order! (out was assigned in canonical order above)
    # Recompute because order changed; simply use original out variable
    return out / out.sum()


def exact_chain(kmax, M, mu, u, delta, r):
    """Exact stationary Wright-Fisher chain for aggregate state space."""
    NB = 1 << kmax; K = 4 * NB
    states = [c for c in itertools.product(range(M + 1), repeat=K - 1) if sum(c) <= M]
    states = np.array([list(c) + [M - sum(c)] for c in states], dtype=np.int64)
    n = len(states); facts = [math.factorial(i) for i in range(M + 1)]
    coefs = np.empty(n)
    for i, c in enumerate(states):
        z = facts[M]
        for v in c: z //= facts[v]
        coefs[i] = z
    P = np.zeros((n, n))
    for i, c in enumerate(states):
        f = c / M
        out = map_step_py(f, kmax, mu, u, delta, r)
        # multinomial probabilities over all states
        # normalize out to guard numerical error
        out = np.maximum(out, 0.0); out /= out.sum()
        logp = np.log(np.maximum(out, 1e-300))
        P[i, :] = coefs * np.exp(states @ logp)
    A = P.T - np.eye(n); A[-1, :] = 1.0; b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0.0); pi /= pi.sum()
    assert abs(pi.sum() - 1.0) < 1e-9
    vals = states / M
    xb = np.zeros((n, 4))
    for b in range(4):
        xb[:, b] = vals[:, b*NB:(b+1)*NB].sum(axis=1)
    p = xb[:, 2] + xb[:, 3]
    H = 2 * p * (1 - p); Q = 2 * (xb[:, 0] * xb[:, 1] + xb[:, 2] * xb[:, 3])
    return dict(pi=pi, states=states, H=float(np.dot(pi, H)), Q=float(np.dot(pi, Q)),
                T=float(np.dot(pi, H + Q)), n=n)


def copying_CQ_Q_bound_check(states_counts, pi, M, kmax, u, delta):
    """Evaluate exact copying drift C_Q and check universal bound."""
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    Qs = []; CQs = []
    for c, pv in zip(states_counts, pi):
        if pv == 0: continue
        f = np.asarray(c, float) / M
        Cs = np.bincount(scores, weights=f, minlength=ns)
        phi = np.zeros(ns)
        for s in range(ns): phi[s] = Cs[:s].sum() - Cs[s+1:].sum()
        g = 2.0 * u * delta * f * phi[scores]
        arr = f.reshape(4, NB); ga = g.reshape(4, NB)
        xb = arr.sum(axis=1); B = ga.sum(axis=1)
        partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        CQ = 2.0 * float(np.dot(B, partner))
        Q = 2.0 * (xb[0]*xb[1] + xb[2]*xb[3])
        assert CQ >= -4.0 * u * delta * Q - 1e-15
        assert CQ >= -4.0 * u * delta_max_global * Q - 1e-15
        Qs.append(Q); CQs.append(CQ)
    return float(np.dot(pi, Qs)), float(np.dot(pi, CQs))


delta_max_global = m.DELTA_MAX_PROB


def main():
    sim = pd.read_csv(OUT / "stage4_simulation_predictions.tsv", sep="\t")
    pred = pd.read_csv(OUT / "stage4_predictions.tsv", sep="\t")
    budget = pd.read_csv(OUT / "stage4_suppression_budget.tsv", sep="\t")
    th = pd.read_csv(OUT / "stage4_thresholds.tsv", sep="\t")
    el = pd.read_csv(OUT / "stage4_elasticity_validation.tsv", sep="\t")
    conv = pd.read_csv(OUT / "stage4_simulation_convergence.tsv", sep="\t")
    dur = pd.read_csv(OUT / "stage4_duration_validation.tsv", sep="\t")
    rec = pd.read_csv(OUT / "stage4_recombination_sensitivity.tsv", sep="\t")
    det = pd.read_csv(OUT / "stage4_deterministic_limits.tsv", sep="\t")
    sd = pd.read_csv(OUT / "stage4_site_density_bounds.tsv", sep="\t")
    val = pd.read_csv(OUT / "stage4_simulation_validation.tsv", sep="\t")
    met = json.loads((OUT / "stage4_metrics.json").read_text())
    assert len(sim) == 185 == 37 * 5 and len(pred) == 185
    assert len(budget) == 111 and len(th) == 37 and len(sd) == 21
    assert len(conv) == 25 and len(dur) == 4 and len(rec) == 6
    for s in ["neutral","unlinked_biased","single_neighbor","multi_site","phase_independent"]:
        sub = pred[pred.scenario == s].sort_values("Nc")
        assert len(sub) == 37 and np.allclose(sub.Nc, NCS, rtol=1e-9)
    # prediction consistency
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-10, atol=1e-15)
    for c in ("pi_ch","pi_co","pi_total","beta_pi_ch","beta_pi_co","beta_pi_total"):
        assert (pred[c+"_lo"] <= pred[c] + 1e-12).all()
        assert (pred[c] <= pred[c+"_hi"] + 1e-12).all()
    assert (pred.pi_ch >= 0).all() and (pred.pi_co >= 0).all() and (pred.pi_total > 0).all()
    sh = pred.pi_ch / pred.pi_total; sco = pred.pi_co / pred.pi_total
    assert (sh * pred.beta_pi_ch + sco * pred.beta_pi_co - pred.beta_pi_total).abs().max() <= 1e-8
    # neutral and unlinked exact recovery
    for sc, kind in (("neutral","neutral"),("unlinked_biased","direct")):
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            p, e = m.stage2_baseline(kind, float(rr.Nc))
            assert abs(rr.pi_ch - p["pi_ch"]) < 1e-12
            assert abs(rr.pi_co - p["pi_co"]) < 1e-12
            assert abs(rr.pi_total - p["pi_total"]) < 1e-12
            assert abs(rr.beta_pi_total - e["beta_pi_total"]) < 1e-10
    # raw simulation validation vs exact Stage2
    assert val.relative_diff.abs().max() <= 0.06
    assert val.z.abs().max() <= 7.0
    # independent Stage2 check on neutral and unlinked simulation rows (quadrature)
    ind_rows = []
    # full independent check for 74 neutral/unlinked model rows
    for sc, kind in (("neutral","neutral"),("unlinked_biased","direct")):
        sub = sim[sim.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            M = 0.2 * float(rr.Nc)
            p_exact, _ = m.stage2_baseline(kind, float(rr.Nc))
            s_eff = 0.0 if kind == "neutral" else m.S0
            H_ind = independent_H_logit_quad(M, s_eff)
            beta = 2.0 * M * m.MU / 3.0
            Q_ind = (1.0 - H_ind) * beta / (2.0 * beta + 1.0)
            T_ind = H_ind + Q_ind
            ind_rows.append(dict(scenario=sc, Nc=float(rr.Nc), H_stored=p_exact["pi_ch"],
                H_independent=H_ind, Q_stored=p_exact["pi_co"], Q_independent=Q_ind,
                total_stored=p_exact["pi_total"], total_independent=T_ind,
                rel_H=(H_ind-p_exact["pi_ch"])/p_exact["pi_ch"],
                rel_Q=(Q_ind-p_exact["pi_co"])/p_exact["pi_co"],
                rel_total=(T_ind-p_exact["pi_total"])/p_exact["pi_total"]))
    inddf = pd.DataFrame(ind_rows)
    inddf.to_csv(OUT / "stage4_independent_stage2_validation.tsv", sep="\t", index=False, float_format="%.12g")
    max_ind = float(inddf[["rel_H","rel_Q","rel_total"]].abs().max().max())
    assert max_ind < 2e-6

    # Exact small-population Markov chain validation of the collective 16-state simulator
    binp = ensure_bin()
    exact_cases = [
        ("multi_site", 2, 2, .05, .10, m.DELTA, .10, 8101, 24000, 2500),
        ("multi_site", 2, 3, .05, .10, m.DELTA, .10, 8102, 16000, 2500),
        ("single_neighbor", 1, 4, .05, .10, m.DELTA, .10, 8103, 32000, 2500),
    ]
    exrows = []
    for sc, kmax, M, mu_t, u_t, delta_t, r_t, seed, R, Tgen in exact_cases:
        ch = exact_chain(kmax, M, mu_t, u_t, delta_t, r_t)
        cmd = [str(binp), str(kmax), "0", str(M), repr(mu_t), repr(u_t), repr(delta_t), repr(r_t),
               str(R), repr(Tgen), str(seed), "0.2", "0"]
        out = subprocess.check_output(cmd, text=True).strip().split()
        vals = [float(x) for x in out]
        st, sh, sq, seT, seH, seQ = vals[0], vals[1], vals[2], vals[11], vals[12], vals[13]
        zT = (st - ch["T"]) / seT; zH = (sh - ch["H"]) / seH; zQ = (sq - ch["Q"]) / seQ
        exrows.append(dict(scenario=sc, M=M, mu=mu_t, u=u_t, delta=delta_t, r=r_t,
            exact_total=ch["T"], sim_total=st, se_total=seT, z_total=zT,
            exact_H=ch["H"], sim_H=sh, se_H=seH, z_H=zH,
            exact_Q=ch["Q"], sim_Q=sq, se_Q=seQ, z_Q=zQ, n_states=ch["n"]))
        assert abs(zT) <= 4.0 and abs(zH) <= 4.0 and abs(zQ) <= 4.0
        # exact copying-drift bound check (algebraic); the diffusion stationary Q
        # lower bound is checked separately on calibrated predictions.
        Q_ex, CQ_ex = copying_CQ_Q_bound_check(ch["states"], ch["pi"], M, kmax, u_t, delta_t)
        assert CQ_ex >= -4.0 * u_t * delta_t * Q_ex - 1e-12
        exrows[-1].update(dict(Q_exact_check=Q_ex, CQ_exact_check=CQ_ex,
                               CQ_bound_margin=CQ_ex + 4.0 * u_t * delta_t * Q_ex))
    exdf = pd.DataFrame(exrows)
    exdf.to_csv(OUT / "stage4_exact_chain_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert exdf.z_total.abs().max() <= 4.0

    # Universal bound on all predictions
    for _, rr in pred.iterrows():
        M = 0.2 * float(rr.Nc)
        assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, m.DELTA_MAX_PROB) - 1e-15
        if rr.scenario != "neutral":
            assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, m.DELTA) - 1e-15

    # Phase-independent factor checks
    assert abs(m.phase_factor(0, .3) - 1.0) < 1e-15
    assert abs(m.phase_factor(2, .4) - (1.0 - .4 + .4*.4/2.0)) < 1e-15
    for k in range(1, 10):
        assert abs(m.phase_factor(k, 1.0) - m.phase_factor_all_mismatch(k)) < 1e-12
    assert sd.phase_factor_H1.is_monotonic_decreasing
    assert sd.phase_factor_H1.iloc[-1] < 0.22

    # Random-state algebraic check of |C_Q| <= 4 u delta_max Q and the threshold algebra
    rng = np.random.default_rng(7)
    for _ in range(200):
        pvec = rng.dirichlet(np.ones(16))
        arr = pvec.reshape(4, 4); xb = arr.sum(1); p = xb[2] + xb[3]
        Qrand = 2 * (xb[0]*xb[1] + xb[2]*xb[3])
        Cs = np.bincount(np.array([(1 if b >= 2 else 0) + bin(mask).count("1")
                                   for b in range(4) for mask in range(4)]), weights=pvec, minlength=4)
        phi = np.zeros(4)
        for s0 in range(4): phi[s0] = Cs[:s0].sum() - Cs[s0+1:].sum()
        g = 2 * m.U * m.DELTA * pvec * phi[np.array([(1 if b >= 2 else 0) + bin(mask).count("1")
                                                     for b in range(4) for mask in range(4)])]
        B = g.reshape(4, 4).sum(1)
        partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        CQ = 2 * float(np.dot(B, partner))
        assert CQ >= -4 * m.U * m.DELTA * Qrand - 1e-14
        assert CQ >= -4 * m.U * m.DELTA_MAX_PROB * Qrand - 1e-14
    # Threshold and suppression budget assertions
    assert abs(th.loc[np.isclose(th.Nc,1e6),"necessary_delta_fixed_u_profile"].iloc[0] - 3.18140362) < 1e-6
    assert abs(th.loc[np.isclose(th.Nc,1e6),"necessary_u_fixed_max_delta_profile"].iloc[0] - 5.0075293e-5) < 1e-10
    assert abs(th.loc[np.isclose(th.Nc,1e6),"necessary_u_fixed_max_delta_over_calibrated"].iloc[0] - 6.36280725) < 1e-5
    assert th.necessary_u_delta_profile.max() > 0.0
    assert abs(th.necessary_delta_fixed_u_profile.max() - 3.2557332) < 1e-5
    assert abs(th.necessary_u_fixed_max_delta_over_calibrated.max() - 6.5114664) < 1e-5
    assert th.loc[np.isclose(th.Nc,1e6),"necessary_delta_fixed_u_level_target"].iloc[0] == 0.0
    assert (~th.loc[th.necessary_delta_fixed_u_profile > 0, "necessary_delta_fixed_u_within_max_bias"]).all()
    assert budget.simultaneous_linked.sum() == 0
    for sc in ("single_neighbor","multi_site","phase_independent"):
        b = budget[budget.scenario == sc]
        assert b.level_ok_linked.sum() == 14 and b.elasticity_ok_linked.sum() == 13
        assert b.simultaneous_linked.sum() == 0
        assert b.beta_relation_residual.abs().max() <= 1e-4
        assert b.suppression_total_hi.max() < 0.07
        assert (b.required_profile_suppression - b.suppression_total).abs().max() > 0.9
    # site density bound independent of k/phase
    assert all(sd.q_bound_independent_of_k)
    # elasticity FD unit check and stored check
    dln = float(np.diff(np.log(NCS))[0])
    for sc in ("neutral","unlinked_biased","single_neighbor","multi_site","phase_independent"):
        sub = el[(el.scenario == sc) & (el.component == "pi_total")].sort_values("Nc")
        assert sub.iloc[2:-2].abs_diff_fd.max() <= 0.025
    # phase-independent projection removes focal-neighbor and neighbor-neighbor phase associations
    ph = pred[pred.scenario == "phase_independent"]
    assert ph.mean_phase_cov.abs().max() < 1e-12
    assert ph.mean_phase_corr.abs().max() < 1e-5
    assert pred[pred.scenario == "phase_independent"].mean_neighbor_corr.abs().max() < 1e-5
    # single-neighbor neutral recovery as delta=0 limit of deterministic k=1 model
    dn1 = m.deterministic_map(1, delta=0.0)
    assert abs(dn1["pi_ch"] - 0.5) < 1e-10 and abs(dn1["pi_co"] - 0.25) < 1e-10
    # deterministic limits
    detd = det.set_index("scenario")
    assert abs(detd.loc["neutral_k2","pi_total"] - 0.75) < 1e-10
    assert abs(detd.loc["unlinked_biased","pi_total"] - 0.5010943) < 1e-5
    assert abs(detd.loc["multi_site","pi_total"] - 0.5010967) < 1e-5
    assert abs(detd.loc["phase_independent","pi_total"] - 0.5010967) < 1e-5
    # convergence and duration
    assert conv[conv.z_diff.notna()].z_diff.abs().max() <= 3.0
    assert conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max() <= 3.0
    assert dur.z_diff.abs().max() <= 3.0
    assert len(rec) == 6
    # seed audit for primary simulations
    total_streams = 37 * 5 * 128; seen = set()
    A = 0x9e3779b97f4a7c15; mask = (1 << 64) - 1
    for i in range(37):
        for j in range(5):
            base = splitmix64(1000003 * (1000 * i + j + 1) + 17)
            for rr in range(128):
                sd_rep = splitmix64(base ^ ((A * (rr + 1)) & mask))
                seen.add(sd_rep)
    assert len(seen) == total_streams
    out = {
        "all_checks_passed": True,
        "independent_stage2_validation": {"rows": len(inddf), "max_relative_error": max_ind},
        "exact_chain_validation": exdf.to_dict(orient="records"),
        "simulation_validation": met["simulation_validation"],
        "thresholds": met["thresholds"],
        "convergence": {"rows": len(conv), "max_abs_z_total": float(conv[conv.z_diff.notna()].z_diff.abs().max()),
                        "max_abs_z_suppression": float(conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max())},
        "duration": {"rows": len(dur), "max_abs_z": float(dur.z_diff.abs().max())},
        "recombination_sensitivity": {"rows": len(rec), "r_eff_min": float(rec.r_eff.min()),
            "r_eff_max": float(rec.r_eff.max()), "suppression_min": float(rec.suppression_vs_exact_unlinked.min()),
            "suppression_max": float(rec.suppression_vs_exact_unlinked.max())},
        "primary_seed_audit": {"streams": total_streams, "unique": len(seen)},
    }
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    (OUT / "stage4_validation.json").write_text(json.dumps(san(out), indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("exact_chain_validation","simulation_validation","thresholds")}, indent=2))


if __name__ == "__main__":
    main()
