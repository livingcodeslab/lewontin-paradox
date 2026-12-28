#!/usr/bin/env python3
"""Independent checks, exact small chains and assertions for Stage 4."""
from __future__ import annotations
import itertools, json, math, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import mpmath as mp
from scipy.linalg import solve
from scipy.integrate import solve_ivp
import model as m
from simulate import ensure_bin, splitmix64, SC_FLAGS, SCENARIOS, params_for_scenario

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
ALLSC = ["neutral", "neutral_linkage_off", "unlinked_biased", "single_neighbor",
         "multi_site", "phase_independent", "linkage_off"]
LINED = ["single_neighbor", "multi_site", "phase_independent", "linkage_off"]
DELTA_MAX = m.DELTA_MAX_PROB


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
    for s in range(ns): phi[s] = Cs[:s].sum() - Cs[s+1:].sum()
    g = arr.reshape(K) * (1.0 + 2.0 * u * delta * phi[scores])
    g = np.maximum(g, 0.0); g /= g.sum()
    g2 = np.zeros(K); ga = g.reshape(4, NB)
    for mask in range(NB):
        blk = ga[:, mask]
        for b in range(4):
            g2[b * NB + mask] = (1.0 - 4.0 * mu / 3.0) * blk[b] + (mu / 3.0) * blk.sum()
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
    out = np.maximum(out, 0.0)
    return out / out.sum()


def _freq_stats(f, kmax):
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    arr = np.asarray(f, float).reshape(4, NB)
    xb = arr.sum(axis=1); p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Q = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    q = np.array([sum(arr[:, mask].sum() for mask in range(NB) if mask & (1 << j)) for j in range(kmax)])
    Hn = sum(2 * q[j] * (1 - q[j]) for j in range(kmax))
    mism = H + Hn
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    Cs = np.bincount(scores, weights=np.asarray(f, float), minlength=ns)
    absD = sum(Cs[s] * Cs[t] * abs(s - t) for s in range(ns) for t in range(ns))
    D2 = sum(Cs[s] * Cs[t] * (s - t) ** 2 for s in range(ns) for t in range(ns))
    phcov = 0.0
    for j in range(kmax):
        EFy = sum(arr[b, mask] for b in range(2, 4) for mask in range(NB) if mask & (1 << j))
        phcov += EFy - p * q[j]
    if kmax > 0: phcov /= kmax
    EK = EK2 = EFK = 0.0
    for b in range(4):
        for mask in range(NB):
            kk = bin(mask).count('1'); w = arr[b, mask]
            EK += kk * w; EK2 += kk * kk * w
            if b >= 2: EFK += kk * w
    varF = p * (1 - p); varK = EK2 - EK * EK
    phcor = 0.0
    if varF > 1e-14 and varK > 1e-14:
        phcor = max(-1.0, min(1.0, (EFK - p * EK) / math.sqrt(varF * varK)))
    nbrcor = 0.0
    if kmax == 2:
        Eyy = sum(arr[b, 3] for b in range(4))
        varq = q[0] * (1 - q[0]) * q[1] * (1 - q[1])
        if varq > 1e-14:
            nbrcor = max(-1.0, min(1.0, (Eyy - q[0] * q[1]) / math.sqrt(varq)))
    qmean = float(q.mean()) if kmax > 0 else 0.0
    return dict(H=H, Q=Q, T=H + Q, mismatch=mism, absD=absD, D2=D2,
                phase_cov=phcov, phase_corr=phcor, neighbor_corr=nbrcor,
                qn=qmean, pS=p)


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
        out = np.maximum(out, 0.0); out /= out.sum()
        logp = np.log(np.maximum(out, 1e-300))
        P[i, :] = coefs * np.exp(states @ logp)
    A = P.T - np.eye(n); A[-1, :] = 1.0; b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0.0); pi /= pi.sum()
    assert abs(pi.sum() - 1.0) < 1e-9
    stsum = {k: 0.0 for k in ("H","Q","T","mismatch","absD","D2","phase_cov","phase_corr","neighbor_corr","qn","pS")}
    for c, pv in zip(states, pi):
        if pv == 0: continue
        ss = _freq_stats(c / M, kmax)
        for k in stsum: stsum[k] += pv * ss[k]
    return dict(pi=pi, states=states, n=n, **stsum)


def copying_CQ_Q_bound_check(states_counts, pi, M, kmax, u, delta):
    """Evaluate exact copying drift C_Q and check universal bound on states."""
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
        assert CQ >= -4.0 * u * DELTA_MAX * Q - 1e-15
        Qs.append(Q); CQs.append(CQ)
    return float(np.dot(pi, Qs)), float(np.dot(pi, CQs))


def microscopic_pair_drift_bound_check(rng, n_trials=100, n_hap=16):
    """Independent pairwise sum check of |C_Q|<=4*u*deltaMax*Q for random kernels."""
    max_ratio = 0.0
    for _ in range(n_trials):
        # make focal classes and scores for 16 arbitrary haplotypes
        bases = np.repeat(np.arange(4), n_hap // 4)
        scores = bases // 2 + rng.integers(0, 3, size=n_hap)
        p = rng.dirichlet(np.ones(n_hap))
        dmax = rng.uniform(0.0, 0.5)
        u = 10 ** rng.uniform(-7, -4)
        # q(a,b)=1/2+h(a,b) with |h|<=dmax (not assumed antisymmetric here)
        h = rng.uniform(-dmax, dmax, size=(n_hap, n_hap))
        q = 0.5 + h
        # expected haplotype drift from microscopic replacement flux:
        # g_h = u*p_h*(sum_b p_b q(h,b) - sum_a p_a q(a,h))
        A = q @ p; B = q.T @ p
        g = u * p * (A - B)
        # base drift from haplotype drift
        Bd = np.array([g[bases == b].sum() for b in range(4)])
        xb = np.array([p[bases == b].sum() for b in range(4)])
        Q = 2.0 * (xb[0] * xb[1] + xb[2] * xb[3])
        CQ = 2.0 * (Bd[0] * xb[1] + Bd[1] * xb[0] + Bd[2] * xb[3] + Bd[3] * xb[2])
        # bound must hold with dmax (and probability cap)
        assert np.all(np.abs(Bd) <= 2.0 * u * dmax * xb + 1e-14)
        assert abs(CQ) <= 4.0 * u * dmax * Q + 1e-14
        if Q > 1e-12: max_ratio = max(max_ratio, abs(CQ) / (4 * u * dmax * Q))
    return max_ratio


def independent_phase_decomp(f, kmax, u, delta):
    """Separately coded correct phase decomposition using neighbour-count Q_k."""
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    arr = np.asarray(f, float).reshape(4, NB); xb = arr.sum(axis=1)
    qmask = arr.sum(axis=0)
    Qk = np.zeros(kmax + 1)
    for mask in range(NB): Qk[bin(mask).count('1')] += qmask[mask]
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    def phi_of(v):
        C = np.bincount(scores, weights=v, minlength=ns)
        return np.array([C[:s].sum() - C[s+1:].sum() for s in range(ns)])
    phi = phi_of(arr.reshape(K))
    p0 = np.array([xb[b] * qmask[mask] for b in range(4) for mask in range(NB)])
    phi0 = phi_of(p0)
    B = np.zeros(4); Bind = np.zeros(4)
    for b in range(4):
        Fb = 1 if b >= 2 else 0
        B[b] = 2*u*delta*sum(arr[b, mask] * phi[Fb + bin(mask).count('1')] for mask in range(NB))
        Bind[b] = 2*u*delta*xb[b] * sum(Qk[k] * phi0[Fb + k] for k in range(kmax + 1))
    return B, Bind, B - Bind, xb, qmask, Qk, phi, phi0


def independent_generator_operator(f, kmax, mu, u, delta, r):
    """Separately written first-order generator for independent fixed-point check."""
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    arr = np.asarray(f, float).reshape(4, NB); out = np.zeros((4, NB))
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    Cs = np.bincount(scores, weights=arr.reshape(K), minlength=ns)
    phi = np.array([Cs[:s].sum() - Cs[s+1:].sum() for s in range(ns)])
    out += (2*u*delta*arr.reshape(K)*phi[scores]).reshape(4, NB)
    for mask in range(NB):
        col = arr[:, mask].sum()
        out[:, mask] += mu * (col/3.0 - 4.0*arr[:, mask]/3.0)
    for b in range(4):
        for mask in range(NB):
            for j in range(kmax):
                out[b, mask] += (2*mu/3.0)*(arr[b, mask ^ (1 << j)] - arr[b, mask])
    if r > 0 and kmax == 1:
        xb = arr.sum(1); q1 = arr[:, 1].sum()
        for b in range(4):
            for mask in range(2):
                prod = xb[b]*(q1 if mask else 1-q1)
                out[b, mask] += r*(prod - arr[b, mask])
    elif r > 0 and kmax == 2:
        xb = arr.sum(1); q1 = arr[:, 1].sum() + arr[:, 3].sum(); q2 = arr[:, 2].sum() + arr[:, 3].sum()
        for b in range(4):
            for y2 in range(2):
                joint = arr[b, y2 << 1] + arr[b, 1 | (y2 << 1)]
                for y1 in range(2): out[b, y1 | (y2 << 1)] += r*(q1 if y1 else 1-q1)*joint
            for y1 in range(2):
                joint = arr[b, y1] + arr[b, y1 | 2]
                for y2 in range(2): out[b, y1 | (y2 << 1)] += r*(q2 if y2 else 1-q2)*joint
            for y1 in range(2):
                for y2 in range(2): out[b, y1 | (y2 << 1)] -= 2*r*arr[b, y1 | (y2 << 1)]
    return out.reshape(K)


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
    mpdf = pd.read_csv(OUT / "stage4_mismatch_phase.tsv", sep="\t")
    raw = pd.read_csv(OUT / "stage4_simulation_replicates.tsv", sep="\t")
    met = json.loads((OUT / "stage4_metrics.json").read_text())
    assert len(sim) == 37 * len(ALLSC) and len(pred) == 37 * len(ALLSC)
    assert len(budget) == 37 * len(LINED) and len(th) == 37 and len(sd) == 21
    assert len(raw) == 37 * len(ALLSC) * 128
    assert len(conv) == 5 * len(ALLSC), len(conv)
    assert len(rec) == 6
    for s in ALLSC:
        sub = pred[pred.scenario == s].sort_values("Nc")
        assert len(sub) == 37 and np.allclose(sub.Nc, NCS, rtol=1e-9)
    assert np.allclose(raw.groupby(["scenario", "Nc"]).size().to_numpy(), 128)

    # prediction consistency and joint bootstrap bands
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-10, atol=1e-15)
    for c in ("pi_ch","pi_co","pi_total","beta_pi_ch","beta_pi_co","beta_pi_total"):
        assert (pred[c+"_lo"] <= pred[c] + 1e-12).all()
        assert (pred[c] <= pred[c+"_hi"] + 1e-12).all()
    assert (pred.pi_ch >= 0).all() and (pred.pi_co >= 0).all() and (pred.pi_total > 0).all()
    sh = pred.pi_ch / pred.pi_total; sco = pred.pi_co / pred.pi_total
    assert (sh * pred.beta_pi_ch + sco * pred.beta_pi_co - pred.beta_pi_total).abs().max() <= 1e-8
    # neutral and unlinked exact recovery
    for sc, kind in (("neutral","neutral"),("neutral_linkage_off","neutral"),("unlinked_biased","direct")):
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            p, e = m.stage2_baseline(kind, float(rr.Nc))
            assert abs(rr.pi_ch - p["pi_ch"]) < 1e-12
            assert abs(rr.pi_co - p["pi_co"]) < 1e-12
            assert abs(rr.pi_total - p["pi_total"]) < 1e-12
            assert abs(rr.beta_pi_total - e["beta_pi_total"]) < 1e-10

    # raw simulation validation vs exact Stage2
    assert val.relative_diff.abs().max() <= 0.10
    assert val.z.abs().max() <= 8.0
    # neutral symmetry checks (correct finite-pop waiting-time averaging)
    for sc in ("neutral", "neutral_linkage_off"):
        sub = pred[pred.scenario == sc]
        assert sub.mean_pS.abs().max() < 1.0
        assert (sub.mean_pS - 0.5).abs().max() < 0.04
        assert (sub.mean_qn - 0.5).abs().max() < 0.04
    # phase correlation bounded and projection zero
    assert mpdf.mean_phase_corr.abs().max() <= 1.0 + 1e-12
    assert mpdf.mean_neighbor_corr.abs().max() <= 1.0 + 1e-12
    ph = pred[pred.scenario == "phase_independent"]
    assert ph.mean_phase_cov.abs().max() < 1e-12
    assert ph.mean_phase_corr.abs().max() < 1e-5
    assert ph.mean_neighbor_corr.abs().max() < 1e-5
    # linkage-off retained-neighbour finite-population control
    lo = pred[pred.scenario == "linkage_off"]
    assert np.allclose(lo.r_eff, 0.5) and np.allclose(lo.r_sim, 0.5)
    assert (lo.r_mode == "max_physical_0.5_compressed_M").all()
    assert (lo.M_sim <= lo.M_actual).all()
    assert SC_FLAGS["linkage_off"][0] == 2 and SC_FLAGS["linkage_off"][1] == 0
    assert (lo.mismatch_density > pred[pred.scenario == "unlinked_biased"].set_index("Nc").loc[lo.Nc].mismatch_density.to_numpy() - 1e-12).mean() > 0.8
    # Phase-independent is not a linkage-off limit; label in metrics
    assert "not a linkage-off limit" in met["model"]["phase_independent_control"]

    # independent Stage2 quadrature check on neutral and unlinked model rows
    ind_rows = []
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

    # Exact small-population Markov chains incl. retained-neighbour linkage-off r=0.5
    binp = ensure_bin()
    exact_cases = [
        ("multi_site", 2, 2, .05, .10, m.DELTA, .10, 8101, 16000, 2500),
        ("multi_site", 2, 3, .05, .10, m.DELTA, .10, 8102, 12000, 2500),
        ("single_neighbor", 1, 4, .05, .10, m.DELTA, .10, 8103, 20000, 2500),
        ("linkage_off", 2, 2, .05, .10, m.DELTA, .50, 8104, 20000, 2500),
        ("neutral_linkage_off", 2, 2, .05, .10, 0.0, .50, 8105, 20000, 2500),
    ]
    exrows = []
    exact_chains = {}
    for sc, kmax, M, mu_t, u_t, delta_t, r_t, seed, R, Tgen in exact_cases:
        ch = exact_chain(kmax, M, mu_t, u_t, delta_t, r_t)
        exact_chains[(sc, M)] = ch
        cmd = [str(binp), str(kmax), "0", str(M), repr(mu_t), repr(u_t), repr(delta_t), repr(r_t),
               str(R), repr(Tgen), str(seed), "0.2", "0"]
        out = subprocess.check_output(cmd, text=True).strip().splitlines()[0].split()
        vals = [float(x) for x in out]
        st, sh, sq, seT, seH, seQ = vals[0], vals[1], vals[2], vals[11], vals[12], vals[13]
        zT = (st - ch["T"]) / seT; zH = (sh - ch["H"]) / seH; zQ = (sq - ch["Q"]) / seQ
        # phase/observable metrics (C++ order: mismatch=3, phase_corr=7, neighbor_corr=8, qn=9, pS=10)
        zMism = (vals[3] - ch["mismatch"]) / vals[14]
        zPS = (vals[10] - ch["pS"]) / vals[21]
        zPh = (vals[7] - ch["phase_corr"]) / vals[18] if vals[18] > 0 else 0.0
        exrows.append(dict(scenario=sc, M=M, mu=mu_t, u=u_t, delta=delta_t, r=r_t,
            exact_total=ch["T"], sim_total=st, se_total=seT, z_total=zT,
            exact_H=ch["H"], sim_H=sh, se_H=seH, z_H=zH,
            exact_Q=ch["Q"], sim_Q=sq, se_Q=seQ, z_Q=zQ,
            exact_mismatch=ch["mismatch"], sim_mismatch=vals[3], z_mismatch=zMism,
            exact_pS=ch["pS"], sim_pS=vals[10], z_pS=zPS,
            exact_phase_corr=ch["phase_corr"], sim_phase_corr=vals[7], z_phase_corr=zPh,
            n_states=ch["n"]))
        assert abs(zT) <= 4.5 and abs(zH) <= 4.5 and abs(zQ) <= 4.5
        assert abs(zMism) <= 4.5 and abs(zPS) <= 4.5
        Q_ex, CQ_ex = copying_CQ_Q_bound_check(ch["states"], ch["pi"], M, kmax, u_t, delta_t)
        assert CQ_ex >= -4.0 * u_t * delta_t * Q_ex - 1e-12
        exrows[-1].update(dict(Q_exact_check=Q_ex, CQ_exact_check=CQ_ex,
                               CQ_bound_margin=CQ_ex + 4.0 * u_t * delta_t * Q_ex))
    exdf = pd.DataFrame(exrows)
    exdf.to_csv(OUT / "stage4_exact_chain_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert exdf.z_total.abs().max() <= 4.5

    # microscopic pairwise copying-drift bound independent check
    rng = np.random.default_rng(7)
    max_pair_ratio = microscopic_pair_drift_bound_check(rng)

    # phase decomposition: compare model implementation with independent Q_k
    # implementation, check identity B=B_ind+B_assoc, sum B=0; no sign claim.
    decomp_rows = []
    max_res = 0.0; max_sumB = 0.0; max_bassoc = 0.0
    for _ in range(200):
        f = rng.dirichlet(np.ones(16))
        pdm = m.phase_decomposition(f, 2)
        B, Bind, Bassoc, xb, qmask, Qk, phi, phi0 = independent_phase_decomp(f, 2, m.U, m.DELTA)
        assert np.allclose(pdm["B"], B, atol=1e-14)
        assert np.allclose(pdm["B_ind"], Bind, atol=1e-14)
        assert np.allclose(pdm["B_assoc"], Bassoc, atol=1e-14)
        assert np.allclose(pdm["Qk"], Qk, atol=1e-14)
        max_res = max(max_res, float(np.max(np.abs(B - (Bind + Bassoc)))))
        max_sumB = max(max_sumB, abs(float(B.sum())))
        max_bassoc = max(max_bassoc, float(np.max(np.abs(Bassoc))))
    decomp_rows.append(dict(case="random_16state_200", n_distributions=200,
        max_abs_identity_residual=max_res, max_abs_sum_B=max_sumB,
        max_abs_B_assoc=max_bassoc, note="neighbour-count Q_k baseline; phi0 from phase-independent p0; no sign claim for B_assoc"))
    # phase decomposition on all exact stationary states (pointwise identity)
    exres = 0.0; exsum = 0.0
    for c in exdf.itertuples():
        kmax = int(SC_FLAGS[c.scenario][0]); M = int(c.M)
        ch = exact_chains[(c.scenario, M)]
        for cc, pv in zip(ch["states"], ch["pi"]):
            if pv == 0: continue
            pdm = m.phase_decomposition(np.asarray(cc, float) / M, kmax, c.u, c.delta)
            exres = max(exres, abs(pdm["identity_residual"])); exsum = max(exsum, abs(pdm["sum_B"]))
    decomp_rows.append(dict(case="exact_small_chains_all_states", n_distributions=int(sum(exdf.n_states)),
        max_abs_identity_residual=exres, max_abs_sum_B=exsum,
        max_abs_B_assoc=float("nan"), note="pointwise identity on all exact stationary states"))
    # deterministic fixed-point decomposition table
    detdep = []
    for label, kmax, proj, delta in (("neutral_k2",2,0,0.0), ("unlinked_biased",0,0,m.DELTA),
                                     ("single_neighbor",1,0,m.DELTA), ("multi_site",2,0,m.DELTA),
                                     ("phase_independent",2,1,m.DELTA)):
        rr = m.deterministic_generator_fixed_point(kmax, delta=delta, phase_project=bool(proj))
        pdm = m.phase_decomposition(rr["freqs"], kmax)
        for b, nm in enumerate(["A","T","G","C"]):
            detdep.append(dict(scenario=label, base=nm, B=float(pdm["B"][b]),
                B_ind=float(pdm["B_ind"][b]), B_assoc=float(pdm["B_assoc"][b]),
                identity_residual=float(pdm["identity_residual"]), sum_B=float(pdm["sum_B"])))
    pd.DataFrame(decomp_rows).to_csv(OUT / "stage4_phase_decomposition_validation.tsv", sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(detdep).to_csv(OUT / "stage4_phase_decomposition_deterministic.tsv", sep="\t", index=False, float_format="%.12g")
    assert max_res < 1e-13 and max_sumB < 1e-12 and exres < 1e-12

    # Universal bound on all predictions
    for _, rr in pred.iterrows():
        M = 0.2 * float(rr.Nc)
        assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, DELTA_MAX) - 1e-15
        if rr.scenario not in ("neutral", "neutral_linkage_off"):
            assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, m.DELTA) - 1e-12

    # Phase-independent factor checks
    assert abs(m.phase_factor(0, .3) - 1.0) < 1e-15
    assert abs(m.phase_factor(2, .4) - (1.0 - .4 + .4*.4/2.0)) < 1e-15
    for k in range(1, 10):
        assert abs(m.phase_factor(k, 1.0) - m.phase_factor_all_mismatch(k)) < 1e-12
    assert sd.phase_factor_H1.is_monotonic_decreasing
    assert sd.phase_factor_H1.iloc[-1] < 0.22

    # Universal bound on random states and exact sign-rule C_Q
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
        B = g.reshape(4, 4).sum(1); partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        CQ = 2 * float(np.dot(B, partner))
        assert CQ >= -4 * m.U * m.DELTA * Qrand - 1e-14
        assert CQ >= -4 * m.U * DELTA_MAX * Qrand - 1e-14

    # Benchmark-level vs conditional anchor-profile threshold assertions
    assert th.benchmark_level_bound_compatible.all()
    assert (~th.anchor_profile_bound_compatible).any()
    # benchmark-only level bound is weak/non-binding
    assert abs(th.benchmark_level_required_u_delta.max() - 4.364e-8) < 2e-10
    assert th.benchmark_level_required_u_fixed_max_delta.max() < m.U * 0.02
    assert th.benchmark_level_required_delta_fixed_u.max() < m.DELTA
    # conditional auxiliary anchor-profile thresholds (explicitly non-universal)
    a1 = th.loc[np.isclose(th.Nc, 1e6)]
    assert abs(a1.anchor_required_delta_fixed_u.iloc[0] - 3.18140362) < 1e-6
    assert abs(a1.anchor_required_u_fixed_max_delta.iloc[0] - 5.0075293e-5) < 1e-10
    assert abs(a1.anchor_required_u_fixed_max_delta_over_calibrated.iloc[0] - 6.36280725) < 1e-5
    assert th.anchor_required_u_delta.max() > 0.0
    assert abs(th.anchor_required_delta_fixed_u.max() - 3.2557332) < 1e-5
    assert abs(th.anchor_required_u_fixed_max_delta_over_calibrated.max() - 6.5114664) < 1e-5
    assert (~th.loc[th.anchor_required_delta_fixed_u > 0, "anchor_required_delta_within_max_bias"]).all()
    assert "NOT benchmark-only" in met["threshold_scope"]

    # Suppression budget assertions
    assert budget.simultaneous_linked.sum() == 0
    for sc in LINED:
        b = budget[budget.scenario == sc].sort_values("Nc")
        assert b.level_ok_linked.sum() > 0 and b.elasticity_ok_linked.sum() > 0
        assert b.simultaneous_linked.sum() == 0
        assert b.beta_relation_residual.abs().max() <= 3e-4
        assert b.suppression_total_hi.max() < 0.10
        assert (b.anchor_profile_suppression - b.suppression_total).abs().max() > 0.9
    # site density bound independent of k/phase
    assert all(sd.q_bound_independent_of_k)
    # elasticity FD unit check and stored check
    dln = float(np.diff(np.log(NCS))[0])
    for sc in ALLSC:
        sub = el[(el.scenario == sc) & (el.component == "pi_total")].sort_values("Nc")
        assert sub.iloc[2:-2].abs_diff_fd.max() <= 0.05
    # single-neighbor/neutral recovery as delta=0 deterministic generator limit
    dn1 = m.deterministic_generator_fixed_point(1, delta=0.0)
    assert abs(dn1["pi_ch"] - 0.5) < 1e-10 and abs(dn1["pi_co"] - 0.25) < 1e-10
    # deterministic generator limits with nonzero default recombination
    detd = det.set_index("scenario")
    assert (det.residual < 1e-18).all() and (det.min_prob > 0).all()
    assert np.allclose(det.r_used, m.r_effective(1.0))
    assert abs(detd.loc["neutral_k2","pi_total"] - 0.75) < 1e-10
    assert abs(detd.loc["unlinked_biased","pi_total"] - 0.50109423392968) < 1e-10
    assert abs(detd.loc["single_neighbor","pi_total"] - 0.50109542897600) < 1e-9
    assert abs(detd.loc["multi_site","pi_total"] - 0.50109662434748) < 1e-10
    assert abs(detd.loc["phase_independent","pi_total"] - 0.50109663122452) < 1e-9
    # independent generator root (separately coded operator, least_squares)
    rr_det = m.deterministic_generator_fixed_point(2, delta=m.DELTA, phase_project=False)
    f_ind = rr_det["freqs"]
    ind_resid = float(np.max(np.abs(independent_generator_operator(f_ind, 2, m.MU, m.U, m.DELTA, m.r_effective(1.0)))))
    assert ind_resid < 1e-18
    # independent fixed point via time integration of separately coded generator
    r0 = m.r_effective(1.0)
    def rhs_ode(t, y):
        ff = np.concatenate([y, [1.0 - np.sum(y)]])
        return 1e6 * independent_generator_operator(ff, 2, m.MU, m.U, m.DELTA, r0)[:-1]
    solode = solve_ivp(rhs_ode, [0.0, 1e3], np.ones(15) / 16.0, method="BDF",
                       rtol=1e-10, atol=1e-14)
    assert solode.success
    f_ode = np.concatenate([solode.y[:, -1], [1.0 - np.sum(solode.y[:, -1])]])
    arr_ode = f_ode.reshape(4, 4); xb_ode = arr_ode.sum(1); p_ode = xb_ode[2] + xb_ode[3]
    T_ode = 2*p_ode*(1-p_ode) + 2*(xb_ode[0]*xb_ode[1] + xb_ode[2]*xb_ode[3])
    ode_resid = float(np.max(np.abs(independent_generator_operator(f_ode, 2, m.MU, m.U, m.DELTA, r0))))
    assert ode_resid < 1e-18
    assert abs(T_ode - detd.loc["multi_site","pi_total"]) < 1e-10

    # convergence and duration
    assert conv[conv.z_diff.notna()].z_diff.abs().max() <= 4.0
    assert conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max() <= 4.0
    assert dur.z_diff.abs().max() <= 4.0
    assert len(rec) == 6
    # seed audit for primary simulations
    total_streams = 37 * len(ALLSC) * 128; seen = set()
    A = 0x9e3779b97f4a7c15; mask = (1 << 64) - 1
    for i in range(37):
        for j in range(len(ALLSC)):
            base = splitmix64(1000003 * (1000 * i + j + 1) + 17)
            for rr in range(128):
                sd_rep = splitmix64(base ^ ((A * (rr + 1)) & mask))
                seen.add(sd_rep)
    assert len(seen) == total_streams
    out = {
        "all_checks_passed": True,
        "independent_stage2_validation": {"rows": len(inddf), "max_relative_error": max_ind},
        "exact_chain_validation": exdf.to_dict(orient="records"),
        "microscopic_pair_drift_bound": {"max_|CQ|/(4*u*deltaMax*Q)": float(max_pair_ratio)},
        "phase_decomposition": {"random_max_identity_residual": max_res,
            "exact_states_max_identity_residual": exres,
            "note": "B_ind uses neighbour-count distribution Q_k and phase-dependent baseline phi0; B_assoc has no universal sign"},
        "simulation_validation": met["simulation_validation"],
        "thresholds": met["thresholds"],
        "convergence": {"rows": len(conv), "max_abs_z_total": float(conv[conv.z_diff.notna()].z_diff.abs().max()),
                        "max_abs_z_suppression": float(conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max())},
        "duration": {"rows": len(dur), "max_abs_z": float(dur.z_diff.abs().max())},
        "recombination_sensitivity": {"rows": len(rec), "r_eff_min": float(rec.r_eff.min()),
            "r_eff_max": float(rec.r_eff.max()), "suppression_min": float(rec.suppression_vs_exact_unlinked.min()),
            "suppression_max": float(rec.suppression_vs_exact_unlinked.max())},
        "primary_seed_audit": {"streams": total_streams, "unique": len(seen)},
        "bootstrap": {"draws": 256,
                      "joint_HQ_resample_and_total_elasticity": True},
        "independent_generator_ode": {"method": "solve_ivp_BDF_from_uniform", "T": float(T_ode),
            "residual": ode_resid, "matches_deterministic_multi_within_1e-10": True},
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
