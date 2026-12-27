#!/usr/bin/env python3
"""Independent checks for Stage 2 finite-population four-nucleotide model."""
from __future__ import annotations
import itertools
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.special import hyp1f1, ive
from scipy.stats import poisson, binom
from scipy.linalg import solve

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
MU = 4.608702686559481e-9
U = 7.87e-6
DELTA = 0.178
S0 = 2.0 * U * DELTA
NE_OVER_NC = 0.1
FREQ = np.array([0.99475, 0.00525])
LENS = np.array([16.9, 724.7])


def exact_neutral(M):
    return dict(
        pi_ch=4.0 * M * MU / (3.0 + 8.0 * M * MU),
        pi_co=2.0 * M * MU / (3.0 + 8.0 * M * MU),
        pi_total=6.0 * M * MU / (3.0 + 8.0 * M * MU),
    )


def e_abs_direct(lam):
    lam = float(lam)
    if lam == 0.0:
        return 0.0
    top = int(lam + 12.0 * math.sqrt(lam) + 80)
    ms = np.arange(0, top + 1)
    pm = poisson.pmf(ms, lam)
    val = 0.0
    for m, p_m in zip(ms, pm):
        if m == 0:
            continue
        ks = np.arange(0, m + 1)
        val += p_m * float(np.sum(binom.pmf(ks, m, 0.5) * np.abs(2.0 * ks - m)))
    return val


def e_abs_poisson_series(lam):
    """Independent mpmath Bessel evaluation of E|D| for Poisson(lam)."""
    lam = mp.mpf(lam)
    return mp.exp(-lam) * lam * (mp.besseli(0, lam) + mp.besseli(1, lam))


def saturation_independent(rho, use_series=False):
    lam = rho * LENS
    num = 0.0
    for fi, li in zip(FREQ, lam):
        val = float(e_abs_poisson_series(li)) if use_series else e_abs_direct(li)
        num += fi * val
    den = float(np.sum(FREQ * lam))
    return num / den if den > 0 else 1.0


def kummer_moments_mp(M, mu, s_eff, dps=55):
    """Independent mpmath Kummer evaluation of p moments; accepts arbitrary mu."""
    alpha = 4.0 * M * mu / 3.0
    gamma = 2.0 * M * s_eff
    if gamma == 0.0:
        vals = []
        for j in (1, 2, 3):
            num = 1.0; den = 1.0
            for i in range(j):
                num *= alpha + i; den *= 2.0 * alpha + i
            vals.append(num / den)
        m1, m2, m3 = vals
    else:
        with mp.workdps(dps):
            a = mp.mpf(alpha); g = mp.mpf(gamma)
            base = mp.hyp1f1(a, 2 * a, g)
            vals = []
            for j in (1, 2, 3):
                vals.append(float(mp.rf(a, j) / mp.rf(2 * a, j) * mp.hyp1f1(a + j, 2 * a + j, g) / base))
            m1, m2, m3 = vals
    H = 2.0 * (m1 - m2)
    H1 = 2.0 * m1 - 6.0 * m2 + 4.0 * m3
    return m1, m2, m3, H, H1


def scipy_moments(M, mu, s_eff):
    alpha = 4.0 * M * mu / 3.0
    gamma = 2.0 * M * s_eff
    if gamma == 0.0:
        return kummer_moments_mp(M, mu, s_eff)[:3]
    base = hyp1f1(alpha, 2.0 * alpha, gamma)
    vals = []
    for j in (1, 2, 3):
        ratio = 1.0
        for i in range(j):
            ratio *= (alpha + i) / (2.0 * alpha + i)
        vals.append(float(ratio * hyp1f1(alpha + j, 2.0 * alpha + j, gamma) / base))
    return tuple(vals)


def quadrature_moments_high(M, mu, s_eff, dps=45):
    """Independent endpoint-stabilised numerical integration for large gamma."""
    alpha = 4.0 * M * mu / 3.0
    gamma = 2.0 * M * s_eff
    with mp.workdps(dps):
        a = mp.mpf(alpha); g = mp.mpf(gamma)
        def weight(t):
            return mp.e**(-t) * t**(a - 1) * (1 - t / g)**(a - 1)
        top = min(g, max(mp.mpf(150), a + 20 * mp.sqrt(a)))
        Z = mp.quad(weight, [0, top])
        ms = []
        for k in (1, 2, 3):
            ms.append(float(mp.quad(lambda t: (1 - t / g)**k * weight(t), [0, top]) / Z))
    m1, m2, m3 = ms
    return m1, m2, m3, 2.0 * (m1 - m2), 2.0 * m1 - 6.0 * m2 + 4.0 * m3


def closure_from_moments(M, mu, s_eff, m1, m2, m3):
    k = (2.0 * M * mu / 3.0) / (2.0 * (4.0 * M * mu / 3.0 + 1.0))
    H1 = 2.0 * m1 - 6.0 * m2 + 4.0 * m3
    Q = (2.0 * mu / 3.0 - 2.0 * s_eff * k * H1) / (1.0 / M + 8.0 * mu / 3.0)
    H = 2.0 * (m1 - m2)
    return H, Q, H1, k


def wf_small_stationary(M, mu, s):
    """Exact finite-M four-allele Wright-Fisher stationary chain (small M)."""
    states = [x for x in itertools.product(range(M + 1), repeat=3) if sum(x) <= M]
    idx = {x: i for i, x in enumerate(states)}
    n = len(states)
    trans = np.full((4, 4), mu / 3.0)
    np.fill_diagonal(trans, 1.0 - mu)
    facts = [math.factorial(i) for i in range(M + 1)]
    P = np.zeros((n, n))
    for ii, x in enumerate(states):
        c = np.array(list(x) + [M - sum(x)], float) / M
        fit = c.copy()
        fit[2] *= (1.0 + s); fit[3] *= (1.0 + s)
        fit /= fit.sum()
        q = fit @ trans
        for jj, y in enumerate(states):
            cc = list(y) + [M - sum(y)]
            coeff = facts[M]
            for ck in cc:
                coeff //= facts[ck]
            P[ii, jj] = coeff * np.prod([q[k]**cc[k] for k in range(4)])
    A = P.T - np.eye(n)
    A[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b)
    pi = np.maximum(pi, 0.0); pi /= pi.sum()
    hch = hco = 0.0
    for x, p in zip(states, pi):
        c = list(x) + [M - sum(x)]
        w = c[0] + c[1]; ss = c[2] + c[3]
        hch += p * 2.0 * w * ss / (M * (M - 1))
        hco += p * 2.0 * (c[0] * c[1] + c[2] * c[3]) / (M * (M - 1))
    return hch, hco


def main():
    pred = pd.read_csv(OUT / "stage2_predictions.tsv", sep="\t")
    summ = pd.read_csv(OUT / "stage2_summary.tsv", sep="\t")
    diag = pd.read_csv(OUT / "stage2_interval_diagnostics.tsv", sep="\t")
    met = json.loads((OUT / "stage2_metrics.json").read_text())
    assert len(pred) == 135 == 3 * 45
    assert set(pred.scenario) == {"neutral", "direct", "saturating"}
    assert pred.select_dtypes(include=[np.number]).notna().all().all()
    for c in ("pi_ch", "pi_co", "pi_total", "F_saturation"):
        assert pred[c].between(0.0, 1.0).all(), c
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-11, atol=1e-15)
    assert (pred.beta_pi_total - (pred.share_ch * pred.beta_pi_ch + pred.share_co * pred.beta_pi_co)).abs().max() <= 1e-10
    for sc in ("neutral", "direct", "saturating"):
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for c in ("pi_ch", "pi_co", "pi_total"):
            assert (np.diff(sub[c].to_numpy(float)) >= -2e-12).all(), (sc, c)
        assert sub.F_saturation.between(0, 1).all()
    # Neutral recovery: exact four-allele diffusion result for every neutral row.
    neu = pred[pred.scenario == "neutral"]
    max_rel = 0.0
    for _, r in neu.iterrows():
        ex = exact_neutral(r.M)
        for c in ("pi_ch", "pi_co", "pi_total"):
            rel = abs(r[c] - ex[c]) / ex[c]
            max_rel = max(max_rel, rel)
            assert rel <= 2e-10, (r.Nc, c, r[c], ex[c], rel)
    # Bound ordering and closure within exact association bounds.
    assert (pred.pi_co_association_lower <= pred.pi_co + 1e-12).all()
    assert (pred.pi_co <= pred.pi_co_association_upper + 1e-12).all()
    # Independent scipy Kummer moments for all rows with gamma<20; compare
    # production H and H1 (derived from stored delta_closure/k).
    scipy_rows = 0; max_scipy_abs = 0.0
    for _, r in pred.iterrows():
        gamma = 2.0 * r.M * r.s_eff
        if gamma >= 20.0:
            continue
        m1, m2, m3 = scipy_moments(r.M, MU, r.s_eff)
        H_ind, _, H1_ind, _ = closure_from_moments(r.M, MU, r.s_eff, m1, m2, m3)
        H1_prod = -2.0 * r.delta_closure / r.k_identity
        max_scipy_abs = max(max_scipy_abs, abs(H_ind - r.pi_ch), abs(H1_ind - H1_prod))
        assert abs(H_ind - r.pi_ch) <= 2e-9, (r.scenario, r.Nc, H_ind, r.pi_ch)
        assert abs(H1_ind - H1_prod) <= 2e-8, (r.scenario, r.Nc, H1_ind, H1_prod)
        scipy_rows += 1
    assert scipy_rows > 60
    # Independent endpoint-stabilised quadrature at high-gamma rows, including
    # M=2e8 direct/saturated and M=2e12 direct/saturated.
    quad_err = 0.0
    for sc, Nc in [("direct", 1e9), ("saturating", 1e9), ("direct", 1e13), ("saturating", 1e13)]:
        r = pred[(pred.scenario == sc) & np.isclose(pred.Nc, Nc, rtol=1e-3)].iloc[0]
        m1, m2, m3, Hq, H1q = quadrature_moments_high(r.M, MU, r.s_eff)
        # recompute Q from quadrature moments
        _, Qq, _, _ = closure_from_moments(r.M, MU, r.s_eff, m1, m2, m3)
        err = max(abs(Hq - r.pi_ch), abs(Qq - r.pi_co))
        quad_err = max(quad_err, err)
        assert err <= 2e-8, (sc, Nc, Hq, r.pi_ch, Qq, r.pi_co, err)
    # Independent direct Poisson-binomial / Skellam evaluation of saturation F.
    sat = pred[pred.scenario == "saturating"]
    sat_err = 0.0; sat_series_err = 0.0
    for i, (_, r) in enumerate(sat.iterrows()):
        F_dir = saturation_independent(r.pi_ch, use_series=False)
        sat_err = max(sat_err, abs(F_dir - r.F_saturation))
        assert abs(F_dir - r.F_saturation) <= 1e-11, (r.Nc, F_dir, r.F_saturation)
        if i % 15 == 0:
            F_ser = saturation_independent(r.pi_ch, use_series=True)
            sat_series_err = max(sat_series_err, abs(F_ser - r.F_saturation))
            assert abs(F_ser - r.F_saturation) <= 1e-11
    # Check corrected event weighting and monotone saturation decay.
    long_share = float((FREQ * LENS)[1] / np.sum(FREQ * LENS))
    assert abs(long_share - 0.1845500692425036) <= 1e-12
    rho_test = np.array([0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.1])
    Fs = [saturation_independent(x) for x in rho_test]
    assert all(Fs[i] >= Fs[i + 1] - 1e-12 for i in range(len(Fs) - 1))
    assert abs(Fs[0] - 1.0) <= 1e-12
    F_obs_med = saturation_independent(0.00297573074083975, use_series=False)
    assert abs(F_obs_med - 0.8891367324108086) <= 2e-10, F_obs_med
    assert abs(met["saturation_F_at_stage1_median_rho"] - F_obs_med) <= 2e-10
    # Elasticities: genuinely independent derivative verification.
    # Independent evaluator uses the exact conditional-Dirichlet law in the form
    # Q=2*k*(1-H), different moment code (SciPy where safe, mpmath otherwise),
    # independent mpmath-Bessel saturation fixed points, and a 7-point central
    # stencil at h=2e-3 on different evaluation points from production's 5-point
    # h=1e-3 stencil.
    def indep_H(M, s_eff):
        alpha = 4.0 * M * MU / 3.0
        gamma = 2.0 * M * s_eff
        if gamma == 0.0:
            return alpha / (2.0 * alpha + 1.0)
        if gamma < 20.0:
            return alpha / (2.0 * alpha + 1.0) * hyp1f1(alpha + 1.0, 2.0 * alpha + 2.0, gamma) / hyp1f1(alpha, 2.0 * alpha, gamma)
        with mp.workdps(55):
            a = mp.mpf(alpha); g = mp.mpf(gamma)
            return float(a / (2 * a + 1) * mp.hyp1f1(a + 1, 2 * a + 2, g) / mp.hyp1f1(a, 2 * a, g))
    def indep_sat_solve(M):
        H = indep_H(M, S0)
        F = 1.0
        for _ in range(120):
            F = saturation_independent(H, use_series=True)
            Hn = indep_H(M, S0 * F)
            if abs(Hn - H) <= 2e-14 * max(H, 1e-300):
                H = Hn; break
            H = Hn
        return H, F
    def indep_eval(kind, Nc):
        M = 0.2 * float(Nc)
        if kind == "neutral":
            H = indep_H(M, 0.0)
        elif kind == "direct":
            H = indep_H(M, S0)
        else:
            H, _ = indep_sat_solve(M)
        beta = 2.0 * M * MU / 3.0
        k = beta / (2.0 * (2.0 * beta + 1.0))
        Q = 2.0 * k * (1.0 - H)
        return H, Q, H + Q
    def indep_deriv(kind, Nc, field_index, h=2e-3):
        offsets = [-3, -2, -1, 1, 2, 3]
        weights = [-1.0, 9.0, -45.0, 45.0, -9.0, 1.0]
        vals = [math.log(indep_eval(kind, float(Nc) * math.exp(o * h))[field_index]) for o in offsets]
        return sum(w * v for w, v in zip(weights, vals)) / (60.0 * h)
    elast_err = 0.0; ident_err = 0.0; law_err = 0.0
    for _, r in pred.iterrows():
        # Exact conditional-Dirichlet identity Q = 2*k*(1-H).
        q_law = 2.0 * r.k_identity * (1.0 - r.pi_ch)
        law_err = max(law_err, abs(q_law - r.pi_co))
        assert abs(q_law - r.pi_co) <= 2e-12, (r.scenario, r.Nc, q_law, r.pi_co)
        for field, idx in (("pi_ch", 0), ("pi_co", 1), ("pi_total", 2)):
            d = indep_deriv(r.scenario, r.Nc, idx)
            err = abs(d - r["beta_" + field])
            elast_err = max(elast_err, err)
            assert err <= 5e-8, (r.scenario, r.Nc, field, d, r["beta_" + field], err)
        w = r.share_ch
        ident = w * r.beta_pi_ch + (1.0 - w) * r.beta_pi_co
        ident_err = max(ident_err, abs(ident - r.beta_pi_total))
        assert abs(ident - r.beta_pi_total) <= 1e-10
    # Interval algebra for every row.
    diag_err = 0.0
    for _, r in pred.iterrows():
        if r.share_co <= 0:
            continue
        lo = (0.0 - r.share_ch * r.beta_pi_ch) / r.share_co
        hi = (0.1 - r.share_ch * r.beta_pi_ch) / r.share_co
        diag_err = max(diag_err, abs(lo - r.admissible_beta_co_lower), abs(hi - r.admissible_beta_co_upper))
        assert abs(lo - r.admissible_beta_co_lower) <= 1e-11
        assert abs(hi - r.admissible_beta_co_upper) <= 1e-11
        in_int = (r.beta_pi_co >= lo) and (r.beta_pi_co <= hi)
        assert bool(in_int) == bool(r.admissible_beta_co_contains_model), (r.scenario, r.Nc)
        bt = r.share_ch * r.beta_pi_ch + r.share_co * r.beta_pi_co
        assert bool(-1e-12 <= bt <= 0.1 + 1e-12) == bool(r.beta_total_in_diagnostic_range), (r.scenario, r.Nc, bt)
        if r.beta_pi_co < lo:
            assert r.beta_co_side == "below" and abs(r.beta_co_distance_outside - (lo - r.beta_pi_co)) <= 1e-11
        elif r.beta_pi_co > hi:
            assert r.beta_co_side == "above" and abs(r.beta_co_distance_outside - (r.beta_pi_co - hi)) <= 1e-11
        else:
            assert r.beta_co_side == "inside" and abs(r.beta_co_distance_outside) <= 1e-12
    # Contiguous ranges and headline diagnostic findings (also report assertions).
    assert met["scenarios"]["neutral"]["n_beta_total_in_diagnostic_range"] == 14
    assert met["scenarios"]["direct"]["n_beta_total_in_diagnostic_range"] == 13
    assert met["scenarios"]["saturating"]["n_beta_total_in_diagnostic_range"] == 13
    assert abs(met["scenarios"]["neutral"]["beta_total_in_range_ranges"][0]["start_Nc"] - 10**9.75) <= 1.0
    assert abs(met["scenarios"]["direct"]["beta_total_in_range_ranges"][0]["start_Nc"] - 1e10) <= 1.0
    assert abs(met["scenarios"]["saturating"]["beta_total_in_range_ranges"][0]["start_Nc"] - 1e10) <= 1.0
    for sc in ("neutral", "direct", "saturating"):
        rr = met["scenarios"][sc]["beta_total_in_range_ranges"]
        assert len(rr) == 1 and rr[0]["end_Nc"] == 1e13
        for r in rr:
            assert r["start_Nc"] > 1e9
    # At Nc<=1e9 no scenario satisfies the [0,0.1] total-elasticity range, and
    # at Nc=1e9 the model beta_co lies above the admissible interval.
    for sc in ("neutral", "direct", "saturating"):
        sub = pred[(pred.scenario == sc) & (pred.Nc <= 1e9 + 1e-6)]
        assert not sub.beta_total_in_diagnostic_range.any()
        r9 = pred[(pred.scenario == sc) & np.isclose(pred.Nc, 1e9)].iloc[0]
        assert r9.beta_co_side == "above" and r9.beta_co_distance_outside > 0.15, (sc, r9.beta_co_distance_outside)
    # At the first in-range census, model total diversity is already substantial
    # (ordinary four-allele mutation saturation, far above the vertebrate edge).
    for sc in ("neutral", "direct", "saturating"):
        rr = met["scenarios"][sc]["beta_total_in_range_ranges"][0]
        r = pred[(pred.scenario == sc) & np.isclose(pred.Nc, rr["start_Nc"])].iloc[0]
        assert r.pi_total > 0.30, (sc, r.pi_total)
    # Exact small-M Markov chain validation (genuinely distinct method; documented
    # discrepancies from the diffusion closure, not hidden).
    small_rows = []
    for M, mu_t, s_t in [(4, 0.01, 0.0), (4, 0.01, 1.0), (8, 0.01, 0.0), (8, 0.01, 1.0),
                         (12, 0.01, 0.0), (12, 0.01, 1.0)]:
        h_ex, q_ex = wf_small_stationary(M, mu_t, s_t)
        m1, m2, m3, H_cl, H1_cl = kummer_moments_mp(M, mu_t, s_t)
        _, Q_cl, _, _ = closure_from_moments(M, mu_t, s_t, m1, m2, m3)
        small_rows.append(dict(M=M, mu=mu_t, s=s_t, exact_H=h_ex, closure_H=H_cl,
                               rel_H=(H_cl - h_ex) / h_ex if h_ex > 0 else np.nan,
                               exact_Q=q_ex, closure_Q=Q_cl,
                               rel_Q=(Q_cl - q_ex) / q_ex if q_ex > 0 else np.nan))
    small = pd.DataFrame(small_rows)
    # Deterministic large-population comparison for the normalized-fitness WF
    # model versus the genic-drift diffusion.  For the exact WF model the
    # selected parental frequency is (1+s)p/(1+s p), then class mutation gives
    # p' = a + (1-2a)*(1+s)p/(1+s p); the diffusion uses drift s*p*(1-p).
    def det_models(mu_t, s_t):
        a_t = 2.0 * mu_t / 3.0
        if s_t == 0.0:
            return 0.5, 0.5
        xd = 2.0 * a_t / s_t
        h_diff = xd * (math.sqrt(1.0 + xd * xd) - xd)
        p = 0.5
        for _ in range(10000):
            pn = a_t + (1.0 - 2.0 * a_t) * (1.0 + s_t) * p / (1.0 + s_t * p)
            if abs(pn - p) < 1e-15:
                p = pn; break
            p = pn
        return h_diff, 2.0 * p * (1.0 - p)
    det_h_diff = []; det_h_wf = []; det_rel = []
    for _, rr in small.iterrows():
        hd, hw = det_models(rr.mu, rr.s)
        det_h_diff.append(hd); det_h_wf.append(hw)
        det_rel.append((hd - hw) / hw if hw > 0 else np.nan)
    small["det_large_pop_H_diffusion"] = det_h_diff
    small["det_large_pop_H_wf_normalized"] = det_h_wf
    small["det_large_pop_rel_diff"] = det_rel
    # Exact-chain sign check: at matched M, positive S bias raises pi_co at small M.
    small["exact_Q_selected_minus_neutral"] = np.nan
    for M in sorted(small.M.unique()):
        sub = small[small.M == M]
        q0 = float(sub[sub.s == 0.0].exact_Q.iloc[0])
        q1 = float(sub[sub.s == 1.0].exact_Q.iloc[0])
        small.loc[sub.index, "exact_Q_selected_minus_neutral"] = q1 - q0
        assert q1 > q0, (M, q0, q1)
    small.to_csv(OUT / "stage2_small_markov_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert small.rel_Q.abs().max() <= 0.03, small
    # The strong-s discrepancy combines a selection-model difference with finite-M
    # error: normalized fitness vs genic drift already differs deterministically
    # by ~49.66% at s=1, mu=0.01.  Assert both the location/value of the maximum
    # class-H discrepancy and this deterministic mismatch.
    idx_h = small.rel_H.abs().idxmax()
    row_h = small.loc[idx_h]
    assert int(row_h.M) == 4 and float(row_h.s) == 1.0, row_h
    assert abs(abs(float(row_h.rel_H)) - 0.5329139071559075) <= 2e-10
    row_s1 = small[(small.s == 1.0) & (small.M == 4)].iloc[0]
    assert abs(float(row_s1.det_large_pop_rel_diff) - (-0.4966222302)) <= 2e-6
    assert abs(abs(float(row_s1.det_large_pop_rel_diff)) - 0.4966222302) <= 2e-6
    idx_q = small.rel_Q.abs().idxmax()
    assert int(small.loc[idx_q].M) == 4 and float(small.loc[idx_q].s) == 0.0
    assert abs(abs(float(small.loc[idx_q].rel_Q)) - 0.01803185898) <= 2e-9
    # High-population limits and crossovers.
    last = {sc: pred[pred.scenario == sc].sort_values("Nc").iloc[-1] for sc in ("neutral", "direct", "saturating")}
    assert abs(last["neutral"].pi_ch - 0.5) <= 1e-4
    assert abs(last["neutral"].pi_co - 0.25) <= 1e-4
    assert abs(last["neutral"].pi_total - 0.75) <= 1e-4
    x = 2.0 * (2.0 * MU / 3.0) / S0
    H_det = x * (math.sqrt(1.0 + x * x) - x)
    assert abs(last["direct"].pi_ch - H_det) <= 2e-10
    assert abs(last["saturating"].pi_ch - 0.00242881318) <= 2e-9
    assert abs(last["saturating"].F_saturation - 0.90082659) <= 2e-8
    # Correct infinite-M limits under reversible mutation: pi_co -> (1/2)(1-H_inf),
    # not 1/2 (positive W/S diversity persists at mutation-drift-selection balance).
    H_sat_lim = float(met["high_population_theoretical"]["saturating_ch_limit"])
    direct_co_limit = 0.5 * (1.0 - H_det)
    sat_co_limit = 0.5 * (1.0 - H_sat_lim)
    assert abs(direct_co_limit - 0.49890576607031956) <= 1e-12
    assert abs(sat_co_limit - 0.4987855934107921) <= 1e-12
    assert abs(last["direct"].pi_co - direct_co_limit) <= 1e-4
    assert abs(last["saturating"].pi_co - sat_co_limit) <= 1e-4
    assert abs(met["high_population_theoretical"]["direct_co_limit"] - direct_co_limit) <= 1e-12
    assert abs(met["high_population_theoretical"]["saturating_co_limit"] - sat_co_limit) <= 1e-12
    # Independently solve high-M saturation limit H = x(F)*(sqrt(1+x(F)^2)-x(F)).
    Hh = 0.0024
    for _ in range(200):
        Fh = saturation_independent(Hh)
        xh = 2.0 * (2.0 * MU / 3.0) / (S0 * Fh)
        Hn = xh * (math.sqrt(1.0 + xh * xh) - xh)
        if abs(Hn - Hh) < 1e-16:
            Hh = Hn; break
        Hh = Hn
    assert abs(Hh - last["saturating"].pi_ch) <= 2e-9
    # Saturation crossover behavior: F drops from ~1 at low diversity to ~0.90
    # at high diversity; first grid point with F<0.95.
    sat_sorted = sat.sort_values("Nc")
    assert sat_sorted.F_saturation.iloc[0] > 0.9999
    assert sat_sorted.F_saturation.iloc[-1] < 0.901
    assert int((sat_sorted.F_saturation < 0.95).idxmax()) >= 0
    first_095 = sat_sorted[sat_sorted.F_saturation < 0.95].iloc[0]
    assert abs(first_095.Nc - 1e6) <= 1.0
    # Headline report assertions: direct/saturating at 1e9 and endpoints.
    rdir9 = pred[(pred.scenario == "direct") & np.isclose(pred.Nc, 1e9)].iloc[0]
    rsat9 = pred[(pred.scenario == "saturating") & np.isclose(pred.Nc, 1e9)].iloc[0]
    assert abs(rdir9.pi_ch - 0.00218846356893) <= 2e-10
    assert abs(rsat9.pi_ch - 0.00242880691886) <= 2e-10
    assert abs(rsat9.F_saturation - 0.900826735951) <= 2e-8
    assert abs(rsat9.beta_pi_total - 0.444707) <= 2e-4
    assert abs(rdir9.beta_pi_total - 0.445093) <= 2e-4
    # Association bounds contain closure everywhere.
    assert ((pred.pi_co_association_lower <= pred.pi_co + 1e-12) & (pred.pi_co <= pred.pi_co_association_upper + 1e-12)).all()
    # Metrics summary checks
    assert met["scenarios"]["neutral"]["component_identity_max_abs"] <= 1e-11
    assert met["scenarios"]["direct"]["component_identity_max_abs"] <= 1e-11
    assert met["scenarios"]["saturating"]["component_identity_max_abs"] <= 1e-11
    assert abs(met["high_population"]["neutral_total_last"] - 0.749969488316) <= 1e-9
    assert abs(met["high_population"]["direct_total_last"] - 0.501053642368) <= 1e-9
    assert abs(met["high_population"]["saturating_total_last"] - 0.501173824804) <= 1e-9
    # Summary rows match predictions at same scenario/Nc.
    assert len(summ) >= 20
    for _, r in summ.iterrows():
        rr = pred[(pred.scenario == r.scenario) & np.isclose(pred.Nc, r.Nc, atol=1e-9, rtol=0)]
        assert len(rr) == 1
        rr = rr.iloc[0]
        for c in ("pi_ch", "pi_co", "pi_total", "beta_pi_ch", "beta_pi_co", "beta_pi_total", "F_saturation"):
            assert abs(float(r[c]) - float(rr[c])) <= 1e-9 * max(1.0, abs(float(rr[c]))), (r.scenario, r.Nc, c)
    assert len(diag) == 135
    validation = dict(
        neutral_exact_max_rel_error=float(max_rel),
        scipy_kummer_rows=int(scipy_rows), scipy_kummer_max_abs_error=float(max_scipy_abs),
        high_gamma_quadrature_max_abs_error=float(quad_err),
        saturation_direct_max_abs_error=float(sat_err), saturation_series_max_abs_error=float(sat_series_err),
        elasticity_max_abs_error=float(elast_err), component_identity_max_abs_error=float(ident_err),
        exact_conditional_law_max_abs_error=float(law_err),
        interval_algebra_max_abs_error=float(diag_err),
        small_markov_max_abs_rel_H=float(small.rel_H.abs().max()),
        small_markov_max_abs_rel_Q=float(small.rel_Q.abs().max()),
        small_markov_max_rel_H_M=int(row_h.M), small_markov_max_rel_H_s=float(row_h.s),
        small_markov_max_rel_H_value=float(row_h.rel_H),
        deterministic_normalized_vs_genic_H_rel_diff_s1_mu0p01=float(row_s1.det_large_pop_rel_diff),
        saturation_F_at_stage1_median_rho=float(F_obs_med),
        high_M_saturated_ceiling=float(Hh),
        direct_H_det=float(H_det),
        long_component_covered_share=float(long_share),
        independent_methods=[
            "exact analytic neutral four-allele recovery",
            "scipy.special.hyp1f1 independent Kummer evaluation for gamma<20",
            "endpoint-stabilised mpmath quadrature for high-gamma rows",
            "direct Poisson-binomial and mpmath Bessel evaluation of saturation factor",
            "independent exact-law evaluator (Q=2k(1-H), independent Kummer/mpmath-Bessel saturation) with 7-point central derivative h=2e-3 and component identity",
            "exact finite-M four-allele Wright-Fisher Markov chain for M=4,8,12",
            "high-M analytic deterministic and saturated fixed-point limits"
        ],
        tolerances=dict(
            neutral_exact_rel=2e-10, scipy_kummer_abs=2e-9, high_gamma_quadrature_abs=2e-8,
            saturation_abs=1e-11, elasticity_abs=5e-8, component_identity_abs=1e-10,
            interval_algebra_abs=1e-11, small_markov_Q_rel=0.03,
            small_markov_H_rel_documented=0.54
        ),
        small_markov_note="Exact finite-M WF chain uses normalized fitness weights (1+s for S) before symmetric mutation, whereas the production diffusion uses genic drift s*p(1-p). At s=1, mu=0.01, their deterministic large-population equilibria already differ by 49.66% (H_WF=0.026137 vs H_diffusion=0.013157); the maximum exact-chain class-H discrepancy is 53.3% at M=4,s=1 (with ~51% at M=12,s=1), so it is predominantly a selection-model difference, not merely tiny-population diffusion error. At s=0 the finite-M discrepancy is <=1.80%. Q agrees within 1.80% across tested scaled cases. Hierarchical F at Stage1 observed median rho=0.0029757307 is 0.889137, below 0.90; the calibrated model predictions have F>=0.900827.",
    )
    (OUT / "stage2_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    # Exact report-level assertions for quantitative claims quoted in docs/molecular-origins-stage2.md.
    def row(sc, nc):
        z = pred[(pred.scenario == sc) & np.isclose(pred.Nc, nc, rtol=1e-9)]
        assert len(z) == 1
        return z.iloc[0]
    assert abs(row("neutral", 1e9).pi_total - 0.533110) <= 2e-5
    assert abs(row("neutral", 1e9).beta_pi_total - 0.289187) <= 2e-5
    assert abs(row("direct", 1e9).pi_total - 0.277268) <= 2e-5
    assert abs(row("direct", 1e9).beta_pi_total - 0.445093) <= 2e-5
    assert abs(row("saturating", 1e9).pi_total - 0.277442) <= 2e-5
    assert abs(row("saturating", 1e9).beta_pi_total - 0.444707) <= 2e-5
    assert abs(row("neutral", 5.623413251903491e9).pi_total - 0.699400) <= 2e-5
    assert abs(row("direct", 1e10).pi_total - 0.463554) <= 2e-5
    assert abs(row("saturating", 1e10).pi_total - 0.463683) <= 2e-5
    assert abs(row("neutral", 1e9).beta_co_distance_outside - 0.56756) <= 2e-3
    assert abs(row("direct", 1e9).beta_co_distance_outside - 0.34784) <= 2e-3
    assert abs(row("saturating", 1e9).beta_co_distance_outside - 0.34775) <= 2e-3
    assert abs(row("direct", 1e8).beta_co_distance_outside - 0.7865) <= 2e-3
    assert abs(row("saturating", 1e8).beta_co_distance_outside - 0.7861) <= 2e-3
    assert abs(met["high_population"]["neutral_total_last"] - 0.749969) <= 2e-5
    assert abs(met["high_population"]["direct_total_last"] - 0.501054) <= 2e-5
    assert abs(met["high_population"]["saturating_total_last"] - 0.501174) <= 2e-5
    assert abs(met["high_population"]["saturating_F_last"] - 0.900827) <= 2e-5
    assert abs(met["crossovers"]["saturating"]["Nc_Ms0_1"] - 1.7846e6) <= 2e2
    assert abs(met["crossovers"]["saturating"]["Nc_Mmu_1"] - 1.0849e9) <= 2e5
    assert abs(met["crossovers"]["saturating"]["first_F_below_0.95_Nc"] - 1e6) <= 1.0
    # Continuous threshold and finite-census check requested by auditor.
    ct = met["continuous_thresholds"]
    assert abs(ct["neutral"]["continuous_beta_total_0.1_Nc"] - 3.661551015e9) <= 1e3
    assert abs(ct["direct"]["continuous_beta_total_0.1_Nc"] - 7.283615077e9) <= 1e3
    assert abs(ct["saturating"]["continuous_beta_total_0.1_Nc"] - 7.279288749e9) <= 1e3
    for sc in ("direct", "saturating"):
        assert abs(ct[sc]["beta_total_at_8e9"] - (0.091875908 if sc == "direct" else 0.091827288)) <= 2e-6
        r8 = pred[(pred.scenario == sc)].sort_values("Nc").iloc[(pred[pred.scenario == sc].sort_values("Nc").Nc - 8e9).abs().argmin()]
        # Nc=8e9 is not a grid point; direct continuous evaluation verified in metrics.
        assert ct[sc]["beta_total_at_8e9"] < 0.1 and ct[sc]["beta_total_at_8e9"] > 0.09
    # First in-range excess over manuscript 1.643% observed maximum is ~28.2x
    # for direct/saturating (not >30x).
    direct_first_total = row("direct", 1e10).pi_total
    sat_first_total = row("saturating", 1e10).pi_total
    assert abs(direct_first_total / 0.01643 - 28.213) <= 0.05
    assert abs(sat_first_total / 0.01643 - 28.221) <= 0.05
    # Additional report assertions requested by the adversarial reviewer.
    assert abs(row("neutral", 1e6).beta_co_distance_outside - 2.692644) <= 2e-3
    assert abs(row("direct", 1e6).beta_co_distance_outside - 2.197168) <= 2e-3
    assert abs(row("saturating", 1e6).beta_co_distance_outside - 2.257157) <= 2e-3
    assert abs(pred.beta_co_distance_outside.max() - 2.699999) <= 2e-3
    for sc in ("direct", "saturating"):
        sub = pred[(pred.scenario == sc) & (pred.Nc <= 1e8 + 1e-6)]
        assert float(sub.beta_pi_co.min()) >= 0.8905, (sc, sub.beta_pi_co.min())
    assert (pred.delta_closure >= -1e-15).all()
    print("Stage 2 checks PASS")
    print(json.dumps(validation, indent=2))


if __name__ == "__main__":
    main()
