#!/usr/bin/env python3
"""Independent checks for Stage 3 explicit linked four-nucleotide/neighbor model."""
from __future__ import annotations
import itertools
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.special import hyp1f1
from scipy.linalg import solve
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
import model as m
from model import (
    MU, U, DELTA, S0, A_CLASS, NU_IDENTITY, FREQ, LENS,
    tract_kernel, r_physical, r_effective, predict_scenario, local_elasticities,
    EFFICACY_C, TARGET_LEVEL, focal_fixed_B,
)

TARGET_BETA = (0.0, 0.1)


def independent_H_class(M, s_eff, mu=MU):
    alpha = 4.0 * M * mu / 3.0
    gamma = 2.0 * M * s_eff
    if gamma == 0.0:
        return alpha / (2.0 * alpha + 1.0)
    if gamma < 20.0:
        return float(alpha / (2.0 * alpha + 1.0) *
                     hyp1f1(alpha + 1.0, 2.0 * alpha + 2.0, gamma) /
                     hyp1f1(alpha, 2.0 * alpha, gamma))
    with mp.workdps(55):
        a = mp.mpf(alpha); g = mp.mpf(gamma)
        return float(a / (2 * a + 1) * mp.hyp1f1(a + 1, 2 * a + 2, g) /
                     mp.hyp1f1(a, 2 * a, g))


def independent_F(rho):
    num = mp.mpf(0); den = mp.mpf(0)
    for f, l in zip(FREQ, [mp.mpf(x) for x in LENS]):
        li = mp.mpf(rho) * l
        num += mp.mpf(f) * mp.exp(-li) * li * (mp.besseli(0, li) + mp.besseli(1, li))
        den += mp.mpf(f) * li
    return float(num / den) if den > 0 else 1.0


def indep_s_eff_base(base_name, M):
    if base_name == "neutral":
        return 0.0, 1.0, 0.0
    if base_name == "direct":
        return S0, 1.0, 0.0
    H = independent_H_class(M, S0); F = independent_F(H)
    for _ in range(80):
        Hn = independent_H_class(M, S0 * F); Fn = independent_F(Hn)
        if abs(Hn - H) < 1e-15 and abs(Fn - F) < 1e-15:
            H, F = Hn, Fn; break
        H, F = Hn, Fn
    return S0 * F, F, H


def indep_focus(M, s_eff, mu=MU):
    H = independent_H_class(M, s_eff, mu=mu)
    beta = 2.0 * M * mu / 3.0
    qid = beta / (2.0 * beta + 1.0)
    Q = (1.0 - H) * qid
    return H, Q, qid


def independent_closure(base_name, Nc, d=m.D_DEFAULT, r_bp=m.R_BP_DEFAULT, B_override=None):
    M = 2.0 * 0.1 * float(Nc)
    s_eff, F, Hbase = indep_s_eff_base(base_name, M)
    K = float(np.sum(FREQ * LENS / np.sum(FREQ * LENS) *
                     np.exp(-d * (-np.log1p(-1.0 / LENS)))))
    rp = 0.0 if (d <= 0 or r_bp <= 0) else min(0.5, 1.0 - math.exp(d * math.log1p(-r_bp)))
    re = min(0.5, 1.0 - (1.0 - rp) * (1.0 - U * (1.0 - K)))
    u = M * s_eff
    g = u * u / (EFFICACY_C + u * u) if u > 0 else 0.0
    B = 1.0 if s_eff <= 0 else math.exp(-A_CLASS / (s_eff + re) * g)
    if B_override is not None:
        B = float(B_override)
    H, Q, qid = indep_focus(B * M, s_eff)
    return dict(H=H, Q=Q, T=H + Q, B=B, M_eff=B * M, qid=qid, F=F,
                s_eff=s_eff, K=K, r_phys=rp, r_eff=re)


def wf_eight_haplotype(M, mu_t, s, r):
    """Exact finite-M 8-haplotype Wright-Fisher chain.

    Haplotype index h=2*b+y, focal base b in {A,T,G,C} (0..3), neighbor
    y in {W,S} (0,1).  One generation: matched additive genic selection map
    f'_h proportional to f_h[1 + s((I_c(b)-p_f)+(I_y(y)-p_y))], then symmetric
    four-base Jukes-Cantor mutation at the focal site (each other base mu/3),
    symmetric class flip a=2mu/3 at neighbor, then reassortment with probability
    r to the product of focal-base and neighbor-class marginals (r=1 unlinked).
    The selection map gives E[Delta p_f]=s p_f(1-p_f) to first order and has
    nonnegative weights over the tested range.
    """
    a = 2.0 * mu_t / 3.0
    M4 = np.full((4, 4), mu_t / 3.0); np.fill_diagonal(M4, 1.0 - mu_t)
    M2 = np.array([[1.0 - a, a], [a, 1.0 - a]])
    MUT = np.kron(M4, M2)
    states = [c for c in itertools.product(range(M + 1), repeat=7) if sum(c) <= M]
    n = len(states)
    facts = [math.factorial(i) for i in range(M + 1)]
    coins = []
    for st in states:
        cc = list(st) + [M - sum(st)]
        coef = facts[M]
        for c in cc:
            coef //= facts[c]
        coins.append((cc, coef))
    P = np.zeros((n, n))
    for ii, st in enumerate(states):
        cc = np.array(list(st) + [M - sum(st)], dtype=float)
        f = cc / M
        pf = f[4] + f[5] + f[6] + f[7]
        py = f[1] + f[3] + f[5] + f[7]
        fs = np.empty(8)
        for h in range(8):
            b = h // 2; y = h % 2
            Ic = 1.0 if b >= 2 else 0.0
            fs[h] = f[h] * (1.0 + s * ((Ic - pf) + (y - py)))
        if fs.min() < -1e-14:
            raise ValueError(f"negative selected haplotype weight {fs.min()}")
        fs = np.maximum(fs, 0.0); fs /= fs.sum()
        g = fs @ MUT
        bf = np.array([g[0] + g[1], g[2] + g[3], g[4] + g[5], g[6] + g[7]])
        yf = np.array([g[0] + g[2] + g[4] + g[6], g[1] + g[3] + g[5] + g[7]])
        eq = np.array([bf[h // 2] * yf[h % 2] for h in range(8)])
        fr = (1.0 - r) * g + r * eq
        fr = np.maximum(fr, 0.0); fr /= fr.sum()
        for jj, (cc2, coef) in enumerate(coins):
            pr = coef
            for k in range(8):
                if cc2[k]:
                    pr *= fr[k] ** cc2[k]
            P[ii, jj] = pr
    A = P.T - np.eye(n); A[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0.0); pi /= pi.sum()
    Hf = 0.0; Qco = 0.0
    for (cc2, _), pv in zip(coins, pi):
        x = np.array(cc2, float) / M
        xb = np.array([x[0] + x[1], x[2] + x[3], x[4] + x[5], x[6] + x[7]])
        pf = xb[2] + xb[3]
        Hf += pv * 2.0 * pf * (1.0 - pf)
        Qco += pv * 2.0 * (xb[0] * xb[1] + xb[2] * xb[3])
    if abs(sum(pi) - 1) > 1e-10:
        raise AssertionError("WF stationary normalization")
    return float(Qco), float(Hf)


def closure_for_exact(M, mu_t, s, r):
    """Evaluate the Stage 3 closure at exact-test parameters and recombination r."""
    beta = 2.0 * M * mu_t / 3.0
    H0, Q0, qid0 = indep_focus(M, s, mu=mu_t)
    a = 2.0 * mu_t / 3.0
    u = M * s
    g = u * u / (EFFICACY_C + u * u) if u > 0 else 0.0
    B = 1.0 if s <= 0 else math.exp(-a / (s + r) * g)
    H1, Q1, qid1 = indep_focus(B * M, s, mu=mu_t)
    oldB = 1.0 if s <= 0 else math.exp(-a / (s + r))
    Ho, Qo, _ = indep_focus(oldB * M, s, mu=mu_t)
    return dict(B=B, H0=H0, Q0=Q0, T0=H0 + Q0, H1=H1, Q1=Q1, T1=H1 + Q1,
                qid0=qid0, qid1=qid1, oldB=oldB, Hold=Ho, Qold=Qo, g=g)


def main():
    pred = pd.read_csv(OUT / "stage3_predictions.tsv", sep="\t")
    summ = pd.read_csv(OUT / "stage3_summary.tsv", sep="\t")
    budget = pd.read_csv(OUT / "stage3_suppression_budget.tsv", sep="\t")
    sens = pd.read_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t")
    sweep = pd.read_csv(OUT / "stage3_constant_B_simultaneous.tsv", sep="\t")
    met = json.loads((OUT / "stage3_metrics.json").read_text())
    assert len(pred) == 225 and len(summ) == 30
    assert set(pred.scenario) == {"neutral", "unlinked_direct", "unlinked_saturating",
                                  "linked_direct", "linked_saturating"}
    for c in ("pi_ch", "pi_co", "pi_total", "beta_pi_ch", "beta_pi_co", "beta_pi_total",
              "M", "M_eff", "B_link", "s_eff"):
        assert pred[c].notna().all(), c
    assert (pred.pi_ch.between(0, 1) & pred.pi_co.between(0, 1) & pred.pi_total.between(0, 1)).all()
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-11, atol=1e-15)
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for c in ("pi_ch", "pi_co", "pi_total"):
            assert (np.diff(sub[c].to_numpy(float)) >= -2e-12).all(), (sc, c)
    link = pred[pred.linkage == "on"]
    unlink = pred[pred.linkage == "off"]
    assert link[["K_d", "r_phys", "r_eff", "B_link"]].notna().all().all()
    assert (link.B_link > 0).all() and (link.B_link <= 1).all()
    assert (link.M_eff <= link.M + 1e-9).all() and (link.M_eff > 0).all()
    # Component elasticity identity and independent derivative check.
    sh_ch = pred.pi_ch / pred.pi_total; sh_co = pred.pi_co / pred.pi_total
    assert np.allclose(sh_ch + sh_co, 1.0, atol=1e-12)
    assert (sh_ch * pred.beta_pi_ch + sh_co * pred.beta_pi_co - pred.beta_pi_total).abs().max() <= 1e-10

    # Independent evaluator (separate special-function/coverage/efficacy path)
    indep_err = 0.0
    for _, r in pred.iterrows():
        if r.scenario == "neutral":
            base_name = "neutral"
        elif r.scenario == "unlinked_direct":
            base_name = "direct"
        elif r.scenario == "unlinked_saturating":
            base_name = "saturating"
        elif r.scenario == "linked_direct":
            base_name = "direct"
        else:
            base_name = "saturating"
        # independent_closure uses linked formula; for unlinked force B=1 via separate evaluation
        if r.linkage == "off":
            M = 2.0 * 0.1 * float(r.Nc)
            s_eff, F, _ = indep_s_eff_base(base_name, M)
            H, Q, qid = indep_focus(M, s_eff)
            B = 1.0
        else:
            ic = independent_closure(base_name, float(r.Nc), d=m.D_DEFAULT, r_bp=m.R_BP_DEFAULT)
            H, Q, B = ic["H"], ic["Q"], ic["B"]
        indep_err = max(indep_err, abs(H - r.pi_ch), abs(Q - r.pi_co), abs(B - r.B_link))
        assert abs(H - r.pi_ch) <= 2e-12, (r.scenario, r.Nc, H, r.pi_ch)
        assert abs(Q - r.pi_co) <= 2e-12, (r.scenario, r.Nc, Q, r.pi_co)
        assert abs(B - r.B_link) <= 2e-12, (r.scenario, r.Nc, B, r.B_link)

    # Independent derivative check with a distinct 6-point stencil (h=2e-3)
    def indep_deriv(sc, Nc, field, h=2e-3):
        offs = [-3, -2, -1, 1, 2, 3]; ws = [-1.0, 9.0, -45.0, 45.0, -9.0, 1.0]
        vals = []
        for o in offs:
            if sc in ("neutral", "unlinked_direct", "unlinked_saturating"):
                bn = {"neutral": "neutral", "unlinked_direct": "direct",
                      "unlinked_saturating": "saturating"}[sc]
                H, Q, _ = indep_focus(2.0 * 0.1 * Nc * math.exp(o * h), indep_s_eff_base(bn, 2.0 * 0.1 * Nc * math.exp(o * h))[0])
                val = {"pi_ch": H, "pi_co": Q, "pi_total": H + Q}[field]
            else:
                bn = "direct" if sc == "linked_direct" else "saturating"
                ic = independent_closure(bn, Nc * math.exp(o * h))
                val = {"pi_ch": ic["H"], "pi_co": ic["Q"], "pi_total": ic["T"]}[field]
            vals.append(math.log(val))
        return sum(w * v for w, v in zip(ws, vals)) / (60.0 * h)
    el_err = 0.0
    for _, r in pred.iterrows():
        for field in ("pi_ch", "pi_co", "pi_total"):
            d = indep_deriv(r.scenario, float(r.Nc), field)
            err = abs(d - float(r["beta_" + field]))
            el_err = max(el_err, err)
            assert err <= 5e-7, (r.scenario, r.Nc, field, d, r["beta_" + field], err)

    # Neutral / unlinked / linkage-off recoveries and double-counting guard.
    for _, r in unlink.iterrows():
        beta = float(r.beta_param); H = float(r.pi_ch)
        Qex = (1.0 - H) * beta / (2.0 * beta + 1.0)
        assert abs(Qex - r.pi_co) <= 1e-11
        assert abs(r.M - r.M_eff) <= 1e-12 and abs(r.B_link - 1.0) <= 1e-15
    for sc in ("linked_direct", "linked_saturating"):
        r0 = predict_scenario(sc, 1e9, s_scale=0.0)
        rn = predict_scenario("neutral", 1e9)
        assert abs(r0["B_link"] - 1.0) <= 1e-15 and abs(r0["pi_total"] - rn["pi_total"]) <= 1e-12
        for rbp in (0.1, 0.25, 0.5, 0.999):
            rr = predict_scenario(sc, 1e9, d=1.0, r_bp=rbp)
            assert abs(rr["B_link"] - 1.0) <= 1e-7, (sc, rbp, rr["B_link"])
            assert abs(rr["pi_total"] - rr["pi_total_unlinked"]) / rr["pi_total_unlinked"] <= 1e-7
        # finite r_bp=.01 is not the unlinked limit; must match the declared closure formula
        rr = predict_scenario(sc, 1e9, d=1.0, r_bp=0.01)
        u = rr["M"] * rr["s_eff"]; g = u*u/(EFFICACY_C+u*u)
        assert abs(rr["B_link"] - math.exp(-A_CLASS/(rr["s_eff"]+rr["r_eff"])*g)) <= 1e-12
    # F is applied exactly once: s_eff equals Stage2 unlinked s_eff; K enters only through r_eff/B.
    for _, r in link.iterrows():
        bn = "direct" if r.scenario == "linked_direct" else "saturating"
        base = m._base_stage2(bn, float(r.Nc))
        assert abs(float(r.s_eff) - float(base["s_eff"])) <= 1e-10
        assert abs(float(r.F_saturation) - float(base["F_saturation"])) <= 1e-10
        # B formula direct from s_eff+r_eff and g(Ms) (no second saturation factor)
        u = r.M * r.s_eff; g = u * u / (EFFICACY_C + u * u)
        Bchk = math.exp(-A_CLASS / (r.s_eff + r.r_eff) * g)
        assert abs(Bchk - r.B_link) <= 5e-11, (r.scenario, r.Nc, Bchk, r.B_link)

    # Covariance bound and independent covariance reconstruction
    cov_err = 0.0; max_cov_ratio = 0.0
    for _, r in link.iterrows():
        qid = float(r.qid)
        if r.s_eff > 0:
            C = (qid * (1.0 / r.M + 4.0 * NU_IDENTITY) - 2.0 * NU_IDENTITY) / (2.0 * r.s_eff)
            cov_err = max(cov_err, abs(C - r.identity_covariance_C))
            assert abs(C) <= qid / 2.0 + 1e-15, (r.scenario, r.Nc, C, qid / 2)
            max_cov_ratio = max(max_cov_ratio, abs(C) / (qid / 2.0))
        # independent conditional identity checks
        M_eff = r.M_eff; s_eff = r.s_eff
        H_ind = independent_H_class(M_eff, s_eff)
        beta_eff = 2.0 * M_eff * MU / 3.0
        qid_ind = beta_eff / (2.0 * beta_eff + 1.0)
        assert abs(H_ind - r.pi_ch) <= 1e-11
        assert abs((1.0 - H_ind) * qid_ind - r.pi_co) <= 1e-11
    assert cov_err <= 1e-11
    assert max_cov_ratio < 1e-3, max_cov_ratio
    assert max_cov_ratio <= max(met["scenarios"]["linked_direct"]["max_abs_C_over_Q_half"],
                                met["scenarios"]["linked_saturating"]["max_abs_C_over_Q_half"]) + 1e-8

    # Tract kernel / recombination checks
    K = [tract_kernel(d) for d in [0, 1, 20, 725, 2000]]
    assert abs(K[0] - 1.0) <= 1e-15 and all(K[i] >= K[i + 1] for i in range(len(K) - 1))
    assert abs(K[1] - 0.951493867612213) <= 1e-12
    assert abs(K[2] - 0.4202949826328322) <= 1e-12
    assert r_physical(0) == 0.0 and abs(r_effective(0) - 0.0) <= 1e-15
    assert abs(r_effective(1) - 3.91743258165711e-07) <= 1e-15
    assert sum(FREQ) == 1.0 and np.allclose(FREQ * LENS / np.sum(FREQ * LENS),
                                           [0.99475 * 16.9 / (0.99475 * 16.9 + 0.00525 * 724.7),
                                            0.00525 * 724.7 / (0.99475 * 16.9 + 0.00525 * 724.7)])

    # Continuous level roots and structural no-simultaneous result
    assert len(budget) == 90
    assert budget.simultaneous_linked.sum() == 0 and budget.simultaneous_unlinked.sum() == 0
    assert not budget.continuous_overlap.any()
    assert met["suppression_budget"]["direct"]["min_beta_under_level"] > 0.5
    assert met["suppression_budget"]["saturating"]["min_beta_under_level"] > 0.5
    assert met["suppression_budget"]["direct"]["min_total_under_elasticity"] > 0.4
    assert met["suppression_budget"]["saturating"]["min_total_under_elasticity"] > 0.4
    assert met["suppression_budget"]["direct"]["continuous_B_overlap_any"] is False
    assert met["suppression_budget"]["saturating"]["continuous_B_overlap_any"] is False
    assert len(sweep) > 0 and sweep.simultaneous.sum() == 0
    assert met["sweep"]["direct"]["n_simultaneous"] == 0 and met["sweep"]["saturating"]["n_simultaneous"] == 0
    # Verify continuous roots independently at representative points
    for mode in ("direct", "saturating"):
        for Nc in (1e8, 1e9, 1e10, 1e13):
            row = budget[(budget.bias_mode == mode) & np.isclose(budget.Nc, Nc)].iloc[0]
            Blev = float(row.required_B_level)
            if Blev < 1.0:
                def gt(lb):
                    B = math.exp(lb)
                    # override B and evaluate total independent at M_eff=B*M
                    M = 2.0 * 0.1 * float(Nc)
                    s_eff, _, _ = indep_s_eff_base(mode, M)
                    H, Q, _ = indep_focus(B * M, s_eff)
                    return H + Q - TARGET_LEVEL
                root = math.exp(brentq(gt, math.log(Blev) - 1e-8, math.log(Blev) + 1e-8, xtol=1e-14, rtol=1e-14))
                assert abs(root - Blev) <= 2e-7 * max(1.0, Blev), (mode, Nc, root, Blev)
            else:
                assert Blev == 1.0
    # Max covariance ratio recorded in metrics
    assert min(met["scenarios"]["linked_direct"]["max_abs_C_over_Q_half"],
               met["scenarios"]["linked_saturating"]["max_abs_C_over_Q_half"]) <= max_cov_ratio <= max(
               met["scenarios"]["linked_direct"]["max_abs_C_over_Q_half"],
               met["scenarios"]["linked_saturating"]["max_abs_C_over_Q_half"]) + 1e-8

    # Exact 8-haplotype finite-M validation (small populations, matched selection convention)
    cases = [(4, 0.02, 0.2, 0.0), (4, 0.02, 0.2, 0.5), (4, 0.02, 0.2, 1.0),
             (4, 0.005, 0.2, 0.0), (4, 0.005, 0.2, 1.0),
             (5, 0.02, 0.2, 0.0), (5, 0.02, 0.2, 1.0),
             (4, 0.02, 0.0, 0.0), (4, 0.02, 0.0, 1.0)]
    rows = []
    for M, mu_t, s_t, r_t in cases:
        Qe, He = wf_eight_haplotype(M, mu_t, s_t, r_t)
        cl = closure_for_exact(M, mu_t, s_t, r_t)
        row = dict(M=M, mu=mu_t, s=s_t, recomb=r_t, exact_Qco=Qe, exact_Hf=He,
                   closure_Q_unlinked=cl["Q0"], closure_H_unlinked=cl["H0"],
                   closure_Q_linked=cl["Q1"], closure_H_linked=cl["H1"],
                   closure_B=cl["B"], closure_g=cl["g"],
                   old_bgs_B=cl["oldB"], old_bgs_Q_linked=cl["Qold"])
        rows.append(row)
    sm = pd.DataFrame(rows)
    # neutral invariance to recombination
    for M in (4,):
        n0 = sm[(sm.M == M) & (sm.mu == 0.02) & (sm.s == 0.0) & (sm.recomb == 0.0)].iloc[0]
        n1 = sm[(sm.M == M) & (sm.mu == 0.02) & (sm.s == 0.0) & (sm.recomb == 1.0)].iloc[0]
        assert abs(n0.exact_Qco - n1.exact_Qco) <= 1e-12
        assert abs(n0.exact_Hf - n1.exact_Hf) <= 1e-12
    # suppression-magnitude validation for linked r=0 and r=0.5 relative to r=1
    val_rows = []
    for M, mu_t, s_t in sorted(set((x[0], x[1], x[2]) for x in cases if x[2] > 0), key=str):
        sub = sm[(sm.M == M) & (sm.mu == mu_t) & (sm.s == s_t)]
        if len(sub) < 2:
            continue
        un = sub[sub.recomb == 1.0].iloc[0]
        for _, lk in sub[sub.recomb < 1.0].iterrows():
            ex_Q_supp = 1.0 - float(lk.exact_Qco) / float(un.exact_Qco)
            ex_H_supp = 1.0 - float(lk.exact_Hf) / float(un.exact_Hf)
            cl_Q_supp = 1.0 - float(lk.closure_Q_linked) / float(lk.closure_Q_unlinked)
            cl_H_supp = 1.0 - float(lk.closure_H_linked) / float(lk.closure_H_unlinked)
            old_Q_supp = 1.0 - float(lk.old_bgs_Q_linked) / float(lk.closure_Q_unlinked)
            # also compare absolute suppression magnitudes (not near-unity ratios)
            val_rows.append(dict(M=M, mu=mu_t, s=s_t, recomb=float(lk.recomb),
                exact_Q_supp=ex_Q_supp, closure_Q_supp=cl_Q_supp,
                abs_err_Q=abs(cl_Q_supp - ex_Q_supp),
                exact_H_supp=ex_H_supp, closure_H_supp=cl_H_supp,
                abs_err_H=abs(cl_H_supp - ex_H_supp),
                old_bgs_Q_supp=old_Q_supp,
                abs_err_old_Q=abs(old_Q_supp - ex_Q_supp)))
    vdf = pd.DataFrame(val_rows)
    vdf.to_csv(OUT / "stage3_small_eight_haplotype_validation.tsv", sep="\t", index=False, float_format="%.12g")
    sm.to_csv(OUT / "stage3_small_eight_haplotype.tsv", sep="\t", index=False, float_format="%.12g")
    assert len(vdf) >= 3
    # closure must reproduce suppression magnitudes within a modest absolute tolerance
    assert vdf.abs_err_Q.max() <= 0.006, vdf.abs_err_Q.max()
    assert vdf.abs_err_H.max() <= 0.006, vdf.abs_err_H.max()
    # new finite-N closure is materially better than old BGS at the test scales
    assert vdf.abs_err_Q.mean() < 0.25 * vdf.abs_err_old_Q.mean(), (vdf.abs_err_Q.mean(), vdf.abs_err_old_Q.mean())

    # High-census limiting checks and no resurrection of the rejected BGS closure
    for mode in ("direct", "saturating"):
        sub = pred[pred.scenario == "linked_" + mode].sort_values("Nc")
        assert abs(sub.iloc[-1].pi_total - sub.iloc[-1].pi_total_unlinked) / sub.iloc[-1].pi_total_unlinked <= 2e-6
        assert sub.iloc[-1].B_link > 0.998 and sub.iloc[-1].B_link < 1.0
        assert sub.suppression_total.max() < 0.002
    # Sensitivity sweep finite and monotone in separation at fixed Nc
    for mode in ("direct", "saturating"):
        ss = sens[(sens.sweep == "separation") & (sens.bias_mode == mode) & (sens.Nc == 1e9)].sort_values("d_bp")
        assert len(ss) == 12
        assert (np.diff(ss.B_link.to_numpy(float)) >= -1e-12).all()  # B increases with distance
        assert (ss.K_d.to_numpy(float) <= 1.0 + 1e-12).all()
        assert (ss.r_eff.to_numpy(float) >= 0).all()
    # Programmatically assert reported key numbers in metrics
    assert abs(met["scenarios"]["unlinked_saturating"]["pi_total_last"] - 0.5011738) < 1e-6
    assert abs(met["scenarios"]["linked_saturating"]["pi_total_last"] - 0.5011738) < 1e-6
    assert met["suppression_budget"]["saturating"]["max_suppression_pct"] < 0.11
    out = {
        "rows_predictions": int(len(pred)),
        "independent_pointwise_max_error": float(indep_err),
        "independent_elasticity_max_error": float(el_err),
        "covariance_reconstruction_max_error": float(cov_err),
        "max_abs_C_over_Q_half": float(max_cov_ratio),
        "exact_validation_max_abs_err_Q": float(vdf.abs_err_Q.max()),
        "exact_validation_max_abs_err_H": float(vdf.abs_err_H.max()),
        "exact_validation_mean_abs_err_old_Q": float(vdf.abs_err_old_Q.mean()),
        "exact_validation_mean_abs_err_new_Q": float(vdf.abs_err_Q.mean()),
        "no_simultaneous_linked_rows": bool(budget.simultaneous_linked.sum() == 0),
        "no_simultaneous_continuous_overlap": bool(not budget.continuous_overlap.any()),
        "all_checks_passed": True,
    }
    (OUT / "stage3_validation.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
