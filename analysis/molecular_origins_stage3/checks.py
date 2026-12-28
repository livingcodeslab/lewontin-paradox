#!/usr/bin/env python3
"""Independent checks and exact-generator validation for Stage 3."""
from __future__ import annotations
import itertools, json, math, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.special import hyp1f1
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.interpolate import UnivariateSpline
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
import model as m
from model import (
    MU, U, DELTA, S0, A_CLASS, NU_IDENTITY, FREQ, LENS, TARGET_LEVEL,
    tract_kernel, r_physical, r_effective, q_lower_bound,
    unlinked_prediction, unlinked_elasticities, TARGET_BETA,
)


def independent_H_logit_quadrature(M, s_eff):
    """Independent stationary class H by logit-coordinate quadrature.

    Uses the one-dimensional stationary density
      p(y) ∝ y^{alpha-1}(1-y)^{alpha-1} exp(-g y), y=1-p,
    with alpha=4M*mu/3, g=2M*s_eff.  Integrates in z=logit(p) with analytic
    tails to avoid endpoint singularities; distinct from Kummer hypergeometric.
    """
    alpha = 4.0 * float(M) * MU / 3.0
    g = 2.0 * float(M) * float(s_eff)
    if g == 0.0:
        return float(alpha / (2.0 * alpha + 1.0))
    with mp.workdps(30):
        a = mp.mpf(alpha); gg = mp.mpf(g); Z = mp.mpf(50)
        def pfun(z):
            return 1 / (1 + mp.e ** (-z))
        def w0(z):
            p = pfun(z)
            return mp.e ** (a * (mp.log(p) + mp.log(1 - p)) + gg * (p - 1))
        def w1(z):
            p = pfun(z)
            return w0(z) * p * (1 - p)
        br = [-Z, Z]
        if a > mp.mpf('0.1'):
            sa = 1 / mp.sqrt(a)
            z0 = mp.log(gg / a) if gg > 1 else mp.mpf(0)
            for k in [-12, -4, -1, 0, 1, 4, 12]:
                br.append(max(-Z, min(Z, z0 + k * sa)))
        else:
            for k in [-10, -1, 0, 1, 10]:
                if -Z < k < Z:
                    br.append(mp.mpf(k))
        br = sorted(set(br))
        I0 = mp.quad(w0, br) + mp.e ** (-gg) * mp.e ** (-a * Z) / a + mp.e ** (-a * Z) / a
        I1 = mp.quad(w1, br) + mp.e ** (-gg) * mp.e ** (-(a + 1) * Z) / (a + 1) + mp.e ** (-(a + 1) * Z) / (a + 1)
        return float(2 * I1 / I0)


def independent_saturation_factor(H):
    """Independent saturation factor using mpmath Bessel I0/I1 (not scipy ive)."""
    with mp.workdps(35):
        h = mp.mpf(float(H)); num = mp.mpf(0); den = mp.mpf(0)
        for fi, li in zip(FREQ, LENS):
            lam = h * mp.mpf(float(li))
            val = lam * (mp.besseli(0, lam) + mp.besseli(1, lam)) * mp.e ** (-lam)
            num += mp.mpf(float(fi)) * val
            den += mp.mpf(float(fi)) * lam
        return float(num / den)


_independent_stage2_cache = {}


def independent_stage2(kind, Nc):
    """Independent H/Q/total for the 111 raw-control scenarios."""
    key = (kind, round(float(Nc), 6))
    if key in _independent_stage2_cache:
        return _independent_stage2_cache[key]
    M = 0.2 * float(Nc)
    if kind == "neutral":
        s_eff = 0.0
        H = independent_H_logit_quadrature(M, 0.0)
    elif kind == "direct":
        s_eff = S0
        H = independent_H_logit_quadrature(M, s_eff)
    else:
        # independent fixed point: H = H_quad(M, S0*F_ind(H))
        a = 4.0 * M * MU / 3.0
        H = a / (2.0 * a + 1.0)
        for _ in range(100):
            F = independent_saturation_factor(H)
            Hn = independent_H_logit_quadrature(M, S0 * F)
            if abs(Hn - H) <= 1e-11 * max(H, 1e-300):
                H = Hn; break
            H = Hn
        s_eff = S0 * independent_saturation_factor(H)
    beta = 2.0 * M * MU / 3.0
    qid = beta / (2.0 * beta + 1.0)
    Q = (1.0 - H) * qid
    out = dict(H=float(H), Q=float(Q), T=float(H + Q), s_eff=float(s_eff))
    _independent_stage2_cache[key] = out
    return out

def wf_eight_haplotype(M, mu_t, s, r, return_dist=False):
    """Exact finite-M 8-haplotype Wright-Fisher stationary chain.

    h=2*b+y; focal b in {A,T,G,C}, neighbor y in {W,S}.  One generation:
    matched additive class selection map, symmetric focal Jukes-Cantor mutation,
    symmetric neighbor class mutation a=2mu/3, recombination/reassortment r.
    """
    a = 2.0 * mu_t / 3.0
    M4 = np.full((4, 4), mu_t / 3.0); np.fill_diagonal(M4, 1.0 - mu_t)
    M2 = np.array([[1.0 - a, a], [a, 1.0 - a]])
    MUT = np.kron(M4, M2)
    states = [c for c in itertools.product(range(M + 1), repeat=7) if sum(c) <= M]
    n = len(states); facts = [math.factorial(i) for i in range(M + 1)]
    coins = []
    for st in states:
        cc = list(st) + [M - sum(st)]
        coef = facts[M]
        for c in cc: coef //= facts[c]
        coins.append((cc, coef))
    P = np.zeros((n, n))
    for ii, st in enumerate(states):
        f = np.array(list(st) + [M - sum(st)], float) / M
        pf = f[4] + f[5] + f[6] + f[7]
        py = f[1] + f[3] + f[5] + f[7]
        fs = np.empty(8)
        for h in range(8):
            b = h // 2; y = h % 2
            fs[h] = f[h] * (1.0 + s * ((1.0 if b >= 2 else 0.0) - pf + (y - py)))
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
                if cc2[k]: pr *= fr[k] ** cc2[k]
            P[ii, jj] = pr
    A = P.T - np.eye(n); A[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0.0); pi /= pi.sum()
    assert abs(pi.sum() - 1.0) <= 1e-10
    Hf = 0.0; Qco = 0.0
    for (cc2, _), pv in zip(coins, pi):
        x = np.array(cc2, float) / M
        xb = np.array([x[0] + x[1], x[2] + x[3], x[4] + x[5], x[6] + x[7]])
        pf = xb[2] + xb[3]
        Hf += pv * 2.0 * pf * (1.0 - pf)
        Qco += pv * 2.0 * (xb[0] * xb[1] + xb[2] * xb[3])
    if return_dist:
        return float(Qco), float(Hf), pi, coins
    return float(Qco), float(Hf)


def wf_four_base(M, mu_t, s):
    """Matched four-base Wright-Fisher chain (selection then JC mutation)."""
    states=[c for c in itertools.product(range(M+1),repeat=3) if sum(c)<=M]
    n=len(states); facts=[math.factorial(i) for i in range(M+1)]
    coins=[]
    for st in states:
        cc=list(st)+[M-sum(st)]; coef=facts[M]
        for c in cc: coef//=facts[c]
        coins.append((cc,coef))
    P=np.zeros((n,n))
    for ii,st in enumerate(states):
        f=np.array(list(st)+[M-sum(st)],float)/M
        p=f[2]+f[3]
        fs=np.array([f[b]*(1.0+s*((1.0 if b>=2 else 0.0)-p)) for b in range(4)])
        fs=np.maximum(fs,0); fs/=fs.sum()
        g=np.empty(4)
        for b in range(4):
            g[b]=(1-mu_t)*fs[b]+(mu_t/3.0)*sum(fs[bb] for bb in range(4) if bb!=b)
        g=np.maximum(g,0); g/=g.sum()
        for jj,(cc2,coef) in enumerate(coins):
            pr=coef
            for k in range(4):
                if cc2[k]: pr*=g[k]**cc2[k]
            P[ii,jj]=pr
    A=P.T-np.eye(n); A[-1,:]=1; b=np.zeros(n); b[-1]=1
    pi=solve(A,b); pi=np.maximum(pi,0); pi/=pi.sum()
    H=Q=0
    for (cc2,_),pv in zip(coins,pi):
        x=np.array(cc2,float)/M; pf=x[2]+x[3]
        H+=pv*2*pf*(1-pf); Q+=pv*2*(x[0]*x[1]+x[2]*x[3])
    return float(Q),float(H)


def focal_L_stage2(fname, x, s_eff, M, mu_t):
    """Single-focal-site four-allele Stage2 generator L0 on H, Q, T."""
    x = np.asarray(x, float); p = x[2] + x[3]
    if fname == "H":
        g = np.array([0.0, 0.0, 2*(1-2*p), 2*(1-2*p)])
        Hmat = np.zeros((4, 4)); Hmat[2:, 2:] = -4.0
    elif fname == "Q":
        g = np.array([2*x[1], 2*x[0], 2*x[3], 2*x[2]])
        Hmat = np.zeros((4, 4)); Hmat[0,1] = Hmat[1,0] = 2.0; Hmat[2,3] = Hmat[3,2] = 2.0
    elif fname == "T":
        g = -2.0 * x
        Hmat = -2.0 * np.eye(4)
    else:
        raise KeyError(fname)
    # mutation drift: focal Jukes-Cantor offdiag mu/3
    mut = np.array([(mu_t/3.0)*sum(x[j] for j in range(4) if j != i) - mu_t*x[i]
                    for i in range(4)])
    # genic class selection drift at focal site
    sel = np.array([s_eff * x[i] * ((1.0 if i >= 2 else 0.0) - p) for i in range(4)])
    diff = 0.0
    for i in range(4):
        for j in range(4):
            diff += x[i] * ((1.0 if i == j else 0.0) - x[j]) * Hmat[i, j]
    return float(np.dot(mut + sel, g) + diff / (2.0 * M))


def symbolic_generator_identity():
    """Symbolically verify L_full f(x)=L_Stage2 f(x)+s sum_b d_b partial_b f(x)."""
    p = sp.symbols('p0:8'); mu, s, r, a, M = sp.symbols('mu s r a M')
    xs = sp.symbols('x0:4')
    x_expr = [p[2*b] + p[2*b+1] for b in range(4)]
    y = sum(p[2*b+1] for b in range(4)); pf_expr = x_expr[2] + x_expr[3]
    d = [p[2*b+1] - x_expr[b]*y for b in range(4)]
    def L_full(f):
        f = sp.expand(f); out = 0
        for h in range(8):
            b, yy = divmod(h, 2)
            bm = 0
            for bb in range(4):
                if bb != b: bm += mu/3 * (p[2*bb+yy] - p[h])
            bm += a * (p[2*b+(1-yy)] - p[h])
            bs = s*p[h]*((1 if b >= 2 else 0) - pf_expr + (yy - y))
            br = -r*(p[h] - x_expr[b]*(y if yy else (1 - y)))
            out += (bm + bs + br) * sp.diff(f, p[h])
        diff = 0
        for h in range(8):
            for k in range(8):
                diff += p[h]*((1 if h == k else 0) - p[k])*sp.diff(f, p[h], p[k])
        return sp.expand(out + diff/(2*M))
    def L_stage2_x(fx):
        pfx = xs[2] + xs[3]
        out = 0
        for b in range(4):
            bm = sum(mu/3*(xs[bb]-xs[b]) for bb in range(4) if bb != b)
            bs = s*xs[b]*((1 if b >= 2 else 0) - pfx)
            out += (bm + bs)*sp.diff(fx, xs[b])
        diff = 0
        for b in range(4):
            for c in range(4):
                diff += xs[b]*((1 if b == c else 0) - xs[c])*sp.diff(fx, xs[b], xs[c])
        return sp.expand(out + diff/(2*M))
    subxtop = {xs[b]: x_expr[b] for b in range(4)}
    Hx = 2*xs[2]*xs[3] + 2*(xs[0]+xs[1])*(xs[2]+xs[3])  # =2p(1-p)
    # simpler exact H expression
    pfx = xs[2]+xs[3]; Hx = 2*pfx*(1-pfx)
    Qx = 2*(xs[0]*xs[1] + xs[2]*xs[3])
    Tx = 1 - sum(xi**2 for xi in xs)
    results = {}
    for name, fx in [("H", Hx), ("Q", Qx), ("T", Tx)]:
        fp = fx.subs(subxtop)
        Lfull = L_full(fp)
        L0 = L_stage2_x(fx).subs(subxtop)
        link = sp.expand(s*sum(d[b]*sp.diff(fx, xs[b]) for b in range(4)).subs(subxtop))
        expr = sp.simplify((Lfull - L0 - link).subs(a, 2*mu/3))
        results[name] = str(expr)
        assert expr == 0, (name, expr)
    # focal class drift exact: L_full(pf) - L_Stage2(pf) - s*D_fy = 0
    D = d[2] + d[3]
    expr = sp.simplify((L_full(pf_expr) - L_stage2_x(pfx).subs(subxtop) - s*D).subs(a, 2*mu/3))
    results["class_drift"] = str(expr)
    assert expr == 0, expr
    return results


def exact_chain_generator_moments(M, mu_t, s, r):
    """Evaluate exact focal generator terms from joint stationary chain haplotypes."""
    Q, H, pi, coins = wf_eight_haplotype(M, mu_t, s, r, return_dist=True)
    vals = {f: {"stage2": 0.0, "link": 0.0} for f in ("H", "Q", "T")}
    for (cc, _), pv in zip(coins, pi):
        fh = np.array(cc, float) / M
        x = np.array([fh[0]+fh[1], fh[2]+fh[3], fh[4]+fh[5], fh[6]+fh[7]])
        y = fh[1]+fh[3]+fh[5]+fh[7]
        d = np.array([fh[2*b+1] - x[b]*y for b in range(4)])
        p = x[2] + x[3]
        grads = {
            "H": np.array([0.0, 0.0, 2*(1-2*p), 2*(1-2*p)]),
            "Q": np.array([2*x[1], 2*x[0], 2*x[3], 2*x[2]]),
            "T": -2.0*x,
        }
        for f in vals:
            vals[f]["stage2"] += pv * focal_L_stage2(f, x, s, M, mu_t)
            vals[f]["link"] += pv * s * float(np.dot(d, grads[f]))
    out = {"Qco": Q, "Hf": H, "terms": vals,
           "residuals": {f: vals[f]["stage2"] + vals[f]["link"] for f in vals}}
    return out


def main():
    sim = pd.read_csv(OUT / "stage3_simulation_predictions.tsv", sep="\t")
    pred = pd.read_csv(OUT / "stage3_predictions.tsv", sep="\t")
    summary = pd.read_csv(OUT / "stage3_summary.tsv", sep="\t")
    budget = pd.read_csv(OUT / "stage3_suppression_budget.tsv", sep="\t")
    sens = pd.read_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t")
    conv = pd.read_csv(OUT / "stage3_simulation_convergence.tsv", sep="\t")
    val = pd.read_csv(OUT / "stage3_simulation_validation.tsv", sep="\t")
    det = pd.read_csv(OUT / "stage3_deterministic_limits.tsv", sep="\t")
    elval = pd.read_csv(OUT / "stage3_elasticity_validation.tsv", sep="\t")
    elval_s = pd.read_csv(OUT / "stage3_elasticity_validation_sensitivity.tsv", sep="\t")
    logrid = pd.read_csv(OUT / "stage3_simulation_linkage_off_grid.tsv", sep="\t")
    durval = pd.read_csv(OUT / "stage3_sensitivity_duration_validation.tsv", sep="\t")
    met = json.loads((OUT / "stage3_metrics.json").read_text())
    assert len(sim) == 185 == 37 * 5
    assert len(pred) == 185 and len(summary) == 30
    assert len(budget) == 74
    assert len(sens) == 72 and len(conv) == 10 and len(val) == 111
    NCS = np.logspace(4, 13, 37)
    assert np.allclose(sim.Nc.drop_duplicates().sort_values().to_numpy(), NCS, rtol=1e-9)
    # simulation inputs finite/positive
    for c in ("M_actual", "M_sim", "mu_sim", "Tgen", "mean_total", "se_total"):
        assert (sim[c] > 0).all(), c
    assert (sim.s_sim >= 0).all() and (sim.r_sim >= 0).all()
    assert (sim.M_sim >= 1000).all() and (sim.Tgen >= 300000).all()
    assert (sim.s_sim <= 0.031).all() and (sim.mu_sim <= 6e-5).all()
    assert (sim.r_sim <= 0.13).all()
    for sc in ("linked_direct", "linked_saturating"):
        assert (sim[sim.scenario == sc].s_sim > 0).all()
    # primary prediction table consistency
    for c in ("pi_ch", "pi_co", "pi_total", "beta_pi_total", "pi_ch_lo", "pi_ch_hi",
              "pi_co_lo", "pi_co_hi", "pi_total_lo", "pi_total_hi",
              "beta_pi_ch", "beta_pi_co", "beta_pi_total",
              "beta_pi_ch_lo", "beta_pi_ch_hi", "beta_pi_co_lo", "beta_pi_co_hi",
              "beta_pi_total_lo", "beta_pi_total_hi"):
        assert pred[c].notna().all(), c
    assert (pred.pi_ch >= 0).all() and (pred.pi_co >= 0).all() and (pred.pi_total > 0).all()
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-10, atol=1e-15)
    for c in ("pi_ch", "pi_co", "pi_total", "beta_pi_ch", "beta_pi_co", "beta_pi_total"):
        assert (pred[c + "_lo"] <= pred[c] + 1e-12).all(), c
        assert (pred[c] <= pred[c + "_hi"] + 1e-12).all(), c
    # component share elasticity identity
    sh_ch = pred.pi_ch / pred.pi_total; sh_co = pred.pi_co / pred.pi_total
    assert np.allclose(sh_ch + sh_co, 1.0, atol=1e-12)
    assert (sh_ch * pred.beta_pi_ch + sh_co * pred.beta_pi_co - pred.beta_pi_total).abs().max() <= 1e-8
    # unlinked/neutral primary predictions are exact Stage2 controls
    for sc, kind in [("neutral","neutral"),("unlinked_direct","direct"),("unlinked_saturating","saturating")]:
        sub = pred[pred.scenario == sc]
        for _, rr in sub.iterrows():
            u = unlinked_prediction(kind, float(rr.Nc), 1.0)
            assert abs(rr.pi_ch - u["pi_ch"]) <= 1e-11 and abs(rr.pi_co - u["pi_co"]) <= 1e-11
            assert abs(rr.pi_total - u["pi_total"]) <= 1e-11
    # raw MC validation against exact Stage2 (independent Kummer/Bessel path)
    if_rows = []
    max_val_rel = 0.0
    for _, rr in val.iterrows():
        kind = "neutral" if rr.scenario == "neutral" else ("direct" if rr.scenario == "unlinked_direct" else "saturating")
        ind = independent_stage2(kind, float(rr.Nc))
        relH = (ind["H"] - float(rr.exact_H)) / float(rr.exact_H)
        relQ = (ind["Q"] - float(rr.exact_Q)) / float(rr.exact_Q)
        relT = (ind["T"] - float(rr.exact_stage2_total)) / float(rr.exact_stage2_total)
        max_val_rel = max(max_val_rel, abs(relH), abs(relQ), abs(relT))
        assert abs(relH) <= 2e-6 and abs(relQ) <= 2e-6 and abs(relT) <= 2e-6
        assert abs(float(rr.relative_diff) - (float(rr.sim_total) - float(rr.exact_stage2_total)) / float(rr.exact_stage2_total)) <= 2e-9
        if_rows.append(dict(scenario=rr.scenario, Nc=float(rr.Nc), M=0.2*float(rr.Nc),
                            H_stored=float(rr.exact_H), H_independent=ind["H"],
                            Q_stored=float(rr.exact_Q), Q_independent=ind["Q"],
                            total_stored=float(rr.exact_stage2_total), total_independent=ind["T"],
                            rel_diff_H=relH, rel_diff_Q=relQ, rel_diff_total=relT,
                            s_eff_stored=float(unlinked_prediction(kind, float(rr.Nc),1.0)["s_eff"]),
                            s_eff_independent=ind["s_eff"]))
    ifdf = pd.DataFrame(if_rows)
    ifdf.to_csv(OUT / "stage3_independent_stage2_validation.tsv", sep="\t", index=False, float_format="%.12g")
    max_val_err = max_val_rel
    assert abs(val.relative_diff.mean() - met["simulation_validation"]["mean_relative_diff_unlinked_neutral"]) <= 1e-10
    assert abs(val.relative_diff.abs().max() - 0.0354445694337) < 1e-10
    assert abs(val.relative_diff.mean() - (-0.000106076107483)) < 1e-11
    assert abs(val.relative_diff.median() - 1.94235993e-05) < 1e-9
    assert abs(val.z_score.abs().max() - 3.10181030484) < 1e-8
    assert abs(val.relative_diff_H.abs().max() - 0.0323197792709) < 1e-9
    assert abs(val.relative_diff_Q.abs().max() - 0.0557015692096) < 1e-9
    assert abs(val.z_H.abs().max() - 6.33726672485) < 1e-8
    assert abs(val.z_Q.abs().max() - 3.26595632361) < 1e-8
    # spline calibration residual consistency (weighted cubic smoothing spline on component log ratios)
    piv = {s: sim[sim.scenario == s].sort_values("Nc").reset_index(drop=True) for s in sim.scenario.unique()}
    lognc = np.log(NCS)
    for kind in ("direct", "saturating"):
        U = piv["unlinked_" + kind]; L = piv["linked_" + kind]
        for comp, col, secol, mkey in [("H", "mean_H", "se_H", "resid_H"), ("Q", "mean_Q", "se_Q", "resid_Q")]:
            y = np.log(L[col].to_numpy() / U[col].to_numpy())
            sig = np.sqrt((L[secol].to_numpy()/L[col].to_numpy())**2 + (U[secol].to_numpy()/U[col].to_numpy())**2)
            spl = UnivariateSpline(lognc, y, w=1.0/sig, k=3, s=float(len(lognc)))
            rss = float(np.sum(((y - spl(lognc))/sig)**2))
            assert abs(rss - met["calibrated_spline_residuals"][kind][mkey]) <= 1e-7
            assert 0.0 < rss <= 60.0
    # suppression relative controls consistency
    for sc, kind in [("linked_direct","direct"),("linked_saturating","saturating")]:
        sub = pred[pred.scenario == sc]
        for _, rr in sub.iterrows():
            assert abs(rr.suppression_total_unlinked - (1.0 - rr.pi_total / rr.stage2_unlinked_pi_total)) <= 1e-10
            assert abs(rr.suppression_total_neutral - (1.0 - rr.pi_total / rr.stage2_neutral_pi_total)) <= 1e-10
            assert rr.suppression_total_unlinked_lo <= rr.suppression_total_unlinked + 1e-12
            assert rr.suppression_total_unlinked <= rr.suppression_total_unlinked_hi + 1e-12
            assert rr.suppression_total_neutral_lo <= rr.suppression_total_neutral + 1e-12
            assert rr.suppression_total_neutral <= rr.suppression_total_neutral_hi + 1e-12
    # budget, population-dependent suppression and no simultaneous qualification
    assert set(budget.bias_kind) == {"direct", "saturating"}
    assert budget.simultaneous_linked.sum() == 0
    assert budget.level_ok_linked.sum() == 28  # 14 per bias
    assert budget.elasticity_ok_linked.sum() == 26  # 13 per bias
    assert budget.beta_relation_residual.abs().max() <= 0.01
    assert met["suppression_budget"]["direct"]["level_ranges"][0]["n_points"] == 14
    assert met["suppression_budget"]["saturating"]["level_ranges"][0]["n_points"] == 14
    assert met["suppression_budget"]["direct"]["elasticity_ranges"][0]["n_points"] == 13
    assert met["suppression_budget"]["saturating"]["elasticity_ranges"][0]["n_points"] == 13
    for kind in ("direct", "saturating"):
        b = budget[budget.bias_kind == kind].sort_values("Nc").reset_index(drop=True)
        assert abs(b.required_level_suppression.max() - (0.9672090997635188 if kind=="direct" else 0.9672169630837898)) <= 1e-10
        assert b.required_profile_suppression.max() > 0.999
        assert b.required_profile_suppression.min() <= 1e-9
        # local slope requirement nonzero at intermediate Nc where beta_U > 0.1
        imid = np.argmin(abs(b.Nc - 1e6))
        assert b.required_dS_dlogN_low_at_S0.iloc[imid] > 0.5
        # profile target <= level target and max growth between grid points <= exp(0.1*delta lnN)
        Tprof = b.required_profile_target.to_numpy(); Uex = b.pi_total_unlinked_exact.to_numpy()
        assert (Tprof <= np.minimum(Uex, TARGET_LEVEL) + 1e-12).all()
        dz = np.log(1e9 / b.Nc.iloc[0]) * 0.25  # grid step log Nc = 0.25 ln 10
        dz = np.diff(np.log(b.Nc.to_numpy()))[0]
        assert (np.diff(np.log(Tprof)) <= 0.1 * dz + 1e-9).all()
        # where calibrated linked level holds, linked elasticity lower CI remains far above 0.1
        lo = b[b.level_ok_linked]
        assert len(lo) == 14 and (lo.beta_total_linked_lo > 0.4).all()
        # where calibrated linked elasticity holds, linked level is far above target
        hi = b[b.elasticity_ok_linked]
        assert len(hi) in (12, 13) and (hi.pi_total_linked_lo > 0.2).all()
        assert (b.required_profile_suppression - b.suppression_total).abs().max() > 0.9
    # deterministic exact M->infinity limits
    for _, row in det.iterrows():
        assert row.D_f_y == 0.0 and abs(row.pi_co - 0.5*(1-row.pi_ch)) <= 1e-12
        if row.bias_kind == "direct": assert abs(row.pi_total - 0.5010942339296804) < 1e-9
        else: assert abs(row.pi_total - 0.501214406589208) < 1e-9
    # convergence: halved rates; max |z| small, all within 3SE
    assert abs(conv.z_diff.abs().max() - 1.735269068) < 1e-8
    assert (conv.z_diff.abs() <= 2.0).sum() == 10
    assert abs(conv.diff_conv_minus_prod.abs().max() - 0.0271075037959) < 1e-10
    # convergence M_sim is exactly twice production M_sim for both bias kinds
    for _, cr in conv.iterrows():
        pr = sim[(sim.scenario == "linked_" + cr.bias_kind) & np.isclose(sim.Nc, cr.Nc)].iloc[0]
        assert int(cr.conv_M_sim) == 2 * int(pr.M_sim)
    assert abs(conv.conv_unlinked_relative_diff).max() <= 0.12
    # sensitivity responses include calibrated diversity and elasticity
    assert len(sens) == 72
    assert sens[["K_d","r_eff","suppression_total_vs_matched"]].notna().all().all()
    assert sens.K_d.between(0,1).all() and sens.r_eff.between(0,0.5).all()
    el = sens[sens.Nc.round(6) == 1e9]
    assert len(el) == 24 and el.beta_linked_estimate.notna().all()
    assert sens[sens.Nc.round(6) != 1e9].beta_linked_estimate.isna().all()
    assert (el.beta_linked_estimate - (el.beta_unlinked_exact + el.log_suppression_elasticity)).abs().max() <= 1e-10
    # exact symbolic generator decomposition
    sym = symbolic_generator_identity()
    # exact 8-hap chains: weak case, O(s^2), neutral r invariance; save table
    cases = [(4,.001,.01,0),(4,.001,.001,0),(4,.001,.0005,0),(4,.02,.2,0),
             (4,.02,.2,.5),(4,.005,.2,0),(5,.01,.2,0),(5,.01,.2,1),
             (4,.02,0,0),(4,.02,0,1)]
    refs = {}
    for M,mu_t,s_t,r_t in cases: refs.setdefault((M,mu_t,s_t), wf_eight_haplotype(M,mu_t,s_t,1.0))
    erows = []
    for M,mu_t,s_t,r_t in cases:
        Q,H = wf_eight_haplotype(M,mu_t,s_t,r_t); Q1,H1 = refs[(M,mu_t,s_t)]
        erows.append(dict(M=M,mu=mu_t,s=s_t,recomb=r_t,exact_Qco=Q,exact_Hf=H,
                          r1_Qco=Q1,r1_Hf=H1,
                          relative_suppression_Qco=1-Q/Q1,relative_suppression_total=1-(H+Q)/(H1+Q1)))
    exdf = pd.DataFrame(erows)
    exdf.to_csv(OUT / "stage3_small_eight_haplotype_validation.tsv", sep="\t", index=False, float_format="%.12g")
    wr = exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.001)&(exdf.recomb==0)].iloc[0]
    wr2 = exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.0005)&(exdf.recomb==0)].iloc[0]
    wratio = float(wr.relative_suppression_Qco / wr2.relative_suppression_Qco)
    wa = exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.01)&(exdf.recomb==0)].iloc[0]
    assert 3.5 <= wratio <= 4.5
    assert abs(wa.relative_suppression_Qco - 7.376809331161027e-07) <= 1e-12
    n0 = exdf[(exdf.M==4)&np.isclose(exdf.mu,.02)&(exdf.s==0)&(exdf.recomb==0)].iloc[0]
    n1 = exdf[(exdf.M==4)&np.isclose(exdf.mu,.02)&(exdf.s==0)&(exdf.recomb==1)].iloc[0]
    assert abs(n0.exact_Qco-n1.exact_Qco) <= 1e-12
    # direct simulator-vs-exact stationary validation at matched finite-M conventions
    from simulate import ensure_bin
    binp = ensure_bin()
    sim_cases = [
        ("fourbase", 4, .02, .2, 0.0, 5101),
        ("fourbase", 4, .02, 0.0, 0.0, 5202),
        ("eight", 4, .02, .2, 0.5, 5303),
        ("eight", 5, .01, .2, 0.5, 5404),
        ("eight", 4, .02, .2, 1.0, 5505),
    ]
    srows = []
    for j, (kind_sim, M, mu_t, s_t, r_t, seed) in enumerate(sim_cases):
        if kind_sim == "fourbase":
            Q,H = wf_four_base(M, mu_t, s_t); mode = 4; r_use = 0.0
        else:
            Q,H = wf_eight_haplotype(M, mu_t, s_t, r_t); mode = 8; r_use = r_t
        out = subprocess.check_output([str(binp), str(mode), str(M), repr(mu_t), repr(s_t), repr(r_use),
                                       "30000", "4000", str(seed), "0.2"], text=True).strip().split()
        st, sh, sq, seT, seH, seQ = [float(x) for x in out[:6]]
        exT = Q + H
        zT = (st - exT) / seT
        srows.append(dict(model=kind_sim, M=M, mu=mu_t, s=s_t, r_recomb=r_t,
                          exact_Qco=float(Q), exact_Hf=float(H), exact_total=float(exT),
                          sim_total=st, sim_H=sh, sim_Q=sq, se_total=seT, se_H=seH, se_Q=seQ,
                          z_total=zT, rel_diff_total=(st-exT)/exT))
        assert np.isfinite(st) and seT > 0 and abs(zT) <= 4.0 and abs((st-exT)/exT) < 0.025
    sdf = pd.DataFrame(srows)
    sdf.to_csv(OUT / "stage3_simulator_exact_validation.tsv", sep="\t", index=False, float_format="%.12g")
    # monomorphic event-shortcut validation: skip-on vs skip-off and exact neutral WF
    sk_rows = []
    Msk = 100; musk = 8.0e-5; Tsk = 30.0 / musk
    csk = 1.0 - 4.0 * musk / 3.0; msk = musk / 3.0
    Ask = (1.0 - 1.0 / Msk) * csk * csk
    Bsk = (1.0 - 1.0 / Msk) * (2 * csk * msk + 4 * msk * msk) + 1.0 / Msk
    exact_neutral_sk = 1.0 - Bsk / (1.0 - Ask)
    for skip_flag, sd in ((1, 7711), (0, 7722)):
        out = subprocess.check_output([str(binp), "4", str(Msk), repr(musk), "0", "0", "4096",
                                       repr(Tsk), str(sd), "0.2", str(skip_flag)], text=True).strip().split()
        st, sh, sq, seT, seH, seQ = [float(x) for x in out[:6]]
        sk_rows.append(dict(skip=int(skip_flag), M=Msk, mu=musk, Tgen=Tsk, replicates=4096,
                            exact_neutral_total=exact_neutral_sk, sim_total=st, se_total=seT,
                            z_vs_exact=(st - exact_neutral_sk) / seT,
                            rel_diff_vs_exact=(st - exact_neutral_sk) / exact_neutral_sk))
    skdf = pd.DataFrame(sk_rows)
    skdf.to_csv(OUT / "stage3_shortcut_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert skdf.z_vs_exact.abs().max() <= 4.0
    diff_sk = float(skdf.iloc[0].sim_total - skdf.iloc[1].sim_total)
    se_diff_sk = math.sqrt(float(skdf.iloc[0].se_total)**2 + float(skdf.iloc[1].se_total)**2)
    assert abs(diff_sk / se_diff_sk) <= 4.0
    assert abs(diff_sk) / exact_neutral_sk <= 0.004
    # exact joint-haplotype generator covariance forcing
    gm1 = exact_chain_generator_moments(4,.001,.01,0)
    gm2 = exact_chain_generator_moments(4,.02,.2,0)
    for gm in (gm1,gm2):
        for f in ("H","Q","T"):
            assert gm["terms"][f]["link"] < 0 and gm["terms"][f]["stage2"] > 0
    # linkage-off control: matched four-base vs eight-haplotype at physical max r=1/2 and r=1
    lo_rows = []
    for M in (4,5):
        Q4,H4 = wf_four_base(M,.02,.2)
        for rloc in (0.0,0.5,1.0):
            Q8,H8 = wf_eight_haplotype(M,.02,.2,rloc)
            lo_rows.append(dict(M=M,mu=.02,s=.2,r_recomb=rloc,fourbase_Qco=Q4,fourbase_Hf=H4,
                                eight_Qco=Q8,eight_Hf=H8,
                                abs_diff_Q=abs(Q8-Q4),abs_diff_H=abs(H8-H4),
                                relative_suppression_Q=1-Q8/Q4,
                                relative_suppression_total=1-(H8+Q8)/(H4+Q4)))
    lodf = pd.DataFrame(lo_rows)
    lodf.to_csv(OUT / "stage3_linkage_off_control.tsv", sep="\t", index=False, float_format="%.12g")
    assert lodf[lodf.r_recomb>=0.5].abs_diff_Q.max() < 1e-4 and lodf[lodf.r_recomb>=0.5].abs_diff_H.max() < 1e-4
    assert lodf[lodf.r_recomb==0].abs_diff_Q.max() > 1e-4
    # principal report-number assertions (calibrated predictions, budget, validation)
    def prow(sc, nc):
        return pred[(pred.scenario == sc) & np.isclose(pred.Nc, nc)].iloc[0]
    assert abs(prow("linked_direct", 1e9).pi_total - 0.2798202975) < 2e-9
    assert abs(prow("linked_saturating", 1e9).pi_total - 0.277608839417) < 2e-9
    assert abs(prow("linked_direct", 1e8).pi_total - 0.0573309324032) < 2e-9
    assert abs(prow("linked_saturating", 1e8).pi_total - 0.0570895130176) < 2e-9
    assert abs(prow("linked_direct", 1e8).suppression_total_unlinked - (-0.00947999761189)) < 2e-9
    assert abs(prow("linked_saturating", 1e8).suppression_total_unlinked - (-0.00122413960175)) < 2e-9
    assert abs(pred[pred.scenario=="linked_direct"].suppression_total_unlinked.max() - 9.4750960131e-05) < 1e-9
    assert abs(pred[pred.scenario=="linked_saturating"].suppression_total_unlinked.max() - 6.45003387589e-07) < 1e-9
    assert abs(pred[pred.scenario=="linked_direct"].suppression_total_unlinked.min() - (-0.0116557866534)) < 1e-9
    assert abs(pred[pred.scenario=="linked_saturating"].suppression_total_unlinked.min() - (-0.00153242816879)) < 1e-9
    assert abs(pred[pred.scenario=="linked_direct"].suppression_total_unlinked_hi.max() - 0.0471858310313) < 1e-9
    assert abs(pred[pred.scenario=="linked_saturating"].suppression_total_unlinked_hi.max() - 0.040354425693) < 1e-9
    assert abs(prow("unlinked_direct", 1e9).suppression_total_neutral - 0.479904685573) < 1e-9
    assert abs(prow("unlinked_saturating", 1e9).suppression_total_neutral - 0.479578139859) < 1e-9
    for kind in ("direct","saturating"):
        b = budget[budget.bias_kind==kind].sort_values("Nc").reset_index(drop=True)
        assert abs(b.required_profile_suppression.max() - (0.999841831178 if kind=="direct" else 0.999841880039)) < 1e-8
        assert abs(b.required_level_suppression.max() - (0.9672090997635188 if kind=="direct" else 0.9672169630837898)) < 1e-9
        assert abs(b.loc[np.isclose(b.Nc,1e6),"required_dS_dlogN_low_at_S0"].iloc[0] - (0.780703891401 if kind=="direct" else 0.796488333248)) < 1e-8
        assert abs(b.loc[np.isclose(b.Nc,1e5),"required_profile_suppression"].iloc[0] - (0.873993 if kind=="direct" else 0.873994)) < 2e-5
        assert abs(b.loc[np.isclose(b.Nc,1e6),"required_profile_suppression"].iloc[0] - (0.983066 if kind=="direct" else 0.983183)) < 2e-5
        assert abs(b.loc[np.isclose(b.Nc,1e8),"required_profile_suppression"].iloc[0] - (0.999185 if kind=="direct" else 0.999188)) < 2e-5
        assert abs((b.required_profile_suppression-b.suppression_total).abs().max() - (1.0112894379755 if kind=="direct" else 1.0005244307515)) < 1e-9
        assert b.beta_relation_residual.abs().max() <= 3e-5
        assert abs(b.iloc[-1].required_dS_dlogN_low_at_level - (-0.00327643376999 if kind=="direct" else -0.00327564935126)) < 1e-9
        assert b.iloc[-1].required_dS_dlogN_low_at_level_monotone == 0.0
        assert abs(b.required_dS_dlogN_low_at_S0.min() - (-0.0999189941832 if kind=="direct" else -0.0999190331157)) < 1e-9
        # necessary mechanistic s_eff threshold from rigorous pi_co lower bound
        assert abs(b.loc[np.isclose(b.Nc,1e6),"necessary_s_eff_pi_co_bound_profile"].iloc[0] - 2.50376465e-05) < 1e-10
        assert abs(b.necessary_s_eff_pi_co_bound_profile.max() - 2.56226203e-05) < 1e-10
        assert abs(b.loc[np.isclose(b.Nc,1e6),"necessary_s_eff_pi_co_bound_level"].iloc[0]) < 1e-12
        assert abs(met["suppression_budget"][kind]["necessary_s_eff_profile_at_Nc1e6_over_S0"] - 8.936527) < 1e-5
        assert abs(met["suppression_budget"][kind]["necessary_s_eff_profile_max_over_S0"] - 9.145318) < 1e-5
        assert abs(met["suppression_budget"][kind]["necessary_factor_Nc1e8_vs_local_upper95"] - (62.895901 if kind=="direct" else 17.6400488)) < 1e-5
        assert abs(met["suppression_budget"][kind]["necessary_factor_Nc1e8_vs_max_upper95"] - (15.0617552 if kind=="direct" else 17.6400488)) < 1e-5
    assert abs(met["simulation_validation"]["max_abs_relative_diff_unlinked_neutral"] - 0.0354445694337) < 1e-10
    assert abs(met["simulation_validation"]["mean_relative_diff_unlinked_neutral"] - (-0.000106076107483)) < 1e-11
    assert abs(met["simulation_validation"]["median_relative_diff"] - 1.94235993e-05) < 1e-9
    assert abs(met["simulation_validation"]["max_abs_z_H"] - 6.33726672485) < 1e-8
    assert abs(sens[sens.sweep=="s_scale"].suppression_total_vs_matched.min() - (-0.0301052757631)) < 1e-9
    assert abs(sens[sens.sweep=="s_scale"].suppression_total_vs_matched.max() - 0.0145436868392) < 1e-9
    assert abs(sens[sens.sweep=="separation"].suppression_total_vs_matched.min() - (-0.0263266395111)) < 1e-9
    assert abs(sens[sens.sweep=="separation"].suppression_total_vs_matched.max() - 0.03908652688) < 1e-9
    assert abs(sens[sens.sweep=="r_bp"].suppression_total_vs_matched.min() - (-0.0171971280196)) < 1e-9
    assert abs(sens[sens.sweep=="r_bp"].suppression_total_vs_matched.max() - 0.0409135226091) < 1e-9
    assert abs(sens[sens.sweep=="s_scale"].beta_linked_estimate.max() - 0.447138719913) < 1e-9
    # independent elasticity validation assertions
    assert len(elval) == 555 and len(elval_s) == 2
    assert abs(met["elasticity_validation"]["linked_total_interior_max_abs_diff"] - 0.0100778476859) < 1e-9
    assert met["elasticity_validation"]["linked_total_interior_max_rel_diff"] < 0.02
    assert abs(met["elasticity_validation"]["sensitivity_max_abs_z"] - 1.84092397299) < 1e-8
    assert (elval_s.z_raw_minus_stored.abs() <= 2.0).all()
    import run as runmod
    dln_v = float(np.diff(np.log(NCS))[0])
    unit_val, _ = runmod.log_fd_derivative(NCS, np.zeros(len(NCS)), dln_v)
    assert np.allclose(unit_val, 1.0, atol=1e-11)
    lt = elval[(elval.scenario=="linked_direct") & (elval.component=="pi_total")].sort_values("Nc")
    assert abs(lt.iloc[-1].beta_fd_calibrated - 0.000110456350098) < 1e-9
    assert abs(lt.iloc[-1].beta_stored - 0.00011533568815) < 1e-9
    # grid-level physical r=0.5 linkage-off control assertions
    assert len(logrid) == 74
    assert np.allclose(logrid.r_sim, 0.5)
    assert abs(logrid.abs_relative_diff.max() - 0.041008432126) < 1e-9
    assert abs(logrid[logrid.Nc > 1e8].abs_relative_diff.max() - 0.033763029387) < 1e-9
    assert abs(logrid.diff_8hap_r05_minus_4base.abs().max() - 0.007172023132) < 1e-9
    assert abs(logrid.z_diff.abs().max() - 3.06401405651) < 1e-9
    assert np.isfinite(logrid.eight_total).all() and np.isfinite(logrid.se_eight_total).all()
    # sensitivity duration/initialization convergence checks
    assert len(durval) == 3
    assert (np.isclose(durval.Tgen_long, 2.0 * durval.Tgen_short)).all()
    assert durval.z_diff.abs().max() <= 2.0
    assert durval.unlinked_rel_change_long_minus_short.abs().max() < 0.03
    assert durval.linked_rel_change_long_minus_short.abs().max() < 0.03
    # distinct-seed audit for primary scenario/replicate streams
    from simulate import splitmix64 as _sm
    mask = (1 << 64) - 1; A_seed = 0x9e3779b97f4a7c15
    all_seeds = []
    for i in range(37):
        for j in range(5):
            base = _sm(1000003 * (1000 * i + j + 1) + 17)
            for rrep in range(128):
                arg = base ^ ((A_seed * (rrep + 1)) & mask)
                all_seeds.append(_sm(arg))
    assert len(set(all_seeds)) == len(all_seeds) == 37 * 5 * 128
    # source checks for derive metrics
    assert met["simulation_convergence"]["max_abs_z_diff"] <= 3.5
    assert abs(met["simulation_convergence"]["max_abs_z_diff"] - conv.z_diff.abs().max()) <= 1e-10
    assert abs(met["simulation_convergence"]["max_abs_diff_prod_vs_conv_suppression"] - conv.diff_conv_minus_prod.abs().max()) <= 1e-10
    out = {
        "simulation_rows": int(len(sim)), "primary_prediction_rows": int(len(pred)),
        "independent_stage2_validation": {"rows": int(len(ifdf)), "max_relative_error": float(max_val_err),
                                          "method": "logit-coordinate numerical quadrature with analytic tails plus mpmath Bessel saturation fixed point"},
        "max_independent_exact_vs_stored_relative": float(max_val_err),
        "simulation_validation": met["simulation_validation"],
        "convergence": met["simulation_convergence"],
        "symbolic_generator_identity": sym,
        "simulator_exact_validation": sdf.to_dict(orient="records"),
        "shortcut_validation": skdf.to_dict(orient="records"),
        "sensitivity_duration_validation": durval.to_dict(orient="records"),
        "primary_seed_audit": {"streams": len(all_seeds), "unique_streams": len(set(all_seeds))},
        "component_validation_metrics": {k: met["simulation_validation"][k] for k in
             ("max_abs_relative_diff_H","max_abs_relative_diff_Q","max_abs_z_H","max_abs_z_Q")},
        "budget_derivative_interval_note": "actual lower dS/dlogNc endpoints retained (negative when beta_U<0.1); *_monotone columns separately clip at 0 under an additional monotonicity assumption",
        "exact_chain_validation": {"cases": int(len(exdf)), "weak_auditor_Q_suppression": float(wa.relative_suppression_Qco),
                                   "weak_scaling_ratio_s_vs_s_over_2": float(wratio),
                                   "neutral_r_invariance": float(abs(n0.exact_Qco-n1.exact_Qco)),
                                   "max_Q_suppression": float(exdf.relative_suppression_Qco.max()),
                                   "max_total_suppression": float(exdf.relative_suppression_total.max())},
        "linkage_off_control": lodf.to_dict(orient="records"),
        "exact_chain_generator_moments": {"weak": gm1, "intermediate": gm2},
        "deterministic_limits": det.to_dict(orient="records"),
        "calibrated_spline_residuals": met["calibrated_spline_residuals"],
        "no_simultaneous_points": True,
        "all_checks_passed": True,
    }
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    (OUT / "stage3_validation.json").write_text(json.dumps(san(out), indent=2) + "\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("symbolic_generator_identity","exact_chain_generator_moments","deterministic_limits","linkage_off_control","calibrated_spline_residuals")}, indent=2))

if __name__ == "__main__":
    main()
