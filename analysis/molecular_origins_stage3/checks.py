#!/usr/bin/env python3
"""Independent checks and exact-generator validation for Stage 3."""
from __future__ import annotations
import itertools, json, math
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.special import hyp1f1
from scipy.linalg import solve
from scipy.optimize import brentq
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
import model as m
from model import (
    MU, U, DELTA, S0, A_CLASS, NU_IDENTITY, FREQ, LENS, TARGET_LEVEL,
    tract_kernel, r_physical, r_effective, suppression_scales,
    unlinked_prediction, unlinked_elasticities, linked_interval, linked_elasticities,
    continuous_level_root, continuous_beta_root, ENVELOPE_MULTIPLIER, ENVELOPE_CAP,
)


def independent_H_class(M, s_eff, mu=MU):
    alpha = 4.0 * M * mu / 3.0
    gamma = 2.0 * M * s_eff
    if gamma == 0.0:
        return alpha / (2.0 * alpha + 1.0)
    if gamma < 20.0:
        return float(alpha / (2 * alpha + 1) * hyp1f1(alpha + 1, 2 * alpha + 2, gamma) /
                     hyp1f1(alpha, 2 * alpha, gamma))
    with mp.workdps(55):
        a = mp.mpf(alpha); g = mp.mpf(gamma)
        return float(a / (2 * a + 1) * mp.hyp1f1(a + 1, 2 * a + 2, g) /
                     mp.hyp1f1(a, 2 * a, g))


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
    pred = pd.read_csv(OUT / "stage3_predictions.tsv", sep="\t")
    summ = pd.read_csv(OUT / "stage3_summary.tsv", sep="\t")
    budget = pd.read_csv(OUT / "stage3_suppression_budget.tsv", sep="\t")
    sens = pd.read_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t")
    det = pd.read_csv(OUT / "stage3_deterministic_limits.tsv", sep="\t")
    met = json.loads((OUT / "stage3_metrics.json").read_text())
    assert len(pred) == 225 == 5 * 45
    assert set(pred.scenario) == {"neutral","unlinked_direct","unlinked_saturating","linked_direct","linked_saturating"}
    for c in ("pi_ch","pi_co","pi_total","beta_pi_total","M","s_eff"):
        assert pred[c].notna().all(), c
    # bounds and monotonicity
    link = pred[pred.linkage == "on"]
    assert (np.isclose(link.pi_total, link.pi_ch + link.pi_co, rtol=1e-11, atol=1e-15)).all()
    for c in ("pi_ch","pi_co","pi_total"):
        assert (link[c+"_lower"] <= link[c+"_nominal"] + 1e-15).all()
        assert (link[c+"_nominal"] <= link[c+"_upper"] + 1e-15).all()
        assert np.allclose(link[c], link[c+"_nominal"], rtol=1e-11, atol=1e-15)
    assert (link.S_base > 0).all() and link.S_base.max() <= 0.01
    assert (link.S_envelope <= ENVELOPE_CAP + 1e-15).all()
    assert np.allclose(link.S_envelope, np.minimum(ENVELOPE_CAP, ENVELOPE_MULTIPLIER*link.S_base), rtol=1e-10, atol=1e-15)
    assert np.allclose(link.S_nominal, link.S_base)
    # matched unlinked baseline / sensitivity denominator fix
    for kind in ("direct","saturating"):
        base = unlinked_prediction(kind, 1e9, 1.0)
        row = link[(link.scenario == "linked_" + kind) & np.isclose(link.Nc, 1e9)].iloc[0]
        assert abs(row.pi_total_upper - base["pi_total"]) <= 1e-12
        ssrow = sens[(sens.bias_kind == kind) & (sens.sweep == "s_scale") & np.isclose(sens.s_scale, 0.01)].iloc[0]
        matched = unlinked_prediction(kind, 1e9, 0.01)
        assert abs(ssrow.matched_pi_total_unlinked - matched["pi_total"]) <= 1e-12
        # old bug used unscaled unlinked baseline in the denominator; fixed matched suppression is positive and <cap
        assert ssrow.S_nominal > 0 and ssrow.S_envelope > 0
        assert abs(ssrow.S_nominal - (1.0 - linked_interval(kind,1e9,s_scale=0.01)["pi_total_nominal"] / matched["pi_total"])) <= 1e-12
        assert abs(ssrow.pi_total_unlinked - ssrow.matched_pi_total_unlinked) <= 1e-12
    # tract kernel / recombination / recoveries
    K = [tract_kernel(d) for d in [0,1,20,725,2000]]
    assert abs(K[0]-1.0)<=1e-15 and all(K[i]>=K[i+1] for i in range(len(K)-1))
    assert abs(K[1]-0.951493867612213)<=1e-12 and abs(K[2]-0.4202949826328322)<=1e-12
    assert r_physical(0)==0.0 and abs(r_effective(0)-0.0)<=1e-15
    assert abs(r_effective(1)-3.91743258165711e-07)<=1e-15
    # neutral recovery: s_eff=0 gives S_base=0 and linked=unlinked exactly
    for kind in ("direct","saturating"):
        r0 = linked_interval(kind, 1e9, s_scale=0.0)
        u0 = unlinked_prediction("neutral", 1e9, 1.0)
        assert r0["S_base"] == 0.0 and r0["S_envelope"] == 0.0
        assert abs(r0["pi_total_lower"] - u0["pi_total"]) <= 1e-15
        # linkage-off recovery: exact r_eff=1 boundary yields zero suppression; physical max r_bp=0.5 residual < 2e-6
        s_at_1 = suppression_scales(1e8, 1e-6, 1.0)
        assert s_at_1 == (0.0, 0.0, 0.0)
        roff = linked_interval(kind, 1e9, d=1.0, r_bp=0.5)
        assert abs(roff["r_eff"] - 0.5) <= 1e-6
        assert roff["S_envelope"] <= 2e-6
        assert abs(roff["pi_total_lower"] - roff["pi_total_upper"]) / roff["pi_total_upper"] <= 2e-6
    # independent pointwise evaluator for unlinked Stage2 formulas
    max_h_err = 0.0
    for _, r in pred.iterrows():
        u = r
        s_eff = float(r.s_eff)
        H_ind = independent_H_class(float(r.M), s_eff)
        beta = 2.0*float(r.M)*MU/3.0
        Q_ind = (1.0-H_ind)*beta/(2.0*beta+1.0)
        max_h_err = max(max_h_err, abs(H_ind-float(r.pi_ch if r.linkage=="off" else r.pi_ch_upper)))
        assert abs(H_ind-float(r.pi_ch if r.linkage=="off" else r.pi_ch_upper)) <= 5e-11
        assert abs(Q_ind-float(r.pi_co if r.linkage=="off" else r.pi_co_upper)) <= 5e-11
    # independent elasticity check
    el_err = 0.0
    for kind in ("neutral","direct","saturating"):
        sc = "neutral" if kind=="neutral" else "unlinked_"+kind
        for Nc in (1e6,1e8,1e9,1e10):
            row = pred[(pred.scenario==sc)&np.isclose(pred.Nc,Nc)].iloc[0]
            vals = []
            for off in (-3,-2,-1,1,2,3):
                N = Nc*math.exp(off*2e-3)
                u = unlinked_prediction(kind,N,1.0)
                # independent H/Q evaluation
                H = independent_H_class(u["M"], u["s_eff"])
                beta = 2*u["M"]*MU/3
                T = H+(1-H)*beta/(2*beta+1)
                vals.append(math.log(T))
            d = (-vals[0]+9*vals[1]-45*vals[2]+45*vals[3]-9*vals[4]+vals[5])/(60*2e-3)
            el_err = max(el_err, abs(d-row.beta_pi_total))
            assert abs(d-row.beta_pi_total) <= 5e-6
    # exact symbolic generator decomposition
    sym_results = symbolic_generator_identity()
    # exact joint stationary chain checks (including auditor weak case)
    exact_rows = []
    cases = [(4,0.001,0.01,0.0),(4,0.001,0.001,0.0),(4,0.001,0.0005,0.0),
             (4,0.02,0.2,0.0),(4,0.02,0.2,0.5),(4,0.005,0.2,0.0),
             (5,0.01,0.2,0.0),(5,0.01,0.2,1.0),(4,0.02,0.0,0.0),(4,0.02,0.0,1.0)]
    # precompute unlinked references for unique (M,mu,s) with r=1
    refs = {}
    for M,mu_t,s_t,r_t in cases:
        key = (M,mu_t,s_t)
        if key not in refs:
            refs[key] = wf_eight_haplotype(M,mu_t,s_t,1.0)
    for M,mu_t,s_t,r_t in cases:
        Q,H = wf_eight_haplotype(M,mu_t,s_t,r_t)
        Q1,H1 = refs[(M,mu_t,s_t)]
        supQ = 1.0 - Q/Q1
        supH = 1.0 - H/H1
        supT = 1.0 - (H+Q)/(H1+Q1)
        a_t = 2.0*mu_t/3.0
        Sbase = (1.0-math.exp(-2.0*a_t/(s_t+r_t))) if s_t>0 else 0.0
        Senv = min(ENVELOPE_CAP, ENVELOPE_MULTIPLIER*Sbase)
        exact_rows.append(dict(M=M, mu=mu_t, s=s_t, recomb=r_t, exact_Qco=Q, exact_Hf=H,
            unlinked_Qco=Q1, unlinked_Hf=H1, suppression_Qco=supQ, suppression_Hf=supH,
            suppression_total=supT, S_base_test=Sbase, S_envelope_test=Senv,
            exact_over_Sbase=(supT/Sbase if Sbase>0 else np.nan),
            envelope_covers=bool(supT <= Senv + 1e-15)))
    exdf = pd.DataFrame(exact_rows)
    exdf.to_csv(OUT / "stage3_small_eight_haplotype.tsv", sep="\t", index=False, float_format="%.12g")
    exdf.to_csv(OUT / "stage3_small_eight_haplotype_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert exdf.envelope_covers.all()
    assert exdf[exdf.S_base_test > 0].exact_over_Sbase.max() < 0.03, exdf.exact_over_Sbase.max()
    # exact weak-selection second-order check (ratio ~4)
    weak_aud = exdf[(exdf.M==4)&np.isclose(exdf.mu,0.001)&np.isclose(exdf.s,0.01)&(exdf.recomb==0)].iloc[0]
    weak_s1 = exdf[(exdf.M==4)&np.isclose(exdf.mu,0.001)&np.isclose(exdf.s,0.001)&(exdf.recomb==0)].iloc[0]
    weak_s2 = exdf[(exdf.M==4)&np.isclose(exdf.mu,0.001)&np.isclose(exdf.s,0.0005)&(exdf.recomb==0)].iloc[0]
    weak_ratio = float(weak_s1.suppression_Qco/weak_s2.suppression_Qco)
    assert 3.5 <= weak_ratio <= 4.5, weak_ratio
    # neutral invariance to r
    n0 = exdf[(exdf.M==4)&np.isclose(exdf.mu,0.02)&(exdf.s==0)&(exdf.recomb==0)].iloc[0]
    n1 = exdf[(exdf.M==4)&np.isclose(exdf.mu,0.02)&(exdf.s==0)&(exdf.recomb==1.0)].iloc[0]
    assert abs(n0.exact_Qco-n1.exact_Qco)<=1e-12 and abs(n0.exact_Hf-n1.exact_Hf)<=1e-12
    # exact joint-haplotype generator terms at weak test and strong test
    gen_moments = {}
    for label, (M,mu_t,s_t,r_t) in [("weak_auditor_case",(4,0.001,0.01,0.0)),
                                    ("intermediate",(4,0.02,0.2,0.0))]:
        gm = exact_chain_generator_moments(M,mu_t,s_t,r_t)
        gen_moments[label] = gm
        for f in ("H","Q","T"):
            # Discrete WF stationary law differs from the continuous diffusion by O(mu,s,r);
            # the symbolic identity is exact at generator level; here we verify the direct
            # joint-haplotype covariance term is nonzero and negative for suppression.
            assert gm["terms"][f]["link"] < 0.0 and gm["terms"][f]["stage2"] > 0.0, (label,f,gm)
        # linkage forcing opposes the Stage2 positive mutation/drift term; residual is
        # recorded as discrete-vs-diffusion discrepancy, not reconstructed from a closure
    # continuous roots
    for kind in ("direct","saturating"):
        for bname, fn, target in [
            ("level_upper_root_Nc", lambda: continuous_level_root(kind,1.0,"upper"), TARGET_LEVEL),
            ("level_lower_root_Nc", lambda: continuous_level_root(kind,1.0,"lower"), TARGET_LEVEL),
        ]:
            rv = met["continuous_roots"][kind][bname]
            # verify residual from reevaluating model
            if bname == "level_upper_root_Nc":
                assert abs(unlinked_prediction(kind,rv)["pi_total"] - target) <= 2e-7
            else:
                assert abs(linked_interval(kind,rv)["pi_total_lower"] - target) <= 2e-7
        for bname, bound in [("beta_unlinked_root_Nc","unlinked"),("beta_nominal_root_Nc","nominal"),("beta_lower_root_Nc","lower")]:
            rv = met["continuous_roots"][kind][bname]
            el = linked_elasticities(kind,rv,h=1e-5)
            val = el["beta_pi_total_"+bound] if bound!="unlinked" else el["beta_pi_total_unlinked"]
            assert abs(val - 0.1) <= 2e-5, (kind,bname,val)
    # deterministic fixed-point limits and product fixed-point residual
    for _, row in det.iterrows():
        assert row.D_f_y == 0.0
        assert abs(row.focal_S_frequency - row.neighbor_S_frequency) <= 1e-12
        if row.bias_kind == "direct":
            assert abs(row.pi_total - 0.5010942334698072) < 1e-9
        else:
            assert abs(row.pi_total - 0.501214406589208) < 1e-9
        assert abs(row.pi_co - 0.5*(1-row.pi_ch)) < 1e-12
    # budget structural assertions
    assert len(budget) == 90
    assert budget.simultaneous_unlinked.sum()==0 and budget.simultaneous_nominal.sum()==0 and budget.simultaneous_lower.sum()==0
    for kind in ("direct","saturating"):
        b = met["suppression_budget"][kind]
        assert b["simultaneous_upper_points"]==0 and b["simultaneous_nominal_points"]==0 and b["simultaneous_lower_points"]==0
        assert b["shortfall_ratio_min_positive"] > 1.0, (kind,b["shortfall_ratio_min_positive"])
        assert b["required_suppression_max"] > 0.96
        assert b["S_envelope_max"] < 0.25
        assert b["min_beta_lower_where_level_lower_ok"] > 0.55
        assert b["min_pi_total_lower_where_elasticity_lower_ok"] > 0.35
    # key report numbers programmatically asserted
    assert abs(met["suppression_budget"]["saturating"]["S_envelope_max"] - 0.21053817066883918) < 1e-9
    assert abs(met["suppression_budget"]["saturating"]["required_suppression_max"] - 0.9672169630837898) < 1e-9
    assert abs(met["continuous_roots"]["saturating"]["level_upper_root_Nc"] - 23500546.5) < 1e2
    assert abs(met["continuous_roots"]["saturating"]["beta_unlinked_root_Nc"] - 7279288750.0) < 1e3
    # output validation
    out = {
        "predictions_rows": int(len(pred)),
        "independent_H_Q_max_error": float(max_h_err),
        "independent_elasticity_max_error": float(el_err),
        "symbolic_generator_identity": sym_results,
        "exact_chain_generator_moments": gen_moments,
        "exact_chain_validation": {
            "cases": int(len(exdf)),
            "envelope_all_covered": bool(exdf.envelope_covers.all()),
            "max_exact_over_S_base": float(exdf[exdf.S_base_test>0].exact_over_Sbase.max()),
            "weak_auditor_case_exact_Q_suppression": float(weak_aud.suppression_Qco),
            "weak_auditor_case_exact_total_suppression": float(weak_aud.suppression_total),
            "weak_auditor_case_S_envelope_test": float(weak_aud.S_envelope_test),
            "weak_scaling_s001_exact_Q_suppression": float(weak_s1.suppression_Qco),
            "weak_scaling_ratio_s_vs_s_over_2": float(weak_ratio),
            "neutral_r_invariance_abs": float(abs(n0.exact_Qco-n1.exact_Qco)),
        },
        "matched_sensitivity_s_scale_001": sens[(sens.sweep=="s_scale")&(sens.bias_kind=="saturating")&np.isclose(sens.s_scale,0.01)][["S_base","S_nominal","S_envelope","pi_total_unlinked","pi_total_nominal"]].to_dict(orient="records"),
        "continuous_roots": met["continuous_roots"],
        "deterministic_limits": det.to_dict(orient="records"),
        "no_simultaneous_points_envelope": True,
        "all_checks_passed": True,
    }
    (OUT / "stage3_validation.json").write_text(json.dumps(out, indent=2, default=str) + "\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("symbolic_generator_identity","exact_chain_generator_moments","deterministic_limits")}, indent=2, default=str))


if __name__ == "__main__":
    main()
