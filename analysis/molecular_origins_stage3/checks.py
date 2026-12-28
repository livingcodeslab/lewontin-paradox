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
    tract_kernel, r_physical, r_effective, q_lower_bound,
    unlinked_prediction, unlinked_elasticities,
    continuous_level_root, continuous_beta_root,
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
    pred=pd.read_csv(OUT/'stage3_predictions.tsv',sep='\t')
    budget=pd.read_csv(OUT/'stage3_suppression_budget.tsv',sep='\t')
    sens=pd.read_csv(OUT/'stage3_linkage_sensitivity.tsv',sep='\t')
    det=pd.read_csv(OUT/'stage3_deterministic_limits.tsv',sep='\t')
    met=json.loads((OUT/'stage3_metrics.json').read_text())
    assert len(pred)==135==3*45
    assert set(pred.scenario)=={'neutral','unlinked_direct','unlinked_saturating'}
    for c in ('pi_ch','pi_co','pi_total','beta_pi_total','M','s_eff'):
        assert pred[c].notna().all(), c
    # exact generator lower bound respected (rigorous)
    for _,r in pred.iterrows():
        lb=q_lower_bound(float(r.M),float(r.s_eff))
        assert r.pi_co >= lb*(1-1e-10) - 1e-15, (r.scenario,r.Nc,r.pi_co,lb)
    # independent pointwise and elasticity evaluator
    maxerr=0.0
    for _,r in pred.iterrows():
        Hi=independent_H_class(float(r.M),float(r.s_eff)); beta=2*float(r.M)*MU/3
        Qi=(1-Hi)*beta/(2*beta+1)
        maxerr=max(maxerr,abs(Hi-r.pi_ch),abs(Qi-r.pi_co))
        assert abs(Hi-r.pi_ch)<=5e-11 and abs(Qi-r.pi_co)<=5e-11
    elerr=0.0
    for kind in ('neutral','direct','saturating'):
        sc='neutral' if kind=='neutral' else 'unlinked_'+kind
        for Nc in (1e6,1e8,1e9,1e10):
            row=pred[(pred.scenario==sc)&np.isclose(pred.Nc,Nc)].iloc[0]
            vals=[]
            for off in (-3,-2,-1,1,2,3):
                u=unlinked_prediction(kind,Nc*math.exp(off*2e-3),1.0)
                H=independent_H_class(u['M'],u['s_eff']); beta=2*u['M']*MU/3
                vals.append(math.log(H+(1-H)*beta/(2*beta+1)))
            d=(-vals[0]+9*vals[1]-45*vals[2]+45*vals[3]-9*vals[4]+vals[5])/(60*2e-3)
            elerr=max(elerr,abs(d-row.beta_pi_total)); assert abs(d-row.beta_pi_total)<=5e-6
    # tract/recomb kernel and finite lengths
    K=[tract_kernel(d) for d in [0,1,20,725,2000]]
    assert abs(K[0]-1.0)<=1e-15 and all(K[i]>=K[i+1] for i in range(len(K)-1))
    assert abs(K[1]-0.951493867612213)<=1e-12 and abs(K[2]-0.4202949826328322)<=1e-12
    assert r_physical(0)==0.0 and r_effective(0)==0.0
    assert abs(r_effective(1)-3.91743258165711e-07)<=1e-15
    # symbolic exact generator decomposition
    sym=symbolic_generator_identity()
    # exact chain validation including weak auditor case and matched four-base linkage-off
    exact_cases=[(4,.001,.01,0),(4,.001,.001,0),(4,.001,.0005,0),(4,.02,.2,0),
                 (4,.02,.2,.5),(4,.005,.2,0),(5,.01,.2,0),(5,.01,.2,1),
                 (4,.02,0,0),(4,.02,0,1)]
    refs={}
    for M,mu_t,s_t,r_t in exact_cases:
        refs.setdefault((M,mu_t,s_t),wf_eight_haplotype(M,mu_t,s_t,1.0))
    erows=[]
    for M,mu_t,s_t,r_t in exact_cases:
        Q,H=wf_eight_haplotype(M,mu_t,s_t,r_t); Q1,H1=refs[(M,mu_t,s_t)]
        erows.append(dict(M=M,mu=mu_t,s=s_t,recomb=r_t,exact_Qco=Q,exact_Hf=H,
            unlinked_Qco=Q1,unlinked_Hf=H1,relative_suppression_Qco=1-Q/Q1,
            relative_suppression_total=1-(H+Q)/(H1+Q1)))
    exdf=pd.DataFrame(erows)
    exdf.to_csv(OUT/'stage3_small_eight_haplotype_validation.tsv',sep='\t',index=False,float_format='%.12g')
    # weak scaling O(s^2)
    w1=exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.001)&(exdf.recomb==0)].iloc[0]
    w2=exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.0005)&(exdf.recomb==0)].iloc[0]
    wrat=float(w1.relative_suppression_Qco/w2.relative_suppression_Qco)
    assert 3.5<=wrat<=4.5, wrat
    wa=exdf[(exdf.M==4)&np.isclose(exdf.mu,.001)&np.isclose(exdf.s,.01)&(exdf.recomb==0)].iloc[0]
    # neutral r invariance
    n0=exdf[(exdf.M==4)&np.isclose(exdf.mu,.02)&(exdf.s==0)&(exdf.recomb==0)].iloc[0]
    n1=exdf[(exdf.M==4)&np.isclose(exdf.mu,.02)&(exdf.s==0)&(exdf.recomb==1)].iloc[0]
    assert abs(n0.exact_Qco-n1.exact_Qco)<=1e-12
    # Matched four-base chain linkage-off control. In the discrete WF, r=1 still
    # leaves a small sampling-LD coupling because selection acts before recomb;
    # the discrepancy is at most 6.9e-5 and its M-scaling is undetermined.
    diffs={}
    for Moff in (4,5):
        Q4,H4=wf_four_base(Moff,.02,.2)
        Q8,H8=wf_eight_haplotype(Moff,.02,.2,1.0)
        diffs[Moff]=max(abs(Q4-Q8),abs(H4-H8))
    assert max(diffs.values()) < 1e-4, diffs
    linkage_off_diff=diffs[5]
    # exact joint-haplotype covariance forcing and signs
    gen_moments={}
    for label,(M,mu_t,s_t,r_t) in [('weak_auditor_case',(4,.001,.01,0)),('intermediate',(4,.02,.2,0))]:
        gm=exact_chain_generator_moments(M,mu_t,s_t,r_t); gen_moments[label]=gm
        for f in ('H','Q','T'):
            assert gm['terms'][f]['link']<0 and gm['terms'][f]['stage2']>0
    # exact chain sensitivity sweep M=4 mu=.02 s=.2 varying r, and M=4 mu=.02 r=0 varying s
    srows=[]
    for r in [0,.05,.1,.25,.5,1.0]:
        Q,H=wf_eight_haplotype(4,.02,.2,r); Q1,H1=wf_eight_haplotype(4,.02,.2,1.0)
        srows.append(dict(sweep='recombination',M=4,mu=.02,s=.2,r=r,relative_Q_supp=1-Q/Q1,
                          relative_total_supp=1-(H+Q)/(H1+Q1)))
    for s_t in [.001,.01,.05,.1,.2]:
        Q,H=wf_eight_haplotype(4,.02,s_t,0); Q1,H1=wf_eight_haplotype(4,.02,s_t,1.0)
        srows.append(dict(sweep='selection',M=4,mu=.02,s=s_t,r=0,relative_Q_supp=1-Q/Q1,
                          relative_total_supp=1-(H+Q)/(H1+Q1)))
    sdf=pd.DataFrame(srows); sdf.to_csv(OUT/'stage3_exact_chain_sensitivity.tsv',sep='\t',index=False,float_format='%.12g')
    # continuous roots and diagnostic budget
    for kind in ('direct','saturating'):
        lr=met['continuous_roots'][kind]['level_unlinked_root_Nc']
        br=met['continuous_roots'][kind]['beta_unlinked_root_Nc']
        assert abs(unlinked_prediction(kind,lr)['pi_total']-TARGET_LEVEL)<=2e-7
        assert abs(unlinked_elasticities(kind,br,1.0,h=1e-5)['beta_pi_total']-0.1)<=2e-5
        b=budget[budget.bias_kind==kind]
        assert b.simultaneous_unlinked.sum()==0
        assert b.required_total_suppression.max()>0.967
        assert b.level_ok_unlinked.sum()==22 and b.elasticity_ok_unlinked.sum()==13
    # deterministic limits
    for _,row in det.iterrows():
        assert row.D_f_y==0.0 and abs(row.pi_co-0.5*(1-row.pi_ch))<=1e-12
        if row.bias_kind=='direct': assert abs(row.pi_total-0.5010942339296804)<1e-9
        else: assert abs(row.pi_total-0.501214406589208)<1e-9
    out={'predictions_rows':int(len(pred)),'independent_H_Q_max_error':float(maxerr),
         'independent_elasticity_max_error':float(elerr),
         'symbolic_generator_identity':sym,
         'exact_chain_generator_moments':gen_moments,
         'exact_chain_validation':{'cases':int(len(exdf)),
            'weak_auditor_Q_suppression':float(wa.relative_suppression_Qco),
            'weak_auditor_total_suppression':float(wa.relative_suppression_total),
            'weak_scaling_ratio_s_vs_s_over_2':float(wrat),
            'neutral_r_invariance':float(abs(n0.exact_Qco-n1.exact_Qco)),
            'linkage_off_four_vs_eight_diff_M4':float(diffs[4]),'linkage_off_four_vs_eight_diff_M5':float(diffs[5]),
            'max_exact_Q_suppression':float(exdf.relative_suppression_Qco.max()),
            'max_exact_total_suppression':float(exdf.relative_suppression_total.max())},
         'diagnostic_budget':met['diagnostic_budget'],
         'continuous_roots':met['continuous_roots'],
         'deterministic_limits':det.to_dict(orient='records'),
         'q_lower_bound_respected':True,
         'status':'unresolved_across_intermediate_finite_population',
         'all_checks_passed':True}
    (OUT/'stage3_validation.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('symbolic_generator_identity','exact_chain_generator_moments','deterministic_limits')},indent=2,default=str))
if __name__=='__main__': main()
