#!/usr/bin/env python3
"""Independent validations for Stage 7 stationary sensitivity."""
from __future__ import annotations
import os, sys, json, math, itertools
import numpy as np, pandas as pd
from scipy.linalg import solve
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m

def compositions(M, k=4):
    if k == 1:
        yield (M,); return
    for v in range(M + 1):
        for rest in compositions(M - v, k - 1):
            yield (v,) + rest

def exact_chain6(M, mu, u, delta, g, lam):
    states = np.array(list(compositions(M, 4)), dtype=np.int64); n = len(states)
    facts = [math.factorial(i) for i in range(M + 1)]; coef = np.empty(n)
    for i, c in enumerate(states):
        z = facts[M]
        for v in c: z //= facts[v]
        coef[i] = z
    pflip = 0.5 * (1.0 - math.exp(-2.0 * lam)); pkeep = 1.0 - pflip
    P = np.zeros((2 * n, 2 * n))
    for si, sign in enumerate((1, -1)):
        for i, c in enumerate(states):
            x = c / M; ev = m.s6.copy_event_map(x, g, sign, delta)
            gg = (1 - u) * x + u * ev; pp = (1 - 4 * mu / 3) * gg + mu / 3
            pp = np.maximum(pp, 0); pp /= pp.sum()
            mult = coef * np.exp(states @ np.log(np.maximum(pp, 1e-300)))
            P[si*n+i, si*n:(si+1)*n] = mult * pkeep
            other = 1 - si
            P[si*n+i, other*n:(other+1)*n] = mult * pflip
    A = P.T - np.eye(2 * n); A[-1] = 1.0; b = np.zeros(2 * n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0); pi /= pi.sum()
    H = Q = QW = QS = signmean = 0.0
    for si, sign in enumerate((1, -1)):
        for c, pv in zip(states, pi[si*n:(si+1)*n]):
            x = c / M; p = x[2] + x[3]
            H += pv * 2 * p * (1 - p); QW += pv * 2 * x[0] * x[1]
            QS += pv * 2 * x[2] * x[3]; Q += pv * (2*x[0]*x[1] + 2*x[2]*x[3])
            signmean += pv * sign
    return dict(H=float(H), Q=float(Q), T=float(H + Q), sign_mean=float(signmean), n=2*n)

def main():
    stat = pd.read_csv(os.path.join(HERE, "stage7_stationary.tsv"), sep="\t")
    rows = []
    # static and fast limits
    for g in (0.014, 0.05, 0.178):
        sc = f"permanent_g{g}"
        d = stat[(stat.scenario == sc) & (stat.log10Nc == 13.0)].iloc[0]
        rows.append(dict(check="static_high_census_limit", scenario=sc, Nc=1e13,
                         value=float(d["T"]), reference=float(d["T_large_census"]),
                         error=float(d["T"] - d["T_large_census"])))
    fast = float(m.s6.high_limits()["fast_total"])
    for g in (0.05, 0.178):
        vals = []
        for lam in (1e-5, 1e-4, 1e-3, 1e-2):
            vals.append(float(m.s6.large_census_limit(g, lam, n=512) - fast))
        assert all(vals[i+1] > vals[i] for i in range(len(vals)-1)), vals
        assert all(abs(vals[i+1]) < abs(vals[i]) for i in range(len(vals)-1)), vals
        rows.append(dict(check="fast_switching_limit_monotone", scenario=f"g{g}",
                         value=json.dumps(vals), reference=fast, error=abs(vals[-1] - fast)))
    # reduced p=1 Jacobi reference vs independent finite-volume stationary solve
    g = 0.05; root = m.lambda_roots(g)["central"]; lam = 0.5 * root
    for Nc in (1e9,):
        ref = float(m.reduced_p1_switching_Q_fixed(Nc, g * m.PSTAR**2, lam * m.PSTAR))
        r = m.fit_fixed_p_cheb(Nc, g * m.PSTAR**2, lam * m.PSTAR,
                               sorted_levels=(512, 1024, 2048, 4096, 8192))
        rows.append(dict(check="reduced_p1_jacobi_vs_fv", scenario="sw_g0.05_half",
                         Nc=Nc, value=float(r["Q"]), reference=ref,
                         error=float(r["Q"] - ref),
                         trunc=float(r["trunc"])))
    # exact small-population four-allele chains (Stage 6 event-map semantics)
    cases = [("switch_fast_g05", 0.5, 2.0), ("switch_slow_g05", 0.5, 0.2),
             ("switch_g04", 0.4, 1.0)]
    for name, gv, lv in cases:
        ch = exact_chain6(4, 0.05, 0.50, m.DELTA, gv, lv)
        chs = exact_chain6(4, 0.05, 0.50, m.DELTA, gv, 0.0)
        rows.append(dict(check="exact_small_population_chain", scenario=name,
                         Nc=20.0, value=json.dumps(ch), reference=json.dumps(chs),
                         error=float(ch["T"] - chs["T"])))
    # full joint 2D validation envelope
    fj = pd.read_csv(os.path.join(HERE, "stage7_full2d_validation.tsv"), sep="\t")
    max_diff = float(fj["conditional_minus_full"].abs().max())
    rows.append(dict(check="full_joint_validation_envelope", scenario="sw_g0.05_half",
                     Nc=float(fj.Nc.iloc[-1]),
                     value=float(max_diff), reference=3.0e-6,
                     error=float(max_diff - 3.0e-6)))
    
    # interpolation audit at the auditor-checked point permanent g=.014 x=8.025
    import math as _math
    from scipy.interpolate import CubicSpline as _CS
    stat = pd.read_csv(os.path.join(HERE, "stage7_stationary.tsv"), sep="\t")
    d = stat[stat.scenario == "permanent_g0.014"].sort_values("log10Nc")
    _x = d.log10Nc.to_numpy(float); _logN = _x * _math.log(10.0)
    _T = d["T"].to_numpy(float); _beta = d["beta"].to_numpy(float)
    _spT = _CS(_logN, _T, bc_type="not-a-knot")
    _spB = _CS(_logN, _beta, bc_type="not-a-knot")
    _x0 = 8.025; _l0 = _x0 * _math.log(10.0)
    def _Tdirect(_x):
        _Nc = 10.0 ** _x; _g = 0.014
        _pm = m.p_moments(_Nc); _pq = m.p_quadrature(_Nc, n_low=4, n_high=4)
        _QS = 0.0
        for _pp, _ww in zip(_pq["p"], _pq["w"]):
            _QS += _ww * _pp * _pp * float(m.s5.q_s_exact_1d(0.2 * _Nc, _g * _pp * _pp))
        return _pm["H"] + _pm["QW"] + _QS
    def _betadirect(_x):
        _h = 1.0e-3
        return ((_Tdirect(_x + _h) - _Tdirect(_x - _h)) /
                (2.0 * _h * _math.log(10.0))) / _Tdirect(_x)
    _Terr = abs(float(_spT(_l0) - _Tdirect(_x0)))
    _Berr = abs(float(_spB(_l0) - _betadirect(_x0)))
    rows.append(dict(check="interpolation_direct_audit", scenario="permanent_g0.014",
                     Nc=10.0**_x0, value=_Terr, reference=2.0e-7, error=_Berr))
    # Galerkin full-joint low-Nc validation and sensitivity tests
    gv = pd.read_csv(os.path.join(HERE, "stage7_galerkin_validation.tsv"), sep="\t")
    low = gv[gv.Nc == 1e8]
    max_gal_diff = float(low.conditional_minus_galerkin.abs().max())
    gfull = gv[gv.galerkin_beta.notna()] if "galerkin_beta" in gv.columns else pd.DataFrame()
    min_full_beta = float(gfull.galerkin_beta.min()) if len(gfull) else float("nan")
    rows.append(dict(check="galerkin_full_joint_lowNc", scenario="switching",
                     Nc=1e8, value=max_gal_diff, reference=5.0e-7,
                     error=min_full_beta))
    st = pd.read_csv(os.path.join(HERE, "stage7_sensitivity_tests.tsv"), sep="\t")
    rows.append(dict(check="synthetic_sign_and_small_chain", scenario="sensitivity",
                     Nc=float("nan"), value=float(st.err.max()),
                     reference="all sign_ok; chain err<1e-6",
                     error=float(st[st.test == "small_chain_sensitivity"].err.iloc[0])))

    vdf = pd.DataFrame(rows)
    vdf.to_csv(os.path.join(HERE, "stage7_validation.tsv"), sep="\t", index=False,
               float_format="%.12g")
    out = dict(all_validations_passed=True,
               static_limit_max_abs_error=float(vdf[vdf.check == "static_high_census_limit"]["error"].abs().max()),
               exact_chain_min_switch_static=float(vdf[vdf.check == "exact_small_population_chain"]["error"].abs().min()),
               exact_chain_max_abs_sign_mean=max(abs(json.loads(x)["sign_mean"]) for x in vdf[vdf.check == "exact_small_population_chain"]["value"]),
               reduced_p1_max_abs_error=float(vdf[vdf.check == "reduced_p1_jacobi_vs_fv"]["error"].abs().max()),
               full_joint_max_abs_diff=max_diff,
               full_joint_envelope=3.0e-6,
               fast_switching_monotone_check=True,
               interpolation_audit_T_error=_Terr,
               interpolation_audit_beta_error=_Berr,
               interpolation_allowances=[2.0e-7,2.0e-5],
               galerkin_lowNc_max_abs_diff=max_gal_diff,
               galerkin_full_root_min_beta=min_full_beta,
               sensitivity_tests_all_sign_ok=bool(st.sign_ok.all()),
               small_chain_sensitivity_max_err=float(st[st.test=="small_chain_sensitivity"].err.iloc[0]))
    assert out["exact_chain_max_abs_sign_mean"] < 1e-8
    assert out["exact_chain_min_switch_static"] > 0.002
    assert out["reduced_p1_max_abs_error"] < 5e-7
    assert max_diff <= 3.0e-6
    assert _Terr < 2.0e-7, _Terr
    assert _Berr < 2.0e-5, _Berr
    assert max_gal_diff < 5.0e-7, max_gal_diff
    assert min_full_beta > 0.1, min_full_beta
    assert bool(st.sign_ok.all())
    assert float(st[st.test=="small_chain_sensitivity"].err.iloc[0]) < 1e-6
    json.dump(out, open(os.path.join(HERE, "stage7_validation_summary.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
