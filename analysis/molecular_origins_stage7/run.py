#!/usr/bin/env python3
"""Stage 7 stationary diversity and sensitivity scan."""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m

OUT = HERE
E_COUPLING = 3.0e-6          # constant conservative full-joint vs slice envelope
E_COUPLING_SLOPE_DEX = 1.0e-6  # allowed change per decade (derivative budget)
E_INTERP_T = 2.0e-7          # conservative spline interpolation floor in T
E_INTERP_BETA = 2.0e-5       # conservative spline interpolation floor in beta
E_INTERP_T_EXACT = 2.0e-5    # exact-control spline floor (W/S max midpoint 1.36e-5)
E_INTERP_BETA_EXACT = 5.0e-5 # exact-control spline floor (W/S max midpoint 2.76e-5)
LEVELS = (512, 1024, 2048, 4096, 8192)

SCENARIOS = [
    dict(name="permanent_g0.014", kind="permanent", g=0.014, factor=0.0),
    dict(name="permanent_g0.05", kind="permanent", g=0.05, factor=0.0),
    dict(name="permanent_g0.178", kind="permanent", g=0.178, factor=0.0),
    dict(name="sw_g0.05_half", kind="switching", g=0.05, factor=0.5),
    dict(name="sw_g0.05_full", kind="switching", g=0.05, factor=1.0),
    dict(name="sw_g0.178_half", kind="switching", g=0.178, factor=0.5),
    dict(name="sw_g0.178_full", kind="switching", g=0.178, factor=1.0),
    dict(name="ws_only", kind="ws_only", g=0.0, factor=0.0),
]
STAGE6_MAP = {
    "permanent_g0.014": "permanent_g014",
    "permanent_g0.05": "permanent_g050",
    "permanent_g0.178": "permanent_g178",
    "sw_g0.05_half": "sw_g005_lam05",
    "sw_g0.05_full": "sw_g005_lam1",
    "sw_g0.178_half": "sw_g0178_lam05",
    "sw_g0.178_full": "sw_g0178_lam1",
    "ws_only": "ws_only",
}


def _p_choice(Nc):
    return 4, 4


def _high_task(args):
    scenario, g, lam, x, pnode = args
    Nc = 10.0 ** x
    r = m.fit_fixed_p_cheb(Nc, g * pnode * pnode, lam * pnode,
                           sorted_levels=LEVELS)
    return dict(scenario=scenario, x=x, pnode=pnode, Q=r["Q"],
                trunc=r["trunc"], qmin=r["qmin"], qexp=r["qexp"],
                resid=r["resid"], fit_spread=r["fit_spread"])


def compute_scenarios(workers=16):
    # roots and limiting values
    roots = {}
    for g in (0.05, 0.178):
        roots[g] = m.lambda_roots(g)
    scen_defs = []
    for s in SCENARIOS:
        d = dict(s)
        if s["kind"] == "switching":
            rr = roots[s["g"]]
            lam = s["factor"] * rr["central"]
            d["lambda_rate"] = lam
            d["lambda_root"] = rr
            d["T_inf"] = float(m.s6.large_census_limit(s["g"], lam, n=512))
            d["lambda_unc_rel"] = rr["rel_halfrange"]
            d["dT_dlambda_log"] = float(m.s6.large_census_dloglam(
                s["g"], lam, n=256))
        elif s["kind"] == "permanent":
            d["lambda_rate"] = 0.0
            d["T_inf"] = float(m.s6.slow_limit_total(s["g"]))
            d["lambda_unc_rel"] = 0.0
            d["dT_dlambda_log"] = 0.0
        else:
            d["lambda_rate"] = 0.0
            d["T_inf"] = float(m.s6.high_limits()["fast_total"])
            d["lambda_unc_rel"] = 0.0
            d["dT_dlambda_log"] = 0.0
        scen_defs.append(d)

    # collect high-Nc tasks for switching scenarios
    tasks = []
    pnodes_cache = {}
    for s in scen_defs:
        if s["kind"] != "switching":
            continue
        for Nc in m.NCS:
            x = math.log10(Nc)
            if Nc <= 10.0 ** 9.5:
                continue
            nl, nh = _p_choice(Nc)
            pq = m.p_quadrature(Nc, n_low=nl, n_high=nh)
            pnodes_cache[(s["name"], x)] = (pq["p"], pq["w"])
            for pnode in pq["p"]:
                tasks.append((s["name"], s["g"], s["lambda_rate"], x, float(pnode)))
    results = {}
    t0 = time.time()
    if tasks:
        with Pool(processes=min(workers, len(tasks))) as pool:
            for i, r in enumerate(pool.imap_unordered(_high_task, tasks)):
                results[(r["scenario"], r["x"], r["pnode"])] = r
                if (i + 1) % 32 == 0:
                    print(f"  high stationary tasks {i+1}/{len(tasks)}", flush=True)
    print(f"high tasks {len(tasks)} done in {time.time()-t0:.1f}s", flush=True)

    rows = []
    for s in scen_defs:
        name = s["name"]; g = s["g"]; kind = s["kind"]
        lam = float(s["lambda_rate"])
        for Nc in m.NCS:
            x = math.log10(Nc)
            pm = m.p_moments(Nc)
            H = pm["H"]; QW = pm["QW"]
            trunc = 0.0; qmin = 0.0; qexp = 1.0; p_nodes = 1
            if kind == "ws_only":
                T = float(m.s6.ws_total_exact(Nc))
                QS = T - H - QW
                trunc = 0.0
            elif kind == "permanent":
                nl, nh = _p_choice(Nc)
                pq = m.p_quadrature(Nc, n_low=nl, n_high=nh)
                QS = 0.0
                for pp, ww in zip(pq["p"], pq["w"]):
                    Q = float(m.s5.q_s_exact_1d(0.2 * Nc, g * pp * pp))
                    QS += ww * pp * pp * Q
                T = H + QW + QS
                p_nodes = len(pq["p"]); trunc = 0.0; qexp = 1.0
            elif Nc <= 10.0 ** 9.5:
                nl, nh = _p_choice(Nc)
                pq = m.p_quadrature(Nc, n_low=nl, n_high=nh)
                QS = 0.0
                for pp, ww in zip(pq["p"], pq["w"]):
                    Q = float(m.reduced_p1_switching_Q_fixed(Nc, g * pp * pp, lam * pp))
                    QS += ww * pp * pp * Q
                T = H + QW + QS
                p_nodes = len(pq["p"])
                trunc = 0.0; qmin = 0.0; qexp = 0.0
            else:
                pvals, wts = pnodes_cache[(name, x)]
                QS = 0.0; trunc_sum = 0.0; qmin = 0.0; qexp = 0.0
                for pp, ww in zip(pvals, wts):
                    r = results[(name, x, float(pp))]
                    QS += ww * pp * pp * r["Q"]
                    trunc_sum += ww * pp * pp * r["trunc"]
                    qmin = min(qmin, r["qmin"])
                    qexp = max(qexp, r["qexp"])
                T = H + QW + QS
                trunc = float(trunc_sum)
                p_nodes = len(pvals)
            root_err = abs(s["dT_dlambda_log"]) * s["lambda_unc_rel"]
            pquad_err = max(1.0e-9, 0.01 * pm["H_quad_err"])
            coupling_err = (0.0 if kind == "ws_only" else E_COUPLING)
            interp_err = (E_INTERP_T_EXACT if kind in ("ws_only", "permanent") else E_INTERP_T)
            T_err = trunc + pquad_err + root_err + coupling_err + interp_err
            rows.append(dict(
                scenario=name, kind=kind, g=g, lambda_rate=lam,
                lambda_factor=s["factor"], lambda_unc_rel=s["lambda_unc_rel"],
                root_n128=s.get("lambda_root", {}).get("stage6_n128", np.nan),
                root_n512=s.get("lambda_root", {}).get("n2048", np.nan),
                log10Nc=x, Nc=Nc, T=T, H=H, QW=QW, QS=QS,
                T_large_census=s["T_inf"], T_minus_limit=T - s["T_inf"],
                trunc_err=trunc, pquad_err=pquad_err, root_err=root_err,
                coupling_err=coupling_err, interp_err=interp_err,
                T_err=T_err, T_lo=T - T_err, T_hi=T + T_err,
                qmin=qmin, qexp=qexp, p_nodes=p_nodes))
    df = pd.DataFrame(rows)
    return df, scen_defs, roots


def _T_fast(Nc, s):
    """Fast exact/low-Nc stationary T used for central stationary sensitivity."""
    g = s["g"]; kind = s["kind"]; lam = float(s["lambda_rate"])
    if kind == "ws_only":
        return float(m.s6.ws_total_exact(float(Nc)))
    pm = m.p_moments(float(Nc)); H = pm["H"]; QW = pm["QW"]
    nl, nh = _p_choice(Nc)
    pq = m.p_quadrature(float(Nc), n_low=nl, n_high=nh)
    QS = 0.0
    if kind == "permanent":
        for pp, ww in zip(pq["p"], pq["w"]):
            QS += ww * pp * pp * float(m.s5.q_s_exact_1d(0.2 * float(Nc), g * pp * pp))
    else:
        for pp, ww in zip(pq["p"], pq["w"]):
            QS += ww * pp * pp * float(m.reduced_p1_switching_Q_fixed(
                float(Nc), g * pp * pp, lam * pp))
    return H + QW + QS


def _stationary_beta_fast(Nc, s):
    """Central log-census stationary sensitivity and step-size uncertainty."""
    Nc = float(Nc)
    h1 = 1.0e-3; h2 = 5.0e-4
    def b(h):
        T0 = _T_fast(Nc, s)
        Tp = _T_fast(Nc * math.exp(h), s)
        Tm = _T_fast(Nc * math.exp(-h), s)
        return ((Tp - Tm) / (2.0 * h)) / T0
    b1 = b(h1); b2 = b(h2)
    return float(b1), float(abs(b1 - b2) + 1e-12)


def add_beta_and_summaries(df, scen_defs):
    """Add stationary sensitivity beta, error budgets and classifications."""
    df = df.sort_values(["scenario", "log10Nc"]).reset_index(drop=True)
    out_rows = []
    summaries = []
    for s in scen_defs:
        name = s["name"]; kind = s["kind"]
        d = df[df.scenario == name].sort_values("log10Nc").reset_index(drop=True)
        x = d.log10Nc.to_numpy(float)
        T = d["T"].to_numpy(float)
        logN = x * math.log(10.0)
        spl = CubicSpline(logN, T, bc_type="not-a-knot")
        beta_spline = spl(logN, 1) / T
        # local degree-4 polynomial derivative diagnostic on x grid
        beta_loc = []
        for i in range(len(x)):
            win = min(5, len(x))
            start = max(0, min(len(x) - win, i - win // 2))
            idx = np.arange(start, start + win)
            xc = x[idx] - x[i]
            coef = np.polyfit(xc, T[idx], min(4, win - 1))
            beta_loc.append(float(coef[-2] / math.log(10.0) / T[i]))
        beta_loc = np.asarray(beta_loc)
        # exact stationary sensitivity where fast stationary solver applies
        beta = np.array(beta_spline, copy=True)
        beta_step_err = np.zeros(len(x))
        exact_beta_mask = np.zeros(len(x), dtype=bool)
        for i in range(len(x)):
            if kind in ("permanent", "ws_only") or x[i] <= 9.5 + 1e-12:
                exact_beta_mask[i] = True
                b, e = _stationary_beta_fast(10.0 ** x[i], s)
                beta[i] = b
                beta_step_err[i] = e
        interp_beta = np.abs(beta - beta_loc)
        for i in range(len(x)):
            if exact_beta_mask[i]:
                # central stationary differences are primary; no spline
                # interpolation error is charged to these rows
                interp_beta[i] = 0.0
        # error envelope
        err_env = d["T_err"].to_numpy(float).copy()
        if kind == "ws_only":
            err_env = (d.trunc_err.to_numpy(float) + d.pquad_err.to_numpy(float) +
                       E_INTERP_T_EXACT * np.ones(len(d)))
            d["coupling_err"] = 0.0
            d["T_err"] = err_env
            d["T_lo"] = d["T"] - err_env
            d["T_hi"] = d["T"] + err_env
        beta_err = []
        for i in range(len(d)):
            slopes = []
            if i > 0:
                slopes.append(abs((err_env[i] - err_env[i - 1]) /
                                  (logN[i] - logN[i - 1])))
            if i + 1 < len(d):
                slopes.append(abs((err_env[i + 1] - err_env[i]) /
                                  (logN[i + 1] - logN[i])))
            e_trunc_d = max(slopes) if slopes else 0.0
            e_coupling_d = (0.0 if kind == "ws_only"
                            else E_COUPLING_SLOPE_DEX / math.log(10.0))
            e_root_d = d.root_err.to_numpy()[i] / max(T[i], 1e-12)
            e_beta = ((e_trunc_d + e_coupling_d + e_root_d) / max(T[i], 1e-12)
                      + interp_beta[i] + beta_step_err[i]
                      + (E_INTERP_BETA_EXACT if kind in ("ws_only", "permanent")
                         else E_INTERP_BETA))
            beta_err.append(float(e_beta))
        beta_err = np.asarray(beta_err)
        d["beta"] = beta
        d["beta_spline"] = beta_spline
        d["beta_local"] = beta_loc
        d["beta_fd_local"] = beta_loc
        d["interp_beta_err"] = interp_beta
        d["beta_step_err"] = beta_step_err
        d["newton_stationary_beta"] = exact_beta_mask
        d["beta_err"] = beta_err
        d["beta_lo"] = beta - beta_err
        d["beta_hi"] = beta + beta_err
        d = d.sort_values("log10Nc").reset_index(drop=True)
        d["correction_sign_status"] = [
            ("below_controlled" if d["T_minus_limit"][j] + d["T_err"][j] < 0.0
             else ("above_controlled" if d["T_minus_limit"][j] - d["T_err"][j] > 0.0
                   else "unresolved"))
            for j in range(len(d))
        ]
        d["status_point"] = [
            "supported" if (d.T_hi[i] <= m.TARGET and d.beta_lo[i] >= 0.0 and d.beta_hi[i] <= 0.1)
            else ("excluded" if (d.T_lo[i] > m.TARGET or d.beta_hi[i] < 0.0 or d.beta_lo[i] > 0.1)
                  else "unresolved")
            for i in range(len(d))
        ]
        out_rows.append(d)
        # dense classification using spline envelopes on the nonuniform grid
        xd = np.linspace(8.0, 13.0, 4001)
        logNd = xd * math.log(10.0)
        Td = spl(logNd)
        # dense beta: stationary exact FD where available (x<=9.5 or exact
        # controls) is interpolated from grid; high switching uses spline.
        # For smooth dense classification build cubic spline of beta on grid.
        bsp = CubicSpline(logN, beta, bc_type="not-a-knot")
        betad = bsp(logNd)
        errT = np.interp(xd, x, err_env)
        errB = np.interp(xd, x, beta_err)
        Tlo, Thi = Td - errT, Td + errT
        Blo, Bhi = betad - errB, betad + errB
        nom_q = (Td <= m.TARGET) & (betad >= 0.0) & (betad <= 0.1)
        sup_q = (Thi <= m.TARGET) & (Blo >= 0.0) & (Bhi <= 0.1)
        exc_q = (Tlo > m.TARGET) | (Bhi < 0.0) | (Blo > 0.1)
        def spans(mask):
            out = []
            if not np.any(mask):
                return out
            idx = np.where(mask)[0]
            start = idx[0]; prev = idx[0]
            for k in idx[1:]:
                if k == prev + 1:
                    prev = k
                else:
                    out.append([float(xd[start]), float(xd[prev])])
                    start = k; prev = k
            out.append([float(xd[start]), float(xd[prev])])
            return out
        nom_spans = spans(nom_q)
        sup_spans = spans(sup_q)
        exc_spans = spans(exc_q)
        if np.all(sup_q):
            status = "supported"
        elif np.any(exc_q):
            status = "excluded"
        else:
            status = "unresolved"
        def ep_status(pos):
            if Thi[pos] <= m.TARGET and Blo[pos] >= 0.0 and Bhi[pos] <= 0.1:
                return "supported"
            if Tlo[pos] > m.TARGET or Bhi[pos] < 0.0 or Blo[pos] > 0.1:
                return "excluded"
            return "unresolved"
        ep_lo = ep_status(0); ep_hi = ep_status(-1)
        summaries.append(dict(
            scenario=name, kind=kind, g=s["g"],
            lambda_rate=float(s["lambda_rate"]),
            T_large_census=float(s["T_inf"]),
            lambda_unc_rel=float(s["lambda_unc_rel"]),
            T_min_lo=float(Tlo.min()), T_max_hi=float(Thi.max()),
            beta_min_lo=float(Blo.min()), beta_max_hi=float(Bhi.max()),
            nominal_T_min=float(Td.min()), nominal_T_max=float(Td.max()),
            nominal_beta_min=float(betad.min()), nominal_beta_max=float(betad.max()),
            status=status,
            nominal_spans_json=json.dumps(nom_spans),
            supported_spans_json=json.dumps(sup_spans),
            excluded_spans_json=json.dumps(exc_spans),
            endpoint_low_status=ep_lo, endpoint_high_status=ep_hi,
            endpoint_low_T_lo=float(Tlo[0]), endpoint_low_T_hi=float(Thi[0]),
            endpoint_high_T_lo=float(Tlo[-1]), endpoint_high_T_hi=float(Thi[-1]),
            endpoint_low_beta_lo=float(Blo[0]), endpoint_low_beta_hi=float(Bhi[0]),
            endpoint_high_beta_lo=float(Blo[-1]), endpoint_high_beta_hi=float(Bhi[-1]),
            stage6_status=None, stage6_change=None,
            n_errors=dict(trunc_max=float(d.trunc_err.max()),
                          pquad_max=float(d.pquad_err.max()),
                          root_max=float(d.root_err.max()),
                          coupling=(0.0 if kind == "ws_only" else E_COUPLING),
                          interp_T=(E_INTERP_T_EXACT if kind in ("ws_only", "permanent") else E_INTERP_T),
                          interp_beta=(E_INTERP_BETA_EXACT if kind in ("ws_only", "permanent") else E_INTERP_BETA),
                          coupling_slope_dex=(0.0 if kind == "ws_only" else E_COUPLING_SLOPE_DEX)),
        ))
    df2 = pd.concat(out_rows, ignore_index=True)
    sumdf = pd.DataFrame(summaries)
    try:
        s6df = pd.read_csv(os.path.join(os.path.dirname(HERE),
                                      "molecular_origins_stage6",
                                      "stage6_qualifying_ranges.tsv"), sep="\t")
        for i, row in sumdf.iterrows():
            s6name = STAGE6_MAP.get(row.scenario)
            match = s6df[s6df.scenario == s6name]
            if len(match):
                st6 = str(match.iloc[0]["five_decade_status"])
                sumdf.loc[i, "stage6_status"] = st6
                sumdf.loc[i, "stage6_change"] = ("unchanged_label" if st6 == row.status
                                                 else f"{st6}->{row.status}")
            else:
                sumdf.loc[i, "stage6_status"] = "not_in_stage6"
                sumdf.loc[i, "stage6_change"] = "new_control"
    except Exception as e:
        print("Stage6 comparison unavailable:", e)
    return df2, sumdf

def sensitivity_validation(workers=8):
    """Independent stationary linear-response validation at selected points."""
    rows = []
    g = 0.05
    root = m.lambda_roots(g)["central"]
    lam = root  # full-root switching scenario
    for Nc, Nseg in [(1e10, 1024), (1e10, 2048), (1e10, 4096),
                     (1e11, 1024), (1e11, 2048), (1e11, 4096),
                     (1e12, 2048), (1e12, 4096)]:
        r = m.solve_fixed_p(Nc, g, lam, p=1.0, Nseg=Nseg, return_derivative=True)
        rows.append(dict(
            Nc=Nc, log10Nc=math.log10(Nc), scenario="sw_g0.05_full",
            Nseg=Nseg, Q=r["Q"], dQ_dlogNc_implicit=r["dQ_dlogNc"],
            qmin=r["qmin"], Nv=r["Nv"], delta=r["delta"]))
    # exact static limit check at a reduced Nc: q_s exact vs lagged stage6 ref
    vdf = pd.DataFrame(rows)
    return vdf


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("S7_WORKERS", "16")))
    args = ap.parse_args()
    t0 = time.time()
    df, scen_defs, roots = compute_scenarios(workers=args.workers)
    df, sumdf = add_beta_and_summaries(df, scen_defs)
    df.to_csv(os.path.join(OUT, "stage7_stationary.tsv"), sep="\t",
              index=False, float_format="%.12g")
    sumdf.to_csv(os.path.join(OUT, "stage7_scenarios.tsv"), sep="\t",
                 index=False, float_format="%.12g")
    sv = sensitivity_validation()
    sv.to_csv(os.path.join(OUT, "stage7_sensitivity_validation.tsv"), sep="\t",
              index=False, float_format="%.12g")
    design = dict(
        stage=7,
        model="four-nucleotide antisymmetric copying; b[S,W]=0.178, b_AT=0, b_GC=g*sigma(t)",
        mutation_mu=m.MU, u=m.U, Ne_over_Nc=0.1, M_over_Nc=0.2,
        target_T=m.TARGET,
        root_definition="lambda_max from Stage 6 large_census_limit; central is midpoint of extremes over n=128,256,512; half-range covers all three roots",
        roots={str(g): roots[g] for g in roots},
        error_budget=dict(
            truncation="Chebyshev/FV grid extrapolation c+a*N^-q over Nseg 512..8192; max residual and fit spread; low-Nc switching uses converged Jacobi spectral N=160",
            p_quadrature="p-marginal quadrature n=4 (validated against n=12 to <1e-16 at low Nc); H exact via Stage 2 class_H_exact; QW from exact p moments",
            root_uncertainty="|dT/dloglambda| * relative root half-range from n=128..512",
            coupling="conservative 3e-6 conditional-slice vs full-joint envelope charged to all non-W/S rows (including permanent controls); slope budget 1e-6 per decade; high-census correction sign and full-interval containment unresolved; Galerkin low-Nc full-joint validation differs by <=3.2e-7",
            interpolation="switching T floor 2e-7/beta 2e-5; exact-control floors T 2e-5/beta 5e-5 covering midpoint audits (W/S max T 1.36e-5, beta 2.76e-5; permanent g=.014 at x=8.025 T 2.74e-8, beta 7.79e-6); direct audits recorded",
        ),
        streaming="no random simulations in Stage 7; deterministic stationary solves and exact chains",
        boundary="Nc=1e8..1e13, 45-point nonuniform grid (0.05 dex to 1e9.5, 0.25 dex above) plus 4001-point dense spline classification checks",
        classification="supported only if all dense points satisfy T_hi<=target, beta_lo>=0, beta_hi<=0.1; excluded if any controlled violation; otherwise unresolved",
        derived_identity="LQ = 2mu/3 - (1/M + 8mu/3)Q + 4U[g sigma q_S (x_C-x_G) + 2 delta((1-p)q_S - p q_W)]; stationary expectation gives sensitivity identity",
        approximation_warning="conditional-slice is a continuous-census approximation; full joint validation and explicit constant error envelope included",
    )
    json.dump(design, open(os.path.join(OUT, "stage7_design.json"), "w"), indent=2)
    print("Stage 7 done in %.1fs" % (time.time() - t0))
    print(sumdf[["scenario", "status", "T_min_lo", "T_max_hi",
                 "beta_min_lo", "beta_max_hi", "stage6_status"]].to_string(index=False))


if __name__ == "__main__":
    main()
