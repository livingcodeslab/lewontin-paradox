#!/usr/bin/env python3
"""Stage 3 ordinary mutation-only background feasibility and GC thresholds.

For each of the 608 Stage 2 defined cases (within Nc=1e8..1e13) and a fixed
copying fraction f and fixed mutation-only background composition p_bg, the
aggregate copying/background constraints are linear in f when the conservative
Stage 2 T and beta envelopes are used:

  f*Thi + (1-f)*T_bg <= TARGET,
  f*prod_hi + (1-f)*T_bg*(beta_bg+err) <= B*(f*Tlo + (1-f)*T_bg),
  f*prod_lo + (1-f)*T_bg*(beta_bg-err) >= -B*(f*Tlo + (1-f)*T_bg).

Thus each case/p_bg yields an exact feasible f interval.  We report symmetric
background p_bg=0.5, best admissible asymmetric background over p_bg in [0,1],
necessary pointwise vs common-parameter joint conditions, empirical matched-site
GC comparison, coupling scale sensitivity (0x and 1x), empirical census-range
restriction, and witness search for any claimed rescue.
"""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE
sys.path.insert(0, S2)
import model as sm

TARGET = 0.01643
BETA_CAP = 0.1
XD_BASE = np.linspace(8.0, 13.0, 4001)
LOG10_EMP_MAX = math.log10(1618744682.0)
# Include the exact empirical census endpoint (1,618,744,682) in the evaluation grid.
XD = np.unique(np.concatenate([XD_BASE, np.array([LOG10_EMP_MAX])]))
NC_D = 10.0 ** XD
EMP_MASK = XD <= LOG10_EMP_MAX + 1e-12
P_BG_GRID = np.linspace(0.0, 1.0, 41)
TOL = 1e-13


def T_bg_vec(mu, pb, Nc=NC_D):
    beta = 4.0 * (0.2 * Nc) * float(mu) / 3.0
    alpha_S = beta * float(pb)
    alpha_W = beta * (1.0 - float(pb))
    A = 2.0 * alpha_S; B = 2.0 * alpha_W
    denom = (A + B) * (A + B + 1.0)
    H = np.where((A <= 0.0) | (B <= 0.0), 0.0, 2.0 * A * B / denom)
    qid_S = alpha_S / (2.0 * alpha_S + 1.0)
    qid_W = alpha_W / (2.0 * alpha_W + 1.0)
    E_p2 = np.where(A <= 0.0, 0.0, A * (A + 1.0) / denom)
    E_w2 = np.where(B <= 0.0, 0.0, B * (B + 1.0) / denom)
    return H + qid_W * E_w2 + qid_S * E_p2


def background_arrays(mu, pbg):
    T0 = T_bg_vec(mu, pbg)
    def beta_at(h):
        Tp = T_bg_vec(mu, pbg, NC_D * math.exp(h))
        Tm = T_bg_vec(mu, pbg, NC_D * math.exp(-h))
        return ((Tp - Tm) / (2.0 * h)) / T0
    b1 = beta_at(5.0e-4); b2 = beta_at(1.0e-3)
    return T0, b1, np.abs(b1 - b2) + 1.0e-13


def dense_case(d, gm, scale):
    d = d.sort_values("log10Nc").reset_index(drop=True)
    x = d.log10Nc.to_numpy(float); logN = x * math.log(10.0)
    T = d["T"].to_numpy(float); beta = d["beta"].to_numpy(float)
    eTb = d["T_err_base"].to_numpy(float); eBb = d["beta_err_base"].to_numpy(float)
    coup = d["coupling_err"].to_numpy(float)
    pmean = d["p_mean"].to_numpy(float)
    splT = CubicSpline(logN, T, bc_type="not-a-knot")
    splB = CubicSpline(logN, beta, bc_type="not-a-knot")
    splP = CubicSpline(logN, pmean, bc_type="not-a-knot")
    logNd = XD * math.log(10.0)
    Td = splT(logNd); bd = splB(logNd); pd = splP(logNd)
    eTb_d = np.interp(XD, x, eTb); eBb_d = np.interp(XD, x, eBb)
    cv = float(coup[0]); sv = sm.E_COUPLING_SLOPE_DEX if cv > 0.0 else 0.0
    cb = sm.coherent_bounds(Td, bd, eTb_d, eBb_d, float(scale),
                            coupling=cv, coupling_slope_dex=sv)
    prod_lo = np.minimum.reduce([cb["Tlo"]*cb["beta_lo"], cb["Tlo"]*cb["beta_hi"],
                                 cb["Thi"]*cb["beta_lo"], cb["Thi"]*cb["beta_hi"]])
    prod_hi = np.maximum.reduce([cb["Tlo"]*cb["beta_lo"], cb["Tlo"]*cb["beta_hi"],
                                 cb["Thi"]*cb["beta_lo"], cb["Thi"]*cb["beta_hi"]])
    return dict(Tlo=cb["Tlo"], Thi=cb["Thi"], Blo=cb["beta_lo"], Bhi=cb["beta_hi"],
                prod_lo=prod_lo, prod_hi=prod_hi, pd=pd,
                T_large=float(d.T_large_census.iloc[0]))


def apply_le(A, C, lb, ub):
    """Intersect bounds with f*A + (1-f)*C <= 0 elementwise."""
    d = A - C
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = -C / d
    pos = d > TOL; neg = d < -TOL; zer = ~(pos | neg)
    ub = np.where(pos, np.minimum(ub, ratio), ub)
    lb = np.where(neg, np.maximum(lb, ratio), lb)
    bad = bool(np.any(zer & (C > TOL)))
    return lb, ub, bad


def eval_bounds(a, bgT, bgB, bgE, pbg_grid, xmask=None, pointwise=True):
    """Return dictionaries of vectorized bounds for f and aggregate GC."""
    if xmask is not None:
        Tlo = a["Tlo"][xmask]; Thi = a["Thi"][xmask]; prod_lo = a["prod_lo"][xmask]
        prod_hi = a["prod_hi"][xmask]; pd = a["pd"][xmask]
        bT = bgT[:, xmask]; bB = bgB[:, xmask]; bE = bgE[:, xmask]
    else:
        Tlo = a["Tlo"]; Thi = a["Thi"]; prod_lo = a["prod_lo"]; prod_hi = a["prod_hi"]
        pd = a["pd"]; bT = bgT; bB = bgB; bE = bgE
    P, X = bT.shape
    pb = pbg_grid[:, None]
    LB = np.full((P, X), -np.inf); UB = np.full((P, X), np.inf)
    bad = False
    # Each constraint is written as f*A + (1-f)*C <= 0.
    cons = [
        (Thi[None, :] - TARGET, bT - TARGET),
        (prod_hi[None, :] - BETA_CAP * Tlo[None, :], bT * (bB + bE - BETA_CAP)),
        (-(prod_lo[None, :] + BETA_CAP * Tlo[None, :]), -bT * (bB - bE + BETA_CAP)),
    ]
    for A, C in cons:
        LB, UB, bd = apply_le(A, C, LB, UB)
        bad = bad or bd
    raw_lo = np.max(LB, axis=1); raw_hi = np.min(UB, axis=1)
    zero_bad = np.any(np.abs((cons[0][0]-cons[0][1])) <= TOL) if False else None
    # detect zero coefficient bad rows explicitly
    bad_x = np.zeros((P, X), dtype=bool)
    for A, C in cons:
        d = A - C
        bad_x |= (np.abs(d) <= TOL) & (C > TOL)
    feas_j = raw_lo <= raw_hi + TOL
    feas_j &= ~np.any(bad_x, axis=1)
    feas_j &= (raw_hi >= -TOL) & (raw_lo <= 1.0 + TOL)
    flo_j = np.clip(raw_lo, 0.0, 1.0); fhi_j = np.clip(raw_hi, 0.0, 1.0)
    feas_x = (~bad_x) & (LB <= UB + TOL) & (UB >= -TOL) & (LB <= 1.0 + TOL)
    flo_x = np.clip(LB, 0.0, 1.0); fhi_x = np.clip(UB, 0.0, 1.0)
    pc_min = float(np.min(pd)); pc_max = float(np.max(pd))
    # joint aggregate composition range over common f and x
    g1 = flo_j * pc_min + (1.0 - flo_j) * pbg_grid
    g2 = fhi_j * pc_min + (1.0 - fhi_j) * pbg_grid
    g3 = flo_j * pc_max + (1.0 - flo_j) * pbg_grid
    g4 = fhi_j * pc_max + (1.0 - fhi_j) * pbg_grid
    g_joint_min = np.where(feas_j, np.minimum(g1, g2), np.nan)
    g_joint_max = np.where(feas_j, np.maximum(g3, g4), np.nan)
    # Common upper envelope required throughout the interval: for a common f,
    # max_x p_agg(x,f) = f*p_c_max+(1-f)*p_bg; minimize over feasible f.
    gmax_flo = flo_j * pc_max + (1.0 - flo_j) * pbg_grid
    gmax_fhi = fhi_j * pc_max + (1.0 - fhi_j) * pbg_grid
    gc_req_joint = np.where(feas_j, np.minimum(gmax_flo, gmax_fhi), np.nan)
    out = dict(pbg=pbg_grid, f_lo_joint=flo_j, f_hi_joint=fhi_j, joint_feasible=feas_j,
               joint_gc_min=g_joint_min, joint_gc_max=g_joint_max,
               gc_req_joint=gc_req_joint,
               pc_min=pc_min, pc_max=pc_max)
    if pointwise:
        # Pointwise relaxation: at each census point x there may be a different
        # copying fraction f_x, but no requirement that aggregate GC equal one
        # constant across x.  A joint feasible (f,p_bg) necessarily satisfies
        # every per-x feasibility constraint, so allfeas is a necessary
        # relaxation.  gpl=max_x min feasible GC(x) and gph=min_x max feasible
        # GC(x) are diagnostics; each x can independently intersect the
        # empirical interval when gpl <= emp_hi and gph >= emp_lo.
        p1 = flo_x * pd[None, :] + (1.0 - flo_x) * pb
        p2 = fhi_x * pd[None, :] + (1.0 - fhi_x) * pb
        glo_x = np.minimum(p1, p2); ghi_x = np.maximum(p1, p2)
        allfeas = np.all(feas_x, axis=1)
        gpl = np.where(allfeas, np.max(np.where(feas_x, glo_x, -np.inf), axis=1), np.nan)
        gph = np.where(allfeas, np.min(np.where(feas_x, ghi_x, np.inf), axis=1), np.nan)
        pfeas = allfeas
        out.update(pointwise_feasible=pfeas, pointwise_gc_min=gpl, pointwise_gc_max=gph,
                   pointwise_f_lo_min=np.where(pfeas, np.min(flo_x, axis=1), np.nan),
                   pointwise_f_hi_max=np.where(pfeas, np.max(fhi_x, axis=1), np.nan))
    return out



def optimistic_T_bounds(a, bgT, pbg_grid, xmask=None):
    """Best-case f interval for T cap using the lower copy T envelope Tlo."""
    Tlo = a["Tlo"] if xmask is None else a["Tlo"][xmask]
    bT = bgT[:, xmask] if xmask is not None else bgT
    P, X = bT.shape
    LB = np.full((P, X), -np.inf); UB = np.full((P, X), np.inf)
    A = Tlo[None, :] - TARGET; C = bT - TARGET
    d = A - C
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = -C / d
    pos = d > TOL; neg = d < -TOL; zer = ~(pos | neg)
    UB = np.where(pos, np.minimum(UB, ratio), UB)
    LB = np.where(neg, np.maximum(LB, ratio), LB)
    bad = np.any(zer & (C > TOL), axis=1)
    lo = np.max(LB, axis=1); hi = np.min(UB, axis=1)
    ok = (~bad) & (lo <= hi + TOL) & (hi >= -TOL) & (lo <= 1.0 + TOL)
    return ok

def scalar_interval_contains_witness(pc_min, pc_max, pb, f_lo, f_hi, g_lo, g_hi):
    """Intersect feasible f with the empirical composition interval containment.

    Require min_x p_agg(x,f) >= g_lo and max_x p_agg(x,f) <= g_hi.
    Returns (ok, f_mid, lo, hi).
    """
    if not (np.isfinite(f_lo) and np.isfinite(f_hi) and f_lo <= f_hi + TOL):
        return False, np.nan, np.nan, np.nan
    lo = f_lo; hi = f_hi
    # max_x p_agg = f*pc_max+(1-f)*pb <= g_hi:
    # f*(pc_max-g_hi) + (1-f)*(pb-g_hi) <=0
    lb, ub, bad = apply_le(np.array([pc_max - g_hi]), np.array([pb - g_hi]),
                           np.array([lo]), np.array([hi]))
    if bad: return False, np.nan, np.nan, np.nan
    lo, hi = float(lb[0]), float(ub[0])
    # min_x p_agg = f*pc_min+(1-f)*pb >= g_lo:
    # -(f*pc_min+(1-f)*pb-g_lo) <=0 -> f*(g_lo-pc_min)+(1-f)*(g_lo-pb) <=0
    lb, ub, bad = apply_le(np.array([g_lo - pc_min]), np.array([g_lo - pb]),
                           np.array([lo]), np.array([hi]))
    if bad: return False, np.nan, np.nan, np.nan
    lo, hi = float(lb[0]), float(ub[0])
    ok = math.isfinite(lo) and math.isfinite(hi) and lo <= hi + TOL
    return bool(ok), (0.5*(lo+hi) if ok else np.nan), lo, hi


def main():
    max_cases = int(os.environ.get("S3_MAX_CASES", "0"))
    stat = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    # empirical matched-site envelope
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    env = bsum["matched_empirical_envelope_union"]
    emp_lo, emp_hi = float(env[0]), float(env[1])
    emp_cons_hi = float(bsum["empirical_conservative_upper"])
    # background arrays cache by unique mu and all pbg values
    uniq_mu = sorted(set(float(x) for x in grid.mu))
    bg_cache = {}
    t0 = time.time()
    for mu in uniq_mu:
        Ts=[];Bs=[];Es=[]
        for pb in P_BG_GRID:
            T,b,e = background_arrays(mu, float(pb))
            Ts.append(T); Bs.append(b); Es.append(e)
        bg_cache[mu] = (np.vstack(Ts), np.vstack(Bs), np.vstack(Es))
    print("background cache built", round(time.time()-t0, 2), "s", flush=True)
    rows = []; grid_rows = []; witness_rows = []
    by_combo = stat.groupby("combo_idx", sort=True)
    done = 0
    for idx, dcombo in by_combo:
        r0 = grid.iloc[int(idx)]
        gm = sm.GeneralModel(float(r0.mu), float(r0.U), float(r0.delta))
        mu_key = min(uniq_mu, key=lambda x: abs(x - float(r0.mu)))
        bgT, bgB, bgE = bg_cache[mu_key]
        for scenario, d in dcombo.groupby("scenario", sort=True):
            if max_cases and done >= max_cases:
                break
            a1 = dense_case(d, gm, 1.0)
            a0 = dense_case(d, gm, 0.0)
            m1 = eval_bounds(a1, bgT, bgB, bgE, P_BG_GRID, None, True)
            m1e = eval_bounds(a1, bgT, bgB, bgE, P_BG_GRID, EMP_MASK, False)
            m0 = eval_bounds(a0, bgT, bgB, bgE, P_BG_GRID, None, False)
            Topt_ok = optimistic_T_bounds(a1, bgT, P_BG_GRID, None)
            Topt_possible = bool(np.any(Topt_ok))
            # identify pb=0.5 and pb=0/1 indexes
            i05 = int(np.argmin(np.abs(P_BG_GRID - 0.5)))
            # best ordinary asymmetric background: continuous bounded Brent
            # optimization of the required common upper envelope over p_bg in [0,1]
            feasible = m1["joint_feasible"] & np.isfinite(m1["gc_req_joint"])
            best_metrics = None
            if np.any(feasible):
                cand = np.where(feasible, m1["gc_req_joint"], np.inf)
                ibest = int(np.argmin(cand))
                p_best = float(P_BG_GRID[ibest]); g_best = float(cand[ibest])
                def obj(pb):
                    Tb, Bb, Eb = background_arrays(float(r0.mu), float(pb))
                    mm = eval_bounds_at_scalar(a1, Tb, Bb, Eb, float(pb))
                    return float(mm["gc_req_joint"][0]) if mm["joint_feasible"][0] else np.inf
                # evaluate endpoints + grid seeds, then refine every local grid minimum
                eval_ps = [0.0, 1.0, 0.5, p_best]
                for j in range(1, len(P_BG_GRID)-1):
                    if feasible[j] and feasible[j-1] and feasible[j+1]:
                        if m1["gc_req_joint"][j] <= m1["gc_req_joint"][j-1] and m1["gc_req_joint"][j] <= m1["gc_req_joint"][j+1]:
                            eval_ps.extend([float(P_BG_GRID[j-1]), float(P_BG_GRID[j]), float(P_BG_GRID[j+1])])
                for pb0 in sorted(set(eval_ps)):
                    v = obj(pb0)
                    if np.isfinite(v) and v < g_best - 1e-14:
                        g_best = v; p_best = pb0
                # global bounded continuous search (deterministic) plus local brackets
                res = minimize_scalar(obj, bounds=(0.0, 1.0), method="bounded",
                                      options={"xatol": 1e-7, "maxiter": 120})
                if np.isfinite(res.fun) and res.fun < g_best:
                    p_best = float(res.x); g_best = float(res.fun)
                for lo_b, hi_b in [(0.0, 0.05), (0.45, 0.55), (0.95, 1.0)]:
                    rr = minimize_scalar(obj, bounds=(lo_b, hi_b), method="bounded",
                                         options={"xatol": 1e-7, "maxiter": 80})
                    if np.isfinite(rr.fun) and rr.fun < g_best:
                        p_best = float(rr.x); g_best = float(rr.fun)
                Tb, Bb, Eb = background_arrays(float(r0.mu), p_best)
                best_metrics = eval_bounds_at_scalar(a1, Tb, Bb, Eb, p_best)
                pbest = p_best
            else:
                pbest = np.nan; gbest = np.nan; best_metrics = None
            # symmetric p_bg=0.5
            sym = dict(
                f_lo=float(m1["f_lo_joint"][i05]), f_hi=float(m1["f_hi_joint"][i05]),
                feasible=bool(m1["joint_feasible"][i05]),
                gc_min=float(m1["gc_req_joint"][i05]) if np.isfinite(m1["gc_req_joint"][i05]) else np.nan,
                gc_max=float(m1["joint_gc_max"][i05]) if np.isfinite(m1["joint_gc_max"][i05]) else np.nan,
                point_feasible=bool(m1["pointwise_feasible"][i05]),
                point_gc_min=float(m1["pointwise_gc_min"][i05]) if np.isfinite(m1["pointwise_gc_min"][i05]) else np.nan,
                point_gc_max=float(m1["pointwise_gc_max"][i05]) if np.isfinite(m1["pointwise_gc_max"][i05]) else np.nan,
                gc_min_scale0=float(m0["gc_req_joint"][i05]) if np.isfinite(m0["gc_req_joint"][i05]) else np.nan,
                gc_min_empcensus=float(m1e["gc_req_joint"][i05]) if np.isfinite(m1e["gc_req_joint"][i05]) else np.nan,
                feasible_scale0=bool(m0["joint_feasible"][i05]),
                feasible_empcensus=bool(m1e["joint_feasible"][i05]),
            )
            # best asymmetric metrics for full range; separate grid optima for
            # coupling-scale 0 and empirical-census subrange sensitivities
            def best_at(metrics, feasible_mask):
                if not np.any(feasible_mask & np.isfinite(metrics["gc_req_joint"])):
                    return None, np.nan
                cand2 = np.where(feasible_mask & np.isfinite(metrics["gc_req_joint"]), metrics["gc_req_joint"], np.inf)
                j = int(np.argmin(cand2))
                return dict(f_lo=float(metrics["f_lo_joint"][j]), f_hi=float(metrics["f_hi_joint"][j]),
                            feasible=True, gc_min=float(metrics["gc_req_joint"][j]), gc_max=float(metrics["joint_gc_max"][j]),
                            point_feasible=bool(metrics["pointwise_feasible"][j]) if "pointwise_feasible" in metrics else False,
                            point_gc_min=float(metrics["pointwise_gc_min"][j]) if ("pointwise_gc_min" in metrics and np.isfinite(metrics["pointwise_gc_min"][j])) else np.nan,
                            point_gc_max=float(metrics["pointwise_gc_max"][j]) if ("pointwise_gc_max" in metrics and np.isfinite(metrics["pointwise_gc_max"][j])) else np.nan,
                            pbg=float(P_BG_GRID[j])), j
            best0, j0 = best_at(m0, m0["joint_feasible"])
            beste, je = best_at(m1e, m1e["joint_feasible"])
            # Asymmetric pointwise relaxation: search p_bg grid for per-x
            # feasibility with no constant-GC-across-x requirement.  Prefer a
            # p_bg that also intersects the empirical interval at every x.
            pt_feas = m1["pointwise_feasible"] & np.isfinite(m1["pointwise_gc_min"]) & np.isfinite(m1["pointwise_gc_max"])
            pt_over = pt_feas & (m1["pointwise_gc_min"] <= emp_hi + 1e-12) & (m1["pointwise_gc_max"] >= emp_lo - 1e-12)
            if np.any(pt_feas):
                cand_pt = m1["pointwise_gc_min"].copy()
                idx_pool = np.where(pt_over)[0] if np.any(pt_over) else np.where(pt_feas)[0]
                jpt = int(idx_pool[np.argmin(cand_pt[idx_pool])])
                asym_point = dict(feasible=True,
                    gc_min=float(m1["pointwise_gc_min"][jpt]),
                    gc_max=float(m1["pointwise_gc_max"][jpt]),
                    f_lo=float(m1["pointwise_f_lo_min"][jpt]),
                    f_hi=float(m1["pointwise_f_hi_max"][jpt]),
                    pbg=float(P_BG_GRID[jpt]), overlap=bool(pt_over[jpt]))
            else:
                asym_point = dict(feasible=False, gc_min=np.nan, gc_max=np.nan,
                                  f_lo=np.nan, f_hi=np.nan, pbg=np.nan, overlap=False)
            if best_metrics is None:
                ib = int(np.argmin(np.abs(P_BG_GRID - pbest))) if np.isfinite(pbest) else -1
                if ib >= 0 and np.isfinite(pbest):
                    best = dict(
                        f_lo=float(m1["f_lo_joint"][ib]), f_hi=float(m1["f_hi_joint"][ib]),
                        feasible=bool(m1["joint_feasible"][ib]),
                        gc_min=float(m1["gc_req_joint"][ib]) if np.isfinite(m1["gc_req_joint"][ib]) else np.nan,
                        gc_max=float(m1["joint_gc_max"][ib]) if np.isfinite(m1["joint_gc_max"][ib]) else np.nan,
                        point_feasible=bool(m1["pointwise_feasible"][ib]),
                        point_gc_min=float(m1["pointwise_gc_min"][ib]) if np.isfinite(m1["pointwise_gc_min"][ib]) else np.nan,
                        point_gc_max=float(m1["pointwise_gc_max"][ib]) if np.isfinite(m1["pointwise_gc_max"][ib]) else np.nan)
                else:
                    best = dict(f_lo=np.nan,f_hi=np.nan,feasible=False,gc_min=np.nan,gc_max=np.nan,
                                point_feasible=False,point_gc_min=np.nan,point_gc_max=np.nan)
            else:
                best = dict(f_lo=float(best_metrics['f_lo_joint'][0]), f_hi=float(best_metrics['f_hi_joint'][0]),
                            feasible=bool(best_metrics['joint_feasible'][0]),
                            gc_min=float(best_metrics['gc_req_joint'][0]), gc_max=float(best_metrics['joint_gc_max'][0]),
                            point_feasible=bool(np.asarray(best_metrics['pointwise_feasible']).ravel()[0]),
                            point_gc_min=float(np.asarray(best_metrics['pointwise_gc_min']).ravel()[0]) if np.isfinite(np.asarray(best_metrics['pointwise_gc_min']).ravel()[0]) else np.nan,
                            point_gc_max=float(np.asarray(best_metrics['pointwise_gc_max']).ravel()[0]) if np.isfinite(np.asarray(best_metrics['pointwise_gc_max']).ravel()[0]) else np.nan)
            best["gc_min_scale0"] = float(best0["gc_min"]) if best0 else np.nan
            best["feasible_scale0"] = bool(best0 is not None)
            best["gc_min_empcensus"] = float(beste["gc_min"]) if beste else np.nan
            best["feasible_empcensus"] = bool(beste is not None)
            best["pbg_scale0"] = float(best0["pbg"]) if best0 else np.nan
            best["pbg_empcensus"] = float(beste["pbg"]) if beste else np.nan
            # empirical matched GC comparison and witness search for interval containment
            # joint empirical containment witness across grid: check any pbg grid point
            witness = None
            for j,pb in enumerate(P_BG_GRID):
                if not m1["joint_feasible"][j]: continue
                ok, fw, lo_w, hi_w = scalar_interval_contains_witness(
                    m1["pc_min"], m1["pc_max"], float(pb), float(m1["f_lo_joint"][j]),
                    float(m1["f_hi_joint"][j]), emp_lo, emp_hi)
                if ok:
                    witness = dict(combo_idx=int(idx), scenario=scenario, p_bg=float(pb),
                                   f=float(fw), empirical_gc_lo=emp_lo, empirical_gc_hi=emp_hi,
                                   f_interval_lo=lo_w, f_interval_hi=hi_w)
                    break
            if witness is not None:
                witness_rows.append(witness)
            # pointwise necessary scalar interval versus empirical envelope
            point_gc_min_sym = sym["point_gc_min"]; point_gc_max_sym = sym["point_gc_max"]
            point_overlap_sym = (np.isfinite(point_gc_min_sym) and np.isfinite(point_gc_max_sym) and
                                 point_gc_min_sym <= emp_hi + 1e-12 and point_gc_max_sym >= emp_lo - 1e-12)
            joint_overlap_sym = (np.isfinite(sym["gc_min"]) and np.isfinite(sym["gc_max"]) and
                                 sym["gc_min"] <= emp_hi + 1e-12 and sym["gc_max"] >= emp_lo - 1e-12)
            joint_overlap_best = (np.isfinite(best["gc_min"]) and np.isfinite(best["gc_max"]) and
                                  best["gc_min"] <= emp_hi + 1e-12 and best["gc_max"] >= emp_lo - 1e-12)
            point_overlap_best = bool(asym_point["overlap"])
            row = dict(
                combo_idx=int(idx), scenario=scenario, kind=str(d.kind.iloc[0]),
                g=float(d.g.iloc[0]), factor=float(d.factor.iloc[0]),
                delta=float(r0.delta), mu=float(r0.mu), U=float(r0.U),
                p_c_mean_min=float(a1["pd"].min()), p_c_mean_max=float(a1["pd"].max()),
                T_c_hi_max=float(a1["Thi"].max()), beta_c_lo_min=float(a1["Blo"].min()), beta_c_hi_max=float(a1["Bhi"].max()),
                empirical_matched_gc_lo=emp_lo, empirical_matched_gc_hi=emp_hi,
                empirical_matched_gc_conservative_upper=emp_cons_hi,
                sym_pbg=0.5,
                sym_f_lo=sym["f_lo"], sym_f_hi=sym["f_hi"], sym_feasible=sym["feasible"],
                sym_gc_min=sym["gc_min"], sym_gc_max=sym["gc_max"],
                sym_pointwise_feasible=sym["point_feasible"],
                sym_pointwise_gc_min=sym["point_gc_min"], sym_pointwise_gc_max=sym["point_gc_max"],
                sym_gc_min_scale0=sym["gc_min_scale0"], sym_feasible_scale0=sym["feasible_scale0"],
                sym_gc_min_empcensus=sym["gc_min_empcensus"], sym_feasible_empcensus=sym["feasible_empcensus"],
                sym_pointwise_overlaps_empirical=bool(point_overlap_sym),
                sym_joint_overlaps_empirical=bool(joint_overlap_sym),
                asym_pbg=float(pbest) if np.isfinite(pbest) else np.nan,
                asym_pbg_scale0=best["pbg_scale0"], asym_pbg_empcensus=best["pbg_empcensus"],
                asym_f_lo=best["f_lo"], asym_f_hi=best["f_hi"], asym_feasible=best["feasible"],
                asym_gc_min=best["gc_min"], asym_gc_max=best["gc_max"],
                asym_pointwise_feasible=asym_point["feasible"],
                asym_pointwise_gc_min=asym_point["gc_min"], asym_pointwise_gc_max=asym_point["gc_max"],
                asym_pointwise_pbg=asym_point["pbg"],
                asym_gc_min_scale0=best["gc_min_scale0"], asym_feasible_scale0=best["feasible_scale0"],
                asym_gc_min_empcensus=best["gc_min_empcensus"], asym_feasible_empcensus=best["feasible_empcensus"],
                asym_pointwise_overlaps_empirical=bool(point_overlap_best),
                asym_joint_overlaps_empirical=bool(joint_overlap_best),
                witness_exists=bool(witness is not None),
                T_optimistic_possible_pbg_grid=bool(Topt_possible),
                conservative_feasibility_status=("certified_feasible_conservative_envelopes" if bool(sym["feasible"] or best["feasible"]) else "not_certified_feasible_conservative_envelopes"),
            )
            rows.append(row)
            # selected background grid table for full p_bg traceability
            for j,pb in enumerate(P_BG_GRID):
                if m1["joint_feasible"][j] or m1["pointwise_feasible"][j]:
                    grid_rows.append(dict(
                        combo_idx=int(idx), scenario=scenario, p_bg=float(pb),
                        f_lo=float(m1["f_lo_joint"][j]), f_hi=float(m1["f_hi_joint"][j]),
                        joint_feasible=bool(m1["joint_feasible"][j]),
                        gc_min_over_census=float(m1["joint_gc_min"][j]) if np.isfinite(m1["joint_gc_min"][j]) else np.nan,
                        gc_required_upper_envelope=float(m1["gc_req_joint"][j]) if np.isfinite(m1["gc_req_joint"][j]) else np.nan,
                        gc_max_over_census=float(m1["joint_gc_max"][j]) if np.isfinite(m1["joint_gc_max"][j]) else np.nan,
                        pointwise_feasible=bool(m1["pointwise_feasible"][j]),
                        pointwise_gc_min=float(m1["pointwise_gc_min"][j]) if np.isfinite(m1["pointwise_gc_min"][j]) else np.nan,
                        pointwise_gc_max=float(m1["pointwise_gc_max"][j]) if np.isfinite(m1["pointwise_gc_max"][j]) else np.nan))
            done += 1
        if max_cases and done >= max_cases:
            break
    rdf = pd.DataFrame(rows)
    rdf.to_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t", index=False, float_format="%.12g")
    s2c = pd.read_csv(os.path.join(S2, "stage2_grid_classifications.tsv"), sep="\t",
                      usecols=["combo_idx", "scenario", "primary_status"])
    rdf = rdf.merge(s2c, on=["combo_idx", "scenario"], how="left")
    rdf.to_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(grid_rows).to_csv(os.path.join(S3, "stage3_background_grid.tsv"), sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(witness_rows, columns=["combo_idx","scenario","p_bg","f","empirical_gc_lo","empirical_gc_hi","f_interval_lo","f_interval_hi"]).to_csv(os.path.join(S3, "stage3_common_parameter_witnesses.tsv"), sep="\t", index=False, float_format="%.12g")
    # summaries
    summary = dict(
        n_cases=int(len(rdf)),
        n_missing_switching_scenarios=22,
        empirical_census_endpoint_nc=1618744682,
        empirical_census_endpoint_log10=LOG10_EMP_MAX,
        empirical_census_endpoint_in_grid=bool(np.any(XD == LOG10_EMP_MAX)),
        empirical_census_grid_points_in_mask=int(EMP_MASK.sum()),
        XD_points=int(len(XD)),
        empirical_matched_gc_envelope=[emp_lo, emp_hi],
        empirical_matched_gc_conservative_upper=emp_cons_hi,
        sym_feasible_n=int(rdf.sym_feasible.sum()),
        sym_pointwise_feasible_n=int(rdf.sym_pointwise_feasible.sum()),
        sym_feasible_scale0_n=int(rdf.sym_feasible_scale0.sum()),
        sym_feasible_empcensus_n=int(rdf.sym_feasible_empcensus.sum()),
        asym_feasible_n=int(rdf.asym_feasible.sum()),
        asym_pointwise_feasible_n=int(rdf.asym_pointwise_feasible.sum()),
        asym_feasible_scale0_n=int(rdf.asym_feasible_scale0.sum()),
        asym_feasible_empcensus_n=int(rdf.asym_feasible_empcensus.sum()),
        sym_gc_min_range=[float(rdf.sym_gc_min.min()), float(rdf.sym_gc_min.max())] if rdf.sym_gc_min.notna().any() else [None,None],
        asym_gc_min_range=[float(rdf.asym_gc_min.min()), float(rdf.asym_gc_min.max())] if rdf.asym_gc_min.notna().any() else [None,None],
        sym_gc_min_median=float(rdf.sym_gc_min.median()) if rdf.sym_gc_min.notna().any() else None,
        asym_gc_min_median=float(rdf.asym_gc_min.median()) if rdf.asym_gc_min.notna().any() else None,
        sym_gc_min_empcensus_range=[float(rdf.sym_gc_min_empcensus.min()), float(rdf.sym_gc_min_empcensus.max())] if rdf.sym_gc_min_empcensus.notna().any() else [None,None],
        asym_gc_min_empcensus_range=[float(rdf.asym_gc_min_empcensus.min()), float(rdf.asym_gc_min_empcensus.max())] if rdf.asym_gc_min_empcensus.notna().any() else [None,None],
        sym_pointwise_overlap_n=int(rdf.sym_pointwise_overlaps_empirical.sum()),
        sym_joint_overlap_n=int(rdf.sym_joint_overlaps_empirical.sum()),
        asym_pointwise_overlap_n=int(rdf.asym_pointwise_overlaps_empirical.sum()),
        asym_joint_overlap_n=int(rdf.asym_joint_overlaps_empirical.sum()),
        witness_n=int(len(witness_rows)),
        certification_status_counts={k:int(v) for k,v in rdf.conservative_feasibility_status.value_counts().to_dict().items()},
        stage2_primary_status_counts={k:int(v) for k,v in rdf.primary_status.value_counts().to_dict().items()},
        certified_feasible_by_stage2_status=rdf[rdf.conservative_feasibility_status == "certified_feasible_conservative_envelopes"].primary_status.value_counts().to_dict(),
        not_certified_feasible_by_stage2_status=rdf[rdf.conservative_feasibility_status != "certified_feasible_conservative_envelopes"].primary_status.value_counts().to_dict(),
        T_optimistic_possible_pbg_grid_n=int(rdf.T_optimistic_possible_pbg_grid.sum()),
        asym_pbg_method="continuous bounded Brent over p_bg in [0,1] with grid-seeded local brackets and endpoint checks",
        asym_pbg_values=sorted(set(round(float(x),4) for x in rdf.asym_pbg.dropna())),
        n_cases_pointwise_only_possible=int(((rdf.sym_pointwise_overlaps_empirical | rdf.asym_pointwise_overlaps_empirical) &
                                             ~(rdf.sym_joint_overlaps_empirical | rdf.asym_joint_overlaps_empirical)).sum()),
        n_cases_sym_pointwise_only_feasible=int((rdf.sym_pointwise_feasible.astype(bool) & ~rdf.sym_feasible.astype(bool)).sum()),
        n_cases_asym_pointwise_only_feasible=int((rdf.asym_pointwise_feasible.astype(bool) & ~rdf.asym_feasible.astype(bool)).sum()),
        coupling_scale0_gc_min_difference_sym=float((rdf.sym_gc_min - rdf.sym_gc_min_scale0).abs().max()) if rdf.sym_gc_min.notna().any() else None,
        coupling_scale0_gc_min_difference_asym=float((rdf.asym_gc_min - rdf.asym_gc_min_scale0).abs().max()) if rdf.asym_gc_min.notna().any() else None,
        empirical_census_gc_min_difference_sym=float((rdf.sym_gc_min - rdf.sym_gc_min_empcensus).abs().max()) if rdf.sym_gc_min.notna().any() else None,
        empirical_census_gc_min_difference_asym=float((rdf.asym_gc_min - rdf.asym_gc_min_empcensus).abs().max()) if rdf.asym_gc_min.notna().any() else None,
    )
    json.dump(summary, open(os.path.join(S3, "stage3_model_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2)[:3000], flush=True)


def eval_bounds_at_scalar(a, Tb, Bb, Eb, pb):
    """Convenience exact feasibility for one p_bg scalar (for interior refinement)."""
    bgT = Tb[None, :]; bgB = Bb[None, :]; bgE = Eb[None, :]
    return eval_bounds(a, bgT, bgB, bgE, np.array([pb]), None, True)


if __name__ == "__main__":
    main()
