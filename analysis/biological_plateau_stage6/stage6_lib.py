#!/usr/bin/env python3
"""Shared utilities for Stage 6 generalized-q feasibility analysis."""
from __future__ import annotations
import os, sys, math
import numpy as np
from scipy.interpolate import CubicSpline, Akima1DInterpolator, PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S3 = os.path.join(REPO, 'analysis', 'biological_plateau_stage3')
sys.path.insert(0, S2); sys.path.insert(0, S3)
import model as sm
import model_requirements as mr

TARGET = 0.01643
BETA_CAP = 0.1
E05_LO = 3.2532279809856056e-9
E05_HI = 1.17e-8
COV_AGG_LO = 7.0e-6
COV_AGG_HI = 8.75e-6
WILLIAMS_RATE = 5.9e-6
PALAMARA_RATE = 6.0e-6
TARGETS = {
    'E25_all_substitutions': 520763.0 / 618192.0,
    'E25_excluding_CpG_to_TpG': 407157.0 / 504586.0,
}
XD = mr.XD
EMP_MASK = mr.EMP_MASK
TOL = mr.TOL


def coupling_slope_for(cv):
    """Coherent slope allowance paired with the T coupling allowance."""
    cv = float(cv)
    return (cv / sm.E_COUPLING) * sm.E_COUPLING_SLOPE_DEX if cv > 0.0 else 0.0


def dense_case_arrays(x, T, beta, p_mean, T_err_base, beta_err_base, coupling,
                      scale=1.0, coupling_slope_dex=None):
    """Build Stage-3-compatible dense census arrays from a 45-point q-grid case."""
    x = np.asarray(x, float); T = np.asarray(T, float); beta = np.asarray(beta, float)
    p_mean = np.asarray(p_mean, float)
    T_err_base = np.asarray(T_err_base, float); beta_err_base = np.asarray(beta_err_base, float)
    order = np.argsort(x)
    x = x[order]; T = T[order]; beta = beta[order]; p_mean = p_mean[order]
    T_err_base = T_err_base[order]; beta_err_base = beta_err_base[order]
    logN = x * math.log(10.0); logNd = XD * math.log(10.0)
    splT = CubicSpline(logN, T, bc_type='not-a-knot')
    splB = Akima1DInterpolator(logN, beta)
    splB_alt = PchipInterpolator(logN, beta)
    splP = CubicSpline(logN, p_mean, bc_type='not-a-knot')
    Td = splT(logNd); bd = splB(logNd); pd = splP(logNd)
    eTb_d = np.interp(XD, x, T_err_base)
    eBb_d = np.interp(XD, x, beta_err_base) + np.abs(splB(logNd) - splB_alt(logNd))
    cv = float(coupling)
    if coupling_slope_dex is None:
        sv = coupling_slope_for(cv)
    else:
        sv = float(coupling_slope_dex) if cv > 0.0 else 0.0
    cb = sm.coherent_bounds(Td, bd, eTb_d, eBb_d, float(scale),
                            coupling=cv, coupling_slope_dex=sv)
    prod_lo = np.minimum.reduce([cb['Tlo'] * cb['beta_lo'], cb['Tlo'] * cb['beta_hi'],
                                 cb['Thi'] * cb['beta_lo'], cb['Thi'] * cb['beta_hi']])
    prod_hi = np.maximum.reduce([cb['Tlo'] * cb['beta_lo'], cb['Tlo'] * cb['beta_hi'],
                                 cb['Thi'] * cb['beta_lo'], cb['Thi'] * cb['beta_hi']])
    return dict(Tlo=cb['Tlo'], Thi=cb['Thi'], Blo=cb['beta_lo'], Bhi=cb['beta_hi'],
                prod_lo=prod_lo, prod_hi=prod_hi, pd=pd, Tcentral=Td, Bcentral=bd,
                p_min=float(np.min(pd)), p_max=float(np.max(pd)))


def model_interval_conservative(a, Tbg, Bb, Eb):
    cons = [
        (a['Thi'] - TARGET, Tbg - TARGET),
        (a['prod_hi'] - BETA_CAP * a['Tlo'], Tbg * (Bb + Eb - BETA_CAP)),
        (-(a['prod_lo'] + BETA_CAP * a['Tlo']), -Tbg * (Bb - Eb + BETA_CAP)),
    ]
    n = len(cons[0][0])
    lb = np.full(n, -np.inf); ub = np.full(n, np.inf); bad = False
    for A, C in cons:
        lb, ub, bd = mr.apply_le(A, C, lb, ub)
        bad = bad or bool(bd)
    raw_lo = float(np.max(lb)); raw_hi = float(np.min(ub))
    ok = bool((not bad) and raw_lo <= raw_hi + TOL and raw_hi >= -TOL and raw_lo <= 1.0 + TOL)
    if not ok:
        return dict(feasible=False, lo=raw_lo, hi=raw_hi, raw_lo=raw_lo, raw_hi=raw_hi)
    lo = float(min(max(raw_lo, 0.0), 1.0)); hi = float(min(max(raw_hi, 0.0), 1.0))
    return dict(feasible=lo <= hi + TOL, lo=lo, hi=hi, raw_lo=raw_lo, raw_hi=raw_hi)


def model_interval_nominal(a, Tbg, Bb):
    Tcopy = a['Tcentral']; Bcopy = a['Bcentral']
    cons = [
        (Tcopy - TARGET, Tbg - TARGET),
        (Tcopy * (Bcopy - BETA_CAP), Tbg * (Bb - BETA_CAP)),
        (-Tcopy * (Bcopy + BETA_CAP), -Tbg * (Bb + BETA_CAP)),
    ]
    n = len(cons[0][0])
    lb = np.full(n, -np.inf); ub = np.full(n, np.inf); bad = False
    for A, C in cons:
        lb, ub, bd = mr.apply_le(A, C, lb, ub)
        bad = bad or bool(bd)
    raw_lo = float(np.max(lb)); raw_hi = float(np.min(ub))
    ok = bool((not bad) and raw_lo <= raw_hi + TOL and raw_hi >= -TOL and raw_lo <= 1.0 + TOL)
    if not ok:
        return dict(feasible=False, lo=raw_lo, hi=raw_hi)
    lo = float(min(max(raw_lo, 0.0), 1.0)); hi = float(min(max(raw_hi, 0.0), 1.0))
    return dict(feasible=lo <= hi + TOL, lo=lo, hi=hi)


def gc_f_interval(pc_min, pc_max, pb, model_lo, model_hi, emp_lo, emp_hi):
    ok, fmid, lo, hi = mr.scalar_interval_contains_witness(
        pc_min, pc_max, pb, model_lo, model_hi, emp_lo, emp_hi)
    if not ok:
        return dict(ok=False, lo=np.nan, hi=np.nan, fmid=np.nan)
    return dict(ok=True, lo=float(lo), hi=float(hi), fmid=float(fmid))


def intersect_interval(lo, hi, olo, ohi):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        if np.isneginf(lo) and np.isfinite(hi):
            pass
        else:
            return None
    l = max(float(lo), float(olo)); h = min(float(hi), float(ohi))
    if l <= h + TOL:
        return float(l), float(h)
    return None


def e04_coverage_f_interval(U):
    if U <= 0:
        return None
    lo = COV_AGG_LO / float(U); hi = min(1.0, COV_AGG_HI / float(U))
    if lo <= hi + TOL:
        return float(lo), float(hi)
    return None


def e05_f_interval(mu, pb):
    K = ((2.0 * float(pb) - 1.0) ** 2) / 3.0
    if K > 1e-15:
        lo = (E05_LO / float(mu) - (1.0 - K)) / K
        hi = (E05_HI / float(mu) - (1.0 - K)) / K
        return float(lo), float(hi)
    if E05_LO - TOL <= float(mu) <= E05_HI + TOL:
        return -np.inf, np.inf
    return None


def mu_aggregate(mu, f, pb):
    return float(mu) * (1.0 - (1.0 - float(f)) * (((2.0 * float(pb) - 1.0) ** 2) / 3.0))


def e05_range_at_f(mu, f, pb):
    val = mu_aggregate(mu, f, pb)
    ok = bool(E05_LO - TOL <= val <= E05_HI + TOL)
    below = bool(val < E05_LO - TOL)
    return val, ok, below


def mixture_share(f, pb, q):
    f = float(f); p = float(pb); q = float(q)
    t = (2.0 * p - 1.0) ** 2
    r = 1.0 - t / 3.0
    bg = 2.0 * (1.0 - t) / (3.0 - t) if t < 1.0 - 1e-15 else 0.0
    den = f + (1.0 - f) * r
    if den <= 0.0:
        return np.nan
    return (f * q + (1.0 - f) * r * bg) / den


def q_required(f, pb, target):
    f = float(f); p = float(pb); target = float(target)
    if f <= 0.0:
        return np.inf
    t = (2.0 * p - 1.0) ** 2
    r = 1.0 - t / 3.0
    bg = 2.0 * (1.0 - t) / (3.0 - t) if t < 1.0 - 1e-15 else 0.0
    den = f + (1.0 - f) * r
    return (target * den - (1.0 - f) * r * bg) / f


def share_at_f_interval(fmax, pb, q):
    if not np.isfinite(fmax) or fmax <= 0.0:
        return np.nan
    return mixture_share(fmax, pb, q)


def describe_failure_stage(a_model, a_gc, a_e04_noe05, a_e04_e05, U, mu, pb):
    """Compact diagnostic for why no common-f E04 region exists at a q point."""
    if not a_model.get('feasible'):
        return 'model_plateau_beta_interval_empty'
    if not a_gc.get('ok'):
        return 'empirical_gc_containment_empty'
    if a_e04_noe05 is None:
        return 'e04_coverage_no_common_f'
    if a_e04_e05 is None:
        return 'e05_mu_aggregate_no_common_f'
    return 'ok'


def full_envelope_interval(a, Tb, Bb, pb, supp, pc_min, pc_max, emp_lo, emp_hi):
    """Stage-5 full-envelope optimistic coexistence interval over common f.

    At each census point allow any copying T in [Tlo,Thi] and beta in
    [Blo,Bhi] (computed from generalized dynamics and recomputed errors), plus
    empirical GC containment.  Returns the feasible common-f interval.  This is
    deliberately generous and never used by itself to certify exclusion.
    """
    Tlo = a['Tlo']; Thi = a['Thi']; Blo = a['Blo']; Bhi = a['Bhi']
    bgt = float(supp) * Tb
    K_low = np.full_like(bgt, -np.inf); K_up = np.full_like(bgt, np.inf)
    c1 = Bhi + BETA_CAP; r1 = -(BETA_CAP + Bb)
    m = c1 > TOL
    if np.any(m): K_low[m] = np.maximum(K_low[m], r1[m] / c1[m])
    m = c1 < -TOL
    if np.any(m): K_up[m] = np.minimum(K_up[m], r1[m] / c1[m])
    c2 = Blo - BETA_CAP; r2 = BETA_CAP - Bb
    m = c2 > TOL
    if np.any(m): K_up[m] = np.minimum(K_up[m], r2[m] / c2[m])
    m = c2 < -TOL
    if np.any(m): K_low[m] = np.maximum(K_low[m], r2[m] / c2[m])
    lb = 0.0; ub = 1.0; bad = False
    def add_le_arrays(A, C):
        nonlocal lb, ub, bad
        A = np.asarray(A, float); C = np.asarray(C, float)
        if A.size == 0: return
        d = A - C
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = -C / d
        pos = d > TOL; neg = d < -TOL; zer = ~(pos | neg)
        if np.any(pos): ub = min(ub, float(np.min(ratio[pos])))
        if np.any(neg): lb = max(lb, float(np.max(ratio[neg])))
        bad = bad or bool(np.any(zer & (C > TOL)))
    add_le_arrays(Tlo - TARGET, bgt - TARGET)
    fin_up = np.isfinite(K_up)
    if np.any(fin_up): add_le_arrays(Tlo[fin_up], -bgt[fin_up] * K_up[fin_up])
    fin_lo = np.isfinite(K_low)
    if np.any(fin_lo):
        add_le_arrays(-Thi[fin_lo], bgt[fin_lo] * K_low[fin_lo])
        add_le_arrays(-TARGET, bgt[fin_lo] * (K_low[fin_lo] + 1.0) - TARGET)
    m = fin_lo & fin_up
    if np.any(m): add_le_arrays(np.zeros(np.sum(m)), bgt[m] * (K_low[m] - K_up[m]))
    z = np.abs(c1) <= TOL
    if np.any(z): add_le_arrays(np.zeros(np.sum(z)), -bgt[z] * (BETA_CAP + Bb[z]))
    z = np.abs(c2) <= TOL
    if np.any(z): add_le_arrays(np.zeros(np.sum(z)), -bgt[z] * (BETA_CAP - Bb[z]))
    add_le_arrays(pc_max - emp_hi, pb - emp_hi)
    add_le_arrays(emp_lo - pc_min, emp_lo - pb)
    raw_lo = float(lb); raw_hi = float(ub)
    ok = bool((not bad) and raw_lo <= raw_hi + TOL and raw_hi >= -TOL and raw_lo <= 1.0 + TOL)
    if not ok:
        return dict(feasible=False, lo=raw_lo, hi=raw_hi)
    lo = float(min(max(raw_lo, 0.0), 1.0)); hi = float(min(max(raw_hi, 0.0), 1.0))
    return dict(feasible=lo <= hi + TOL, lo=lo, hi=hi, raw_lo=raw_lo, raw_hi=raw_hi)


def read_qgrid():
    """Read full working q grid if present, else committed compact gzip artifact."""
    import pandas as pd
    full = os.path.join(HERE, 'stage6_q_grid.tsv')
    if os.path.isfile(full):
        return pd.read_csv(full, sep='\t')
    comp = os.path.join(HERE, 'stage6_q_grid_compact.tsv.gz')
    return pd.read_csv(comp, sep='\t')
