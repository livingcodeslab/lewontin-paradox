#!/usr/bin/env python3
"""Sharp attainable GC-changing mutation-share bounds and E25 comparisons (Stage 6).

This script derives and numerically verifies the attainable range of the
GC-changing mutation share under (i) the audited symmetric copying/background
mixture and (ii) the nested q extension.  The background mutation-only class
drift implies, writing t=(2 p_bg - 1)^2 in [0,1],
    r(t)  = 1 - t/3
    b(t)  = 2(1-t)/(3-t)
for event-rate factor r and GC-changing background share b.  The mixture share
at copying fraction f and copy-component spectrum q is therefore
    S(f,t,q) = [3 f q + 2(1-f)(1-t)] / [3 - (1-f)t].
Its t-derivative is
    dS/dt = (1-f)[N(t)-2D(t)]/D(t)^2,  N-2D = 3 f q - 4 - 2 f <= -3 < 0,
so S is strictly decreasing in t for 0<=f<1 and identically constant in t at f=1 (the prefactor 1-f is zero).  Consequently the sharp fixed-f extrema are
attained at p_bg=1/2 (t=0, maximum) and p_bg in {0,1} (t=1, minimum):
    S_min(f,q) = 3 f q/(2+f),    S_max(f,q) = f q + (1-f)*2/3.
Over an admissible common-f interval [f_lo,f_hi] these give sharp bounds, and
over f in [0,1], p_bg in [0,1] the global reachable share is [0, max(2/3,q)].
"""
from __future__ import annotations
import os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
TARGETS = {
    'E25_all_substitutions': (520763, 618192),
    'E25_excluding_CpG_to_TpG': (407157, 504586),
}


def background_components(p_bg):
    p = np.asarray(p_bg, float)
    t = (2.0 * p - 1.0) ** 2
    r = 1.0 - t / 3.0
    bg = np.where((p > 0.0) & (p < 1.0), 4.0 * p * (1.0 - p) / (1.0 + 2.0 * p * (1.0 - p)), 0.0)
    return r, bg, t


def share_mixture(f, p_bg, q):
    f = np.asarray(f, float); p = np.asarray(p_bg, float); q = np.asarray(q, float)
    r, bg, _ = background_components(p)
    den = f + (1.0 - f) * r
    num = f * q + (1.0 - f) * r * bg
    return np.where(den > 0.0, num / den, np.nan)


def fixed_f_min(f, q):
    f = np.asarray(f, float); q = np.asarray(q, float)
    return np.where(f > 0.0, 3.0 * f * q / (2.0 + f), 0.0)


def fixed_f_max(f, q):
    f = np.asarray(f, float); q = np.asarray(q, float)
    return f * q + (1.0 - f) * (2.0 / 3.0)


def interval_bounds(f_lo, f_hi, q):
    """Sharp bounds over common f in [f_lo,f_hi], p_bg in [0,1]."""
    f_lo = float(f_lo); f_hi = float(f_hi); q = float(q)
    if f_lo > f_hi:
        return None
    lo = fixed_f_min(f_lo, q)
    if q <= 2.0 / 3.0:
        hi = fixed_f_max(f_lo, q)
    else:
        hi = fixed_f_max(f_hi, q)
    return float(lo), float(hi)


def q_required(f, p_bg, target):
    """Copy-component q needed so mixture share equals target at fixed f,p_bg."""
    f = np.asarray(f, float); p = np.asarray(p_bg, float); target = np.asarray(target, float)
    r, bg, _ = background_components(p)
    den = f + (1.0 - f) * r
    num_fixed = (1.0 - f) * r * bg
    with np.errstate(divide='ignore', invalid='ignore'):
        qre = (target * den - num_fixed) / f
    return qre


def main():
    q_grid = np.array([2.0 / 3.0, 0.70, 0.74, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88,
                       0.90, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0])
    # dense numerical verification of the analytic extrema
    fgrid = np.linspace(0.0, 1.0, 101); pgrid = np.linspace(0.0, 1.0, 1001)
    max_err_min = 0.0; max_err_max = 0.0
    rows = []
    for q in q_grid:
        vals = share_mixture(fgrid[:, None], pgrid[None, :], q)
        nmin = np.min(vals, axis=1); nmax = np.max(vals, axis=1)
        emin = np.max(np.abs(nmin - fixed_f_min(fgrid, q)))
        emax = np.max(np.abs(nmax - fixed_f_max(fgrid, q)))
        max_err_min = max(max_err_min, float(emin)); max_err_max = max(max_err_max, float(emax))
        rows.append(dict(bound_type='global_all_f_p', q=float(q), f_lo=0.0, f_hi=1.0,
                         p_min_attained=0.0, p_max_attained=0.5,
                         share_min=0.0, share_max=float(max(2.0 / 3.0, q)),
                         formula_min='0 at f=0,p_bg in {0,1}', formula_max='max(2/3,q) at f=1',
                         numeric_grid_max_abs_error=max(emin, emax)))
    # fixed f grid bounds
    for q in q_grid:
        for f in [0.0, 0.5, 0.8, 0.85, 0.9, 0.95, 1.0]:
            lo = float(fixed_f_min(f, q)); hi = float(fixed_f_max(f, q))
            rows.append(dict(bound_type='fixed_f_all_p', q=float(q), f_lo=float(f), f_hi=float(f),
                             p_min_attained=0.0, p_max_attained=0.5,
                             share_min=lo, share_max=hi,
                             formula_min='3 f q/(2+f)', formula_max='f q+(1-f)2/3',
                             numeric_grid_max_abs_error=0.0))
    # symmetric q=2/3 attainable range and E25 exceedance
    sym_max = 2.0 / 3.0
    tgt_rows = []
    for name, (num, den) in TARGETS.items():
        target = num / den
        tgt_rows.append(dict(target=name, numerator=num, denominator=den, target_share=target,
                             symmetric_global_max=sym_max, exceeds_symmetric_max=bool(target > sym_max),
                             exceedance_above_symmetric_max=float(target - sym_max),
                             required_q_at_f1_p0=float(target),
                             required_q_at_f1_pmid=float(target),
                             q_required_with_any_f_p_ge_sym=float(target)))
    # machine summary
    summary = dict(
        background_formulas=dict(r='1-(2*p_bg-1)^2/3',
                                 bg_share='4*p*(1-p)/(1+2*p*(1-p)) = 2(1-t)/(3-t) with t=(2p-1)^2',
                                 event_weighted_bg='r*bg = 2(1-t)/3',
                                 mixture_share='[f*q+(1-f)*r*bg]/[f+(1-f)*r] = [3*f*q+2*(1-f)*(1-t)]/[3-(1-f)*t]',
                                 derivative_t='(1-f)*(3*f*q-4-2*f)/(3-(1-f)*t)^2; strictly negative for 0<=f<1, identically zero at f=1 (prefactor 1-f vanishes; numerator <= -3)',
                                 fixed_f_bounds='[3*f*q/(2+f), f*q+(1-f)*2/3]',
                                 interval_bounds='min=3*f_lo*q/(2+f_lo); max=f_hi*q+(1-f_hi)*2/3 for q>=2/3, else f_lo*q+(1-f_lo)*2/3',
                                 global_bounds='[0, max(2/3,q)]',
                                 symmetric_q_two_thirds_bounds='[0, 2/3]',
                                 q_equals_2_over_3_recovery='3f*(2/3)/(2+f)=2f/(2+f); f*(2/3)+(1-f)*(2/3)=2/3'),
        numeric_verification=dict(f_points=len(fgrid), p_points=len(pgrid), q_points=len(q_grid),
                                  max_abs_error_min_bound=max_err_min, max_abs_error_max_bound=max_err_max),
        targets=tgt_rows,
        interpretation=(
            'Under the audited symmetric copying/background mixture (q=2/3), the GC-changing share cannot '
            'exceed 2/3 for any copying fraction f or background composition p_bg. Both independent E25 '
            'Icelandic de novo observations (520,763/618,192 = 84.24% overall; 407,157/504,586 = 80.69% '
            'excluding CpG-to-TpG) exceed this sharp symmetric ceiling, so the Stage 5 discrepancy is '
            'structural under that mixture rather than a choice of f or p_bg. The raw and excluding-CpG '
            'denominators differ (618,192 vs 504,586 substitutions), the exclusions remove a context-specific '
            'mutation class, and the observations are from one human population/annotation context; they are '
            'not directly interchangeable with clade-neutral E05 mu or component-U coverage.'),
        comparability_limitations=[
            'E25 raw denominator 618,192 includes CpG-to-TpG; excluding-CpG denominator 504,586 removes it.',
            'Both are Icelandic de novo SNVs, conditioned on detected mutation and annotation context; cross-population and cross-species comparability is limited.',
            'E25 is an empirical mutation-spectrum observation, not an estimate of the model copying fraction or background p_bg.',
            'The q extension is an explicitly hypothetical nested model; q fitting to E25 is not independent biological validation.',
        ])
    pd.DataFrame(rows).to_csv(os.path.join(HERE, 'stage6_spectrum_bounds.tsv'), sep='\t', index=False, float_format='%.15g')
    pd.DataFrame(tgt_rows).to_csv(os.path.join(HERE, 'stage6_E25_targets.tsv'), sep='\t', index=False, float_format='%.15g')
    with open(os.path.join(HERE, 'stage6_spectrum_bounds.json'), 'w') as fh:
        json.dump(summary, fh, indent=2); fh.write('\n')
    print(json.dumps({k: summary[k] for k in ['numeric_verification', 'targets']}, indent=2))


if __name__ == '__main__':
    main()
