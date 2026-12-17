#!/usr/bin/env python3
"""Read-only spectrum and quantile diagnostics for docs/plateau-alternatives.md.

No fit here measures a mutation rate or effective size independently of diversity.
Run directly from this checkout; uses the same primary summaries as edge_sensitivity.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import norm


AUDIT = Path(__file__).resolve().parents[2] / 'results/vgp500/v1/swdef_audit'
QUANTILES = (.1, .5, .9, .95, .99)


def invert_clock(differences):
    """Three mismatch densities -> 2*total mutation rate/hazard and rate shares.

    Symmetric four-state mutation, common exponential pair time within a taxon.
    Each cut sums two of the three mismatch classes.
    """
    cuts = differences.sum(axis=1, keepdims=True) - differences
    assert np.all(differences >= 0) and np.all(cuts < .5)
    scales = cuts / (1 - 2 * cuts)
    clock = scales.sum(axis=1) / 2
    return clock, 1 - scales / clock[:, None]


def check_clock():
    # Independent four-state resolvent, not the cut equations used for inversion.
    rates = np.array([.07, .03, .02])
    hazard = .35
    generator = np.r_[-rates.sum(), rates][np.bitwise_xor.outer(np.arange(4), np.arange(4))]
    differences = np.linalg.solve(hazard * np.eye(4) - 2 * generator, [hazard, 0, 0, 0])
    clock, shares = invert_clock(differences[None, 1:])
    np.testing.assert_allclose(clock, 2 * rates.sum() / hazard)
    np.testing.assert_allclose(shares[0], rates / rates.sum())


def add_clock(rows):
    rows = rows.copy()
    total = rows.pi_core.to_numpy()
    transition = total * rows.ts_core.to_numpy()
    conserving = total / (1 + rows.ratio_core.to_numpy())
    changing_tv = total - conserving - transition
    clock, shares = invert_clock(np.column_stack((transition, changing_tv, conserving)))
    assert np.all(shares > 0)
    np.testing.assert_allclose(shares.sum(axis=1), 1)
    rows['clock'] = clock
    rows['co_share'] = shares[:, 2]
    rows['tv_ratio'] = changing_tv / conserving
    return rows


def quantiles(nc, response):
    """Dual log-quantile fits as in edge_sensitivity.py, intercept at 10^7."""
    x = np.log10(nc) - 7
    assert np.all(response > 0)
    y = np.log10(response)
    design = np.vstack((np.ones_like(x), x))
    fits = []
    for q in QUANTILES:
        fit = linprog(-y, A_eq=design, b_eq=[0, 0], bounds=(q - 1, q), method='highs')
        assert fit.success, fit.message
        fits.append(-fit.eqlin.marginals)
    return np.array(fits)


def main():
    check_clock()
    raw = pd.read_csv(AUDIT / 'figure_data_species.tsv', sep='\t')
    census = add_clock(raw.loc[raw.has_census])
    screened = census.loc[census.flag == 0]
    primary = census.loc[census.nc >= 1e4]
    high = primary.loc[primary.nc >= 1e7]
    current = pd.read_csv(AUDIT / 'current_core_mask_species_summary.tsv', sep='\t')
    alternate = primary[['species', 'nc']].merge(current, on='species', validate='one_to_one')
    alternate = add_clock(alternate)
    matched = primary.loc[primary.species.isin(alternate.species)]
    samples = (census, screened, primary, high, alternate)
    assert tuple(map(len, samples)) == (275, 192, 256, 109, 255)
    print('Screened census: changing/conserving transversion ratios <1, >1:',
          (screened.tv_ratio < 1).sum(), (screened.tv_ratio > 1).sum())
    diverse = census.loc[census.pi_total >= .01]
    assert len(diverse) == 18
    print('Total >=1%: ranges of transversion ratio and implied conserving mutation share')
    print(diverse[['tv_ratio', 'co_share']].agg(['min', 'median', 'max']))
    print('Screened census, implied conserving mutation share by clade')
    print(screened.groupby('clade').co_share.agg(['size', 'median']))

    slopes = pd.read_csv(AUDIT / 'edge_sensitivity/component_slopes.tsv', sep='\t')
    print('Free fits and normal location/scale prediction from q50 and q90:', QUANTILES)
    for col in ('pi_total', 'pi_ch', 'pi_co'):
        fits = quantiles(primary.nc, primary[col])
        reference = slopes.loc[(slopes['sample'] == 'primary') & (slopes.component == col)]
        np.testing.assert_allclose(fits[1:, 1], reference.slope, rtol=0, atol=1e-7)
        scale = (fits[2] - fits[1]) / norm.ppf(.9)
        predicted = fits[1] + norm.ppf(QUANTILES)[:, None] * scale
        assert np.all(scale[0] + scale[1] * (np.log10(primary.nc) - 7) > 0)
        print(col, 'actual', fits[:, 1].round(5), 'predicted', predicted[:, 1].round(5))
        print('  log10 spread at 10^7 and change per decade:', scale.round(5))
        print('  q99 at 10^7 actual fit, predicted:', 10**fits[-1, 0], 10**predicted[-1, 0])

    print('Log slopes of Y/(1-Y/A): sample n A', QUANTILES)
    for name, rows in [('primary', primary), ('screened', primary.loc[primary.flag == 0]),
                       ('high', high), ('matched', matched), ('alternate', alternate)]:
        print(name, 'max Y:', rows.clock.max())
        for A in (np.inf, .02, .018):
            assert rows.clock.max() < A
            response = rows.clock / (1 - rows.clock / A)
            print(name, len(rows), A, quantiles(rows.nc, response)[:, 1].round(5))
    print('Passed four-state inversion, sample, rate-share and archived free-slope checks.')


if __name__ == '__main__':
    main()
