#!/usr/bin/env python3
"""Integer lower certificates for H* in docs/passenger-c-m.md.

The comparisons and iterations use only integers or fractions. Floats are
used only to print. The two population thresholds are sufficient, not optimal.
"""
from fractions import Fraction as F


NU = F(2, 10**9)
MU = F(1, 10**8)
S = 2 * F(787, 10**8) * F(178, 1000)
TARGET = F(38, 10_000)
SCALE = 10**15
HORIZON = 125_000_000  # lambda^t >= 1 - t/HORIZON


def ceil_div(a, b):
    return (a+b-1)//b


def lower_het(start, increment):
    """h/SCALE is an upper bound on the coalesced fraction at depth t."""
    assert (1-2*NU)**2 >= 1-F(1, HORIZON)
    h = start
    total = 0
    for t in range(HORIZON):
        if h >= SCALE:
            break
        total += (HORIZON-t)*(SCALE-h)
        h += increment(h)
    return 2*NU*(1-NU)*F(total, HORIZON*SCALE)


def shadow(M, flanks):
    """Iterate the geometric shadow-pair lower envelope in loss units."""
    # Twice the largest switch budget, in units of 1/SCALE.
    cost = 2*flanks*MU*SCALE/(1-2*MU)
    charge = ceil_div(cost.numerator, cost.denominator)
    return lower_het(0, lambda h: ceil_div(SCALE-h, M)+charge)


def fourth_moment(M):
    """Iterate the upper envelope for the cube root of E[sum F_i^4]."""
    assert ((1+S)**4-1)/3 <= F(3736, 10**9) < 1
    assert 2*(1+S)**3 <= F(200002, 100000)
    drift = ceil_div(200002*SCALE, 100000*M)

    def increment(h):
        return ceil_div(3736*h*(SCALE-h), SCALE*10**9) + drift

    return lower_het(ceil_div(SCALE, M), increment)


def main():
    for M, flanks in [(1_100_000, 1), (1_200_000, 2), (2_000_000, 2), (10_000_000, 2)]:
        value = shadow(M, flanks)
        assert value > TARGET
        print(f'shadow: M >= {M}, flanks <= {flanks}, H* >= {float(value):.9f} (rounded)')
    value = fourth_moment(22_000_000)
    assert value > TARGET
    print(f'fourth moment: M >= 22000000, H* >= {float(value):.9f} (rounded)')


if __name__ == '__main__':
    main()
