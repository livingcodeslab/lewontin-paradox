# Draft paper section: linked conversion pseudoselection (research branch)

*Not yet integrated into manuscript.typ; keep the manuscript/release unchanged
until the authors approve.*

## Linked pseudoselection at a GC-conserving passenger

A single GC-biased conversion event that favours a tract can also change the
fate of a linked allele with no GC advantage of its own. It is a
pseudoselection: the passenger rides the tract-level bias without any fitness
effect of its own.

Let `p` be the frequency of a GC-conserving passenger `A` at the centre of a
tract, `a(x)` its expected pre-mutation shift given the population state `x`,
`nu` the symmetric mutation probability at the centre, `lambda = (1 - 2 nu)^2`
and `H_* = M/(M-1) E[2p(1-p)]`. From the conditional sampling moments and
stationarity of the population distribution,

    [1 - lambda(1 - 1/M)] H_* = 2 nu(1 - nu)
        + lambda { 2 E[(1 - 2p) a] - 2 E[a^2] }.

Both moments of the shift enter: `E[(1 - 2p) a]` and `E[a^2]`. Opposite-phase
effects can cancel in `E[a]` while still changing diversity. With `a = 0` the
formula gives the neutral fixed point
`H_* = 2M nu(1-nu) / (1 + 4(M-1) nu(1-nu))`. In the two-locus tract model,
`a = 2 u delta k D` (the `TractTransmission` passenger marginal). For the
whole tract, with `z` the indicator of the central `A` and `I` the covered
interval,

    a(x) = delta E[ 1_{centre in I} (z_2 - z_1) sgn(G_2 - G_1) | x ],

where `G` counts GC bases inside the interval; the fair part cancels by
exchangeability.

These identities are formalized in `lean/src/LewontinParadox/PassengerEquilibrium.lean`
(`passenger_equilibrium`, `neutral_Hstar`, `passenger_equilibrium_D`,
`tract_shift`).

### What scales

Exact finite-state calculations (fixture rates only) compare the neutral, gBGC
control and linked arms. Every control gives `T = M` for the mean center
pair-coalescence time `T = lim_{nu -> 0} H_*/(2 nu)`. With full tract coupling
the center time is reduced by a slowly growing fraction (`T/M = 0.798` at
`M = 256` and `0.794` at `M = 512`, log-log slope 0.993 over 256-512):
diversity still grows with `M`, so there is no finite limit. Spacing-dependent
co-coverage `k = K(d)` from the human tract-length mixture gives `T/M = 0.818`
at 1 bp and `0.996` at 100 bp (`M = 256`, `r = 0`). The eight-haplotype
three-site calculation (M = 4) gives a 3.25% reduction, distinct from the
two-locus 1.63% at the same M.

See `analysis/passenger/VERDICT.md` for the table, figure command and open
questions (asymptotics, arbitrary spacing/joint coverage, GC-switching real
nucleotides, mapping `M` to census size).
