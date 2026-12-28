# Stage 5: direct within-class discrimination in a four-nucleotide focal model

Stage 5 on `research/plateau-dialectic-2026-12` from audited Stage 4 baseline
`bb827f8`. Four focal nucleotides A,T (W) and G,C (S), ordered donor/recipient
copying `q(a,r)=1/2+b_ar`, antisymmetric `b_ra=-b_ar`, physical bound
`|b_ar|<=1/2`; calibrated S-over-W `b[S,W]=+0.178`; independent within-class
`b_AT=alpha`, `b_GC=gamma`; fixed `U=7.87e-6`, `mu=4.608702686559481e-9`,
`Ne=0.1Nc`, `M=0.2Nc`.

**Exact separation.** The S-class frequency `p=x_G+x_C` has copying drift
`2U delta p(1-p)`, with `alpha`/`gamma` cancelling identically; mutation and WF
sampling also close for `p`. Hence `pi_ch=2E[p(1-p)]` is autonomous and equal to
the Stage 4 W/S-only control for every `alpha,gamma`. `Q=2(x_Ax_T+x_Gx_C)` obeys
the exact generator decomposition in the report and `LQ_generator_decomposition`
in `lean/src/LewontinParadox/Stage5WithinClassBias.lean`; the within-class terms
are `alpha q_W(x_T-x_A)` and `gamma q_S(x_C-x_G)` with sign set by rare/common
favoured identity. `A<->T` and `G<->C` swaps leave `Q` invariant; reverse-complement
event-wise orientation averaging cancels `alpha,gamma` and returns W/S-only,
while persistent opposite-sign site mixtures retain within-site `Q` and must not
be replaced by pooled allele frequencies.

**Outputs.**
- `model.py` — bias matrix, exact event map `M_i=x_i(1+2(Bx)_i)`, map step,
  deterministic fixed point, large-M limits, exact reduced S-class 1D `Q`
  expectation (`q_s_exact_1d`, mpmath 1F1 / asymptotic Laplace series),
  orientation helpers.
- `wf_mc5.cpp`, `simulate.py` — rescaled 4-state WF with GSL binomial sampling,
  splitmix streams, monomorphic-event shortcut; primary controls (`R=256`, six
  scenarios x 37 `Nc`) and preference scan (`R=64`, 43 scenarios x 37 `Nc`).
- `threshold_scan.py` — gamma/alpha grid scan at fixed parameters.
- `extras.py` — boundary spot (`R=512`, 9 scenarios x 3 `Nc`), half-rate
  convergence and double-duration checks (`R=512` at `Nc=1e9`).
- `run.py` — bootstrap predictions/bands, matched recovery table, orientation
  table, exact1d table, threshold roots, preference region map, qualifying
  ranges, large-M limits, conditional-anchor separation, metrics JSON.
- `checks.py` — symbolic `LQ` identity; random-state class/event-map checks;
  exact `M=4` full Markov chains vs C++ for five bias scenarios; class-marginal
  independence; sign symmetry; reduced mpmath validation; threshold/range/region
  assertions; recovery/orientation/convergence/duration/boundary assertions;
  conditional-anchor impossibility assertion.
- `stage5_evidence_matrix.tsv`, `stage5_evidence_comparison.tsv` — independent
  literature evidence separated into within-class repair efficiency, directional
  transmission, W/S gBGC calibration, strand/orientation, mutation asymmetry and
  thermodynamics; `b_AT,b_GC` rules are exploratory and lack direct persistent
  transmission estimates at required magnitude.
- `stage5_evidence_matrix.tsv` and report cite Detloff et al. 1991, Lichten et
  al. 1990, Brown & Jiricny 1988, Brown et al. 1989, Smeds et al. 2016,
  Duret & Arndt 2008, Allawi & SantaLucia 1998/1999, Nag & Petes 1990.

**Thresholds (benchmark-only, reduced exact model + MC validation).**
`|gamma| >= 0.013090296` gives an intermediate simultaneous point at
`Nc=5.3111e7`; `|gamma| >= 0.013509870` reaches the high-census endpoint
`Nc=1e13`; full-MC endpoint root `0.013511675 +/- 0.0000888`, boundary
full-minus-reduced offset `2.34e-5 +/- 1.46e-4`. The admissible region is
`max(|b_AT|,|b_GC|)<=0.5`; thresholds are nearly vertical in `|gamma|` because
`H` is alpha-independent and W-class mass is `~0.0011` at high census. Fixed-
parameter ranges and longest span (6.25 log10 decades at `|gamma|>=0.178`) are
in `stage5_qualifying_ranges.tsv`. The stronger conditional control-anchored
profile is infeasible for any within-class bias at 36/37 points because its
target falls below autonomous `H_exact` (e.g. `Nc=1e6`: target `2.92e-5` vs
`H=0.001112`); benchmark-only and conditional anchor are kept separate.

**Validation.** All checks pass (`stage5_validation.json`): exact chain max
`|z|=2.32`; neutral/W-S-only recovery max total relative errors `2.13%/2.17%`
(raw H outliers at tiny SE reported); half-rate max `|z|=1.50`, duration
`|z|=1.63`; boundary `|z|<4`; orientation persistent `0.003285` vs event-wise
`0.501054` vs pooled `0.501094` at `Nc=1e13`; conditional anchor 36/37
infeasible. Lean `Stage5WithinClassBias.lean` builds locally (2125 jobs); fresh
non-cached Mathlib attempt timed out at 240 s at target `1853/2133`
(`lean_build_evidence.json`).

Run from repository root:
```sh
bash analysis/molecular_origins_stage5/reproduce_all.sh
```
