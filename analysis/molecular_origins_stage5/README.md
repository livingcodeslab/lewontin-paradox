# Stage 5: direct within-class discrimination in a four-nucleotide focal model

Stage 5 on `research/plateau-dialectic-2026-12` from audited Stage 4 baseline
`bb827f8`. Four focal nucleotides A,T (W) and G,C (S), ordered donor/recipient
copying `q(a,r)=1/2+b_ar`, antisymmetric `b_ra=-b_ar`, physical bound
`|b_ar|<=1/2`; calibrated S-over-W `b[S,W]=+0.178`; independent within-class
`b_AT=alpha`, `b_GC=gamma`; fixed `U=7.87e-6`, `mu=4.608702686559481e-9`,
`Ne=0.1Nc`, `M=0.2Nc`.

**Exact separation.** S-class frequency `p=x_G+x_C` has copying drift
`2U delta p(1-p)`, with `alpha`/`gamma` cancelling identically; mutation and WF
sampling also close for `p`. Hence `pi_ch=2E[p(1-p)]` is autonomous and equal to
the Stage 4 W/S-only control for every `alpha,gamma`. `Q=2(x_Ax_T+x_Gx_C)` obeys
the exact generator decomposition in the report and `LQ_generator_decomposition`
in `lean/src/LewontinParadox/Stage5WithinClassBias.lean`. `A<->T` and `G<->C`
swaps leave `Q` invariant; reverse-complement event-wise orientation averaging
cancels `alpha,gamma` and returns W/S-only, while persistent opposite-sign site
mixtures retain within-site `Q` and must not be replaced by pooled allele
frequencies.

**Outputs.**
- `model.py` — bias matrix, exact event map `M_i=x_i(1+2(Bx)_i)`, map step,
  deterministic fixed point, large-M limits, exact reduced S-class 1D `Q`
  (`q_s_exact_1d`; dynamic mpmath precision + asymptotic Laplace series),
  orientation helpers.
- `wf_mc5.cpp`, `simulate.py` — rescaled 4-state WF with GSL binomial sampling,
  splitmix streams, monomorphic shortcut; primary controls (`R=256`, six
  scenarios x 37 `Nc`) and preference scan (`R=64`, 43 scenarios x 37 `Nc`).
- `threshold_scan.py` — gamma/alpha grid scan.
- `range_validation.py` — higher-replicate fixed-parameter scenarios
  (`gamma=.0135,.014,.02,.05`, `R=256`) for full-model range uncertainty.
- `extras.py` — boundary spot (`R=512`, 9 scenarios x 3 `Nc`), half-rate
  convergence and double-duration checks (`R=512` at `Nc=1e9`).
- `run.py` — bootstrap predictions/bands, recovery, orientation, exact1d,
  threshold roots, preference region, provisional ranges, full-model range
  uncertainty, threshold bootstrap uncertainty, large-M limits,
  conditional-anchor separation, metrics/validation.
- `checks.py` — symbolic `LQ` identity; random-state class/event-map checks;
  exact `M=4` full chains vs C++ for five bias scenarios; class-marginal
  independence; sign symmetry; reduced mpmath validation; threshold/range/
  region/range-uncertainty assertions; recovery/orientation/convergence/
  duration/boundary assertions; conditional-anchor impossibility; evidence
  matrix citation/status assertions.
- `stage5_evidence_matrix.tsv`, `stage5_evidence_comparison.tsv`,
  `fig_stage5_evidence_comparison.pdf/png` — evidence review separating repair
  efficiency (Detloff 1991; Lichten 1990; Brown & Jiricny 1988; Brown et al.
  1989; Stahl 2016 Table 1 159/51 FC and 78/78 HC, Table 4 19/43 HC and
  422/585 FC with reversed FC direction; Allawi & SantaLucia 1998/Peyret et
  al. 1999 thermodynamics), strand/orientation (Nag & Petes 1990), mutation
  asymmetry, and W/S calibration provenance (human marker-level: Williams
  2015, Halldorsson 2016, Narasimhan 2017 → midpoint `u=7.875e-6`,
  `delta=0.178`; avian Smeds 2016 59% transmission = excess `0.09`, not 0.18,
  cross-class only). `b_AT,b_GC` rules are exploratory.

**Thresholds and uncertainty.** Reduced `p=1` thresholds are
`|gamma|>=0.013090296` (first simultaneous point at `Nc=5.3111e7`) and
`|gamma|>=0.013509870` (reduced endpoint). Full-model MC bootstrap across the
R=64 gamma scan gives gamma_any median `0.01325697` [0.01287692,0.01334431]
(including level and elasticity-crossing noise); endpoint bootstrap is
`0.01351189` [0.01351093,0.01351297]; corrected analytic weighted root is
`0.013511675 +/- 5.6537e-7` (gradient `[-1/b, -(TARGET-a)/b^2]`; the earlier
`8.88e-5` used a wrong sign). **Long reduced spans are not full-model
supported:** `stage5_range_uncertainty.tsv` localizes beta=0.1 crossings
(log10Nc 6.611 single-S, 6.623 dual, 7.787 gamma .0135, 7.726 gamma .014) but
beta=0 crossings are noisy; full-model longest contiguous spans have median
`0.5` dex (95% up to ~`1.0`–`1.2`, per-strong-bias max `1.25`, global tested max `1.75` at gamma .02), and corrected endpoint qualification probabilities are `0.129` single-S, `0.004` dual, `0.551` gamma .014, `0.590`
gamma .020, `0.836` gamma .05, `0` gamma .0135 (fraction of draws where endpoint itself qualifies). In the six range scenarios joint 95%-band supported span is 0 (isolated points only), but across all 43 preference-scan scenarios 10 have at least one pointwise point (a0_g0.0160 has two adjacent points at log10 Nc11/11.25, span0.25); bands are pointwise, not simultaneous, and this criterion fails calibration on the known reduced+noise curve. Probe derivative validation shows coarse 5-point beta at Nc1e7 is -0.003811 vs continuous +0.000577 and injected MC noise turns reduced 6.25 dex into median0.5 dex; raw spans are noise-fragmentation diagnostics, not duration estimates. Calibrated local 0.1-dex fine-grid crossings and noise-injection validation are in stage5_crossing_calibration.tsv: single-S bound[6.541,6.645] vs reduced6.6046, dual[6.517,6.642], gamma .0135[7.668,7.804], .014[7.624,7.754], .020[7.492,7.592], .050[7.035,7.149]; noise injection covers reduced crossing in all six; discretization 0.0015-0.0054 dex; defensible span bounds [0,6.459/6.483/1.227/5.376/5.508/5.965], lower 0 due unresolved endpoint beta sign. Level-only endpoint threshold has rescaling systematic +1.0274e-6 (rescaled deterministic root0.013511041 vs continuous0.013510013), larger than fit SE5.65e-7; simultaneous endpoint qualification requires 0<=beta<=0.1 and is not statistically resolved (no supported endpoint threshold claimed). The reduced 5.25–6.25-dex spans
in `stage5_qualifying_ranges.tsv` are labeled provisional analytic predictions
and the 6.25-dex supported-span claim is withdrawn. The conditional anchor is
infeasible at 36/37 points because `target<H_exact` (`Nc=1e6`: `2.92e-5` vs
`0.001112`); benchmark-only and conditional anchor stay separate.

**Validation.** All checks pass (`stage5_validation.json`): exact chain max
`|z|=2.32`; neutral/W-S-only recovery max total relative errors `2.13%/2.17%`
(raw H outliers at tiny SE reported); half-rate max `|z|=1.50`, duration
`|z|=1.63`; boundary `|z|<4`; orientation persistent `0.003285` vs event-wise
`0.501054` vs pooled `0.501094` at `Nc=1e13`. Lean
`Stage5WithinClassBias.lean` builds locally (2125 jobs); fresh non-cached
Mathlib attempt timed out at 240 s at target `1853/2133`
(`lean_build_evidence.json`).

Figures: `fig_stage5_predictions.pdf` (four-panel control diversity/elasticity),
`fig_stage5_threshold_region.pdf` (gamma legend, unique preference grid,
visible intermediate/endpoint ranges), `fig_stage5_orientation_limits.pdf`
(orientation estimand and high-census limits), and
`fig_stage5_evidence_comparison.pdf` (evidence matrix, magnitude/scope and
Stahl conversion ratios).

Run from repository root:
```sh
bash analysis/molecular_origins_stage5/reproduce_all.sh
```
