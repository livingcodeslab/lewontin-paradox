/-
! # Biased tract transmission of a linked passenger

The two-locus, gamete-level probability law of the biased tract-transmission
model (manuscript Fig. 2C and Supplement). A tract that covers an S/W
heterozygote converts the weak marker to the strong allele with
probability `s = 2·u·δ` per generation (excess transmission of S over fair
segregation, per unit of coverage). It carries the passenger at the second
site with conditional probability `k`, so the passenger carry coefficient is
`b = s·k = 2·u·δ·k` (`carryCoeff`).

The rule is defined on the 16 **ordered pairs** of haplotypes drawn
independently with replacement from the population frequencies `x`
(`TwoLocus.lean`, indices `0 = AS`, `1 = AW`, `2 = aS`, `3 = aW`): the first
member is the baseline copy and the second the alternative. If the baseline
is `W` and the alternative is `S`, the marker switches with probability
`s`; the mass `s − b` stays on the baseline haplotype with the marker
switched to `S` and the mass `b` moves to the alternative haplotype. Every
other ordered pair returns the baseline unchanged. The definition
`step` implements exactly this rule; `gametes` averages it over the 16
ordered pairs. Nothing in the definition refers to the marginal formulas
proved below.

## What is proved

* `step_nonneg`, `step_sum_one` — `step` is a probability vector;
  `gametes_nonneg`, `gametes_sum_one` — `gametes` preserves the simplex.
* `marker_marginal` — `q_g = q + s·q·(1−q)`.
* `passenger_marginal` — `p_g = p + b·D`.
* `both_marginal` — `y_AS = x_AS + b·x_AS(1−q) + (s−b)·x_AW·q`.
* `ld_after_drive` — `D_g = (1 + b − s·q − b·q_g)·D` before any further
  recombination.
* `site_only_same_marker` — setting `b = 0` at the same `s` leaves `q_g`
  unchanged and gives `p_g = p`.
* `neutral_limit` — with `s = b = 0` (in particular `u = 0` or `δ = 0`),
  `gametes` returns `x`.
* `swap_passenger`, `swap_passenger_het` — swapping passenger labels
  reverses the signed passenger change and preserves heterozygosity.
* `diploid_coupling`, `diploid_repulsion` — within-diploid predictions for
  the double heterozygotes `AS/aW` and `AW/aS` (averaging the two baseline
  orientations): `P(A) = 1/2 + u·δ·k` and `1/2 − u·δ·k`.
* The three exact fixtures of B3 (`u = 1/2`, `δ = 1/4`, `k = 1/2`, so
  `s = 1/4`, `b = 1/8`), plus `k = 0`, `k = 1`, monomorphic marker, fixed
  passenger and uniform frequencies.

These are one-generation statements about a specified two-locus probability
law. They are not a model of the physical timing of D-loop disruption, and
they do not cover the two-flank configuration of Fig. 2C (which needs the
multi-marker rule of `TractChoice.lean`). When `D = 0` the population
passenger shift vanishes even though individual double heterozygotes can
have strong phase-dependent effects.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.Heterozygosity
import LewontinParadox.TwoLocus

namespace LewontinParadox.TractTransmission

open Finset
open LewontinParadox.Heterozygosity (het het_symm)
open LewontinParadox.TwoLocus

/-- Per-generation marker drive `s = 2·u·δ`. -/
noncomputable def drive (u δ : ℝ) : ℝ := 2 * u * δ

/-- Passenger carry coefficient `b = s·k = 2·u·δ·k`. -/
noncomputable def carryCoeff (u δ k : ℝ) : ℝ := 2 * u * δ * k

/-- The baseline haplotype is weak (`W`): `1 = AW`, `3 = aW`. -/
def isW (i : Hap) : Bool := decide (i = 1) || decide (i = 3)

/-- The alternative haplotype is strong (`S`): `0 = AS`, `2 = aS`. -/
def isS (i : Hap) : Bool := decide (i = 0) || decide (i = 2)

/-- The haplotype with the same passenger and the marker switched to `S`:
`AW ↦ AS`, `aW ↦ aS` (unchanged elsewhere). -/
def toS : Hap → Hap
  | 1 => 0
  | 3 => 2
  | i => i

/-- The gamete probability vector produced by the ordered pair
(baseline `i`, alternative `j`) under the biased tract-transmission rule.
If the baseline is `W` and the alternative is `S`: mass `1 − s` at the
baseline, `s − b` at the baseline with the marker switched to `S`, and `b`
at the alternative. Any other pair returns the baseline. -/
noncomputable def step (s b : ℝ) (i j : Hap) : Hap → ℝ :=
  fun k =>
    if isW i && isS j then
      (if k = i then 1 - s else 0) + (if k = toS i then s - b else 0)
        + (if k = j then b else 0)
    else if k = i then 1 else 0

/-- The gamete distribution after one generation of biased transmission:
the average of `step` over the 16 ordered pairs drawn independently with
replacement from `x`. -/
noncomputable def gametes (s b : ℝ) (x : Hap → ℝ) : Hap → ℝ :=
  fun k => ∑ i, ∑ j, x i * x j * step s b i j k

/-- `step` is nonnegative when `0 ≤ b ≤ s ≤ 1`. -/
theorem step_nonneg {s b : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1)
    (hb0 : 0 ≤ b) (hbs : b ≤ s) (i j k : Hap) :
    0 ≤ step s b i j k := by
  fin_cases i <;> fin_cases j <;> fin_cases k <;>
    simp [step, isW, isS, toS] <;> linarith

/-- `step` is a probability vector: it sums to one. -/
theorem step_sum_one (s b : ℝ) (i j : Hap) :
    ∑ k, step s b i j k = 1 := by
  fin_cases i <;> fin_cases j <;>
    simp [step, isW, isS, toS, Fin.sum_univ_four]

/-- `gametes` preserves nonnegativity of the simplex. -/
theorem gametes_nonneg {s b : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1)
    (hb0 : 0 ≤ b) (hbs : b ≤ s) {x : Hap → ℝ} (hx : ∀ i, 0 ≤ x i) :
    ∀ k, 0 ≤ gametes s b x k := by
  intro k
  unfold gametes
  exact Finset.sum_nonneg (fun i _ => Finset.sum_nonneg (fun j _ =>
    mul_nonneg (mul_nonneg (hx i) (hx j)) (step_nonneg hs0 hs1 hb0 hbs i j k)))

/-- `gametes` preserves the normalisation of the simplex. -/
theorem gametes_sum_one {x : Hap → ℝ} (hn : ∑ i, x i = 1) (s b : ℝ) :
    ∑ k, gametes s b x k = 1 := by
  calc ∑ k, gametes s b x k
      = ∑ k, ∑ i, ∑ j, x i * x j * step s b i j k := rfl
    _ = ∑ i, ∑ k, ∑ j, x i * x j * step s b i j k := by
          rw [Finset.sum_comm]
    _ = ∑ i, ∑ j, ∑ k, x i * x j * step s b i j k := by
          refine Finset.sum_congr rfl (fun i _ => ?_)
          rw [Finset.sum_comm]
    _ = ∑ i, ∑ j, x i * x j * ∑ k, step s b i j k := by
          refine Finset.sum_congr rfl (fun i _ =>
            Finset.sum_congr rfl (fun j _ => ?_))
          rw [Finset.mul_sum]
    _ = ∑ i, ∑ j, x i * x j := by
          refine Finset.sum_congr rfl (fun i _ =>
            Finset.sum_congr rfl (fun j _ => ?_))
          rw [step_sum_one, mul_one]
    _ = (∑ i, x i) * (∑ j, x j) := by
          rw [Finset.sum_mul_sum]
    _ = 1 := by rw [hn, one_mul]

/-- Normalisation of the four frequencies written out. -/
theorem sum_four_eq_one {x : Hap → ℝ} (hn : ∑ i, x i = 1) :
    x 0 + x 1 + x 2 + x 3 = 1 := by
  simpa [Fin.sum_univ_four] using hn

/-- **Marker marginal.** `q_g = q + s·q·(1−q)`. -/
theorem marker_marginal (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    q (gametes s b x) = q x + s * q x * (1 - q x) := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := sum_four_eq_one hn
    linarith
  simp only [q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  simp
  rw [h3]
  ring

/-- **Passenger marginal.** `p_g = p + b·D`. -/
theorem passenger_marginal (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    p (gametes s b x) = p x + b * D x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := sum_four_eq_one hn
    linarith
  simp only [p, q, D, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  simp
  rw [h3]
  ring

/-- **Joint `AS` marginal.** `y_AS = x_AS + b·x_AS·(1−q) + (s−b)·x_AW·q`. -/
theorem both_marginal (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    gametes s b x 0 = x 0 + b * (x 0 * (1 - q x)) + (s - b) * (x 1 * q x) := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := sum_four_eq_one hn
    linarith
  simp only [q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  simp
  rw [h3]
  ring

/-- **Disequilibrium after drive.** Before any further recombination,
`D_g = (1 + b − s·q − b·q_g)·D`. -/
theorem ld_after_drive (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    D (gametes s b x)
      = (1 + b - s * q x - b * q (gametes s b x)) * D x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := sum_four_eq_one hn
    linarith
  simp only [p, q, D, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  simp
  rw [h3]
  ring

/-- **Marker-only control.** With `b = 0` at the same `s`, the marker
marginal is unchanged and `p_g = p`. -/
theorem site_only_same_marker (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s : ℝ) :
    q (gametes s 0 x) = q (gametes s 1 x) ∧ p (gametes s 0 x) = p x := by
  constructor
  · rw [marker_marginal x hn s 0, marker_marginal x hn s 1]
  · rw [passenger_marginal x hn s 0]
    ring

/-- **Neutral limit.** With `s = b = 0` the kernel returns `x`. -/
theorem neutral_limit (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    gametes 0 0 x = x := by
  funext k
  have hn' := sum_four_eq_one hn
  fin_cases k
  · simp [gametes, Fin.sum_univ_four, step, isW, isS, toS]
    linear_combination x 0 * hn'
  · simp [gametes, Fin.sum_univ_four, step, isW, isS, toS]
    linear_combination x 1 * hn'
  · simp [gametes, Fin.sum_univ_four, step, isW, isS, toS]
    linear_combination x 2 * hn'
  · simp [gametes, Fin.sum_univ_four, step, isW, isS, toS]
    linear_combination x 3 * hn'

/-- The passenger-label swap preserves normalisation. -/
theorem sum_swapPassenger (x : Hap → ℝ) :
    ∑ i, swapPassenger x i = ∑ i, x i := by
  simp only [Fin.sum_univ_four, swapPassenger]
  ring

/-- **Passenger-label swap reverses the signed passenger change.** -/
theorem swap_passenger (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    p (gametes s b (swapPassenger x)) - p (swapPassenger x)
      = - (p (gametes s b x) - p x) := by
  have hn' : ∑ i, swapPassenger x i = 1 := by
    rw [sum_swapPassenger, hn]
  have hy := passenger_marginal (swapPassenger x) hn' s b
  have hx := passenger_marginal x hn s b
  rw [hy, hx, D_swapPassenger x hn, p_swapPassenger x hn]
  ring

/-- **Passenger-label swap preserves heterozygosity.** -/
theorem swap_passenger_het (x : Hap → ℝ) (hn : ∑ i, x i = 1) (s b : ℝ) :
    het (p (gametes s b (swapPassenger x)))
      = het (p (gametes s b x)) := by
  have hn' : ∑ i, swapPassenger x i = 1 := by
    rw [sum_swapPassenger, hn]
  have hy := passenger_marginal (swapPassenger x) hn' s b
  have hx := passenger_marginal x hn s b
  have hp : p (gametes s b (swapPassenger x)) = 1 - p (gametes s b x) := by
    rw [hy, hx, D_swapPassenger x hn, p_swapPassenger x hn]
    ring
  rw [hp]
  exact (het_symm (p (gametes s b x))).symm

/-! ## Within-diploid predictions -/

/-- Probability that a gamete from the ordered pair (baseline `i`,
alternative `j`) carries the passenger `A` (haplotypes `0 = AS` and
`1 = AW`). -/
noncomputable def aFreq (s b : ℝ) (i j : Hap) : ℝ :=
  step s b i j 0 + step s b i j 1

/-- **Coupling double heterozygote `AS/aW`.** Averaging the two baseline
orientations with equal probability gives `P(A) = 1/2 + u·δ·k`. -/
theorem diploid_coupling (u δ k : ℝ) :
    (aFreq (drive u δ) (carryCoeff u δ k) 0 3
      + aFreq (drive u δ) (carryCoeff u δ k) 3 0) / 2 = 1/2 + u * δ * k := by
  simp only [aFreq, step, isW, isS, toS, drive, carryCoeff]
  simp
  ring

/-- **Repulsion double heterozygote `AW/aS`.** Averaging the two baseline
orientations with equal probability gives `P(A) = 1/2 − u·δ·k`. -/
theorem diploid_repulsion (u δ k : ℝ) :
    (aFreq (drive u δ) (carryCoeff u δ k) 1 2
      + aFreq (drive u δ) (carryCoeff u δ k) 2 1) / 2 = 1/2 - u * δ * k := by
  simp only [aFreq, step, isW, isS, toS, drive, carryCoeff]
  simp
  ring

/-- Full co-coverage (`u = 1`, `k = 1`): coupling gives `1/2 + δ`. -/
theorem diploid_coupling_full (δ : ℝ) :
    (aFreq (drive 1 δ) (carryCoeff 1 δ 1) 0 3
      + aFreq (drive 1 δ) (carryCoeff 1 δ 1) 3 0) / 2 = 1/2 + δ := by
  have h := diploid_coupling 1 δ 1
  simpa using h

/-- Full co-coverage (`u = 1`, `k = 1`): repulsion gives `1/2 − δ`. -/
theorem diploid_repulsion_full (δ : ℝ) :
    (aFreq (drive 1 δ) (carryCoeff 1 δ 1) 1 2
      + aFreq (drive 1 δ) (carryCoeff 1 δ 1) 2 1) / 2 = 1/2 - δ := by
  have h := diploid_repulsion 1 δ 1
  simpa using h

/-! ## Exact fixtures (B3)

`u = 1/2`, `δ = 1/4`, `k = 1/2`: `s = 1/4`, `b = 1/8`; in all three
cases `q_g = 9/16`. In the last row `H(p) = 3/8` and `H(p_g) = 799/2048`,
a required one-step increase (no unconditional loss claim is possible). -/

/-- `u = 1/2`, `δ = 1/4`: the marker drive `s = 1/4`. -/
noncomputable def s0 : ℝ := 1/4

/-- `u = 1/2`, `δ = 1/4`, `k = 1/2`: the carry coefficient `b = 1/8`. -/
noncomputable def b0 : ℝ := 1/8

/-- Fixture 1: `x = (1/2, 0, 0, 1/2)` (`AS/aW`), `D = 1/4`. -/
noncomputable def xC : Hap → ℝ
  | 0 => 1/2
  | 1 => 0
  | 2 => 0
  | 3 => 1/2

/-- Fixture 2: `x = (0, 1/2, 1/2, 0)` (`AW/aS`), `D = −1/4`. -/
noncomputable def xR : Hap → ℝ
  | 0 => 0
  | 1 => 1/2
  | 2 => 1/2
  | 3 => 0

/-- Fixture 3: `x = (1/4, 0, 1/4, 1/2)`, `D = 1/8`. -/
noncomputable def xM : Hap → ℝ
  | 0 => 1/4
  | 1 => 0
  | 2 => 1/4
  | 3 => 1/2

/-- Uniform haplotype frequencies `x = (1/4, 1/4, 1/4, 1/4)`, `D = 0`. -/
noncomputable def xU : Hap → ℝ
  | 0 => 1/4
  | 1 => 1/4
  | 2 => 1/4
  | 3 => 1/4

theorem fixture_coupling :
    D xC = 1/4 ∧ q (gametes s0 b0 xC) = 9/16 ∧ p (gametes s0 b0 xC) = 17/32
      ∧ het (p (gametes s0 b0 xC)) = 255/512 := by
  simp [xC, s0, b0, D, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS, het]
  norm_num

theorem fixture_repulsion :
    D xR = -1/4 ∧ q (gametes s0 b0 xR) = 9/16 ∧ p (gametes s0 b0 xR) = 15/32
      ∧ het (p (gametes s0 b0 xR)) = 255/512 := by
  simp [xR, s0, b0, D, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS, het]
  norm_num

theorem fixture_mixed :
    D xM = 1/8 ∧ p xM = 1/4 ∧ q (gametes s0 b0 xM) = 9/16
      ∧ p (gametes s0 b0 xM) = 17/64 ∧ het (p xM) = 3/8
      ∧ het (p (gametes s0 b0 xM)) = 799/2048 := by
  simp [xM, s0, b0, D, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS, het]
  norm_num

/-- `k = 0` (marker-only control): `p_g = p` and the marker marginal is unchanged. -/
theorem fixture_k0 :
    p (gametes s0 (carryCoeff (1/2) (1/4) 0) xM) = p xM ∧
      q (gametes s0 (carryCoeff (1/2) (1/4) 0) xM) = 9/16 := by
  simp [xM, s0, carryCoeff, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  norm_num

/-- `k = 1`: the full passenger carry, `b = s = 1/4`. -/
theorem fixture_k1 :
    p (gametes s0 (carryCoeff (1/2) (1/4) 1) xM) = p xM + s0 * D xM := by
  have hn : ∑ i, xM i = 1 := by norm_num [xM, Fin.sum_univ_four]
  have h := passenger_marginal xM hn s0 (carryCoeff (1/2) (1/4) 1)
  simpa [s0, carryCoeff] using h

/-- A monomorphic marker with `q = 0` (`x = (0, 1/2, 0, 1/2)`). -/
noncomputable def xQ0 : Hap → ℝ
  | 0 => 0
  | 1 => 1/2
  | 2 => 0
  | 3 => 1/2

/-- A monomorphic marker with `q = 1` (`x = (1/2, 0, 1/2, 0)`). -/
noncomputable def xQ1 : Hap → ℝ
  | 0 => 1/2
  | 1 => 0
  | 2 => 1/2
  | 3 => 0

/-- A fixed passenger with `p = 0` (`x = (0, 0, 1/2, 1/2)`). -/
noncomputable def xP0 : Hap → ℝ
  | 0 => 0
  | 1 => 0
  | 2 => 1/2
  | 3 => 1/2

/-- Monomorphic marker `q = 0`: `q_g = q` and `p_g = p`. -/
theorem fixture_monomorphic_q0 :
    q xQ0 = 0 ∧ q (gametes s0 b0 xQ0) = 0 ∧ p (gametes s0 b0 xQ0) = p xQ0 := by
  simp [xQ0, s0, b0, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  norm_num

/-- Monomorphic marker `q = 1`: `q_g = q` and `p_g = p`. -/
theorem fixture_monomorphic_q1 :
    q xQ1 = 1 ∧ q (gametes s0 b0 xQ1) = 1 ∧ p (gametes s0 b0 xQ1) = p xQ1 := by
  simp [xQ1, s0, b0, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  norm_num

/-- Fixed passenger `p = 0`: `p_g = p` and `D = 0`. -/
theorem fixture_fixed_passenger :
    p xP0 = 0 ∧ D xP0 = 0 ∧ p (gametes s0 b0 xP0) = 0 := by
  simp [xP0, s0, b0, D, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS]

/-- Uniform frequencies: `D = 0`, `p_g = p = 1/2`, `q_g = 1/2 + s/4`. -/
theorem fixture_uniform :
    D xU = 0 ∧ p (gametes s0 b0 xU) = 1/2
      ∧ q (gametes s0 b0 xU) = 1/2 + s0 / 4 := by
  simp [xU, s0, b0, D, p, q, gametes, Fin.sum_univ_four, step, isW, isS, toS]
  norm_num

end LewontinParadox.TractTransmission
