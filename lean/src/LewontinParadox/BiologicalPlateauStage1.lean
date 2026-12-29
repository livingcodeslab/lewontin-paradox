/-
# Stage 1: biologically resolved plateau criterion and minimal-model identities

Formalized model-specific lemmas used by the Stage 1 baseline:

* `one_sided_implies_two_sided`: the former criterion `0 ≤ beta ≤ 0.1`
  implies the new primary criterion `|beta| ≤ 0.1` (with the same T cap).
* `classDrift_pos_below_half` and `classDrift_half_pos`: with positive
  copying bias `U*delta > 0` and positive mutation rate, the deterministic
  W/S class drift is strictly positive for every `0 < p ≤ 1/2`; hence a
  population-genetic equilibrium p cannot lie at or below 1/2.  This is the
  formal core of the GC-composition sanity constraint.
* `mutationOnlyHighMTotal_ge_half`: a mutation-asymmetry-only model without
  within-class copying bias has high-census total diversity
  `1/2 + p(1-p) ≥ 1/2`, strictly above the 0.01643 plateau cap.
* `coupling_upper_support_monotone`: increasing the nonnegative coupling
  error envelope can only tighten the upper-support constraint; if support
  holds at a larger envelope it holds at every smaller scale.  Thus removing
  the transferred coupling allowance cannot create a new exclusion.

Scope: algebra and interval inequalities; finite-population numerical
envelopes, aggregate observations and empirical mechanism claims are not
formalized here.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace LewontinParadox.BiologicalPlateauStage1

noncomputable section

/-- Deterministic W/S class drift in the minimal four-base copying model. -/
def classDrift (mu U delta p : ℝ) : ℝ :=
  2 * U * delta * p * (1 - p) + (2 * mu / 3) * (1 - 2 * p)

/-- Positive copying bias and mutation make class drift positive below 1/2. -/
theorem classDrift_pos_below_half (mu U delta p : ℝ)
    (hmu : 0 < mu) (hU : 0 < U) (hdelta : 0 < delta)
    (hp0 : 0 < p) (hplt : p < 1 / 2) :
    0 < classDrift mu U delta p := by
  unfold classDrift
  have hp1 : 0 < 1 - p := by linarith
  have h1 : 0 < 2 * U * delta * p * (1 - p) := by positivity
  have h2 : 0 < 1 - 2 * p := by linarith
  have h3 : 0 < (2 * mu / 3) * (1 - 2 * p) := by positivity
  linarith

/-- At p = 1/2 the class drift is strictly positive. -/
theorem classDrift_half_pos (mu U delta : ℝ)
    (hU : 0 < U) (hdelta : 0 < delta) :
    0 < classDrift mu U delta (1 / 2) := by
  unfold classDrift
  have h : 0 < U * delta := mul_pos hU hdelta
  nlinarith

/-- No interior equilibrium of the deterministic class equation can have
p ≤ 1/2 when copying bias and mutation are positive. -/
theorem equilibrium_gt_half (mu U delta p : ℝ)
    (hmu : 0 < mu) (hU : 0 < U) (hdelta : 0 < delta)
    (hp0 : 0 < p) (hp1 : p < 1)
    (heq : classDrift mu U delta p = 0) :
    1 / 2 < p := by
  by_contra hnot
  have hle : p ≤ 1 / 2 := by linarith
  rcases lt_or_eq_of_le hle with hlt | heqhalf
  · have hpos := classDrift_pos_below_half mu U delta p hmu hU hdelta hp0 hlt
    linarith
  · subst heqhalf
    have hpos := classDrift_half_pos mu U delta hU hdelta
    linarith

/-- Former one-sided criterion implies the revised two-sided criterion. -/
theorem one_sided_implies_two_sided {T beta cap : ℝ}
    (hT : T ≤ cap) (h0 : 0 ≤ beta) (h1 : beta ≤ 1 / 10) :
    T ≤ cap ∧ |beta| ≤ 1 / 10 := by
  refine ⟨hT, ?_⟩
  rw [abs_le]
  constructor <;> linarith

/-- High-census total diversity without within-class copying bias, at class
frequency p, is `1/2 + p(1-p)`. -/
def mutationOnlyHighMTotal (p : ℝ) : ℝ := 1 / 2 + p * (1 - p)

theorem mutationOnlyHighMTotal_ge_half (p : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) :
    1 / 2 ≤ mutationOnlyHighMTotal p := by
  unfold mutationOnlyHighMTotal
  have h : 0 ≤ p * (1 - p) := mul_nonneg hp0 (by linarith)
  linarith

/-- Mutation asymmetry alone cannot reach the low plateau cap. -/
theorem mutationOnlyHighMTotal_gt_cap (p : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) :
    (1643 / 100000 : ℝ) < mutationOnlyHighMTotal p := by
  have h := mutationOnlyHighMTotal_ge_half p hp0 hp1
  norm_num at h ⊢
  linarith

/-- Coupling-envelope monotonicity for upper support.  If the upper
constraint holds at scale S ≥ s with nonnegative slope E, it holds at s. -/
theorem coupling_upper_support_monotone {T0 E s S cap : ℝ}
    (hE : 0 ≤ E) (hle : s ≤ S) (hcap : T0 + S * E ≤ cap) :
    T0 + s * E ≤ cap := by
  have hm : s * E ≤ S * E := mul_le_mul_of_nonneg_right hle hE
  linarith

end

end LewontinParadox.BiologicalPlateauStage1
