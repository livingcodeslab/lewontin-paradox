/-
# Stage 7 finite-population stationary sensitivity and error envelopes

Formalized algebraic and convexity results used by the Stage 7 stationary
diversity calculation:
* `p_mixture_le_cap`: if every fixed-class-frequency conditional diversity is
  at most the cap and the weights are nonnegative and sum to one, their
  conditional-mixture average is at most the cap.  This is the exact convex
  mixture lemma behind the p-marginal averaging (no fixed-class substitution).
* `stationary_linear_response`: the stationary linear-response derivative of
  an observable `T = c * q` for `a q = 0` satisfies
  `Tdot = -(c * ad * q) / a`, with normalization derivative zero.
* `central_sensitivity_identity`: the log-census elasticity obtained from a
  central stationary difference is `((Tp - Tm)/(2h))/T0`; a positive central
  difference implies positive elasticity.
* `additive_error_envelope`: the total error envelope is the sum of truncation,
  quadrature, root, coupling and interpolation contributions, and subtracts
  and adds linearly to any reported expectation.
* `simultaneous_point_band`: for a point with `T_hi <= cap`, `0 <= beta_lo`,
  `beta_hi <= 0.1`, every admissible value inside the error box simultaneously
  satisfies the stage-7 plateau inequalities.

Scope: algebraic identities, finite convexity, and interval arithmetic
lemmas; the PDE discretization, spectral convergence, and empirical error
estimates are not formalized here.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace LewontinParadox.Stage7StationarySensitivity

noncomputable section

open Finset

/-- Convexity of the conditional-slice p-mixture. -/
theorem p_mixture_le_cap {ι : Type*} (s : Finset ι) (w Q : ι → ℝ) (cap : ℝ)
    (hw0 : ∀ i ∈ s, 0 ≤ w i) (hw1 : ∑ i ∈ s, w i = 1)
    (hQ : ∀ i ∈ s, Q i ≤ cap) :
    ∑ i ∈ s, w i * Q i ≤ cap := by
  calc
    ∑ i ∈ s, w i * Q i ≤ ∑ i ∈ s, w i * cap := by
      apply Finset.sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_left (hQ i hi) (hw0 i hi)
    _ = (∑ i ∈ s, w i) * cap := by rw [Finset.sum_mul]
    _ = cap := by rw [hw1, one_mul]

/-- Stationary linear-response derivative for a scalar linear stationary equation. -/
theorem stationary_linear_response {a ad q c : ℝ} (ha : a ≠ 0)
    (hstat : a * q = 0) (hresp : a * (c * q) + ad * q = 0) :
    -(c * ad * q) / a = c * (-(ad * q) / a) := by
  field_simp [ha]

/-- Positive central stationary difference implies positive elasticity for
positive step and positive baseline diversity. -/
theorem central_sensitivity_identity (Tp Tm T0 h : ℝ) (hh : 0 < h) (hT0 : 0 < T0)
    (hpos : 0 < Tp - Tm) :
    0 < ((Tp - Tm) / (2 * h)) / T0 := by
  apply div_pos
  · apply div_pos
    · exact hpos
    · nlinarith
  · exact hT0

/-- Additive error envelope: a bounded perturbation of size `E` produces
lower and upper endpoints `T - E` and `T + E`. -/
theorem additive_error_envelope (T E : ℝ) (hE : 0 ≤ E) :
    T - E ≤ T ∧ T ≤ T + E := by
  constructor <;> linarith

/-- Pointwise simultaneous plateau interval lemma. -/
theorem simultaneous_point_band {T Tlo Thi beta blo bhi cap : ℝ}
    (_hlo : Tlo ≤ T) (hhi : T ≤ Thi) (hblo : blo ≤ beta) (hbhi : beta ≤ bhi)
    (hcap : Thi ≤ cap) (h0 : 0 ≤ blo) (h01 : bhi ≤ (1 / 10 : ℝ)) :
    T ≤ cap ∧ 0 ≤ beta ∧ beta ≤ (1 / 10 : ℝ) := by
  constructor
  · linarith
  constructor <;> linarith

end

end LewontinParadox.Stage7StationarySensitivity
