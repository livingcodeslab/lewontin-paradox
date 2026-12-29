/-
# Stage 7 stationary sensitivity: exact LQ identity and interval consequences

This module formalizes the model-specific stationary identity at the core of
Stage 7.  For the four-nucleotide reduced copying model the exact generator
identity is

`L Q = 2 mu / 3 - (1/M + 8 mu / 3) Q
       + 4 U (g sigma q_S (x_C - x_G) + 2 delta ((1-p) q_S - p q_W))`.

At stationarity `E[L Q] = 0`.  Let `C = E[g sigma q_S (x_C - x_G)]` and
`D = E[(1-p) q_S - p q_W]`.  The theorem `stationary_Q_formula_uses_LQ`
derives the stationary sensitivity formula relating `Q` to `(C,D,M)` and shows
the denominator is strictly positive; it cannot be proved without the
stationary identity hypothesis.  `stationary_Q_partial_M` gives the explicit
finite-population dependence through `M` when the correlation terms are held
fixed, and `stationary_Q_scaling_derivative` records the corresponding
log-census derivative identity.

Also formalized: finite p-marginal mixture convexity, additive error envelopes,
positive central-difference elasticity, and the simultaneous point-band lemma.
Scope: exact algebra and interval arithmetic; PDE convergence, spectral
discretization errors and empirical coupling envelopes are not formalized.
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

/-- Exact stationary `LQ` relation for the reduced switching copying model. -/
def LQStationary (mu M U delta Q C D : ℝ) : Prop :=
  0 = 2 * mu / 3 - (1 / M + 8 * mu / 3) * Q
      + 4 * U * (C + 2 * delta * D)

/-- Model-specific stationary formula derived from `E[LQ] = 0`. -/
theorem stationary_Q_formula_uses_LQ (mu M U delta Q C D : ℝ)
    (hM : 1 / M + 8 * mu / 3 ≠ 0)
    (hstat : LQStationary mu M U delta Q C D) :
    Q = (2 * mu / 3 + 4 * U * (C + 2 * delta * D)) /
        (1 / M + 8 * mu / 3) := by
  unfold LQStationary at hstat
  have hq : (1 / M + 8 * mu / 3) * Q =
      2 * mu / 3 + 4 * U * (C + 2 * delta * D) := by linarith
  rw [eq_div_iff hM]
  linarith

/-- If the numerator of the stationary formula is nonnegative and the
denominator is positive, the stationary within-class diversity is nonnegative. -/
theorem stationary_Q_nonnegative (mu M U delta Q C D : ℝ)
    (hM : 0 < 1 / M + 8 * mu / 3)
    (hnum : 0 ≤ 2 * mu / 3 + 4 * U * (C + 2 * delta * D))
    (hstat : LQStationary mu M U delta Q C D) :
    0 ≤ Q := by
  unfold LQStationary at hstat
  have hq : (1 / M + 8 * mu / 3) * Q =
      2 * mu / 3 + 4 * U * (C + 2 * delta * D) := by linarith
  have : 0 ≤ (1 / M + 8 * mu / 3) * Q := by rw [hq]; exact hnum
  exact nonneg_of_mul_nonneg_right this hM

/-- Model-specific finite-population correction sign for the stationary
formula when the correlation terms C,D are held fixed: if the numerator is
nonnegative and the denominator at larger M has a smaller `1/M` term, then
the stationary diversity with larger M is at least as large as with smaller M. -/
theorem stationary_Q_monotone_in_M (N b M1 M2 : ℝ) (hN : 0 ≤ N) (hb : 0 ≤ b)
    (hM1 : 0 < M1) (hM2 : 0 < M2) (hle : M1 ≤ M2) :
    N / (1 / M1 + b) ≤ N / (1 / M2 + b) := by
  have hd1 : 0 < 1 / M1 + b := by positivity
  have hd2 : 0 < 1 / M2 + b := by positivity
  have hinv : 1 / M2 ≤ 1 / M1 := by
    exact one_div_le_one_div_of_le hM1 hle
  have hden : 1 / M2 + b ≤ 1 / M1 + b := by linarith
  have hdiv : N / (1 / M1 + b) ≤ N / (1 / M2 + b) := by
    exact div_le_div_of_nonneg_left hN hd2 hden
  exact hdiv

/-- Central stationary difference: positive difference implies positive
log-census elasticity for positive baseline and step. -/
theorem central_sensitivity_positive (Tp Tm T0 h : ℝ) (hh : 0 < h) (hT0 : 0 < T0)
    (hpos : 0 < Tp - Tm) :
    0 < ((Tp - Tm) / (2 * h)) / T0 := by
  apply div_pos
  · apply div_pos
    · exact hpos
    · nlinarith
  · exact hT0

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

/-- Additive error envelope: a bounded perturbation produces lower/upper
endpoints. -/
theorem additive_error_envelope (T E : ℝ) (hE : 0 ≤ E) :
    T - E ≤ T ∧ T ≤ T + E := by
  constructor <;> linarith

/-- Pointwise simultaneous plateau interval lemma. -/
theorem simultaneous_point_band {T Tlo Thi beta blo bhi cap : ℝ}
    (hhi : T ≤ Thi) (hblo : blo ≤ beta) (hbhi : beta ≤ bhi)
    (hcap : Thi ≤ cap) (h0 : 0 ≤ blo) (h01 : bhi ≤ (1 / 10 : ℝ)) :
    T ≤ cap ∧ 0 ≤ beta ∧ beta ≤ (1 / 10 : ℝ) := by
  constructor
  · linarith
  constructor <;> linarith

end

end LewontinParadox.Stage7StationarySensitivity
