/-
# Linkage scale invariance and level feasibility (Stage 3)

If a linkage/background-selection factor `B` multiplies the focal identity
component by a constant independent of population size, it changes the level
of identity diversity but cancels exactly from the discrete log-log elasticity.
This isolates the linkage-induced change in level from any change in slope.
The second result records the elementary simultaneous-level infeasibility:
if the class component alone exceeds a target ceiling, no nonnegative identity
component can bring the total below that ceiling.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace LewontinParadox.Stage3LinkageElasticity

/-- Discrete log-log elasticity between two positive values. -/
noncomputable def discreteLogElasticity (x1 x2 stride : ℝ) : ℝ :=
  (Real.log x2 - Real.log x1) / stride

/-- A positive constant multiplicative factor cancels in log differences. -/
theorem log_scale_cancels {c x1 x2 : ℝ} (hc : 0 < c) (hx1 : 0 < x1) (hx2 : 0 < x2) :
    Real.log (c * x2) - Real.log (c * x1) = Real.log x2 - Real.log x1 := by
  rw [Real.log_mul (ne_of_gt hc) (ne_of_gt hx2),
      Real.log_mul (ne_of_gt hc) (ne_of_gt hx1)]
  ring

/-- Constant linkage scaling changes the identity level but not its
discrete log-log elasticity. -/
theorem constant_linkage_scale_invariance {B x1 x2 stride : ℝ}
    (hB : 0 < B) (hx1 : 0 < x1) (hx2 : 0 < x2) :
    discreteLogElasticity (B * x1) (B * x2) stride
      = discreteLogElasticity x1 x2 stride := by
  unfold discreteLogElasticity
  rw [log_scale_cancels hB hx1 hx2]

/-- If the GC-changing component alone exceeds a target ceiling, no
nonnegative GC-conserving component can satisfy the ceiling. -/
theorem level_ceiling_infeasible {pi_ch pi_co pi_max : ℝ}
    (hco : 0 ≤ pi_co) (hH : pi_max < pi_ch) :
    pi_max < pi_ch + pi_co := by
  linarith

end LewontinParadox.Stage3LinkageElasticity
