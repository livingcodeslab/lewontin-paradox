/-
# Stage 3 elasticity and simultaneous level-elasticity diagnostics

These results concern the declared Stage 3 diagnostic calculations: component
elasticity shares, invariance of discrete log-log elasticity under a constant
total multiplicative suppression, and the neutral four-allele level/elasticity
tradeoff.  They do NOT assert an exact closed form for the population-dependent
linked diffusion; that model is treated with exact finite-M chains and an
explicit conservative uncertainty envelope in analysis/molecular_origins_stage3.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace LewontinParadox.Stage3LinkageElasticity

/-- Discrete log-log elasticity between two positive values. -/
noncomputable def discreteLogElasticity (x1 x2 stride : ℝ) : ℝ :=
  (Real.log x2 - Real.log x1) / stride

/-- Multiplying a diversity curve by a positive constant independent of
population size leaves its discrete log-log elasticity unchanged. -/
theorem constant_total_suppression_preserves_elasticity {c x1 x2 stride : ℝ}
    (hc : 0 < c) (hx1 : 0 < x1) (hx2 : 0 < x2) :
    discreteLogElasticity (c * x1) (c * x2) stride
      = discreteLogElasticity x1 x2 stride := by
  unfold discreteLogElasticity
  rw [Real.log_mul (ne_of_gt hc) (ne_of_gt hx2),
      Real.log_mul (ne_of_gt hc) (ne_of_gt hx1)]
  ring

/-- Total elasticity is the component-share weighted average of the class and
conditional-identity elasticities; in particular, bounds on both component
elasticities bound the total elasticity. -/
theorem elasticity_weighted_average {H Q betaH betaQ betaT lo hi : ℝ}
    (hH : 0 < H) (hQ : 0 < Q) (hloH : lo ≤ betaH) (hloQ : lo ≤ betaQ)
    (hhiH : betaH ≤ hi) (hhiQ : betaQ ≤ hi)
    (hbeta : betaT = (H * betaH + Q * betaQ) / (H + Q)) :
    lo ≤ betaT ∧ betaT ≤ hi := by
  have hsum : 0 < H + Q := by linarith
  constructor
  · rw [hbeta]
    rw [le_div_iff₀ hsum]
    nlinarith [mul_le_mul_of_nonneg_left hloH (le_of_lt hH),
               mul_le_mul_of_nonneg_left hloQ (le_of_lt hQ)]
  · rw [hbeta]
    rw [div_le_iff₀ hsum]
    nlinarith [mul_le_mul_of_nonneg_left hhiH (le_of_lt hH),
               mul_le_mul_of_nonneg_left hhiQ (le_of_lt hQ)]

/-- In the neutral four-allele model total diversity `T(x)=6x/(3+8x)` with
`x = M mu` and log-log elasticity `beta(x)=3/(3+8x)`.  Meeting the Stage 3 level
benchmark `T(x) <= 0.01643` forces `beta(x) >= 0.9`. -/
theorem neutral_level_forces_steep_elasticity {x : ℝ} (hx : 0 < x)
    (hlevel : 6 * x / (3 + 8 * x) ≤ 1643 / 100000) :
    9 / 10 ≤ 3 / (3 + 8 * x) := by
  have hd : 0 < 3 + 8 * x := by linarith
  have hxbound : x ≤ 4929 / 586736 := by
    rw [div_le_iff₀ hd] at hlevel
    nlinarith
  rw [le_div_iff₀ hd]
  nlinarith

/-- If the GC-changing component alone exceeds a target ceiling, no
nonnegative GC-conserving component can satisfy the ceiling. -/
theorem level_ceiling_infeasible {pi_ch pi_co pi_max : ℝ}
    (hco : 0 ≤ pi_co) (hH : pi_max < pi_ch) :
    pi_max < pi_ch + pi_co := by
  linarith

end LewontinParadox.Stage3LinkageElasticity
