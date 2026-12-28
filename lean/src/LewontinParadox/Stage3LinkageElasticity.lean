/-
# Nonlinear linkage level and elasticity (Stage 3)

The linkage closure scales the focal effective population size by a factor
`B` inside the nonlinear conditional-identity law
`Q(B, beta) = B*beta/(2*B*beta+1)`, where `beta = 2*M*mu/3` is proportional to
population size.  Consequently a linkage factor is not a constant multiplier
of identity diversity: its continuous log-log elasticity with respect to
population size is `1/(2*B*beta+1) = 1 - 2*Q`.  Suppressing the level by
lowering `B` therefore drives the conditional-identity elasticity towards `1`
rather than leaving it unchanged.  The theorems below formalize this exact
relation, monotonicity, the single-component level threshold, and the
incompatibility of a very low level with low elasticity.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace LewontinParadox.Stage3LinkageElasticity

/-- Conditional focal identity level under effective-size linkage factor `B`
and mutation-drift parameter `beta`. -/
noncomputable def linkedIdentityLevel (B beta : ℝ) : ℝ :=
  (B * beta) / (2 * B * beta + 1)

/-- Continuous log-log elasticity of `linkedIdentityLevel` with respect to
`beta` (equivalently population size when `B` is held fixed). -/
noncomputable def linkedIdentityElasticity (B beta : ℝ) : ℝ :=
  1 / (2 * B * beta + 1)

/-- The nonlinear denominator gives the exact relation
`elasticity = 1 - 2 * level`. -/
theorem elasticity_level_relation {B beta : ℝ} (hB : 0 < B) (hbeta : 0 ≤ beta) :
    linkedIdentityElasticity B beta = 1 - 2 * linkedIdentityLevel B beta := by
  unfold linkedIdentityElasticity linkedIdentityLevel
  have hden : 2 * B * beta + 1 ≠ 0 := by nlinarith
  field_simp [hden]
  ring

/-- Increasing the linkage factor `B` increases the identity level. -/
theorem level_mono {B1 B2 beta : ℝ} (hbeta : 0 ≤ beta) (hB1 : 0 < B1) (hB12 : B1 ≤ B2) :
    linkedIdentityLevel B1 beta ≤ linkedIdentityLevel B2 beta := by
  unfold linkedIdentityLevel
  have hd1 : 0 < 2 * B1 * beta + 1 := by nlinarith
  have hd2 : 0 < 2 * B2 * beta + 1 := by nlinarith
  rw [div_le_div_iff₀ hd1 hd2]
  nlinarith [mul_nonneg hbeta (sub_nonneg.mpr hB12)]

/-- Increasing the linkage factor `B` decreases the conditional-identity
elasticity: linkage suppression pushes elasticity upward. -/
theorem elasticity_antitone {B1 B2 beta : ℝ} (hbeta : 0 ≤ beta)
    (hB1 : 0 < B1) (hB12 : B1 ≤ B2) :
    linkedIdentityElasticity B2 beta ≤ linkedIdentityElasticity B1 beta := by
  unfold linkedIdentityElasticity
  have hd1 : 0 < 2 * B1 * beta + 1 := by nlinarith
  have hd2 : 0 < 2 * B2 * beta + 1 := by nlinarith
  rw [div_le_div_iff₀ hd2 hd1]
  nlinarith [mul_nonneg hbeta (sub_nonneg.mpr hB12)]

/-- Exact single-component level threshold: for a target `R < 1/2`,
`Q(B,beta) ≤ R` iff `B ≤ R / (beta * (1 - 2 R))`. -/
theorem level_le_threshold_iff {B beta R : ℝ}
    (hB : 0 ≤ B) (hbeta : 0 < beta) (hR : R < 1 / 2) :
    linkedIdentityLevel B beta ≤ R ↔ B ≤ R / (beta * (1 - 2 * R)) := by
  unfold linkedIdentityLevel
  have hd : 0 < 2 * B * beta + 1 := by nlinarith
  have hpos : 0 < beta * (1 - 2 * R) := by nlinarith
  constructor
  · intro h
    rw [div_le_iff₀ hd] at h
    rw [le_div_iff₀ hpos]
    nlinarith
  · intro h
    rw [le_div_iff₀ hpos] at h
    rw [div_le_iff₀ hd]
    nlinarith

/-- A low conditional identity level (at most 0.05) forces conditional
identity elasticity of at least 0.9 under the nonlinear closure. -/
theorem low_level_forces_high_elasticity {B beta : ℝ}
    (hB : 0 < B) (hbeta : 0 ≤ beta)
    (hlevel : linkedIdentityLevel B beta ≤ 1 / 20) :
    9 / 10 ≤ linkedIdentityElasticity B beta := by
  rw [elasticity_level_relation hB hbeta]
  linarith

/-- If the GC-changing component alone exceeds a target ceiling, no
nonnegative GC-conserving component can satisfy the ceiling. -/
theorem level_ceiling_infeasible {pi_ch pi_co pi_max : ℝ}
    (hco : 0 ≤ pi_co) (hH : pi_max < pi_ch) :
    pi_max < pi_ch + pi_co := by
  linarith

end LewontinParadox.Stage3LinkageElasticity
