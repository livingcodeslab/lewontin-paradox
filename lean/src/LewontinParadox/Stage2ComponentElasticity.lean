/-
# Component elasticity and admissible-interval criterion (Stage 2)

For additive diversity components `pi = pi_ch + pi_co`, the total log-log
elasticity is the share-weighted average of the component elasticities.
Equivalently, for a target interval `[lo, hi]` for the total elasticity, the
admissible `pi_co` elasticity is the interval obtained by affinely inverting
that weighted average.  These are the algebraic identities used as a diagnostic
in `analysis/molecular_origins_stage2/`.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace LewontinParadox.Stage2ComponentElasticity

/-- Share-weighted total elasticity from a GC-changing share `f`. -/
def componentElasticity (f bch bco : ℝ) : ℝ :=
  f * bch + (1 - f) * bco

/-- Component identity in share form. -/
theorem component_elasticity_share (pitch pico bch bco : ℝ)
    (h : pitch + pico ≠ 0) :
    (pitch / (pitch + pico)) * bch + (pico / (pitch + pico)) * bco
      = (pitch * bch + pico * bco) / (pitch + pico) := by
  field_simp [h]

/-- The total elasticity equals the share-weighted component average. -/
theorem component_elasticity_identity (pitch pico bch bco : ℝ)
    (h : pitch + pico ≠ 0) :
    componentElasticity (pitch / (pitch + pico)) bch bco
      = (pitch * bch + pico * bco) / (pitch + pico) := by
  unfold componentElasticity
  field_simp [h]
  ring

/-- Membership in a target total-elasticity interval is equivalent to the
corresponding affine interval for the `pi_co` elasticity (when `f < 1`). -/
theorem interval_membership_iff (f bch bco lo hi : ℝ) (hf : 0 < 1 - f) :
    (lo ≤ componentElasticity f bch bco ∧ componentElasticity f bch bco ≤ hi)
      ↔ ((lo - f * bch) / (1 - f) ≤ bco ∧
         bco ≤ (hi - f * bch) / (1 - f)) := by
  unfold componentElasticity
  have hne : (1 - f) ≠ 0 := ne_of_gt hf
  constructor
  · rintro ⟨hlo, hhi⟩
    constructor
    · rw [div_le_iff₀ hf]
      nlinarith
    · rw [le_div_iff₀ hf]
      nlinarith
  · rintro ⟨hlo, hhi⟩
    constructor
    · have h := (div_le_iff₀ hf).mp hlo
      nlinarith
    · have h := (le_div_iff₀ hf).mp hhi
      nlinarith

/-- Soundness direction used as the Stage 2 diagnostic: if the model's
`pi_co` elasticity lies in the affine interval, the resulting total elasticity
lies in `[lo, hi]`. -/
theorem admissible_interval_sound {f bch bco lo hi : ℝ}
    (hf : 0 < 1 - f)
    (hlo : (lo - f * bch) / (1 - f) ≤ bco)
    (hhi : bco ≤ (hi - f * bch) / (1 - f)) :
    lo ≤ componentElasticity f bch bco ∧
      componentElasticity f bch bco ≤ hi :=
  (interval_membership_iff f bch bco lo hi hf).mpr ⟨hlo, hhi⟩

end LewontinParadox.Stage2ComponentElasticity
