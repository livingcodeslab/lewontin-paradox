/-
# Stage 4 collective transmission suppression bound

These results formalize an algebraic consequence of the Stage 4 stationary
moment balance for GC-conserving focal diversity Q_co plus a bound on the total
copying drift available when each tract transmission has directional distortion
bounded by `deltaMax` and tract events occur at fixed rate `u`.

Scope and modelling assumptions
-------------------------------
The derivation concerns the declared Stage 4 minimal class-based copying
generator, in which copying acts only on W/S mismatch orientation and never
directly on within-class identity.  From the focal generator applied to
`Q_co = 2(x_A x_T + x_G x_C)` one obtains the stationary balance
  Q * (1/M + 8*mu/3) = 2*mu/3 + C_Q,
where C_Q is the copying contribution, and bounded transmission distortion
`|h(D)| <= deltaMax` with event fraction `u` implies
  -4 * u * deltaMax * Q <= C_Q.
The theorems below do not assume a particular number of neighbours, their
phase coherence, or a population-size-dependent effective size.  They give
necessary conditions only, not sufficiency, and do not formalize the full
multi-locus diffusion or the numerical simulation.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace LewontinParadox.Stage4CollectiveBound

/-- Universal lower bound on GC-conserving focal diversity for any bounded
class-based copying rule with fixed tract-event budget. -/
theorem collective_q_lower_bound {M u deltaMax mu Q C : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hdelta : 0 ≤ deltaMax)
    (_hQ : 0 ≤ Q)
    (hbalance : Q * (1 / M + 8 * mu / 3) = 2 * mu / 3 + C)
    (hbound : -4 * u * deltaMax * Q ≤ C) :
    (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * deltaMax) ≤ Q := by
  have hden : 0 < 1 / M + 8 * mu / 3 + 4 * u * deltaMax := by positivity
  rw [div_le_iff₀ hden]
  have hprod : Q * (1 / M + 8 * mu / 3 + 4 * u * deltaMax)
      = Q * (1 / M + 8 * mu / 3) + 4 * u * deltaMax * Q := by ring
  nlinarith [hbalance, hbound, hprod]

/-- Necessary threshold on the event-rate/directional-bias product `u*deltaMax`
for any stationary model satisfying the balance and drift bound to reach a
target total diversity `T >= Q`. -/
theorem necessary_u_delta_threshold {M u deltaMax mu Q C T : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hdelta : 0 ≤ deltaMax)
    (hQ : 0 ≤ Q) (hT : 0 < T) (hQT : Q ≤ T)
    (hbalance : Q * (1 / M + 8 * mu / 3) = 2 * mu / 3 + C)
    (hbound : -4 * u * deltaMax * Q ≤ C) :
    ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 4 ≤ u * deltaMax := by
  have hden : 0 < 1 / M + 8 * mu / 3 + 4 * u * deltaMax := by positivity
  have hL := collective_q_lower_bound hM hmu hu hdelta hQ hbalance hbound
  have hLT : (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * deltaMax) ≤ T := le_trans hL hQT
  rw [div_le_iff₀ hden] at hLT
  have hTne : T ≠ 0 := ne_of_gt hT
  have hrewrite : ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 4
      = (2 * mu / 3 - T * (1 / M + 8 * mu / 3)) / (4 * T) := by
    field_simp [hTne]
    ring
  rw [hrewrite]
  rw [div_le_iff₀ (by positivity : (0 : ℝ) < 4 * T)]
  nlinarith [hLT]

/-- Because a transmission probability is at most one, any directional bias
`deltaMax` is at most `1/2`.  Combining this probability cap with the necessary
threshold yields a necessary lower bound on the tract-event budget `u` alone. -/
theorem necessary_event_rate_at_max_bias {M u deltaMax mu Q C T : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hdelta : 0 ≤ deltaMax)
    (hdeltaCap : deltaMax ≤ 1 / 2)
    (hQ : 0 ≤ Q) (hT : 0 < T) (hQT : Q ≤ T)
    (hbalance : Q * (1 / M + 8 * mu / 3) = 2 * mu / 3 + C)
    (hbound : -4 * u * deltaMax * Q ≤ C) :
    ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 2 ≤ u := by
  have hnec := necessary_u_delta_threshold hM hmu hu hdelta hQ hT hQT hbalance hbound
  have hmul : u * deltaMax ≤ u * (1 / 2) := by
    exact mul_le_mul_of_nonneg_left hdeltaCap hu
  linarith

/-- The bound is independent of the number of neighboring sites `k` and of any
phase-coherence statistic; both enter only through the already-bounded total
copying drift `C_Q`. -/
theorem collective_bound_uniform_in_site_count (_k : ℕ) {M u deltaMax mu Q : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hdelta : 0 ≤ deltaMax)
    (hQ : 0 ≤ Q) (C : ℝ)
    (hbalance : Q * (1 / M + 8 * mu / 3) = 2 * mu / 3 + C)
    (hbound : -4 * u * deltaMax * Q ≤ C) :
    (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * deltaMax) ≤ Q := by
  exact collective_q_lower_bound hM hmu hu hdelta hQ hbalance hbound

/-- Under independent fair phase with neighbor mismatch probability `H`, two
neighbors give marginal focal bias factor `1 - H + H^2/2` (where k=0 is 1 and
k neighbors contribute through independent mismatch cancellation). -/
noncomputable def twoNeighborPhaseFactor (H : ℝ) : ℝ := 1 - H + H ^ 2 / 2

theorem two_neighbor_phase_factor_bounds {H : ℝ} (h0 : 0 ≤ H) (h1 : H ≤ 1) :
    1 / 2 ≤ twoNeighborPhaseFactor H ∧ twoNeighborPhaseFactor H ≤ 1 := by
  unfold twoNeighborPhaseFactor
  constructor <;> nlinarith

theorem two_neighbor_phase_factor_declines {H1 H2 : ℝ}
    (_h0 : 0 ≤ H1) (h12 : H1 ≤ H2) (h2 : H2 ≤ 1) :
    twoNeighborPhaseFactor H2 ≤ twoNeighborPhaseFactor H1 := by
  unfold twoNeighborPhaseFactor
  nlinarith

end LewontinParadox.Stage4CollectiveBound
