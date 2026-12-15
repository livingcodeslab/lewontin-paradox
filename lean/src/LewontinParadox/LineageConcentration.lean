/-
! # Lineage concentration and a lower bound on genealogical time

Label all `M = 2N` gene copies at one passenger position by their founder
label `i` at generation 0. Let `F_{i,t}` be the realised frequency of founder
label `i` at generation `t` and `Q_t = ∑ᵢ F_{i,t}²`. Then `Q_0 = 1/M`, and
`Q_t` is the probability that two independent draws from generation `t` pick
the same founder at that position.

## Sampling assumption and the concentration bound

Suppose each generation samples `M` offspring copies independently from a
gamete distribution `w` with `wᵢ ≤ B·Fᵢ` for a uniform constant `B ≥ 1`
(`B` can be derived for a specified mechanism: for two independent uniform
draws the union bound gives `B = 2`; for the excess kernel of
`TractTransmission.lean` the passenger switches from the baseline with
probability at most `b`, giving `B = 1 + b` before any further operation).

* `expected_Q_next` — independent sampling gives
  `E[Q' | X] = 1/M + (1 − 1/M)·∑ᵢ wᵢ²`.
* `Q_next_le` — with `wᵢ ≤ B Fᵢ` this is at most
  `1/M + R·Q` with `R = (1 − 1/M)·B²`.
* `Q_le_geometric` — by induction,
  `E[Q_t] ≤ (1/M)·∑_{j=0}^{t} R^j`. The finite sum is the primary result and
  also covers `R = 1`.
* `distinct_shared_founder` — for two distinct final copies, the expected
  probability of a shared founder is `(M·E[Q_t] − 1)/(M − 1)`.

At fixed `t` the bound tends to `1/M → 0` as `M` grows with `B` fixed, so a
uniformly bounded pairwise coalescence time is impossible under these
sampling assumptions. The bound is a lower bound on genealogy length; actual
growth could be faster. It does not exclude a plateau across the observed
range, a direct W/S mutation–bias balance, or other inheritance processes
(shared reproductive shocks, size-dependent family-size skew, or direct
effects of the passenger nucleotide on repair require separate treatment).

## Neutral baseline (`B = 1`)

With `B = 1` the recursion is exact and gives `E[Q_t] = 1 − (1−1/M)^{t+1}`
(`neutral_Q`); the pairwise coalescence probability is `1 − (1−1/M)^t`
(`neutral_coalescence`), whose finite-time geometric sum is `M` (up to an
exponentially small remainder), giving mean coalescence time `M` generations
for distinct copies (`neutral_mean_bound`). Relating pairwise branch length
to neutral variation requires the mutations reading that branch length to be
independent of the genealogy.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.WrightFisherMoments

namespace LewontinParadox.LineageConcentration

open Finset
open LewontinParadox.WrightFisherMoments (expect sampleFreq sampling_moments)

/-- **Sampling moment for `Q'`.** With `M` independent gametes drawn from
`p`, and indicator systems `I i j` for label `i` at draw `j` satisfying the
independence moments, `E[∑ᵢ P'ᵢ²] = 1/M + (1 − 1/M)·∑ᵢ pᵢ²`. -/
theorem expected_Q_next {Ω : Type*} [Fintype Ω]
    (wgt : Ω → ℝ) (hw1 : ∑ ω, wgt ω = 1)
    (M : ℕ) (hM : 0 < M) (p : Fin M → ℝ) (hp : ∑ i, p i = 1)
    (I : Fin M → Fin M → Ω → ℝ)
    (hdiag : ∀ i j ω, I i j ω * I i j ω = I i j ω)
    (hmean : ∀ i j, expect wgt (I i j) = p i)
    (hcross : ∀ i j k, j ≠ k → expect wgt (fun ω => I i j ω * I i k ω) = (p i) ^ 2) :
    expect wgt (fun ω => ∑ i, (sampleFreq (I i) ω) ^ 2)
      = 1 / (M : ℝ) + (1 - 1 / (M : ℝ)) * ∑ i, (p i) ^ 2 := by
  have hper : ∀ i, expect wgt (fun ω => (sampleFreq (I i) ω) ^ 2)
      = (p i) ^ 2 + p i * (1 - p i) / (M : ℝ) := by
    intro i
    exact (sampling_moments wgt hw1 M hM (p i) (I i) (hdiag i) (hmean i) (hcross i)).2
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  have hcomm : expect wgt (fun ω => ∑ i, (sampleFreq (I i) ω) ^ 2)
      = ∑ i, expect wgt (fun ω => (sampleFreq (I i) ω) ^ 2) := by
    unfold expect
    calc ∑ ω, wgt ω * ∑ i, (sampleFreq (I i) ω) ^ 2
        = ∑ ω, ∑ i, wgt ω * (sampleFreq (I i) ω) ^ 2 := by
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            rw [Finset.mul_sum]
      _ = ∑ i, ∑ ω, wgt ω * (sampleFreq (I i) ω) ^ 2 := Finset.sum_comm
  rw [hcomm]
  simp only [hper]
  have hsplit : ∑ i : Fin M, ((p i) ^ 2 + p i * (1 - p i) / (M : ℝ))
      = (∑ i : Fin M, (p i) ^ 2)
        + (1 / (M : ℝ)) * (∑ i : Fin M, p i - ∑ i : Fin M, (p i) ^ 2) := by
    rw [Finset.sum_add_distrib]
    congr 1
    calc ∑ i : Fin M, p i * (1 - p i) / (M : ℝ)
        = ∑ i : Fin M, (1 / (M : ℝ)) * (p i - (p i) ^ 2) := by
            refine Finset.sum_congr rfl (fun i _ => by ring)
      _ = (1 / (M : ℝ)) * ∑ i : Fin M, (p i - (p i) ^ 2) := by
            rw [← Finset.mul_sum]
      _ = (1 / (M : ℝ)) * (∑ i : Fin M, p i - ∑ i : Fin M, (p i) ^ 2) := by
            rw [Finset.sum_sub_distrib]
  rw [hsplit, hp]
  field_simp [hMne]
  ring

/-- **One-step concentration inequality.** If the gamete masses satisfy
`wᵢ ≤ B·Fᵢ` with `B ≥ 1` and `Fᵢ ≥ 0`, then
`E[Q' | X] ≤ 1/M + R·Q` with `R = (1 − 1/M)·B²`. -/
theorem Q_next_le (M : ℕ) (hM : 0 < M) (B : ℝ) (hB : 1 ≤ B)
    (F w : Fin M → ℝ) (hF : ∀ i, 0 ≤ F i) (hw : ∀ i, 0 ≤ w i)
    (hBbound : ∀ i, w i ≤ B * F i) :
    1 / (M : ℝ) + (1 - 1 / (M : ℝ)) * ∑ i, (w i) ^ 2
      ≤ 1 / (M : ℝ) + (1 - 1 / (M : ℝ)) * B ^ 2 * ∑ i, (F i) ^ 2 := by
  have h1 : (0 : ℝ) ≤ 1 - 1 / (M : ℝ) := by
    have hMreal : (0:ℝ) < M := by exact_mod_cast hM
    rw [sub_nonneg, div_le_one hMreal]
    exact_mod_cast hM
  have hsum : ∑ i, (w i) ^ 2 ≤ B ^ 2 * ∑ i, (F i) ^ 2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum (fun i _ => ?_)
    have hwB : (w i) ^ 2 ≤ (B * F i) ^ 2 := by
      apply sq_le_sq'
      · nlinarith [hw i, hF i, hB, hBbound i]
      · nlinarith [hw i, hF i, hB, hBbound i]
    calc (w i) ^ 2 ≤ (B * F i) ^ 2 := hwB
      _ = B ^ 2 * (F i) ^ 2 := by ring
  have hstep := mul_le_mul_of_nonneg_left hsum h1
  linarith

/-- **Geometric bound by induction.** If `Q₀ ≤ 1/M` and
`Q_{t+1} ≤ 1/M + R·Q_t` with `R ≥ 0`, then
`Q_t ≤ (1/M)·∑_{j=0}^{t} R^j`. The finite sum is the primary result and
also covers `R = 1`. -/
theorem Q_le_geometric (M : ℕ) (hM : 0 < M) (R : ℝ) (hR : 0 ≤ R)
    (Q : ℕ → ℝ) (h0 : Q 0 ≤ 1 / (M : ℝ))
    (hstep : ∀ t, Q (t + 1) ≤ 1 / (M : ℝ) + R * Q t) :
    ∀ t, Q t ≤ (1 / (M : ℝ)) * ∑ j ∈ Finset.range (t + 1), R ^ j := by
  intro t
  induction t with
  | zero =>
      simp only [zero_add, Finset.range_one, Finset.sum_singleton, pow_zero, mul_one]
      exact h0
  | succ t ih =>
      calc Q (t + 1) ≤ 1 / (M : ℝ) + R * Q t := hstep t
        _ ≤ 1 / (M : ℝ) + R * ((1 / (M : ℝ)) * ∑ j ∈ Finset.range (t + 1), R ^ j) := by
            have := mul_le_mul_of_nonneg_left ih hR
            linarith
        _ = (1 / (M : ℝ)) * (1 + ∑ j ∈ Finset.range (t + 1), R ^ (j + 1)) := by
            have hh : R * ∑ j ∈ Finset.range (t + 1), R ^ j
                = ∑ j ∈ Finset.range (t + 1), R ^ (j + 1) := by
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl (fun j _ => ?_)
              rw [pow_succ]
              ring
            rw [← hh]
            ring
        _ = (1 / (M : ℝ)) * ∑ j ∈ Finset.range (t + 1 + 1), R ^ j := by
            congr 1
            conv_rhs => rw [Finset.sum_range_succ']
            simp
            ring

/-- Two distinct final copies: the probability that they share a founder is
`(M·Q − 1)/(M − 1)` when `Q = ∑ᵢ Fᵢ²`. -/
theorem distinct_shared_founder (M : ℕ) (hM : 1 < M) (F : Fin M → ℝ)
    (hF : ∑ i, F i = 1) :
    ((∑ i, (F i) ^ 2) - 1 / (M : ℝ)) / (1 - 1 / (M : ℝ))
      = ((M : ℝ) * (∑ i, (F i) ^ 2) - 1) / ((M : ℝ) - 1) := by
  have hMne : (M : ℝ) ≠ 0 := by
    have : (0:ℝ) < M := by exact_mod_cast (lt_trans Nat.zero_lt_one hM)
    exact ne_of_gt this
  have hM1 : (M : ℝ) - 1 ≠ 0 := by
    have : (1:ℝ) < M := by exact_mod_cast hM
    linarith
  have h1 : (1 : ℝ) - 1 / (M : ℝ) ≠ 0 := by
    have : (1:ℝ) < M := by exact_mod_cast hM
    have hM0 : (0:ℝ) < M := by linarith
    rw [sub_ne_zero]
    intro h
    have : (1:ℝ) = M := by field_simp [hMne] at h; linarith
    linarith
  field_simp [hMne, hM1, h1]

/-- **Neutral baseline (`B = 1`): exact recursion.** With `Q₀ = 1/M` and
`Q_{t+1} = 1/M + (1 − 1/M)·Q_t`, `Q_t = 1 − (1 − 1/M)^{t+1}`. -/
theorem neutral_Q (M : ℕ) (hM : 0 < M) (t : ℕ) :
    1 - (1 - 1 / (M : ℝ)) ^ (t + 1)
      = 1 / (M : ℝ) + (1 - 1 / (M : ℝ)) * (1 - (1 - 1 / (M : ℝ)) ^ t) := by
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  rw [pow_succ]
  field_simp [hMne]
  ring

/-- **Neutral pairwise coalescence probability** in the first `t`
generations: `1 − (1 − 1/M)^t`. -/
theorem neutral_coalescence (M : ℕ) (hM : 0 < M) (t : ℕ) :
    (M : ℝ) * (1 - (1 - 1 / (M : ℝ)) ^ (t + 1)) - 1
      = ((M : ℝ) - 1) * (1 - (1 - 1 / (M : ℝ)) ^ t) := by
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  rw [pow_succ]
  field_simp [hMne]
  ring

/-- Finite geometric sum for the neutral mean: for any `T`,
`∑_{t<T} (1 − 1/M)^t = M·(1 − (1 − 1/M)^T)`, whose limit is `M`
generations. -/
theorem neutral_mean_sum (M : ℕ) (hM : 0 < M) (T : ℕ) :
    ∑ t ∈ Finset.range T, (1 - 1 / (M : ℝ)) ^ t
      = (M : ℝ) * (1 - (1 - 1 / (M : ℝ)) ^ T) := by
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  induction T with
  | zero => simp
  | succ T ih =>
      rw [Finset.sum_range_succ, ih, pow_succ]
      field_simp [hMne]
      ring

end LewontinParadox.LineageConcentration
