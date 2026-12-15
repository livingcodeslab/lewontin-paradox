/-
! # Random phase: the exact one-generation control

Fix the counts: `M` gene copies, `A` passenger-`A` copies and `S` strong
marker copies, with `p = A/M` and `q = S/M`. Randomly permute the passenger
labels among the `M` chromosomes (equivalently, draw the set of `A`
passenger positions uniformly). Let `J` be the number of `AS` haplotypes;
then `D = J/M − p·q`.

## What is proved

From `S` indicator functions `X_s` (s over the `S` strong positions), with
`X_s² = X_s`, `E[X_s] = A/M = p` (each strong position carries `A` with
probability `p`), and `E[X_s·X_t] = A(A−1)/(M(M−1))` for `s ≠ t` (two
distinct positions both carry `A` — sampling without replacement from the
`A` copies),

* `random_phase_D_moments` — `E[D] = 0` and
  `E[D²] = p(1−p)·q(1−q)/(M−1)`.
* `expected_het_random_phase` — combining with the C1 one-step formula at
  each phase, `E[H(P') | p,q] = H(p)·(1 − (1 + b²q(1−q))/M)`.
* `extra_loss_eq` / `extra_loss_bound` — the extra one-step loss relative
  to neutral sampling is `H(p)·b²·q(1−q)/M`, at most `H(p)·b²/(4M)`; it
  remains on the drift scale in this control.
* `fixture_M4` — for `M = 4`, `p = q = 1/2`, `b = 1/8` the exact value is
  `767/2048`, against `3/8` under neutral sampling.

## Interpretation

Randomizing phase once gives a one-generation control. Repeating the
randomization every generation defines an artificial process; neither is a
model of persistent linkage (`LinkedDynamics.lean` and
`LineageConcentration.lean`). The local sign permutations in the empirical
chapter condition on positions in two assembled haplotypes; they are
different from a population permutation among `M` chromosomes. In
particular an empirically measured mean of squared tract contrasts cannot
be substituted for population `E[D²]`.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.Heterozygosity
import LewontinParadox.TwoLocus
import LewontinParadox.TractTransmission
import LewontinParadox.WrightFisherMoments

namespace LewontinParadox.RandomPhase

open Finset
open LewontinParadox.Heterozygosity (het)
open LewontinParadox.WrightFisherMoments (expect)

/-- **Random-phase moments of `D`.** With the counts `A` (passenger `A`) and
`S` (strong `S`) fixed among `M` copies and the passenger labels randomly
permuted, the linkage disequilibrium `D = J/M − p·q` has mean zero and
variance `p(1−p)·q(1−q)/(M−1)`. -/
theorem random_phase_D_moments {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 2 ≤ M) (A S : ℕ)
    (X : Fin S → Ω → ℝ)
    (hdiag : ∀ s ω, X s ω * X s ω = X s ω)
    (hmean : ∀ s, expect w (X s) = (A : ℝ) / (M : ℝ))
    (hcross : ∀ s t, s ≠ t → expect w (fun ω => X s ω * X t ω)
      = (A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))) :
    expect w (fun ω => ((∑ s, X s ω) / (M : ℝ))
        - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ))) = 0 ∧
      expect w (fun ω => (((∑ s, X s ω) / (M : ℝ))
        - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ))) ^ 2)
        = ((A : ℝ) / (M : ℝ)) * (1 - (A : ℝ) / (M : ℝ))
          * ((S : ℝ) / (M : ℝ)) * (1 - (S : ℝ) / (M : ℝ)) / ((M : ℝ) - 1) := by
  have hMne : (M : ℝ) ≠ 0 := by
    have : 0 < M := lt_of_lt_of_le (by norm_num) hM
    exact_mod_cast (Nat.pos_iff_ne_zero.mp this)
  have hM1 : (M : ℝ) - 1 ≠ 0 := by
    have h2 : (2 : ℝ) ≤ M := by exact_mod_cast hM
    linarith
  have hJ1 : expect w (fun ω => ∑ s, X s ω)
      = (S : ℝ) * ((A : ℝ) / (M : ℝ)) := by
    unfold expect
    calc ∑ ω, w ω * (∑ s, X s ω)
        = ∑ ω, ∑ s, w ω * X s ω := by
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            rw [Finset.mul_sum]
      _ = ∑ s, ∑ ω, w ω * X s ω := Finset.sum_comm
      _ = ∑ s : Fin S, ((A : ℝ) / (M : ℝ)) := by
            exact Finset.sum_congr rfl (fun s _ => hmean s)
      _ = (S : ℝ) * ((A : ℝ) / (M : ℝ)) := by
            rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have hdiagE : ∀ s, expect w (fun ω => X s ω * X s ω) = (A : ℝ) / (M : ℝ) := by
    intro s
    have hfun : (fun ω => X s ω * X s ω) = X s := funext (hdiag s)
    rw [hfun, hmean s]
  have hJ2 : expect w (fun ω => (∑ s, X s ω) ^ 2)
      = (S : ℝ) * ((A : ℝ) / (M : ℝ))
        + (S : ℝ) * ((S : ℝ) - 1)
          * ((A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))) := by
    have hsq : ∀ ω : Ω, (∑ s, X s ω) ^ 2 = ∑ s, ∑ t, X s ω * X t ω := by
      intro ω
      rw [sq, Finset.sum_mul_sum]
    unfold expect
    calc ∑ ω, w ω * (∑ s, X s ω) ^ 2
        = ∑ ω, w ω * (∑ s, ∑ t, X s ω * X t ω) := by
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            rw [hsq ω]
      _ = ∑ ω, ∑ s, ∑ t, w ω * (X s ω * X t ω) := by
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl (fun s _ => ?_)
            rw [Finset.mul_sum]
      _ = ∑ s, ∑ t, ∑ ω, w ω * (X s ω * X t ω) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun s _ => ?_)
            rw [Finset.sum_comm]
      _ = ∑ s, ∑ t, expect w (fun ω => X s ω * X t ω) := rfl
      _ = ∑ s, ((A : ℝ) / (M : ℝ)
            + ∑ t ∈ Finset.univ.erase s,
                (A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))) := by
            refine Finset.sum_congr rfl (fun s _ => ?_)
            rw [← Finset.add_sum_erase (s := Finset.univ)
              (f := fun t => expect w (fun ω => X s ω * X t ω)) (Finset.mem_univ s)]
            congr 1
            · exact hdiagE s
            · refine Finset.sum_congr rfl (fun t ht => ?_)
              exact hcross s t (Finset.ne_of_mem_erase ht).symm
      _ = ∑ s : Fin S, ((A : ℝ) / (M : ℝ)
            + ((S : ℝ) - 1) * ((A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1)))) := by
            refine Finset.sum_congr rfl (fun s _ => ?_)
            congr 1
            have hcard : ((Finset.univ.erase s).card : ℝ) = (S : ℝ) - 1 := by
              have hS1 : 1 ≤ S := by
                have := s.isLt
                omega
              rw [Finset.card_erase_of_mem (Finset.mem_univ s), Finset.card_univ,
                  Fintype.card_fin, Nat.cast_sub (n := S) (m := 1) hS1]
              norm_num
            calc ∑ t ∈ Finset.univ.erase s,
                  (A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))
                = ((Finset.univ.erase s).card : ℝ)
                    * ((A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))) := by
                    rw [Finset.sum_const, nsmul_eq_mul]
              _ = ((S : ℝ) - 1)
                    * ((A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1))) := by
                    rw [hcard]
      _ = (S : ℝ) * ((A : ℝ) / (M : ℝ)
            + ((S : ℝ) - 1) * ((A : ℝ) * ((A : ℝ) - 1) / ((M : ℝ) * ((M : ℝ) - 1)))) := by
            rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    ring
  constructor
  · -- E[D] = 0.
    have hsplit : expect w (fun ω => ((∑ s, X s ω) / (M : ℝ))
        - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)))
        = (expect w (fun ω => ∑ s, X s ω)) / (M : ℝ)
          - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) := by
      have hpt : ∀ ω, w ω * (((∑ s, X s ω) / (M : ℝ))
          - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)))
          = w ω * (∑ s, X s ω) / (M : ℝ)
            - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) * w ω := by
        intro ω; ring
      calc expect w (fun ω => ((∑ s, X s ω) / (M : ℝ))
            - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)))
          = ∑ ω, (w ω * (∑ s, X s ω) / (M : ℝ)
              - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) * w ω) := by
              unfold expect
              exact Finset.sum_congr rfl (fun ω _ => hpt ω)
        _ = (∑ ω, w ω * (∑ s, X s ω)) / (M : ℝ)
              - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) * (∑ ω, w ω) := by
              rw [Finset.sum_sub_distrib, ← Finset.sum_div, ← Finset.mul_sum]
        _ = (expect w (fun ω => ∑ s, X s ω)) / (M : ℝ)
              - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) := by
              rw [hw1]
              simp only [expect]
              ring
    rw [hsplit, hJ1]
    field_simp [hMne]
    ring
  · -- E[D²] = p(1−p) q(1−q)/(M−1).
    have hD2 : expect w (fun ω => (((∑ s, X s ω) / (M : ℝ))
        - ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ))) ^ 2)
        = (expect w (fun ω => (∑ s, X s ω) ^ 2)) / (M : ℝ) ^ 2
          - 2 * ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ))
              * ((expect w (fun ω => ∑ s, X s ω)) / (M : ℝ))
          + (((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ))) ^ 2 := by
      set c : ℝ := ((A : ℝ) / (M : ℝ)) * ((S : ℝ) / (M : ℝ)) with hc
      have hpt : ∀ ω, w ω * (((∑ s, X s ω) / (M : ℝ)) - c) ^ 2
          = w ω * (∑ s, X s ω) ^ 2 / (M : ℝ) ^ 2
            - (2 * c) * (w ω * (∑ s, X s ω) / (M : ℝ))
            + c ^ 2 * w ω := by
        intro ω
        ring
      calc expect w (fun ω => (((∑ s, X s ω) / (M : ℝ)) - c) ^ 2)
          = ∑ ω, (w ω * (∑ s, X s ω) ^ 2 / (M : ℝ) ^ 2
              - (2 * c) * (w ω * (∑ s, X s ω) / (M : ℝ))
              + c ^ 2 * w ω) := by
              unfold expect
              exact Finset.sum_congr rfl (fun ω _ => hpt ω)
        _ = (∑ ω, w ω * (∑ s, X s ω) ^ 2) / (M : ℝ) ^ 2
              - (2 * c) * ((∑ ω, w ω * (∑ s, X s ω)) / (M : ℝ))
              + c ^ 2 * (∑ ω, w ω) := by
              rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
              have hA : ∑ ω, w ω * (∑ s, X s ω) ^ 2 / (M : ℝ) ^ 2
                  = (∑ ω, w ω * (∑ s, X s ω) ^ 2) / (M : ℝ) ^ 2 :=
                (Finset.sum_div _ _ _).symm
              have hB : ∑ ω, (2 * c) * (w ω * (∑ s, X s ω) / (M : ℝ))
                  = (2 * c) * ((∑ ω, w ω * (∑ s, X s ω)) / (M : ℝ)) := by
                rw [← Finset.mul_sum, ← Finset.sum_div]
              have hC : ∑ ω, c ^ 2 * w ω = c ^ 2 * ∑ ω, w ω := by
                rw [Finset.mul_sum]
              rw [hA, hB, hC]
        _ = (expect w (fun ω => (∑ s, X s ω) ^ 2)) / (M : ℝ) ^ 2
              - (2 * c) * ((expect w (fun ω => ∑ s, X s ω)) / (M : ℝ))
              + c ^ 2 := by
              rw [hw1]
              simp only [expect]
              ring
      rw [hc]
      ring
    rw [hD2, hJ1, hJ2]
    field_simp [hMne, hM1]
    ring

/-- **Expected heterozygosity under random phase.** Applying the C1 formula
pointwise over phases and using the random-phase moments of `D`:
`E[H(P') | p,q] = H(p)·(1 − (1 + b²q(1−q))/M)`. -/
theorem expected_het_random_phase {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ)
    (M : ℕ) (hM : 2 ≤ M) (p q b : ℝ) (D : Ω → ℝ)
    (hD : expect w D = 0)
    (hD2 : expect w (fun ω => D ω ^ 2)
      = p * (1 - p) * q * (1 - q) / ((M : ℝ) - 1)) :
    (1 - 1 / (M : ℝ)) * (het p + 2 * b * (1 - 2 * p) * expect w D
        - 2 * b ^ 2 * expect w (fun ω => D ω ^ 2))
      = het p * (1 - (1 + b ^ 2 * q * (1 - q)) / (M : ℝ)) := by
  rw [hD, hD2]
  unfold het
  have hMne : (M : ℝ) ≠ 0 := by
    have : 0 < M := lt_of_lt_of_le (by norm_num) hM
    exact_mod_cast (Nat.pos_iff_ne_zero.mp this)
  have hM1 : (M : ℝ) - 1 ≠ 0 := by
    have h2 : (2 : ℝ) ≤ M := by exact_mod_cast hM
    linarith
  field_simp [hMne, hM1]
  ring

/-- The exact extra one-step loss of expected heterozygosity relative to
neutral sampling: `H(p)·b²·q(1−q)/M`. -/
theorem extra_loss_eq (M : ℕ) (hM : 2 ≤ M) (p q b : ℝ) :
    het p * (1 - 1 / (M : ℝ))
      - het p * (1 - (1 + b ^ 2 * q * (1 - q)) / (M : ℝ))
      = het p * b ^ 2 * q * (1 - q) / (M : ℝ) := by
  have hMne : (M : ℝ) ≠ 0 := by
    have : 0 < M := lt_of_lt_of_le (by norm_num) hM
    exact_mod_cast (Nat.pos_iff_ne_zero.mp this)
  field_simp [hMne]
  ring

/-- The extra loss is at most `H(p)·b²/(4M)` for `H(p) ≥ 0`. -/
theorem extra_loss_bound (M : ℕ) (hM : 2 ≤ M) (p q b : ℝ) (hp : 0 ≤ het p) :
    het p * (1 - 1 / (M : ℝ))
      - het p * (1 - (1 + b ^ 2 * q * (1 - q)) / (M : ℝ))
      ≤ het p * b ^ 2 / (4 * M) := by
  rw [extra_loss_eq M hM]
  have hMpos : (0 : ℝ) < M := by
    have h2 : (2 : ℝ) ≤ M := by exact_mod_cast hM
    linarith
  have hq : q * (1 - q) ≤ 1 / 4 := by nlinarith [sq_nonneg (q - 1 / 2)]
  have hcoef : 0 ≤ het p * b ^ 2 / (M : ℝ) := by
    have : 0 ≤ b ^ 2 := sq_nonneg b
    positivity
  calc het p * b ^ 2 * q * (1 - q) / (M : ℝ)
      = (het p * b ^ 2 / (M : ℝ)) * (q * (1 - q)) := by ring
    _ ≤ (het p * b ^ 2 / (M : ℝ)) * (1 / 4) :=
        mul_le_mul_of_nonneg_left hq hcoef
    _ = het p * b ^ 2 / (4 * M) := by ring

/-- Exact value for `M = 4`, `p = q = 1/2`, `b = 1/8`: `767/2048`, against
`3/8` under neutral sampling. -/
theorem fixture_M4 :
    het (1 / 2) * (1 - (1 + (1 / 8 : ℝ) ^ 2 * (1 / 2) * (1 - 1 / 2)) / 4) = 767 / 2048
      ∧ het (1 / 2) * (1 - 1 / 4) = 3 / 8 := by
  constructor <;> norm_num [het]

end LewontinParadox.RandomPhase
