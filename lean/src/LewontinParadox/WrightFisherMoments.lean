/-
! # Wright–Fisher sampling moments for the passenger frequency

One generation of sampling of a two-locus gamete pool. Conditional on the
gamete distribution `y` (the `gametes` output of `TractTransmission.lean`),
`M = 2N` gametes are drawn independently; `P' = (1/M)·∑ⱼ Iⱼ` is the
passenger-A frequency among them, where `Iⱼ` is the indicator that draw `j`
carries A.

## Moment lemma

On a finite sample space `Ω` with weights `w` (normalised), the moment
identities follow from three explicitly named assumptions on the indicators:

* `hdiag` — `Iⱼ² = Iⱼ` (indicators),
* `hmean` — `E[Iⱼ] = p_g` (same marginal for every draw),
* `hcross` — `E[Iⱼ·I_k] = p_g²` for `j ≠ k` (independence).

They give

    E[P'] = p_g,
    E[(P')²] = p_g² + p_g(1 − p_g)/M,

and hence, without mutation,

    E[H(P') | x] = (1 − 1/M)·[H(p) + 2·b·(1 − 2p)·D − 2·b²·D²].

The last bracket is `H(p_g)` expanded around `p_g = p + b·D`. The same
sampling moment lemma is used for a marker-only control with the same
`p, q, s, M` and `b = 0`.

## What is distinguished here

* `H(P')` is the heterozygosity of the *sample* frequency (probability that
  two independent draws with replacement differ, times two). The unbiased
  estimator for two different sampled chromosomes is `M·H(P')/(M−1)`; its
  expectation is `H(p_g)` (`distinct_pair_estimator`).
* `E[D] = 0` alone does not cancel `E[(1−2p)·D]` over a distribution of
  states. Conditional centering given `p, q` suffices for fixed `b`; if `b`
  varies with context, centre `b·D` instead. These are remarks, not
  hypotheses of the theorems below.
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

namespace LewontinParadox.WrightFisherMoments

open Finset
open LewontinParadox.Heterozygosity (het)
open LewontinParadox.TwoLocus
open LewontinParadox.TractTransmission

/-- Expectation over a finite sample space with weights `w`:
`E[g] = ∑ ω, w ω * g ω`. -/
noncomputable def expect {Ω : Type*} [Fintype Ω] (w : Ω → ℝ) (g : Ω → ℝ) : ℝ :=
  ∑ ω, w ω * g ω

/-- Passenger-A frequency among `M` sampled gametes:
`P' = (1/M)·∑ⱼ Iⱼ`. -/
noncomputable def sampleFreq {Ω : Type*} {M : ℕ} (I : Fin M → Ω → ℝ) (ω : Ω) : ℝ :=
  (∑ j, I j ω) / (M : ℝ)

/-- **Finite-sum moment lemma for `M` indicators.** With `Iⱼ² = Iⱼ`,
`E[Iⱼ] = p_g` and `E[Iⱼ·I_k] = p_g²` for `j ≠ k` (independence of the
draws), the sample passenger frequency has `E[P'] = p_g` and
`E[(P')²] = p_g² + p_g(1 − p_g)/M`. -/
theorem sampling_moments {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (pg : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmean : ∀ j, expect w (I j) = pg)
    (hcross : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω) = pg ^ 2) :
    expect w (sampleFreq I) = pg ∧
      expect w (fun ω => sampleFreq I ω ^ 2)
        = pg ^ 2 + pg * (1 - pg) / (M : ℝ) := by
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  constructor
  · -- First moment.
    have hsum1 : ∑ ω, w ω * (∑ j, I j ω) = (M : ℝ) * pg := by
      calc ∑ ω, w ω * (∑ j, I j ω)
          = ∑ ω, ∑ j, w ω * I j ω := by
              refine Finset.sum_congr rfl (fun ω _ => ?_)
              rw [Finset.mul_sum]
        _ = ∑ j, ∑ ω, w ω * I j ω := Finset.sum_comm
        _ = ∑ j : Fin M, pg := by
              exact Finset.sum_congr rfl (fun j _ => hmean j)
        _ = (M : ℝ) * pg := by
              rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    calc expect w (sampleFreq I)
        = ∑ ω, (w ω * (∑ j, I j ω)) / (M : ℝ) := by
            unfold expect sampleFreq
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            ring
      _ = (∑ ω, w ω * (∑ j, I j ω)) / (M : ℝ) := (Finset.sum_div _ _ _).symm
      _ = ((M : ℝ) * pg) / (M : ℝ) := by rw [hsum1]
      _ = pg := by field_simp [hMne]
  · -- Second moment.
    have hdiagE : ∀ j, expect w (fun ω => I j ω * I j ω) = pg := by
      intro j
      have hfun : (fun ω => I j ω * I j ω) = I j := funext (hdiag j)
      rw [hfun, hmean j]
    have hcrossE : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω) = pg ^ 2 := hcross
    have hsq : ∀ ω : Ω, (∑ j, I j ω) ^ 2 = ∑ j, ∑ k, I j ω * I k ω := by
      intro ω
      rw [sq, Finset.sum_mul_sum]
    have hZ2 : ∑ ω, w ω * (∑ j, I j ω) ^ 2
        = (M : ℝ) * (pg + ((M : ℝ) - 1) * pg ^ 2) := by
      calc ∑ ω, w ω * (∑ j, I j ω) ^ 2
          = ∑ ω, w ω * (∑ j, ∑ k, I j ω * I k ω) := by
              refine Finset.sum_congr rfl (fun ω _ => ?_)
              rw [hsq ω]
        _ = ∑ ω, ∑ j, ∑ k, w ω * (I j ω * I k ω) := by
              refine Finset.sum_congr rfl (fun ω _ => ?_)
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl (fun j _ => ?_)
              rw [Finset.mul_sum]
        _ = ∑ j, ∑ k, ∑ ω, w ω * (I j ω * I k ω) := by
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl (fun j _ => ?_)
              rw [Finset.sum_comm]
        _ = ∑ j, ∑ k, expect w (fun ω => I j ω * I k ω) := rfl
        _ = ∑ j, (pg + ∑ k ∈ Finset.univ.erase j, pg ^ 2) := by
              refine Finset.sum_congr rfl (fun j _ => ?_)
              rw [← Finset.add_sum_erase (s := Finset.univ)
                (f := fun k => expect w (fun ω => I j ω * I k ω)) (Finset.mem_univ j)]
              congr 1
              · exact hdiagE j
              · refine Finset.sum_congr rfl (fun k hk => ?_)
                exact hcrossE j k (Finset.ne_of_mem_erase hk).symm
        _ = ∑ j : Fin M, (pg + ((M : ℝ) - 1) * pg ^ 2) := by
              refine Finset.sum_congr rfl (fun j _ => ?_)
              congr 1
              have hcard : ((Finset.univ.erase j).card : ℝ) = (M : ℝ) - 1 := by
                rw [Finset.card_erase_of_mem (Finset.mem_univ j), Finset.card_univ,
                    Fintype.card_fin, Nat.cast_sub (n := M) (m := 1) (Nat.succ_le_of_lt hM)]
                norm_num
              calc ∑ k ∈ Finset.univ.erase j, pg ^ 2
                  = ((Finset.univ.erase j).card : ℝ) * pg ^ 2 := by
                      rw [Finset.sum_const, nsmul_eq_mul]
                _ = ((M : ℝ) - 1) * pg ^ 2 := by rw [hcard]
        _ = (M : ℝ) * (pg + ((M : ℝ) - 1) * pg ^ 2) := by
              rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    calc expect w (fun ω => sampleFreq I ω ^ 2)
        = ∑ ω, (w ω * (∑ j, I j ω) ^ 2) / (M : ℝ) ^ 2 := by
            unfold expect sampleFreq
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            dsimp only
            rw [div_pow]
            ring
      _ = (∑ ω, w ω * (∑ j, I j ω) ^ 2) / (M : ℝ) ^ 2 := (Finset.sum_div _ _ _).symm
      _ = ((M : ℝ) * (pg + ((M : ℝ) - 1) * pg ^ 2)) / (M : ℝ) ^ 2 := by
            rw [hZ2]
      _ = pg ^ 2 + pg * (1 - pg) / (M : ℝ) := by
            field_simp [hMne]
            ring

/-- **Expected heterozygosity after sampling.** `E[H(P')] = (1 − 1/M)·H(p_g)`. -/
theorem expected_het_from_moments {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (pg : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmean : ∀ j, expect w (I j) = pg)
    (hcross : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω) = pg ^ 2) :
    expect w (fun ω => het (sampleFreq I ω))
      = (1 - 1 / (M : ℝ)) * het pg := by
  obtain ⟨h1, h2⟩ := sampling_moments w hw1 M hM pg I hdiag hmean hcross
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  have hH : ∀ ω, het (sampleFreq I ω)
      = 2 * sampleFreq I ω - 2 * (sampleFreq I ω) ^ 2 := by
    intro ω
    unfold het
    ring
  calc expect w (fun ω => het (sampleFreq I ω))
      = expect w (fun ω => 2 * sampleFreq I ω - 2 * (sampleFreq I ω) ^ 2) := by
          unfold expect
          exact Finset.sum_congr rfl (fun ω _ => by dsimp only; rw [hH ω])
    _ = 2 * expect w (sampleFreq I) - 2 * expect w (fun ω => sampleFreq I ω ^ 2) := by
          unfold expect
          rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
          exact Finset.sum_congr rfl (fun ω _ => by ring)
    _ = 2 * pg - 2 * (pg ^ 2 + pg * (1 - pg) / (M : ℝ)) := by
          rw [h1, h2]
    _ = (1 - 1 / (M : ℝ)) * het pg := by
          unfold het
          field_simp [hMne]
          ring

/-- Expansion of `H(p + b·D)` around `p`. -/
theorem het_add (p b D : ℝ) :
    het (p + b * D) = het p + 2 * b * (1 - 2 * p) * D - 2 * b ^ 2 * D ^ 2 := by
  unfold het
  ring

/-- **One-step expected heterozygosity after biased tract transmission.**
Given the two-locus gamete frequency `p_g = p + b·D` from `passenger_marginal`
and the sampling moments, without mutation,

`E[H(P') | x] = (1 − 1/M)·[H(p) + 2·b·(1 − 2p)·D − 2·b²·D²]`. -/
theorem expected_het_after_drive {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (x : Hap → ℝ) (hn : ∑ i, x i = 1)
    (s b : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmean : ∀ j, expect w (I j) = p (gametes s b x))
    (hcross : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω)
      = (p (gametes s b x)) ^ 2) :
    expect w (fun ω => het (sampleFreq I ω))
      = (1 - 1 / (M : ℝ))
        * (het (p x) + 2 * b * (1 - 2 * p x) * D x - 2 * b ^ 2 * (D x) ^ 2) := by
  have hH := expected_het_from_moments w hw1 M hM (p (gametes s b x)) I hdiag hmean hcross
  have hpg : p (gametes s b x) = p x + b * D x := passenger_marginal x hn s b
  rw [hH, hpg, het_add]

/-- **Marker-only control.** With `b = 0` at the same `p, q, s, M`, the
one-step expected heterozygosity is `(1 − 1/M)·H(p)`. -/
theorem expected_het_control {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (x : Hap → ℝ) (hn : ∑ i, x i = 1)
    (s : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmean : ∀ j, expect w (I j) = p (gametes s 0 x))
    (hcross : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω)
      = (p (gametes s 0 x)) ^ 2) :
    expect w (fun ω => het (sampleFreq I ω)) = (1 - 1 / (M : ℝ)) * het (p x) := by
  have hH := expected_het_from_moments w hw1 M hM (p (gametes s 0 x)) I hdiag hmean hcross
  have hpg : p (gametes s 0 x) = p x := by
    have := passenger_marginal x hn s 0
    simpa using this
  rw [hH, hpg]

/-- **Exact difference from the marker-only control.** With the same
`p, q, s, M` and identical sampling, the full model minus the `b = 0` control
is `(1 − 1/M)·[2·b·(1 − 2p)·D − 2·b²·D²]`. -/
theorem het_control_difference {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (x : Hap → ℝ) (hn : ∑ i, x i = 1)
    (s b : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmeanD : ∀ j, expect w (I j) = p (gametes s b x))
    (hcrossD : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω)
      = (p (gametes s b x)) ^ 2) :
    expect w (fun ω => het (sampleFreq I ω))
      - (1 - 1 / (M : ℝ)) * het (p x)
      = (1 - 1 / (M : ℝ)) * (2 * b * (1 - 2 * p x) * D x - 2 * b ^ 2 * (D x) ^ 2) := by
  rw [expected_het_after_drive w hw1 M hM x hn s b I hdiag hmeanD hcrossD]
  ring

/-- **`D = 0` corollary.** Random phase (`D = 0`) gives the same one-step
expected passenger heterozygosity as the marker-only control. -/
theorem het_control_difference_eq_zero {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (x : Hap → ℝ) (hn : ∑ i, x i = 1)
    (s b : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmeanD : ∀ j, expect w (I j) = p (gametes s b x))
    (hcrossD : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω)
      = (p (gametes s b x)) ^ 2)
    (hD : D x = 0) :
    expect w (fun ω => het (sampleFreq I ω))
      = (1 - 1 / (M : ℝ)) * het (p x) := by
  have h := het_control_difference w hw1 M hM x hn s b I hdiag hmeanD hcrossD
  rw [hD] at h
  simpa [sub_eq_zero] using h

/-- **`p = 1/2` corollary.** At `p = 1/2`, any phase with `b·D ≠ 0` gives a
strict reduction relative to the marker-only control. -/
theorem het_control_difference_neg_of_half {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (x : Hap → ℝ) (hn : ∑ i, x i = 1)
    (s b : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmeanD : ∀ j, expect w (I j) = p (gametes s b x))
    (hcrossD : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω)
      = (p (gametes s b x)) ^ 2)
    (hp : p x = 1 / 2) (hbD : b * D x ≠ 0) :
    expect w (fun ω => het (sampleFreq I ω))
      < (1 - 1 / (M : ℝ)) * het (p x) := by
  have hM0 : 0 < M := lt_trans Nat.zero_lt_one hM
  have hMne : (M : ℝ) ≠ 0 := by exact_mod_cast (Nat.pos_iff_ne_zero.mp hM0)
  have h := het_control_difference w hw1 M hM0 x hn s b I hdiag hmeanD hcrossD
  rw [hp] at h ⊢
  have hM1pos : (0 : ℝ) < 1 - 1 / (M : ℝ) := by
    have hMreal : (1 : ℝ) < M := by exact_mod_cast hM
    field_simp [hMne]
    nlinarith
  have hsq : 0 < (b * D x) ^ 2 := sq_pos_of_ne_zero hbD
  have hneg : 2 * b * (1 - 2 * (1 / 2 : ℝ)) * D x - 2 * b ^ 2 * (D x) ^ 2
      = - 2 * (b * D x) ^ 2 := by ring
  rw [hneg] at h
  have hneg2 : (1 - 1 / (M : ℝ)) * (- 2 * (b * D x) ^ 2) < 0 :=
    mul_neg_of_pos_of_neg hM1pos (by nlinarith)
  linarith

/-- **Distinct-chromosome estimator.** `M·H(P')/(M−1)` has expectation
`H(p_g)` in this model; this is distinct from `H(P')` itself. -/
theorem distinct_pair_estimator {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (pg : ℝ) (I : Fin M → Ω → ℝ)
    (hdiag : ∀ j ω, I j ω * I j ω = I j ω)
    (hmean : ∀ j, expect w (I j) = pg)
    (hcross : ∀ j k, j ≠ k → expect w (fun ω => I j ω * I k ω) = pg ^ 2) :
    (M : ℝ) / ((M : ℝ) - 1) * expect w (fun ω => het (sampleFreq I ω))
      = het pg := by
  rw [expected_het_from_moments w hw1 M (Nat.lt_trans Nat.zero_lt_one hM) pg I hdiag hmean hcross]
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp (Nat.lt_trans Nat.zero_lt_one hM))
  have hM1 : (M : ℝ) - 1 ≠ 0 := by
    have hMreal : (1 : ℝ) < M := by exact_mod_cast hM
    linarith
  field_simp [hMne, hM1]

end LewontinParadox.WrightFisherMoments
