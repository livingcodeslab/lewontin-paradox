/-
! # Persistence across generations: recombination, mutation, sampling

`TractTransmission.lean` gives the one-generation excess kernel `y` of the
two-locus biased tract-transmission rule. This module extends it by the
operations that separate associations across generations:

1. **Recombination.** With probability `r` the two markers are drawn
   independently from their marginal pools; otherwise their association is
   retained (`recombine`). This is partial randomization with `0 ≤ r ≤ 1`.
   `p_recombine`, `q_recombine` — the marginals are unchanged;
   `D_recombine` — the disequilibrium is multiplied by `1 − r`.
2. **Mutation.** Independent two-state mutation kernels: passenger
   `a → A` at rate `νp`, `A → a` at rate `νm`; marker `S → W` at rate `α`,
   `W → S` at rate `β`. `p_mutatePassenger` gives
   `p_m = νp + (1 − νp − νm)·p`; `q_mutateMarker` gives
   `q_m = β + (1 − α − β)·q`. `D_mutate` — the disequilibrium is multiplied
   by both mutation slopes: `D_m = (1−νp−νm)(1−α−β)·D`.
3. **Sampling.** `M` independent gametes give sample frequencies `P'`, `Q'`
   and the sample `AS` frequency `Y'`; the sample disequilibrium
   `D' = Y' − P'·Q'` has `E[D' | x] = (1 − 1/M)·D_m` (`sampled_ld_expectation`),
   using the shared index in the product of the two sample frequencies.

Together, one full generation maps

    D ↦ (1 − r)·(1 + b − s·q − b·q_g)·(1−νp−νm)·(1−α−β)·D

before sampling and `D'` has expectation `(1−1/M)` times the resulting
`D_m`. This sequential model is distinct from the additive update of
`StationaryMean.lean`. In the marker-only control (`b = 0`) the passenger
has the exact neutral sampling law under these assumptions **even when `D`
differs from zero**; this is a property of this specific conversion rule,
not a general statement about selection at a linked site.

Recurrences for first moments alone do not determine `E[D²]` or `E[pD]`.
The exact finite transition matrix on count vectors (four haplotype counts
summing to `M`, weighted by the multinomial law) is the right object for
those moments; here we only treat the first moment of `D'` and the neutral
baseline.

## Neutral baseline

For `δ = 0` (no bias), symmetric passenger mutation probability `ν` and
independent sampling, `het (ν + (1−2ν)·p) = 2ν(1−ν) + (1−2ν)²·het p`
(`het_mutated`), so the expected heterozygosity obeys the affine recurrence
`h_{t+1} = (1−1/M)·[2ν(1−ν) + (1−2ν)²·h_t]` (`neutral_recurrence`). Its
fixed point for the distinct-chromosome estimator `M·H(P')/(M−1)` is
`2Mν(1−ν)/(1 + 4(M−1)ν(1−ν))` (`distinct_fixed_point`), whose derivative
at `ν = 0` is `2M = 4N` (`low_mutation_slope`). Keep `M` fixed when taking
that derivative: a biallelic heterozygosity bounded by `1/2` cannot grow
like `N` indefinitely at fixed mutation.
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
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Analysis.Calculus.Deriv.Inv
import LewontinParadox.Heterozygosity
import LewontinParadox.TwoLocus
import LewontinParadox.TractTransmission
import LewontinParadox.WrightFisherMoments

namespace LewontinParadox.LinkedDynamics

open Polynomial Filter
open scoped Topology
open LewontinParadox.Heterozygosity (het)
open LewontinParadox.TwoLocus
open LewontinParadox.TractTransmission
open LewontinParadox.WrightFisherMoments (expect)

/-! ## Recombination -/

/-- The product haplotype distribution with passenger frequency `p` and
strong-marker frequency `q` (independent assortment). -/
noncomputable def product (p q : ℝ) : Hap → ℝ
  | 0 => p * q
  | 1 => p * (1 - q)
  | 2 => (1 - p) * q
  | 3 => (1 - p) * (1 - q)

/-- Partial randomization: with probability `r` the two markers are drawn
independently from their marginal pools; otherwise the association is
retained. -/
noncomputable def recombine (r : ℝ) (y : Hap → ℝ) : Hap → ℝ :=
  fun i => (1 - r) * y i + r * product (p y) (q y) i

theorem p_product (p q : ℝ) : LewontinParadox.TwoLocus.p (product p q) = p := by
  simp only [TwoLocus.p, product]
  ring

theorem q_product (p q : ℝ) : LewontinParadox.TwoLocus.q (product p q) = q := by
  simp only [TwoLocus.q, product]
  ring

theorem D_product (p q : ℝ) : LewontinParadox.TwoLocus.D (product p q) = 0 := by
  simp only [TwoLocus.D, TwoLocus.p, TwoLocus.q, product]
  ring

/-- Recombination leaves the passenger marginal unchanged. -/
theorem p_recombine (r : ℝ) (y : Hap → ℝ) :
    LewontinParadox.TwoLocus.p (recombine r y) = LewontinParadox.TwoLocus.p y := by
  simp only [recombine, TwoLocus.p, TwoLocus.q, product]
  ring

/-- Recombination leaves the marker marginal unchanged. -/
theorem q_recombine (r : ℝ) (y : Hap → ℝ) :
    LewontinParadox.TwoLocus.q (recombine r y) = LewontinParadox.TwoLocus.q y := by
  simp only [recombine, TwoLocus.p, TwoLocus.q, product]
  ring

/-- Recombination multiplies the disequilibrium by `1 − r`. -/
theorem D_recombine (r : ℝ) (y : Hap → ℝ) :
    LewontinParadox.TwoLocus.D (recombine r y)
      = (1 - r) * LewontinParadox.TwoLocus.D y := by
  simp only [recombine, TwoLocus.D, TwoLocus.p, TwoLocus.q, product]
  ring

/-! ## Mutation -/

/-- Passenger mutation: `a → A` at rate `νp`, `A → a` at rate `νm`. -/
noncomputable def mutatePassenger (νp νm : ℝ) (x : Hap → ℝ) : Hap → ℝ
  | 0 => (1 - νm) * x 0 + νp * x 2
  | 1 => (1 - νm) * x 1 + νp * x 3
  | 2 => νm * x 0 + (1 - νp) * x 2
  | 3 => νm * x 1 + (1 - νp) * x 3

/-- Marker mutation: `S → W` at rate `α`, `W → S` at rate `β`. -/
noncomputable def mutateMarker (α β : ℝ) (x : Hap → ℝ) : Hap → ℝ
  | 0 => (1 - α) * x 0 + β * x 1
  | 1 => α * x 0 + (1 - β) * x 1
  | 2 => (1 - α) * x 2 + β * x 3
  | 3 => α * x 2 + (1 - β) * x 3

/-- Combined independent two-locus mutation. -/
noncomputable def mutate (νp νm α β : ℝ) (x : Hap → ℝ) : Hap → ℝ :=
  mutateMarker α β (mutatePassenger νp νm x)

theorem p_mutatePassenger (νp νm : ℝ) (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    LewontinParadox.TwoLocus.p (mutatePassenger νp νm x)
      = νp + (1 - νp - νm) * LewontinParadox.TwoLocus.p x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn; simp only [Fin.sum_univ_four] at h; linarith
  simp only [TwoLocus.p, mutatePassenger]
  rw [h3]
  ring

theorem q_mutatePassenger (νp νm : ℝ) (x : Hap → ℝ) :
    LewontinParadox.TwoLocus.q (mutatePassenger νp νm x)
      = LewontinParadox.TwoLocus.q x := by
  simp only [TwoLocus.q, mutatePassenger]
  ring

theorem p_mutateMarker (α β : ℝ) (x : Hap → ℝ) :
    LewontinParadox.TwoLocus.p (mutateMarker α β x)
      = LewontinParadox.TwoLocus.p x := by
  simp only [TwoLocus.p, mutateMarker]
  ring

theorem q_mutateMarker (α β : ℝ) (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    LewontinParadox.TwoLocus.q (mutateMarker α β x)
      = β + (1 - α - β) * LewontinParadox.TwoLocus.q x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn; simp only [Fin.sum_univ_four] at h; linarith
  simp only [TwoLocus.q, mutateMarker]
  rw [h3]
  ring

theorem D_mutatePassenger (νp νm : ℝ) (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    LewontinParadox.TwoLocus.D (mutatePassenger νp νm x)
      = (1 - νp - νm) * LewontinParadox.TwoLocus.D x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn; simp only [Fin.sum_univ_four] at h; linarith
  simp only [TwoLocus.D, TwoLocus.p, TwoLocus.q, mutatePassenger]
  rw [h3]
  ring

theorem D_mutateMarker (α β : ℝ) (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    LewontinParadox.TwoLocus.D (mutateMarker α β x)
      = (1 - α - β) * LewontinParadox.TwoLocus.D x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn; simp only [Fin.sum_univ_four] at h; linarith
  simp only [TwoLocus.D, TwoLocus.p, TwoLocus.q, mutateMarker]
  rw [h3]
  ring

/-- Independent mutation at both markers multiplies `D` by both slopes. -/
theorem D_mutate (νp νm α β : ℝ) (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    LewontinParadox.TwoLocus.D (mutate νp νm α β x)
      = (1 - νp - νm) * (1 - α - β) * LewontinParadox.TwoLocus.D x := by
  have hn' : ∑ i, mutatePassenger νp νm x i = 1 := by
    have hsum : ∑ i, mutatePassenger νp νm x i = ∑ i, x i := by
      simp only [Fin.sum_univ_four, mutatePassenger]; ring
    rw [hsum, hn]
  unfold mutate
  rw [D_mutateMarker α β (mutatePassenger νp νm x) hn']
  rw [D_mutatePassenger νp νm x hn]
  ring

/-! ## Sampling: expectation of the sample disequilibrium -/

/-- **Sample disequilibrium.** `Y' = (1/M)∑ⱼ Kⱼ` is the sample `AS`
frequency, `P'` and `Q'` the sample marginals; `D' = Y' − P'·Q'`. -/
noncomputable def sampleLD {Ω : Type*} (M : ℕ) (I J K : Fin M → Ω → ℝ) (ω : Ω) : ℝ :=
  (1 / (M : ℝ)) * (∑ j, K j ω)
    - ((1 / (M : ℝ)) * (∑ j, I j ω)) * ((1 / (M : ℝ)) * (∑ j, J j ω))

/-- **Expectation of the sample disequilibrium.** If `I`, `J`, `K` are the
sample indicators of passenger `A`, marker `S` and haplotype `AS` with the
given single-draw and independent-draw moments, then
`E[D'] = (1 − 1/M)·D` (where `D = x_AS − p·q`), using the shared index in
`P'·Q'`. -/
theorem sampled_ld_expectation {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 0 < M) (x : Hap → ℝ)
    (I J K : Fin M → Ω → ℝ)
    (hK : ∀ j, expect w (K j) = x 0)
    (hI : ∀ j, expect w (I j) = LewontinParadox.TwoLocus.p x)
    (hJ : ∀ j, expect w (J j) = LewontinParadox.TwoLocus.q x)
    (hIJ : ∀ j k, j ≠ k → expect w (fun ω => I j ω * J k ω)
      = LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)
    (hK_eq : ∀ j ω, I j ω * J j ω = K j ω) :
    expect w (sampleLD M I J K)
      = (1 - 1 / (M : ℝ)) * LewontinParadox.TwoLocus.D x := by
  have hMne : (M : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.pos_iff_ne_zero.mp hM)
  have hY : expect w (fun ω => (1 / (M : ℝ)) * (∑ j, K j ω)) = x 0 := by
    have hcomm : ∑ ω, w ω * ((1 / (M : ℝ)) * (∑ j, K j ω))
        = (1 / (M : ℝ)) * ∑ j, expect w (K j) := by
      calc ∑ ω, w ω * ((1 / (M : ℝ)) * (∑ j, K j ω))
          = (1 / (M : ℝ)) * (∑ ω, w ω * (∑ j, K j ω)) := by
              rw [Finset.mul_sum]
              exact Finset.sum_congr rfl (fun ω _ => by ring)
        _ = (1 / (M : ℝ)) * (∑ j, ∑ ω, w ω * K j ω) := by
              congr 1
              calc ∑ ω, w ω * (∑ j, K j ω)
                  = ∑ ω, ∑ j, w ω * K j ω := by
                      refine Finset.sum_congr rfl (fun ω _ => ?_)
                      rw [Finset.mul_sum]
                _ = ∑ j, ∑ ω, w ω * K j ω := Finset.sum_comm
        _ = (1 / (M : ℝ)) * ∑ j, expect w (K j) := rfl
    unfold expect
    rw [hcomm]
    have h2 : ∑ j : Fin M, expect w (K j) = (M : ℝ) * x 0 := by
      rw [Finset.sum_congr rfl (fun j _ => hK j)]
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    rw [h2]
    field_simp [hMne]
  have hPQ : expect w (fun ω =>
        ((1 / (M : ℝ)) * (∑ j, I j ω)) * ((1 / (M : ℝ)) * (∑ j, J j ω)))
      = (1 / (M : ℝ)) * (x 0 + ((M : ℝ) - 1)
          * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)) := by
    have hexpand : ∀ ω, ((1 / (M : ℝ)) * (∑ j, I j ω))
        * ((1 / (M : ℝ)) * (∑ j, J j ω))
        = (1 / (M : ℝ)) ^ 2 * ∑ j, ∑ k, I j ω * J k ω := by
      intro ω
      rw [show (1 / (M : ℝ)) * (∑ j, I j ω) * ((1 / (M : ℝ)) * (∑ j, J j ω))
          = (1 / (M : ℝ)) ^ 2 * ((∑ j, I j ω) * (∑ k, J k ω)) by ring]
      rw [Finset.sum_mul_sum]
    have hcalc : ∑ ω, w ω * (((1 / (M : ℝ)) * (∑ j, I j ω))
          * ((1 / (M : ℝ)) * (∑ j, J j ω)))
        = (1 / (M : ℝ)) ^ 2 * ∑ j, ∑ k, expect w (fun ω => I j ω * J k ω) := by
      calc ∑ ω, w ω * (((1 / (M : ℝ)) * (∑ j, I j ω))
            * ((1 / (M : ℝ)) * (∑ j, J j ω)))
          = ∑ ω, w ω * ((1 / (M : ℝ)) ^ 2 * ∑ j, ∑ k, I j ω * J k ω) := by
              exact Finset.sum_congr rfl (fun ω _ => by rw [hexpand ω])
        _ = (1 / (M : ℝ)) ^ 2 * ∑ ω, w ω * (∑ j, ∑ k, I j ω * J k ω) := by
              rw [Finset.mul_sum]
              exact Finset.sum_congr rfl (fun ω _ => by ring)
        _ = (1 / (M : ℝ)) ^ 2 * ∑ j, ∑ k, expect w (fun ω => I j ω * J k ω) := by
              congr 1
              unfold expect
              calc ∑ ω, w ω * ∑ j, ∑ k, I j ω * J k ω
                  = ∑ ω, ∑ j, ∑ k, w ω * (I j ω * J k ω) := by
                      refine Finset.sum_congr rfl (fun ω _ => ?_)
                      rw [Finset.mul_sum]
                      refine Finset.sum_congr rfl (fun j _ => ?_)
                      rw [Finset.mul_sum]
                _ = ∑ j, ∑ k, ∑ ω, w ω * (I j ω * J k ω) := by
                      rw [Finset.sum_comm]
                      refine Finset.sum_congr rfl (fun j _ => ?_)
                      rw [Finset.sum_comm]
    rw [show expect w (fun ω => ((1 / (M : ℝ)) * (∑ j, I j ω))
          * ((1 / (M : ℝ)) * (∑ j, J j ω))) = _ from hcalc]
    have hsplit : ∑ j, ∑ k, expect w (fun ω => I j ω * J k ω)
        = (M : ℝ) * (x 0 + ((M : ℝ) - 1)
            * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)) := by
      have hdiag : ∀ j, expect w (fun ω => I j ω * J j ω) = x 0 := by
        intro j
        have hfun : (fun ω => I j ω * J j ω) = K j := funext (hK_eq j)
        rw [hfun, hK j]
      calc ∑ j, ∑ k, expect w (fun ω => I j ω * J k ω)
          = ∑ j, (x 0 + ∑ k ∈ Finset.univ.erase j,
              (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)) := by
              refine Finset.sum_congr rfl (fun j _ => ?_)
              rw [← Finset.add_sum_erase (s := Finset.univ)
                (f := fun k => expect w (fun ω => I j ω * J k ω)) (Finset.mem_univ j)]
              congr 1
              · exact hdiag j
              · refine Finset.sum_congr rfl (fun k hk => ?_)
                exact hIJ j k (Finset.ne_of_mem_erase hk).symm
        _ = ∑ j : Fin M, (x 0 + ((M : ℝ) - 1)
              * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)) := by
              refine Finset.sum_congr rfl (fun j _ => ?_)
              congr 1
              have hcard : ((Finset.univ.erase j).card : ℝ) = (M : ℝ) - 1 := by
                rw [Finset.card_erase_of_mem (Finset.mem_univ j), Finset.card_univ,
                    Fintype.card_fin, Nat.cast_sub (n := M) (m := 1) (Nat.succ_le_of_lt hM)]
                norm_num
              calc ∑ k ∈ Finset.univ.erase j,
                    (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)
                  = ((Finset.univ.erase j).card : ℝ)
                      * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x) := by
                      rw [Finset.sum_const, nsmul_eq_mul]
                _ = ((M : ℝ) - 1)
                      * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x) := by
                      rw [hcard]
        _ = (M : ℝ) * (x 0 + ((M : ℝ) - 1)
              * (LewontinParadox.TwoLocus.p x * LewontinParadox.TwoLocus.q x)) := by
              rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    rw [hsplit]
    field_simp [hMne]
  have hD : expect w (sampleLD M I J K)
      = expect w (fun ω => (1 / (M : ℝ)) * (∑ j, K j ω))
        - expect w (fun ω => ((1 / (M : ℝ)) * (∑ j, I j ω))
            * ((1 / (M : ℝ)) * (∑ j, J j ω))) := by
    unfold expect sampleLD
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun ω _ => by ring)
  rw [hD, hY, hPQ]
  unfold LewontinParadox.TwoLocus.D
  field_simp [hMne]
  ring

/-! ## Neutral baseline -/

/-- Symmetric passenger mutation: `H(ν + (1−2ν)p) = 2ν(1−ν) + (1−2ν)²·H(p)`. -/
theorem het_mutated (ν p : ℝ) :
    het (ν + (1 - 2 * ν) * p) = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * het p := by
  unfold het
  ring

/-- **Neutral recurrence.** With `δ = 0`, symmetric mutation `ν` and sampling
of `M` gametes, `h_{t+1} = (1 − 1/M)·[2ν(1−ν) + (1−2ν)² h_t]` where
`h_t = E[H(p_t)]`. -/
theorem neutral_recurrence (M : ℕ) (ν p : ℝ) :
    (1 - 1 / (M : ℝ)) * het (ν + (1 - 2 * ν) * p)
      = (1 - 1 / (M : ℝ)) * (2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * het p) := by
  rw [het_mutated]

/-- **Fixed point of the neutral recurrence for the distinct-chromosome
estimator.** `h* = 2Mν(1−ν)/(1 + 4(M−1)ν(1−ν))` solves
`h* = 2ν(1−ν) + (1−2ν)²·((M−1)/M)·h*`. -/
theorem distinct_fixed_point (M : ℕ) (hM : 1 < M) (ν : ℝ)
    (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1) :
    let hstar : ℝ := 2 * (M : ℝ) * ν * (1 - ν)
      / (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν))
    hstar = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * ((M : ℝ) - 1) / (M : ℝ) * hstar := by
  intro hstar
  have hMne : (M : ℝ) ≠ 0 := by
    have h1 : (0:ℝ) < M := by exact_mod_cast (lt_trans Nat.zero_lt_one hM)
    exact ne_of_gt h1
  have hden : 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν) ≠ 0 := by
    have hcoef : (0:ℝ) ≤ 4 * ((M : ℝ) - 1) * ν * (1 - ν) := by
      have hM1 : (0:ℝ) ≤ (M : ℝ) - 1 := by
        have : (1:ℝ) < M := by exact_mod_cast hM
        linarith
      have hν : 0 ≤ ν * (1 - ν) := mul_nonneg hν0 (by linarith)
      have h4 : (0:ℝ) ≤ 4 := by norm_num
      nlinarith
    linarith
  have h1 : (1 - (1 - 2 * ν) ^ 2 * ((M : ℝ) - 1) / (M : ℝ))
      = (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) / (M : ℝ) := by
    field_simp [hMne]
    ring
  have key : hstar - (1 - 2 * ν) ^ 2 * ((M : ℝ) - 1) / (M : ℝ) * hstar
      = 2 * ν * (1 - ν) := by
    calc hstar - (1 - 2 * ν) ^ 2 * ((M : ℝ) - 1) / (M : ℝ) * hstar
        = (1 - (1 - 2 * ν) ^ 2 * ((M : ℝ) - 1) / (M : ℝ)) * hstar := by ring
      _ = ((1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) / (M : ℝ)) * hstar := by rw [h1]
      _ = ((1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) / (M : ℝ))
            * (2 * (M : ℝ) * ν * (1 - ν)
              / (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν))) := by simp only [hstar]
      _ = 2 * ν * (1 - ν) := by field_simp [hMne, hden]
  linarith

/-- **Low-mutation slope.** The derivative of the distinct-copy fixed point
at `ν = 0` (with `M` held fixed) is `2M = 4N`. -/
theorem low_mutation_slope (M : ℕ) :
    HasDerivAt (fun ν : ℝ => 2 * (M : ℝ) * ν * (1 - ν)
      / (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν))) (2 * (M : ℝ)) 0 := by
  let Np : Polynomial ℝ := Polynomial.C (2 * (M : ℝ)) * Polynomial.X * (1 - Polynomial.X)
  let Dp : Polynomial ℝ := 1 + Polynomial.C (4 * ((M : ℝ) - 1)) * Polynomial.X * (1 - Polynomial.X)
  have hN : HasDerivAt (fun ν : ℝ => 2 * (M : ℝ) * ν * (1 - ν)) (2 * (M : ℝ)) 0 := by
    have h := Np.hasDerivAt (0 : ℝ)
    have hfun : (fun ν : ℝ => 2 * (M : ℝ) * ν * (1 - ν)) =ᶠ[𝓝 (0 : ℝ)] (fun x => Np.eval x) := by
      apply Filter.Eventually.of_forall
      intro ν
      simp [Np]
    have h2 := h.congr_of_eventuallyEq hfun
    have hder : Polynomial.eval 0 (Polynomial.derivative Np) = 2 * (M : ℝ) := by simp [Np]
    rw [hder] at h2
    exact h2
  have hD : HasDerivAt (fun ν : ℝ => 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν))
      (4 * ((M : ℝ) - 1)) 0 := by
    have h := Dp.hasDerivAt (0 : ℝ)
    have hfun : (fun ν : ℝ => 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) =ᶠ[𝓝 (0 : ℝ)] (fun x => Dp.eval x) := by
      apply Filter.Eventually.of_forall
      intro ν
      simp [Dp]
    have h2 := h.congr_of_eventuallyEq hfun
    have hder : Polynomial.eval 0 (Polynomial.derivative Dp) = 4 * ((M : ℝ) - 1) := by simp [Dp]
    rw [hder] at h2
    exact h2
  have hD0 : (1 + 4 * ((M : ℝ) - 1) * (0 : ℝ) * (1 - 0)) ≠ 0 := by norm_num
  have h := hN.div hD hD0
  have hfun : (fun ν : ℝ => 2 * (M : ℝ) * ν * (1 - ν)
      / (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)))
      =ᶠ[𝓝 (0 : ℝ)] ((fun ν : ℝ => 2 * (M : ℝ) * ν * (1 - ν))
        / fun ν : ℝ => 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) := by
    apply Filter.Eventually.of_forall
    intro ν
    rfl
  have h2 := h.congr_of_eventuallyEq hfun
  have hval : (2 * (M : ℝ) * (1 + 4 * ((M : ℝ) - 1) * (0 : ℝ) * (1 - 0))
        - 2 * (M : ℝ) * 0 * (1 - 0) * (4 * ((M : ℝ) - 1)))
        / (1 + 4 * ((M : ℝ) - 1) * (0 : ℝ) * (1 - 0)) ^ 2 = 2 * (M : ℝ) := by
    norm_num
  rw [hval] at h2
  exact h2

end LewontinParadox.LinkedDynamics
