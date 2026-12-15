/-
! # Stationary mean and the single-site ceiling (manuscript §4.1)

`AsymmetricMutation.heterozygosity_le_ceiling` bounds W/S heterozygosity
**pointwise**: if a realised frequency `f` is at or below the
mutation–conversion level `μSW/(2·u·δ)`, then `2·f·(1−f) ≤ μSW/(u·δ)`.
The stationary-mean argument of manuscript §4.1 is different: it concerns the
*expected* heterozygosity `⟨H(f)⟩ = ∑ᵢ wᵢ H(fᵢ)` of a finite population
whose mean W frequency is stationary, and it uses the exact mean balance
rather than the deterministic threshold.

The conditional mean update at a W/S site is (Appendix A, Eq. for `d(f)`)

    d(f) = α·(1−f) − β·f − 2·u·δ·f·(1−f),

with `f` the W frequency, `α = μ(S→W)`, `β = μ(W→S)` and `c = u·δ` the
per-generation drive. This module proves:

* `mean_drift_eq` — for any normalised weights,
  `⟨d⟩ = α − (α+β)·⟨f⟩ − u·δ·⟨H(f)⟩`. The second moment `⟨H(f)⟩` is kept:
  `⟨H(f)⟩ ≠ H(⟨f⟩)` (a state can lie above the deterministic threshold
  with positive probability), so the pointwise lemma cannot be used state
  by state.
* `stationary_flux` — if `⟨d⟩ = 0` then `α = (α+β)·⟨f⟩ + u·δ·⟨H(f)⟩`.
  This is a rearrangement *without division* and remains meaningful at
  zero bias (`u·δ = 0`).
* `stationary_het_eq` — for `u·δ > 0`,
  `⟨H(f)⟩ = (α − (α+β)·⟨f⟩)/(u·δ)`.
* `stationary_het_le` — under nonnegative rates, valid weights and
  frequencies, `⟨H(f)⟩ ≤ α/(u·δ)`.

A finite transition kernel `P` (rows sum to one, entries nonnegative) with
initial law `w` and conditional mean update
`∑ⱼ Pᵢⱼ·fⱼ = fᵢ + d(fᵢ)` turns stationarity of the *mean*,
`⟨f⟩_{w'} = ⟨f⟩_w`, into `⟨d⟩_w = 0` by commuting the two finite sums
(`mean_step`, `mean_stationary_implies_zero_drift`). The corollary
`invariant_law_het_le` takes a kernel and law with `w' = w` and derives the
ceiling without assuming stationarity of `w`, detailed balance, uniqueness
of a stationary law, or a binomial law; `mean_stationary_het_le` is the
weaker hypothesis (equality of successive means).

What this does **not** show: it does not prove that the process converges,
that the bound is attained, or that the bound saturates genome-wide
diversity. It is a one-step expectation identity plus a finite-state
algebra; the linked-genealogy question remains the open one. The three-state
witness at the end (`M = 2`, `α = β = 1/32`, `u = 1/2`, `δ = 1/4`) shows a
nonvacuous case where two states exceed the deterministic threshold `1/8`
and yet the stationary mean heterozygosity `31/582` is below `1/4`; it is
the kind of statement `heterozygosity_le_ceiling` alone cannot give.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.Heterozygosity
import LewontinParadox.AsymmetricMutation

namespace LewontinParadox.StationaryMean

open Finset
open LewontinParadox.Heterozygosity (het)
open LewontinParadox.AsymmetricMutation (dAT_asym)
open LewontinParadox.GBGC (selectionCoeff)

variable {ι : Type*} [Fintype ι]

/-! ## Weighted averages and the exact mean balance -/

/-- Population-weighted average of a state function:
`⟨g⟩_w = ∑ᵢ wᵢ·gᵢ`. -/
noncomputable def avg (w g : ι → ℝ) : ℝ :=
  ∑ i, w i * g i

/-- Pointwise rewriting of the conditional mean update in terms of `het`:
`d(f) = α − (α+β)·f − u·δ·H(f)`. -/
theorem dAT_asym_eq_het (f α β u δ : ℝ) :
    dAT_asym f α β u δ = α - (α + β) * f - u * δ * het f := by
  dsimp [dAT_asym, het, selectionCoeff]
  ring

/-- **Exact mean balance.** For any normalised weights `w`,
`⟨d⟩ = α − (α+β)·⟨f⟩ − u·δ·⟨H(f)⟩`. The heterogeneity of states is kept in
`⟨H(f)⟩`; no state-by-state threshold is used. -/
theorem mean_drift_eq (w f : ι → ℝ) (α β u δ : ℝ)
    (hn : ∑ i, w i = 1) :
    avg w (fun i => dAT_asym (f i) α β u δ)
      = α - (α + β) * avg w f - u * δ * avg w (fun i => het (f i)) := by
  calc avg w (fun i => dAT_asym (f i) α β u δ)
      = avg w (fun i => α - (α + β) * f i - u * δ * het (f i)) := by
          unfold avg
          exact Finset.sum_congr rfl (fun i _ => by dsimp only; rw [dAT_asym_eq_het])
    _ = α - (α + β) * avg w f - u * δ * avg w (fun i => het (f i)) := by
          dsimp only [avg]
          have hsplit : ∑ i, w i * (α - (α + β) * f i - u * δ * het (f i))
              = ∑ i, (α * w i - (α + β) * (w i * f i)
                  - u * δ * (w i * het (f i))) :=
            Finset.sum_congr rfl (fun i _ => by ring)
          rw [hsplit]
          have h1 : (∑ i, (α * w i - (α + β) * (w i * f i)
                - u * δ * (w i * het (f i))))
              = (∑ i, α * w i) - (∑ i, (α + β) * (w i * f i))
                - (∑ i, u * δ * (w i * het (f i))) := by
            rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib]
          have h2 : (∑ i, α * w i) = α := by
            rw [← Finset.mul_sum, hn]; ring
          have h3 : (∑ i, (α + β) * (w i * f i))
              = (α + β) * (∑ i, w i * f i) := by
            rw [Finset.mul_sum]
          have h4 : (∑ i, u * δ * (w i * het (f i)))
              = u * δ * (∑ i, w i * het (f i)) := by
            rw [Finset.mul_sum]
          rw [h1, h2, h3, h4]

/-- **Stationary flux identity.** Under zero mean drift the exact balance
rearranges *without dividing*:
`α = (α+β)·⟨f⟩ + u·δ·⟨H(f)⟩`. The identity remains meaningful at zero bias
(`u·δ = 0`), where `stationary_het_eq` is unavailable. -/
theorem stationary_flux (w f : ι → ℝ) (α β u δ : ℝ)
    (hn : ∑ i, w i = 1)
    (hstat : avg w (fun i => dAT_asym (f i) α β u δ) = 0) :
    α = (α + β) * avg w f + u * δ * avg w (fun i => het (f i)) := by
  have h := mean_drift_eq w f α β u δ hn
  rw [hstat] at h
  linarith

/-- **Stationary mean heterozygosity.** For `u·δ ≠ 0`, the flux identity
solves for the expected heterozygosity:
`⟨H(f)⟩ = (α − (α+β)·⟨f⟩)/(u·δ)`. -/
theorem stationary_het_eq (w f : ι → ℝ) (α β u δ : ℝ)
    (hn : ∑ i, w i = 1) (hc : u * δ ≠ 0)
    (hstat : avg w (fun i => dAT_asym (f i) α β u δ) = 0) :
    avg w (fun i => het (f i)) = (α - (α + β) * avg w f) / (u * δ) := by
  have h := stationary_flux w f α β u δ hn hstat
  rw [eq_div_iff hc]
  linarith

/-- **The ceiling for expected heterozygosity.** With nonnegative rates,
valid weights and frequencies, and `u·δ > 0`, stationarity of the mean
implies `⟨H(f)⟩ ≤ α/(u·δ)`. Both inequalities `0 ≤ ⟨f⟩` and
`0 ≤ (α+β)` are needed; the pointwise `heterozygosity_le_ceiling` is *not*
invoked. -/
theorem stationary_het_le (w f : ι → ℝ) (α β u δ : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hn : ∑ i, w i = 1)
    (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < u * δ)
    (hstat : avg w (fun i => dAT_asym (f i) α β u δ) = 0) :
    avg w (fun i => het (f i)) ≤ α / (u * δ) := by
  have hEq := stationary_het_eq w f α β u δ hn (ne_of_gt hc) hstat
  have hmean_nonneg : 0 ≤ avg w f := by
    unfold avg
    refine Finset.sum_nonneg (fun i _ => ?_)
    exact mul_nonneg (hw i) (hf i).1
  have hprod_nonneg : 0 ≤ (α + β) * avg w f :=
    mul_nonneg (by linarith) hmean_nonneg
  have hnum : α - (α + β) * avg w f ≤ α := by linarith
  rw [hEq]
  exact div_le_div_of_nonneg_right hnum (le_of_lt hc)

/-- Interface check for the stationary-mean corollary in the brief's binder
order: valid weights, frequencies and nonnegative rates with `u·δ > 0` and
zero mean drift give `⟨H(f)⟩ ≤ α/(u·δ)`. -/
example (w f : ι → ℝ) (α β u δ : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hn : ∑ i, w i = 1)
    (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < u * δ)
    (hstat : avg w (fun i => dAT_asym (f i) α β u δ) = 0) :
    avg w (fun i => het (f i)) ≤ α / (u * δ) := by
  exact stationary_het_le w f α β u δ hw hn hf hα hβ hc hstat

/-! ## Finite transition kernels and stationarity of the mean -/

/-- One generation of a finite transition kernel `P` acting on a law `w`:
`w'ⱼ = ∑ᵢ wᵢ·Pᵢⱼ`. -/
noncomputable def nextLaw (P : ι → ι → ℝ) (w : ι → ℝ) : ι → ℝ :=
  fun j => ∑ i, w i * P i j

/-- Row-stochasticity implies that `nextLaw P w` is again a probability law
when `w` is. -/
theorem nextLaw_sum (P : ι → ι → ℝ) (w : ι → ℝ)
    (hP1 : ∀ i, ∑ j, P i j = 1) :
    ∑ j, nextLaw P w j = ∑ i, w i := by
  unfold nextLaw
  calc ∑ j, ∑ i, w i * P i j
      = ∑ i, ∑ j, w i * P i j := by
          simpa using Finset.sum_comm
    _ = ∑ i, w i := by
          refine Finset.sum_congr rfl (fun i _ => ?_)
          rw [← Finset.mul_sum, hP1 i, mul_one]

theorem nextLaw_nonneg (P : ι → ι → ℝ) (w : ι → ℝ)
    (hP : ∀ i j, 0 ≤ P i j) (hw : ∀ i, 0 ≤ w i) :
    ∀ j, 0 ≤ nextLaw P w j := by
  intro j
  unfold nextLaw
  exact Finset.sum_nonneg (fun i _ => mul_nonneg (hw i) (hP i j))

/-- **Law of total expectation for one step.** If the conditional mean
update is `∑ⱼ Pᵢⱼ·fⱼ = fᵢ + d(fᵢ)`, then
`⟨f⟩_{w'} − ⟨f⟩_w = ⟨d⟩_w`. Proved by commuting the two finite sums; no
normalisation of `P` is needed for this identity. -/
theorem mean_step (P : ι → ι → ℝ) (w f : ι → ℝ) (α β u δ : ℝ)
    (hupd : ∀ i, ∑ j, P i j * f j = f i + dAT_asym (f i) α β u δ) :
    avg (nextLaw P w) f - avg w f
      = avg w (fun i => dAT_asym (f i) α β u δ) := by
  have hswap : avg (nextLaw P w) f = ∑ i, w i * ∑ j, P i j * f j := by
    unfold avg nextLaw
    calc ∑ j, (∑ i, w i * P i j) * f j
        = ∑ j, ∑ i, (w i * P i j) * f j := by
            refine Finset.sum_congr rfl (fun j _ => ?_)
            rw [Finset.sum_mul]
      _ = ∑ i, ∑ j, (w i * P i j) * f j := by
            simpa using Finset.sum_comm
      _ = ∑ i, w i * ∑ j, P i j * f j := by
            refine Finset.sum_congr rfl (fun i _ => ?_)
            rw [Finset.mul_sum]
            exact Finset.sum_congr rfl (fun j _ => by ring)
  rw [hswap]
  have h2 : ∑ i, w i * ∑ j, P i j * f j
      = ∑ i, w i * (f i + dAT_asym (f i) α β u δ) :=
    Finset.sum_congr rfl (fun i _ => by rw [hupd i])
  rw [h2]
  dsimp only [avg]
  have hadd : ∑ i, w i * (f i + dAT_asym (f i) α β u δ)
      = ∑ i, (w i * f i + w i * dAT_asym (f i) α β u δ) :=
    Finset.sum_congr rfl (fun i _ => by ring)
  rw [hadd, Finset.sum_add_distrib]
  ring

/-- **Stationary mean implies zero mean drift.** If the law keeps its mean
frequency, `⟨f⟩_{w'} = ⟨f⟩_w`, then `⟨d⟩_w = 0`. -/
theorem mean_stationary_implies_zero_drift (P : ι → ι → ℝ) (w f : ι → ℝ) (α β u δ : ℝ)
    (hupd : ∀ i, ∑ j, P i j * f j = f i + dAT_asym (f i) α β u δ)
    (hmean : avg (nextLaw P w) f = avg w f) :
    avg w (fun i => dAT_asym (f i) α β u δ) = 0 := by
  have h := mean_step P w f α β u δ hupd
  linarith

/-- **Ceiling from equality of successive means.** The weaker hypothesis:
only the mean is stationary, not the whole law. -/
theorem mean_stationary_het_le (P : ι → ι → ℝ) (w f : ι → ℝ) (α β u δ : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hn : ∑ i, w i = 1)
    (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < u * δ)
    (hupd : ∀ i, ∑ j, P i j * f j = f i + dAT_asym (f i) α β u δ)
    (hmean : avg (nextLaw P w) f = avg w f) :
    avg w (fun i => het (f i)) ≤ α / (u * δ) :=
  stationary_het_le w f α β u δ hw hn hf hα hβ hc
    (mean_stationary_implies_zero_drift P w f α β u δ hupd hmean)

/-- **Ceiling from an invariant law.** The caller supplies the kernel, the
law, the conditional mean update and invariance `w' = w`; zero mean drift is
derived internally. -/
theorem invariant_law_het_le (P : ι → ι → ℝ) (w f : ι → ℝ) (α β u δ : ℝ)
    (hP : ∀ i j, 0 ≤ P i j) (hP1 : ∀ i, ∑ j, P i j = 1)
    (hw : ∀ i, 0 ≤ w i) (hn : ∑ i, w i = 1)
    (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < u * δ)
    (hupd : ∀ i, ∑ j, P i j * f j = f i + dAT_asym (f i) α β u δ)
    (hinv : nextLaw P w = w) :
    avg w (fun i => het (f i)) ≤ α / (u * δ) :=
  mean_stationary_het_le P w f α β u δ hw hn hf hα hβ hc hupd (by rw [hinv])

/-! ## An exact three-state witness (A3)

`M = 2`, `f = (0, 1/2, 1)`, `α = β = 1/32`, `u = 1/2`, `δ = 1/4`. Sampling
two copies independently with success probability `f + d(f)` gives the
conditional means `g = (1/32, 7/16, 31/32)` and the binomial transition
matrix `P = (1/1024)·[[961,62,1],[324,504,196],[1,62,961]]`, whose stationary
weights are `w = (1/291)·(161,31,99)`. The deterministic threshold
`μSW/(2uδ) = 1/8` is exceeded in two states (`1/2` and `1`), yet
`⟨H(f)⟩ = 31/582 ≤ 1/4 = α/(uδ)`: stationarity of the mean plus the exact
mean balance gives a bound that the pointwise lemma cannot. -/

/-- The three state frequencies `0, 1/2, 1` of the witness. -/
noncomputable def witnessF : Fin 3 → ℝ
  | 0 => 0
  | 1 => 1/2
  | 2 => 1

/-- The conditional means `g = f + d(f) = (1/32, 7/16, 31/32)` of the witness. -/
noncomputable def witnessG : Fin 3 → ℝ
  | 0 => 1/32
  | 1 => 7/16
  | 2 => 31/32

/-- The stationary weights `w = (161, 31, 99)/291` of the witness. -/
noncomputable def witnessW : Fin 3 → ℝ
  | 0 => 161/291
  | 1 => 31/291
  | 2 => 99/291

/-- The `M = 2` binomial transition matrix `(1/1024)·[[961,62,1],[324,504,196],[1,62,961]]`. -/
noncomputable def witnessP : Fin 3 → Fin 3 → ℝ
  | 0, 0 => 961/1024
  | 0, 1 => 62/1024
  | 0, 2 => 1/1024
  | 1, 0 => 324/1024
  | 1, 1 => 504/1024
  | 1, 2 => 196/1024
  | 2, 0 => 1/1024
  | 2, 1 => 62/1024
  | 2, 2 => 961/1024

theorem witnessP_nonneg (i j : Fin 3) : 0 ≤ witnessP i j := by
  fin_cases i <;> fin_cases j <;> norm_num [witnessP]

theorem witnessP_row_sum (i : Fin 3) : ∑ j, witnessP i j = 1 := by
  fin_cases i <;> norm_num [witnessP, Fin.sum_univ_three]

theorem witnessW_nonneg (i : Fin 3) : 0 ≤ witnessW i := by
  fin_cases i <;> norm_num [witnessW]

theorem witnessW_sum : ∑ i, witnessW i = 1 := by
  norm_num [witnessW, Fin.sum_univ_three]

theorem witnessF_mem (i : Fin 3) : witnessF i ∈ Set.Icc (0 : ℝ) 1 := by
  fin_cases i <;> norm_num [witnessF]

/-- The conditional mean update holds at every state of the witness. -/
theorem witness_mean_update (i : Fin 3) :
    witnessF i + dAT_asym (witnessF i) (1/32) (1/32) (1/2) (1/4) = witnessG i := by
  fin_cases i <;> norm_num [witnessF, witnessG, dAT_asym, selectionCoeff]

/-- The witness transition matrix is the binomial `M = 2` kernel of `g`. -/
theorem witnessP_binomial (i j : Fin 3) :
    witnessP i j = Nat.choose 2 (j : ℕ) * (witnessG i) ^ (j : ℕ)
      * (1 - witnessG i) ^ (2 - (j : ℕ)) := by
  fin_cases i <;> fin_cases j <;> norm_num [witnessP, witnessG]

/-- The conditional mean update, summed against the witness kernel. -/
theorem witness_update (i : Fin 3) :
    ∑ j, witnessP i j * witnessF j
      = witnessF i + dAT_asym (witnessF i) (1/32) (1/32) (1/2) (1/4) := by
  fin_cases i <;> norm_num [witnessP, witnessF, dAT_asym, selectionCoeff, Fin.sum_univ_three]

/-- `wP = w`: the witness weights are invariant under the kernel. -/
theorem witness_wP : nextLaw witnessP witnessW = witnessW := by
  funext j
  fin_cases j <;> norm_num [nextLaw, witnessP, witnessW, Fin.sum_univ_three]

theorem witness_mean_f : avg witnessW witnessF = 229/582 := by
  norm_num [avg, witnessW, witnessF, Fin.sum_univ_three]

theorem witness_mean_het : avg witnessW (fun i => het (witnessF i)) = 31/582 := by
  norm_num [avg, witnessW, witnessF, het, Fin.sum_univ_three]

/-- Two witness states exceed the deterministic frequency threshold `1/8`. -/
theorem witness_exceeds_threshold :
    (1/8 : ℝ) < witnessF 1 ∧ (1/8 : ℝ) < witnessF 2 := by
  norm_num [witnessF]

/-- The witness does not satisfy the pointwise hypothesis of
`AsymmetricMutation.heterozygosity_le_ceiling` in every state: two states lie
above the deterministic level `μSW/(2uδ) = 1/8`. -/
theorem witness_not_all_below_level :
    ¬ ∀ i : Fin 3, witnessF i ≤ LewontinParadox.AsymmetricMutation.level
        (1/32) (1/2) (1/4) := by
  intro h
  have h1 := h 1
  norm_num [witnessF, LewontinParadox.AsymmetricMutation.level] at h1

/-- The witness satisfies the ceiling `⟨H(f)⟩ = 31/582 ≤ 1/4 = α/(uδ)` via
the general invariant-law corollary. -/
theorem witness_het_le_via_kernel :
    avg witnessW (fun i => het (witnessF i)) ≤ (1/32) / ((1/2) * (1/4)) :=
  invariant_law_het_le witnessP witnessW witnessF (1/32) (1/32) (1/2) (1/4)
    witnessP_nonneg witnessP_row_sum witnessW_nonneg witnessW_sum witnessF_mem
    (by norm_num) (by norm_num) (by norm_num) witness_update witness_wP

/-! ## Zero-bias check (δ = 0)

`stationary_flux` does not divide by `u·δ`, so it remains available at
`δ = 0`, where `stationary_het_eq` is not. A law concentrated at `f = 0`
with `α > 0` is *not* stationary (`⟨d⟩ = α > 0`); a two-state law with
`⟨f⟩ = α/(α+β)` is the stationary-mean law of the pure mutation process. -/

/-- At `δ = 0` the flux identity becomes `α = (α+β)·⟨f⟩`. -/
theorem flux_delta_zero (w f : ι → ℝ) (α β u : ℝ) (hn : ∑ i, w i = 1)
    (hstat : avg w (fun i => dAT_asym (f i) α β u 0) = 0) :
    α = (α + β) * avg w f := by
  have h := stationary_flux w f α β u 0 hn hstat
  simpa using h

/-- A law on a one-state space concentrated at `f = 0` has mean drift `α`. -/
theorem pointMassZero_drift (α β u : ℝ) :
    avg (fun _ : Fin 1 => (1 : ℝ)) (fun _ => dAT_asym 0 α β u 0) = α := by
  norm_num [avg, dAT_asym, selectionCoeff, Fin.sum_univ_one]

/-- With `α > 0` the point mass at `f = 0` is not stationary: its mean drift
is `α ≠ 0`. -/
theorem pointMassZero_not_stationary {α β u : ℝ} (hα : α ≠ 0) :
    avg (fun _ : Fin 1 => (1 : ℝ)) (fun _ => dAT_asym 0 α β u 0) ≠ 0 := by
  rw [pointMassZero_drift]
  exact hα

/-- A two-state law `w = (β, α)/(α+β)` on `f = (0, 1)` has mean frequency
`α/(α+β)` at `δ = 0`. -/
theorem delta_zero_stationary_mean (α β : ℝ) :
    avg (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
        (fun i : Fin 2 => if i = 0 then (0 : ℝ) else 1)
      = α / (α + β) := by
  norm_num [avg, Fin.sum_univ_two]

/-- The same two-state law has zero mean drift at `δ = 0` when `α + β ≠ 0`;
`stationary_flux` then gives `α = (α+β)·⟨f⟩` without dividing by `uδ = 0`. -/
theorem delta_zero_stationary_drift {α β u : ℝ} (h : α + β ≠ 0) :
    avg (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
        (fun i => dAT_asym (if i = 0 then (0 : ℝ) else 1) α β u 0) = 0 := by
  have hb := mean_drift_eq
    (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
    (fun i : Fin 2 => if i = 0 then (0 : ℝ) else 1) α β u 0
    (by norm_num [Fin.sum_univ_two]; field_simp; ring)
  rw [hb]
  have hmean := delta_zero_stationary_mean α β
  have hhet : avg (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
      (fun i => het (if i = 0 then (0 : ℝ) else 1)) = 0 := by
    norm_num [avg, het, Fin.sum_univ_two]
  rw [hmean, hhet]
  field_simp
  ring

/-- At `δ = 0` the stationary flux identity reads `α = (α+β)·⟨f⟩`; the
two-state law above satisfies it with the flux being zero. -/
theorem delta_zero_stationary_flux {α β u : ℝ} (h : α + β ≠ 0) :
    α = (α + β) * avg
      (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
      (fun i : Fin 2 => if i = 0 then (0 : ℝ) else 1) := by
  have hn : ∑ i : Fin 2, (if i = 0 then β / (α + β) else α / (α + β)) = 1 := by
    norm_num [Fin.sum_univ_two]
    field_simp
    ring
  have hstat := delta_zero_stationary_drift (α := α) (β := β) (u := u) h
  have hflux := stationary_flux
    (fun i : Fin 2 => if i = 0 then β / (α + β) else α / (α + β))
    (fun i : Fin 2 => if i = 0 then (0 : ℝ) else 1) α β u 0 hn hstat
  exact hflux.trans (by simp)

end LewontinParadox.StationaryMean
