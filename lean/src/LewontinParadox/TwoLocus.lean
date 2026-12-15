/-
! # Two linked loci: the passenger and the strong marker

Two-locus state space for the two-locus biased tract-transmission model of
manuscript Fig. 2C and Supplement. The four haplotypes are indexed as

    0 = AS,   1 = AW,   2 = aS,   3 = aW,

where `A`/`a` is a GC-conserving passenger (`A` and `a` = `T`, same GC
class) and `S`/`W` is the selected strong/weak marker (`S` = G or C,
`W` = A or T).

The population frequencies `x = (x_AS, x_AW, x_aS, x_aW)` give the two
marginals and the linkage disequilibrium

    p = x_AS + x_AW               (passenger A frequency),
    q = x_AS + x_aS               (strong-marker S frequency),
    D = x_AS − p·q.

Under normalisation `D = x_AS·x_aW − x_AW·x_aS` (`ld_eq_det`). Swapping
the passenger labels swaps `p` with `1−p` and sends `D` to `−D`
(`p_swapPassenger`, `D_swapPassenger`), while heterozygosity is unchanged
(`het_swapPassenger`). The biased transmission rule itself, its marginals
and its sampling are in `TractTransmission.lean` and
`WrightFisherMoments.lean`.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.Heterozygosity

namespace LewontinParadox.TwoLocus

open LewontinParadox.Heterozygosity (het het_symm)

/-- The four two-locus haplotypes, indexed `0 = AS`, `1 = AW`, `2 = aS`,
`3 = aW`. -/
abbrev Hap := Fin 4

/-- Passenger `A` frequency `p = x_AS + x_AW`. -/
noncomputable def p (x : Hap → ℝ) : ℝ := x 0 + x 1

/-- Strong-marker `S` frequency `q = x_AS + x_aS`. -/
noncomputable def q (x : Hap → ℝ) : ℝ := x 0 + x 2

/-- Linkage disequilibrium `D = x_AS − p·q`. -/
noncomputable def D (x : Hap → ℝ) : ℝ := x 0 - p x * q x

/-- Under normalisation the disequilibrium is the determinant
`D = x_AS·x_aW − x_AW·x_aS`. -/
theorem ld_eq_det (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    D x = x 0 * x 3 - x 1 * x 2 := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn
    simp only [Fin.sum_univ_four] at h
    linarith
  simp only [D, p, q, h3]
  ring

/-- Swap the passenger labels `A ↔ a`: `AS ↔ aS`, `AW ↔ aW`. -/
noncomputable def swapPassenger (x : Hap → ℝ) : Hap → ℝ
  | 0 => x 2
  | 1 => x 3
  | 2 => x 0
  | 3 => x 1

/-- Passenger-label swap sends the passenger frequency to `1 − p`. -/
theorem p_swapPassenger (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    p (swapPassenger x) = 1 - p x := by
  have h4 : x 2 + x 3 = 1 - (x 0 + x 1) := by
    have h := hn
    simp only [Fin.sum_univ_four] at h
    linarith
  simp only [p, swapPassenger]
  linarith

/-- Passenger-label swap sends the disequilibrium to `−D`. -/
theorem D_swapPassenger (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    D (swapPassenger x) = - D x := by
  have h3 : x 3 = 1 - x 0 - x 1 - x 2 := by
    have h := hn
    simp only [Fin.sum_univ_four] at h
    linarith
  simp only [D, p, q, swapPassenger, h3]
  ring

/-- Passenger-label swap preserves passenger heterozygosity
`H(p) = 2·p·(1−p)`. -/
theorem het_swapPassenger (x : Hap → ℝ) (hn : ∑ i, x i = 1) :
    het (p (swapPassenger x)) = het (p x) := by
  rw [p_swapPassenger x hn]
  exact (het_symm (p x)).symm

end LewontinParadox.TwoLocus
